/* 
 * 文件头注释：说明文件所属项目、开发者信息和使用条款
 * This file is part of FAST-LIVO2: Fast, Direct LiDAR-Inertial-Visual Odometry.
 * Developer: Chunran Zheng <zhengcr@connect.hku.hk>
 * For commercial use, please contact me at <zhengcr@connect.hku.hk> or
 * Prof. Fu Zhang at <fuzhang@hku.hk>.
 * This file is subject to the terms and conditions outlined in the 'LICENSE' file,
 * which is included as part of this source code package.
 */

// 包含IMU处理类的头文件
#include "IMU_Processing.h"

// 定义点云排序函数：按时间戳(curvature字段)升序排列
const bool time_list(PointType &x, PointType &y) { 
    return (x.curvature < y.curvature); 
}

// IMU处理类构造函数初始化
ImuProcess::ImuProcess() : 
    Eye3d(M3D::Identity()),  // 初始化3x3单位矩阵
    Zero3d(0, 0, 0),        // 初始化零向量
    b_first_frame(true),    // 标记为第一帧
    imu_need_init(true)     // 标记需要初始化IMU
{
    init_iter_num = 1;      // 初始化迭代计数器
    // 初始化各种协方差参数
    cov_acc = V3D(0.1, 0.1, 0.1);       // 加速度计测量噪声协方差
    cov_gyr = V3D(0.1, 0.1, 0.1);       // 陀螺仪测量噪声协方差
    cov_bias_gyr = V3D(0.1, 0.1, 0.1);  // 陀螺仪偏置噪声协方差
    cov_bias_acc = V3D(0.1, 0.1, 0.1);  // 加速度计偏置噪声协方差
    cov_inv_expo = 0.2;                 // 时间偏移估计噪声协方差
    
    // 初始化测量均值
    mean_acc = V3D(0, 0, -1.0);  // 加速度均值(默认重力方向)
    mean_gyr = V3D(0, 0, 0);     // 角速度均值
    
    // 初始化状态变量
    angvel_last = Zero3d;    // 上一帧角速度
    acc_s_last = Zero3d;     // 上一帧加速度
    Lid_offset_to_IMU = Zero3d;  // LiDAR到IMU的平移外参
    Lid_rot_to_IMU = Eye3d;      // LiDAR到IMU的旋转外参
    
    // 初始化消息指针
    last_imu.reset(new sensor_msgs::Imu());  // 上一帧IMU数据
    cur_pcl_un_.reset(new PointCloudXYZI()); // 当前去畸变点云
}

// IMU处理类析构函数
ImuProcess::~ImuProcess() {}

// 重置IMU处理状态
void ImuProcess::Reset()
{
    ROS_WARN("Reset ImuProcess");
    // 重置各种状态变量
    mean_acc = V3D(0, 0, -1.0);
    mean_gyr = V3D(0, 0, 0);
    angvel_last = Zero3d;
    imu_need_init = true;  // 标记需要重新初始化
    init_iter_num = 1;
    
    // 清空IMU位姿缓存
    IMUpose.clear();
    
    // 重置消息指针
    last_imu.reset(new sensor_msgs::Imu());
    cur_pcl_un_.reset(new PointCloudXYZI());
}

// 禁用IMU功能
void ImuProcess::disable_imu()
{
    cout << "IMU Disabled !!!!!" << endl;
    imu_en = false;        // 禁用IMU标志
    imu_need_init = false; // 不需要初始化
}

// 禁用重力估计
void ImuProcess::disable_gravity_est()
{
    cout << "Online Gravity Estimation Disabled !!!!!" << endl;
    gravity_est_en = false; // 禁用重力估计标志
}

// 禁用偏置估计
void ImuProcess::disable_bias_est()
{
    cout << "Bias Estimation Disabled !!!!!" << endl;
    ba_bg_est_en = false;  // 禁用偏置估计标志
}

// 禁用曝光时间估计
void ImuProcess::disable_exposure_est()
{
    cout << "Online Time Offset Estimation Disabled !!!!!" << endl;
    exposure_estimate_en = false; // 禁用时间偏移估计标志
}

// 设置LiDAR到IMU的外参(4x4变换矩阵)
void ImuProcess::set_extrinsic(const MD(4, 4) & T)
{
    // 从变换矩阵提取平移和旋转部分
    Lid_offset_to_IMU = T.block<3, 1>(0, 3); // 平移向量
    Lid_rot_to_IMU = T.block<3, 3>(0, 0);   // 旋转矩阵
}

// 设置LiDAR到IMU的外参(仅平移)
void ImuProcess::set_extrinsic(const V3D &transl)
{
    Lid_offset_to_IMU = transl;  // 设置平移
    Lid_rot_to_IMU.setIdentity(); // 旋转设为单位矩阵
}

// 设置LiDAR到IMU的外参(平移和旋转)
void ImuProcess::set_extrinsic(const V3D &transl, const M3D &rot)
{
    Lid_offset_to_IMU = transl; // 设置平移
    Lid_rot_to_IMU = rot;      // 设置旋转
}

// 设置陀螺仪噪声协方差缩放因子
void ImuProcess::set_gyr_cov_scale(const V3D &scaler) { 
    cov_gyr = scaler; 
}

// 设置加速度计噪声协方差缩放因子
void ImuProcess::set_acc_cov_scale(const V3D &scaler) { 
    cov_acc = scaler; 
}

// 设置陀螺仪偏置噪声协方差
void ImuProcess::set_gyr_bias_cov(const V3D &b_g) { 
    cov_bias_gyr = b_g; 
}

// 设置时间偏移估计噪声协方差
void ImuProcess::set_inv_expo_cov(const double &inv_expo) { 
    cov_inv_expo = inv_expo; 
}

// 设置加速度计偏置噪声协方差
void ImuProcess::set_acc_bias_cov(const V3D &b_a) { 
    cov_bias_acc = b_a; 
}

// 设置IMU初始化需要的帧数
void ImuProcess::set_imu_init_frame_num(const int &num) { 
    MAX_INI_COUNT = num; 
}

// IMU初始化函数
void ImuProcess::IMU_init(const MeasureGroup &meas, StatesGroup &state_inout, int &N)
{
    /** 1. 初始化重力方向、陀螺仪偏置、加速度和角速度协方差
     ** 2. 将加速度测量归一化为单位重力 **/
    ROS_INFO("IMU Initializing: %.1f %%", double(N) / MAX_INI_COUNT * 100);
    V3D cur_acc, cur_gyr;

    // 处理第一帧IMU数据
    if (b_first_frame)
    {
        Reset();  // 重置状态
        N = 1;    // 初始化计数器
        b_first_frame = false; // 标记已处理第一帧
        
        // 获取第一帧IMU数据
        const auto &imu_acc = meas.imu.front()->linear_acceleration;
        const auto &gyr_acc = meas.imu.front()->angular_velocity;
        
        // 初始化均值
        mean_acc << imu_acc.x, imu_acc.y, imu_acc.z;
        mean_gyr << gyr_acc.x, gyr_acc.y, gyr_acc.z;
    }

    // 遍历所有IMU数据计算均值
    for (const auto &imu : meas.imu)
    {
        const auto &imu_acc = imu->linear_acceleration;
        const auto &gyr_acc = imu->angular_velocity;
        
        // 获取当前IMU测量值
        cur_acc << imu_acc.x, imu_acc.y, imu_acc.z;
        cur_gyr << gyr_acc.x, gyr_acc.y, gyr_acc.z;

        // 递推计算均值
        mean_acc += (cur_acc - mean_acc) / N;
        mean_gyr += (cur_gyr - mean_gyr) / N;

        N++; // 增加计数器
    }
    
    // 计算重力方向和初始状态
    IMU_mean_acc_norm = mean_acc.norm(); // 加速度均值范数
    state_inout.gravity = -mean_acc / mean_acc.norm() * G_m_s2; // 重力向量
    state_inout.rot_end = Eye3d; // 初始旋转为单位矩阵
    state_inout.bias_g = Zero3d; // 初始陀螺仪偏置为零
    
    // 保存最后一帧IMU数据
    last_imu = meas.imu.back();
}

// 不使用IMU的前向传播函数
void ImuProcess::Forward_without_imu(LidarMeasureGroup &meas, StatesGroup &state_inout, PointCloudXYZI &pcl_out)
{
    // 复制点云数据
    pcl_out = *(meas.lidar);
    
    /*** 按时间戳对点云排序 ***/
    const double &pcl_beg_time = meas.lidar_frame_beg_time;
    sort(pcl_out.points.begin(), pcl_out.points.end(), time_list);
    
    // 计算点云结束时间
    const double &pcl_end_time = pcl_beg_time + pcl_out.points.back().curvature / double(1000);
    meas.last_lio_update_time = pcl_end_time;
    const double &pcl_end_offset_time = pcl_out.points.back().curvature / double(1000);

    // 状态转移矩阵和噪声协方差矩阵
    MD(DIM_STATE, DIM_STATE) F_x, cov_w;
    double dt = 0;

    // 处理第一帧的特殊情况
    if (b_first_frame)
    {
        dt = 0.1; // 初始时间间隔
        b_first_frame = false; // 标记已处理第一帧
    }
    else
    {
        dt = pcl_beg_time - time_last_scan; // 计算时间间隔
    }

    time_last_scan = pcl_beg_time; // 更新上一帧时间

    /* 计算状态转移矩阵 */
    M3D Exp_f = Exp(state_inout.bias_g, dt); // 指数映射计算旋转变化

    F_x.setIdentity(); // 初始化为单位矩阵
    cov_w.setZero();   // 初始化噪声协方差为零

    // 填充状态转移矩阵
    F_x.block<3, 3>(0, 0) = Exp(state_inout.bias_g, -dt); // 旋转部分
    F_x.block<3, 3>(0, 10) = Eye3d * dt; // 陀螺仪偏置相关部分
    F_x.block<3, 3>(3, 7) = Eye3d * dt;  // 速度相关部分

    // 填充噪声协方差矩阵
    cov_w.block<3, 3>(10, 10).diagonal() = cov_gyr * dt * dt; // 陀螺仪噪声
    cov_w.block<3, 3>(7, 7).diagonal() = cov_acc * dt * dt;   // 加速度噪声

    // 协方差传播
    state_inout.cov = F_x * state_inout.cov * F_x.transpose() + cov_w;

    // 状态传播
    state_inout.rot_end = state_inout.rot_end * Exp_f; // 旋转更新
    state_inout.pos_end = state_inout.pos_end + state_inout.vel_end * dt; // 位置更新

    // 如果不是L515雷达，进行点云去畸变
    if (lidar_type != L515)
    {
        auto it_pcl = pcl_out.points.end() - 1;
        double dt_j = 0.0;
        for(; it_pcl != pcl_out.points.begin(); it_pcl--)
        {
            // 计算每个点的时间偏移
            dt_j= pcl_end_offset_time - it_pcl->curvature/double(1000);
            
            // 计算旋转补偿
            M3D R_jk(Exp(state_inout.bias_g, - dt_j));
            
            // 获取点坐标
            V3D P_j(it_pcl->x, it_pcl->y, it_pcl->z);
            
            // 计算平移补偿
            V3D p_jk = - state_inout.rot_end.transpose() * state_inout.vel_end * dt_j;
            
            // 补偿点坐标
            V3D P_compensate = R_jk * P_j + p_jk;
            
            // 保存补偿后的点
            it_pcl->x = P_compensate(0);
            it_pcl->y = P_compensate(1);
            it_pcl->z = P_compensate(2);
        }
    }
}

// 点云去畸变函数
void ImuProcess::UndistortPcl(LidarMeasureGroup &lidar_meas, StatesGroup &state_inout, PointCloudXYZI &pcl_out)
{
    double t0 = omp_get_wtime(); // 记录开始时间
    pcl_out.clear(); // 清空输出点云
    
    /*** 将上一帧的IMU数据添加到当前帧头部 ***/
    MeasureGroup &meas = lidar_meas.measures.back();
    auto v_imu = meas.imu;
    v_imu.push_front(last_imu); // 添加上一帧IMU数据
    
    // 获取IMU数据时间范围
    const double &imu_beg_time = v_imu.front()->header.stamp.toSec();
    const double &imu_end_time = v_imu.back()->header.stamp.toSec();
    const double prop_beg_time = last_prop_end_time;
    
    // 计算传播结束时间
    const double prop_end_time = lidar_meas.lio_vio_flg == LIO ? meas.lio_time : meas.vio_time;

    // 如果是LIO模式，初始化IMU位姿缓存
    if (lidar_meas.lio_vio_flg == LIO)
    {
        pcl_wait_proc.resize(lidar_meas.pcl_proc_cur->points.size());
        pcl_wait_proc = *(lidar_meas.pcl_proc_cur);
        lidar_meas.lidar_scan_index_now = 0;
        
        // 添加初始位姿到IMU位姿缓存
        IMUpose.push_back(set_pose6d(0.0, acc_s_last, angvel_last, 
                                    state_inout.vel_end, state_inout.pos_end, 
                                    state_inout.rot_end));
    }

    /*** 初始化IMU状态变量 ***/
    V3D acc_imu(acc_s_last), angvel_avr(angvel_last), acc_avr, 
        vel_imu(state_inout.vel_end), pos_imu(state_inout.pos_end);
    M3D R_imu(state_inout.rot_end);
    
    // 状态转移矩阵和噪声协方差矩阵
    MD(DIM_STATE, DIM_STATE) F_x, cov_w;
    double dt, dt_all = 0.0;
    double offs_t;
    double tau;
    
    // 初始化时间偏移参数
    if (!imu_time_init)
    {
        tau = 1.0; // 初始时间偏移参数
        imu_time_init = true;
    }
    else
    {
        tau = state_inout.inv_expo_time; // 使用状态中的时间偏移参数
    }

    // 根据模式(LIO/VIO)进行处理
    switch (lidar_meas.lio_vio_flg)
    {
    case LIO:
    case VIO:
        dt = 0;
        // 遍历IMU数据进行前向传播
        for (int i = 0; i < v_imu.size() - 1; i++)
        {
            auto head = v_imu[i];   // 当前IMU数据
            auto tail = v_imu[i+1]; // 下一IMU数据

            // 跳过过早的IMU数据
            if (tail->header.stamp.toSec() < prop_beg_time) continue;

            // 计算平均角速度和加速度
            angvel_avr << 0.5 * (head->angular_velocity.x + tail->angular_velocity.x),
                          0.5 * (head->angular_velocity.y + tail->angular_velocity.y),
                          0.5 * (head->angular_velocity.z + tail->angular_velocity.z);

            acc_avr << 0.5 * (head->linear_acceleration.x + tail->linear_acceleration.x),
                       0.5 * (head->linear_acceleration.y + tail->linear_acceleration.y),
                       0.5 * (head->linear_acceleration.z + tail->linear_acceleration.z);

            // 写入调试信息
            fout_imu << setw(10) << head->header.stamp.toSec() - first_lidar_time 
                     << " " << angvel_avr.transpose() << " " << acc_avr.transpose() << endl;

            // 去除偏置
            angvel_avr -= state_inout.bias_g; // 减去陀螺仪偏置
            acc_avr = acc_avr * G_m_s2 / mean_acc.norm() - state_inout.bias_a; // 归一化并减去加速度偏置

            // 计算时间间隔
            if (head->header.stamp.toSec() < prop_beg_time)
            {
                dt = tail->header.stamp.toSec() - last_prop_end_time;
                offs_t = tail->header.stamp.toSec() - prop_beg_time;
            }
            else if (i != v_imu.size() - 2)
            {
                dt = tail->header.stamp.toSec() - head->header.stamp.toSec();
                offs_t = tail->header.stamp.toSec() - prop_beg_time;
            }
            else
            {
                dt = prop_end_time - head->header.stamp.toSec();
                offs_t = prop_end_time - prop_beg_time;
            }

            dt_all += dt; // 累计总时间

            /* 计算状态转移矩阵 */
            M3D acc_avr_skew;
            M3D Exp_f = Exp(angvel_avr, dt); // 旋转变化
            acc_avr_skew << SKEW_SYM_MATRX(acc_avr); // 加速度的斜对称矩阵

            F_x.setIdentity(); // 初始化状态转移矩阵
            cov_w.setZero();   // 初始化噪声协方差

            // 填充状态转移矩阵
            F_x.block<3, 3>(0, 0) = Exp(angvel_avr, -dt); // 旋转部分
            if (ba_bg_est_en) F_x.block<3, 3>(0, 10) = -Eye3d * dt; // 陀螺仪偏置相关
            F_x.block<3, 3>(3, 7) = Eye3d * dt;  // 速度相关
            F_x.block<3, 3>(7, 0) = -R_imu * acc_avr_skew * dt; // 加速度相关
            if (ba_bg_est_en) F_x.block<3, 3>(7, 13) = -R_imu * dt; // 加速度偏置相关
            if (gravity_est_en) F_x.block<3, 3>(7, 16) = Eye3d * dt; // 重力相关

            // 填充噪声协方差
            if (exposure_estimate_en) cov_w(6, 6) = cov_inv_expo * dt * dt; // 时间偏移噪声
            cov_w.block<3, 3>(0, 0).diagonal() = cov_gyr * dt * dt; // 陀螺仪噪声
            cov_w.block<3, 3>(7, 7) = R_imu * cov_acc.asDiagonal() * R_imu.transpose() * dt * dt; // 加速度噪声
            cov_w.block<3, 3>(10, 10).diagonal() = cov_bias_gyr * dt * dt; // 陀螺仪偏置噪声
            cov_w.block<3, 3>(13, 13).diagonal() = cov_bias_acc * dt * dt; // 加速度偏置噪声

            // 协方差传播
            state_inout.cov = F_x * state_inout.cov * F_x.transpose() + cov_w;

            /* IMU姿态传播 */
            R_imu = R_imu * Exp_f; // 旋转更新

            /* 计算全局坐标系下的加速度 */
            acc_imu = R_imu * acc_avr + state_inout.gravity;

            /* 位置传播 */
            pos_imu = pos_imu + vel_imu * dt + 0.5 * acc_imu * dt * dt;

            /* 速度传播 */
            vel_imu = vel_imu + acc_imu * dt;

            /* 保存当前IMU状态 */
            angvel_last = angvel_avr;
            acc_s_last = acc_imu;

            // 保存IMU位姿到缓存
            IMUpose.push_back(set_pose6d(offs_t, acc_imu, angvel_avr, vel_imu, pos_imu, R_imu));
        }

        // 更新最后传播时间
        lidar_meas.last_lio_update_time = prop_end_time;
        break;
    }

    // 更新状态变量
    state_inout.vel_end = vel_imu;
    state_inout.rot_end = R_imu;
    state_inout.pos_end = pos_imu;
    state_inout.inv_expo_time = tau;

    // 保存最后一帧IMU数据和传播时间
    last_imu = v_imu.back();
    last_prop_end_time = prop_end_time;

    double t1 = omp_get_wtime(); // 记录前向传播结束时间

    // 如果没有等待处理的点云，直接返回
    if (pcl_wait_proc.points.size() < 1) return;

    /*** 对每个LiDAR点进行去畸变(反向传播)，仅用于LIO更新 ***/
    if (lidar_meas.lio_vio_flg == LIO)
    {
        auto it_pcl = pcl_wait_proc.points.end() - 1;
        
        // 计算外参相关变换
        M3D extR_Ri(Lid_rot_to_IMU.transpose() * state_inout.rot_end.transpose());
        V3D exrR_extT(Lid_rot_to_IMU.transpose() * Lid_offset_to_IMU);
        
        // 反向遍历IMU位姿缓存
        for (auto it_kp = IMUpose.end() - 1; it_kp != IMUpose.begin(); it_kp--)
        {
            auto head = it_kp - 1; // 前一个IMU位姿
            auto tail = it_kp;     // 当前IMU位姿
            
            // 从位姿缓存中提取状态
            R_imu << MAT_FROM_ARRAY(head->rot); // 旋转矩阵
            acc_imu << VEC_FROM_ARRAY(head->acc); // 加速度
            vel_imu << VEC_FROM_ARRAY(head->vel); // 速度
            pos_imu << VEC_FROM_ARRAY(head->pos); // 位置
            angvel_avr << VEC_FROM_ARRAY(head->gyr); // 角速度

            // 处理时间戳在当前IMU区间内的点云
            for (; it_pcl->curvature / double(1000) > head->offset_time; it_pcl--)
            {
                // 计算点相对于IMU位姿的时间差
                dt = it_pcl->curvature / double(1000) - head->offset_time;

                /* 变换到'end'帧 */
                M3D R_i(R_imu * Exp(angvel_avr, dt)); // 点对应时刻的旋转
                V3D T_ei(pos_imu + vel_imu * dt + 0.5 * acc_imu * dt * dt - state_inout.pos_end); // 点对应时刻的平移

                // 获取点坐标
                V3D P_i(it_pcl->x, it_pcl->y, it_pcl->z);
                
                // 计算补偿后的点坐标
                V3D P_compensate = (extR_Ri * (R_i * (Lid_rot_to_IMU * P_i + Lid_offset_to_IMU) + T_ei) - exrR_extT);

                // 保存补偿后的点
                it_pcl->x = P_compensate(0);
                it_pcl->y = P_compensate(1);
                it_pcl->z = P_compensate(2);

                // 如果已经处理到第一个点，则退出
                if (it_pcl == pcl_wait_proc.points.begin()) break;
            }
        }
        
        // 保存处理后的点云并清空缓存
        pcl_out = pcl_wait_proc;
        pcl_wait_proc.clear();
        IMUpose.clear();
    }
}

// 主处理函数
void ImuProcess::Process2(LidarMeasureGroup &lidar_meas, StatesGroup &stat, PointCloudXYZI::Ptr cur_pcl_un_)
{
    double t1, t2, t3;
    t1 = omp_get_wtime(); // 记录开始时间
    
    // 检查输入有效性
    ROS_ASSERT(lidar_meas.lidar != nullptr);
    
    // 如果IMU被禁用，直接使用不带IMU的前向传播
    if (!imu_en)
    {
        Forward_without_imu(lidar_meas, stat, *cur_pcl_un_);
        return;
    }

    // 获取最后一组测量数据
    MeasureGroup meas = lidar_meas.measures.back();

    // 如果需要初始化IMU
    if (imu_need_init)
    {
        double pcl_end_time = lidar_meas.lio_vio_flg == LIO ? meas.lio_time : meas.vio_time;
        
        // 如果没有IMU数据，直接返回
        if (meas.imu.empty()) { return; };
        
        /// 第一帧LiDAR数据
        IMU_init(meas, stat, init_iter_num); // 初始化IMU

        imu_need_init = true; // 标记需要初始化
        last_imu = meas.imu.back(); // 保存最后一帧IMU数据

        // 如果完成足够的初始化迭代
        if (init_iter_num > MAX_INI_COUNT)
        {
            imu_need_init = false; // 标记初始化完成
            // 打印初始化结果
            ROS_INFO("IMU Initials: Gravity: %.4f %.4f %.4f %.4f; acc covarience: "
                     "%.8f %.8f %.8f; gry covarience: %.8f %.8f %.8f \n",
                     stat.gravity[0], stat.gravity[1], stat.gravity[2], mean_acc.norm(), 
                     cov_acc[0], cov_acc[1], cov_acc[2], cov_gyr[0], cov_gyr[1], cov_gyr[2]);
            ROS_INFO("IMU Initials: ba covarience: %.8f %.8f %.8f; bg covarience: "
                     "%.8f %.8f %.8f",
                     cov_bias_acc[0], cov_bias_acc[1], cov_bias_acc[2], 
                     cov_bias_gyr[0], cov_bias_gyr[1], cov_bias_gyr[2]);
                     
            // 打开IMU数据记录文件
            fout_imu.open(DEBUG_FILE_DIR("imu.txt"), ios::out);
        }

        return;
    }

    // 执行点云去畸变
    UndistortPcl(lidar_meas, stat, *cur_pcl_un_);
}
