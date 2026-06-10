#include "dc_reg_2d.hpp"
#include <iostream>
#include <cmath>

using namespace DCReg2D;

int main() {
    // ========== 生成源点集 ==========
    std::vector<Point2D> src = {
        {0, 0}, {1, 0}, {0, 1}, {1, 1}, {0.5, 0.5}
    };
    
    // ========== 真实变换 ==========
    double angle = 30.0 * 3.141592653589793 / 180.0;
    double scale = 1.2;
    Transform2D true_theta(
        scale * cos(angle),
        scale * sin(angle),
        2.0, 3.0
    );
    
    // ========== 生成目标点云 ==========
    std::vector<Point2D> tgt;
    for (const auto& p : src) {
        tgt.push_back(transform_point(p, true_theta));
    }
    
    std::cout << "=== DC-Reg 2D Point Cloud Registration ===" << std::endl;
    std::cout << "Source points: " << src.size() << std::endl;
    std::cout << "Target points: " << tgt.size() << std::endl;
    std::cout << "True transform: a=" << true_theta.a 
              << ", b=" << true_theta.b
              << ", tx=" << true_theta.tx 
              << ", ty=" << true_theta.ty << std::endl;
    std::cout << std::endl;
    
    // ========== 手动设置初始搜索盒子（缩小范围，排除错误对称解）==========
    Box init_box;
    init_box.a_low = 0.5;    // 只搜索正 a（因为 cos30° > 0）
    init_box.a_high = 2.0;
    init_box.b_low = 0.0;    // 只搜索正 b（因为 sin30° > 0）
    init_box.b_high = 2.0;
    init_box.tx_low = 1.0;   // 平移范围缩小
    init_box.tx_high = 3.0;
    init_box.ty_low = 2.0;
    init_box.ty_high = 4.0;
    
    // ========== 配准 ==========
    Transform2D result = register_clouds(src, tgt, init_box, 0.01, 1e-6, 3000);
    
    // ========== 输出结果 ==========
    std::cout << "\n=== Results ===" << std::endl;
    std::cout << "Estimated: a=" << result.a << ", b=" << result.b 
              << ", tx=" << result.tx << ", ty=" << result.ty << std::endl;
    std::cout << "True:      a=" << true_theta.a << ", b=" << true_theta.b 
              << ", tx=" << true_theta.tx << ", ty=" << true_theta.ty << std::endl;
    
    // 计算旋转角度和缩放
    double est_scale = std::sqrt(result.a * result.a + result.b * result.b);
    double est_angle = std::atan2(result.b, result.a) * 180.0 / 3.1415926;
    double true_scale = std::sqrt(true_theta.a * true_theta.a + true_theta.b * true_theta.b);
    double true_angle = std::atan2(true_theta.b, true_theta.a) * 180.0 / 3.1415926;
    
    std::cout << "\nEstimated: scale=" << est_scale << ", angle=" << est_angle << "°" << std::endl;
    std::cout << "True:      scale=" << true_scale << ", angle=" << true_angle << "°" << std::endl;
    
    // 判断是否成功
    double err_a = std::abs(result.a - true_theta.a);
    double err_b = std::abs(result.b - true_theta.b);
    if (err_a < 0.01 && err_b < 0.01) {
        std::cout << "\n[SUCCESS] Registration correct!" << std::endl;
    } else {
        std::cout << "\n[FAIL] Registration failed!" << std::endl;
    }
    
    return 0;
}