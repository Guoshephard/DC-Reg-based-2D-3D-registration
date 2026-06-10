// dc_reg_2d.hpp
// DC-Reg 2D 配准完整接口

#ifndef DC_REG_2D_HPP
#define DC_REG_2D_HPP

#include "bnb_solver_2d.hpp"
#include <vector>

namespace DCReg2D {

using namespace DCDecomp2D;
using namespace BnBSolver2D;

/**
 * @brief 2D 点云配准主函数
 * 
 * @param src       源点集
 * @param tgt       目标点集
 * @param init_box  初始搜索范围（默认自动计算）
 * @param eps_theta 参数精度（默认 0.05）
 * @param eps_error 误差容差（默认 1e-3）
 * @param max_iter  最大迭代次数（默认 2000）
 * @return Transform2D 最优变换参数
 */
inline Transform2D register_clouds(
    const std::vector<Point2D>& src,
    const std::vector<Point2D>& tgt,
    Box init_box = Box(),
    double eps_theta = 0.05,      // 放宽精度，加快收敛
    double eps_error = 1e-3,      // 放宽容差
    int max_iter = 2000) {
    
    // 自动计算平移范围
    if (init_box.a_low == 0 && init_box.a_high == 0 &&
        init_box.b_low == 0 && init_box.b_high == 0) {
        
        double tx_min = 1e20, tx_max = -1e20;
        double ty_min = 1e20, ty_max = -1e20;
        for (const auto& p : tgt) {
            tx_min = std::min(tx_min, p.x);
            tx_max = std::max(tx_max, p.x);
            ty_min = std::min(ty_min, p.y);
            ty_max = std::max(ty_max, p.y);
        }
        
        double src_span = 0.0;
        for (const auto& p : src) {
            src_span = std::max(src_span, std::abs(p.x));
            src_span = std::max(src_span, std::abs(p.y));
        }
        double margin = 2.0 * src_span;
        
        init_box.a_low = -2.0;   init_box.a_high = 2.0;
        init_box.b_low = -2.0;   init_box.b_high = 2.0;
        init_box.tx_low = tx_min - margin;
        init_box.tx_high = tx_max + margin;
        init_box.ty_low = ty_min - margin;
        init_box.ty_high = ty_max + margin;
    }
    
    SolverConfig cfg(eps_theta, eps_error, max_iter, 1000);
    BnBSolver solver(src, tgt, init_box, cfg);
    return solver.solve();
}

} // namespace DCReg2D

#endif // DC_REG_2D_HPP