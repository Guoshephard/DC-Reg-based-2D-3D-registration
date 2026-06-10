// dc_decomp_2d.hpp


#ifndef DC_DECOMP_2D_HPP
#define DC_DECOMP_2D_HPP

#include "lap_solver.hpp"
#include <vector>
#include <cmath>
#include <algorithm>

namespace DCDecomp2D {



// 2D �?
struct Point2D {
    double x, y;
    Point2D(double x_ = 0, double y_ = 0) : x(x_), y(y_) {}
};

// 变换参数 θ = [a, b, tx, ty]
struct Transform2D {
    double a, b, tx, ty;
    Transform2D(double a_ = 0, double b_ = 0, double tx_ = 0, double ty_ = 0)
        : a(a_), b(b_), tx(tx_), ty(ty_) {}
};

// 搜索盒子�?4维区间）
struct Box {
    double a_low, a_high;
    double b_low, b_high;
    double tx_low, tx_high;
    double ty_low, ty_high;
    
    // 获取盒子中心
    Transform2D center() const {
        return Transform2D(
            (a_low + a_high) / 2,
            (b_low + b_high) / 2,
            (tx_low + tx_high) / 2,
            (ty_low + ty_high) / 2
        );
    }
    
    // 获取最大边长（用于分支�?
    double max_width() const {
        return std::max({
            a_high - a_low,
            b_high - b_low,
            tx_high - tx_low,
            ty_high - ty_low
        });
    }
    
    // 生成 16 个顶�?
    std::vector<Transform2D> vertices() const {
        std::vector<Transform2D> verts;
        verts.reserve(16);
        
        std::vector<double> a_vals = {a_low, a_high};
        std::vector<double> b_vals = {b_low, b_high};
        std::vector<double> tx_vals = {tx_low, tx_high};
        std::vector<double> ty_vals = {ty_low, ty_high};
        
        for (double a : a_vals)
        for (double b : b_vals)
        for (double tx : tx_vals)
        for (double ty : ty_vals) {
            verts.push_back(Transform2D(a, b, tx, ty));
        }
        
        return verts;
    }
};

// ==================== 变换函数 ====================

/**
 * @brief 将源�? x 按参�? θ 变换
 */
inline Point2D transform_point(const Point2D& x, const Transform2D& theta) {
    return Point2D(
        theta.a * x.x - theta.b * x.y + theta.tx,
        theta.b * x.x + theta.a * x.y + theta.ty
    );
}

/**
 * @brief 构建 Jacobian 矩阵 J_i
 * 对于�? x = [x1, x2]^T
 * J_i = [x1, -x2, 1, 0;
 *        x2,  x1, 0, 1]
 */
inline std::vector<std::vector<double>> build_jacobian(const Point2D& x) {
    return {
        {x.x, -x.y, 1.0, 0.0},
        {x.y,  x.x, 0.0, 1.0}
    };
}

// ==================== 误差函数 ====================

/**
 * @brief 计算 E_ij(θ) = ||J_i * θ - y_j||^2
 */
inline double point_error(const Point2D& x, const Point2D& y, const Transform2D& theta) {
    Point2D x_trans = transform_point(x, theta);
    double dx = x_trans.x - y.x;
    double dy = x_trans.y - y.y;
    return dx * dx + dy * dy;
}

// ==================== DC 分解核心 ====================

/**
 * @brief 计算梯度 ∇E_ij(θ0)
 * 
 * 推导：E_ij(θ) = ||J_i θ - y_j||^2
 *      ∇E_ij = 2 * J_i^T * (J_i θ - y_j)
 * 
 * @param x         源点
 * @param y         目标�?
 * @param theta0    线性化�?
 * @return std::vector<double> 4维梯�? [∂E/∂a, ∂E/∂b, ∂E/∂tx, ∂E/∂ty]
 */
inline std::vector<double> compute_gradient(const Point2D& x, const Point2D& y,
                                             const Transform2D& theta0) {
    // 先计算变换后的点
    Point2D x_trans = transform_point(x, theta0);
    
    // 残差向量 r = x_trans - y
    double rx = x_trans.x - y.x;
    double ry = x_trans.y - y.y;
    
    // 梯度 = 2 * J^T * r
    // J = [x.x, -x.y, 1, 0; x.y, x.x, 0, 1]
    std::vector<double> grad(4);
    grad[0] = 2.0 * (rx * x.x + ry * x.y);      // ∂E/∂a
    grad[1] = 2.0 * (-rx * x.y + ry * x.x);     // ∂E/∂b
    grad[2] = 2.0 * rx;                          // ∂E/∂tx
    grad[3] = 2.0 * ry;                          // ∂E/∂ty
    
    return grad;
}

/**
 * @brief 计算线性化的下�? m_ij(θ)
 * 
 * m_ij(θ) = E_ij(θ0) + ∇E_ij(θ0)^T (θ - θ0)
 * 
 * 对于 2D 相似变换，E_ij 是凸函数，所以这是全局下界
 */
inline double linearized_cost(const Point2D& x, const Point2D& y,
                               const Transform2D& theta0, const Transform2D& theta) {
    // E_ij(θ0)
    double E0 = point_error(x, y, theta0);
    
    // 梯度
    std::vector<double> grad = compute_gradient(x, y, theta0);
    
    // Δθ
    double da = theta.a - theta0.a;
    double db = theta.b - theta0.b;
    double dtx = theta.tx - theta0.tx;
    double dty = theta.ty - theta0.ty;
    
    // 线性化�?
    double linearized = E0 + grad[0] * da + grad[1] * db + grad[2] * dtx + grad[3] * dty;
    
    // 数值安全：下界不应小于 0
    return std::max(0.0, linearized);
}

/**
 * @brief 构建代价矩阵（使用线性化下界�?
 * 
 * @param src       源点�?
 * @param tgt       目标点集
 * @param theta0    线性化�?
 * @param theta     当前顶点参数
 * @return std::vector<std::vector<double>> n×m 代价矩阵
 */
inline std::vector<std::vector<double>> build_cost_matrix(
    const std::vector<Point2D>& src,
    const std::vector<Point2D>& tgt,
    const Transform2D& theta0,
    const Transform2D& theta) {
    
    int n = src.size();
    int m = tgt.size();
    std::vector<std::vector<double>> cost(n, std::vector<double>(m));
    
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < m; ++j) {
            cost[i][j] = linearized_cost(src[i], tgt[j], theta0, theta);
        }
    }
    
    return cost;
}

/**
 * @brief 计算盒子的下�? LB(M)
 * 
 * LB(M) = min_{v∈V(M)} min_{P} Σ p_ij * m_ij(v)
 * 
 * @param box       搜索盒子
 * @param src       源点�?
 * @param tgt       目标点集
 * @return double   下界�?
 */
inline double compute_lower_bound(const Box& box,
                                   const std::vector<Point2D>& src,
                                   const std::vector<Point2D>& tgt) {
    Transform2D theta0 = box.center();
    std::vector<Transform2D> verts = box.vertices();
    
    double best_lb = 1e30;
    
    for (const auto& theta : verts) {
        // 构建线性化代价矩阵
        auto cost_matrix = build_cost_matrix(src, tgt, theta0, theta);
        
        // 求解 LAP
        double lap_cost = LAPSolver::solve(cost_matrix);
        
        if (lap_cost < best_lb) {
            best_lb = lap_cost;
        }
    }
    
    return best_lb;
}

/**
 * @brief 计算精确误差 E(θ)（用于上界更新）
 * 
 * @param theta     变换参数
 * @param src       源点�?
 * @param tgt       目标点集
 * @return double   最小匹配代�?
 */
inline double compute_exact_error(const Transform2D& theta,
                                   const std::vector<Point2D>& src,
                                   const std::vector<Point2D>& tgt) {
    int n = src.size();
    int m = tgt.size();
    std::vector<std::vector<double>> cost(n, std::vector<double>(m));
    
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < m; ++j) {
            cost[i][j] = point_error(src[i], tgt[j], theta);
        }
    }
    
    return LAPSolver::solve(cost);
}

} // namespace DCDecomp2D

#endif // DC_DECOMP_2D_HPP