// bnb_solver_2d.hpp
// 分支定界 (BnB) 求解器 - 2D 相似变换配准
// 使用 DC 分解计算紧致下界

#ifndef BNB_SOLVER_2D_HPP
#define BNB_SOLVER_2D_HPP

#include "dc_decomp_2d.hpp"
#include <queue>
#include <vector>
#include <limits>
#include <algorithm>
#include <iostream>

namespace BnBSolver2D {

using namespace DCDecomp2D;

// ==================== 带下界的盒子 ====================

struct BoxWithLB {
    Box box;
    double lower_bound;
    
    // 优先队列比较器（下界小的优先）
    bool operator<(const BoxWithLB& other) const {
        return lower_bound > other.lower_bound;  // 最小堆
    }
};

// ==================== 配置结构体 ====================

struct SolverConfig {
    double eps_theta = 0.01;      // 参数收敛精度
    double eps_error = 1e-6;      // 误差容差
    int max_iterations = 2000;    // 最大迭代次数
    int max_queue_size = 500;     // 最大队列大小
    
    SolverConfig() = default;
    SolverConfig(double et, double ee, int mi, int mq)
        : eps_theta(et), eps_error(ee), max_iterations(mi), max_queue_size(mq) {}
};

// ==================== BnB 求解器 ====================

class BnBSolver {
public:
    /**
     * @brief 构造函数
     * 
     * @param src       源点集
     * @param tgt       目标点集
     * @param init_box  初始搜索盒子
     * @param cfg       配置参数
     */
    BnBSolver(const std::vector<Point2D>& src,
              const std::vector<Point2D>& tgt,
              const Box& init_box,
              const SolverConfig& cfg = SolverConfig())
        : src_(src), tgt_(tgt), init_box_(init_box), cfg_(cfg) {}
    
    /**
     * @brief 主求解函数
     * 
     * @return Transform2D 全局最优变换参数
     */
    Transform2D solve() {
        // 1. 初始化优先队列
        std::priority_queue<BoxWithLB> queue;
        
        // 2. 初始上界：盒子中心点的精确误差
        Transform2D center = init_box_.center();
        double best_ub = compute_exact_error(center, src_, tgt_);
        Transform2D best_theta = center;
        
        std::cout << "[BnB] Initial upper bound: " << best_ub << std::endl;
        
        // 3. 计算初始盒子的下界并入队
        BoxWithLB init_item;
        init_item.box = init_box_;
        init_item.lower_bound = compute_lower_bound(init_box_, src_, tgt_);
        queue.push(init_item);
        
        std::cout << "[BnB] Initial lower bound: " << init_item.lower_bound << std::endl;
        
        // 4. 主循环
        int iteration = 0;
        int pruned = 0;
        
        while (!queue.empty()) {
            iteration++;
            
            // ===== 安全限制检查 =====
            if (iteration > cfg_.max_iterations) {
                std::cout << "[BnB] Stopped: max iterations (" << cfg_.max_iterations << ")" << std::endl;
                break;
            }
            if ((int)queue.size() > cfg_.max_queue_size) {
                std::cout << "[BnB] Stopped: queue too large (" << queue.size() << ")" << std::endl;
                break;
            }
            
            // 取出下界最小的盒子
            BoxWithLB current = queue.top();
            queue.pop();
            
            // 剪枝判断（严格剪枝）
            if (current.lower_bound > best_ub) {
                pruned++;
                continue;
            }
            
            // 收敛判断：盒子足够小
            if (current.box.max_width() < cfg_.eps_theta) {
                Transform2D theta_c = current.box.center();
                double error = compute_exact_error(theta_c, src_, tgt_);
                if (error < best_ub) {
                    best_ub = error;
                    best_theta = theta_c;
                    std::cout << "[BnB] Iter " << iteration 
                              << " - New best: " << best_ub << std::endl;
                }
                continue;
            }
            
            // 分支：分裂盒子
            auto children = split_box(current.box);
            
            // 处理每个子盒子
            for (const auto& child_box : children) {
                // 计算下界
                double lb = compute_lower_bound(child_box, src_, tgt_);
                
                // 严格剪枝
                if (lb > best_ub) {
                    continue;
                }
                
                // 计算中心点精确误差，更新上界
                Transform2D center_c = child_box.center();
                double exact = compute_exact_error(center_c, src_, tgt_);
                if (exact < best_ub) {
                    best_ub = exact;
                    best_theta = center_c;
                    std::cout << "[BnB] Iter " << iteration 
                              << " - New best: " << best_ub << std::endl;
                }
                
                // 子盒子入队
                if (child_box.max_width() >= cfg_.eps_theta) {
                    BoxWithLB item;
                    item.box = child_box;
                    item.lower_bound = lb;
                    queue.push(item);
                }
            }
            
            // 进度打印
            if (iteration % 500 == 0) {
                std::cout << "[BnB] Iter " << iteration 
                          << ", Queue size: " << queue.size()
                          << ", Best UB: " << best_ub
                          << ", Current LB: " << current.lower_bound << std::endl;
            }
        }
        
        std::cout << "[BnB] Done. Iterations: " << iteration 
                  << ", Pruned: " << pruned << std::endl;
        std::cout << "[BnB] Optimal error: " << best_ub << std::endl;
        
        return best_theta;
    }
    
private:
    /**
     * @brief 分裂盒子：沿最长边中点分割
     */
    std::vector<Box> split_box(const Box& box) {
        // 找到最长边
        double widths[4] = {
            box.a_high - box.a_low,
            box.b_high - box.b_low,
            box.tx_high - box.tx_low,
            box.ty_high - box.ty_low
        };
        
        int max_dim = 0;
        double max_width = widths[0];
        for (int i = 1; i < 4; ++i) {
            if (widths[i] > max_width) {
                max_width = widths[i];
                max_dim = i;
            }
        }
        
        Box child1 = box;
        Box child2 = box;
        
        double mid;
        switch (max_dim) {
            case 0:
                mid = (box.a_low + box.a_high) / 2.0;
                child1.a_high = mid;
                child2.a_low = mid;
                break;
            case 1:
                mid = (box.b_low + box.b_high) / 2.0;
                child1.b_high = mid;
                child2.b_low = mid;
                break;
            case 2:
                mid = (box.tx_low + box.tx_high) / 2.0;
                child1.tx_high = mid;
                child2.tx_low = mid;
                break;
            case 3:
                mid = (box.ty_low + box.ty_high) / 2.0;
                child1.ty_high = mid;
                child2.ty_low = mid;
                break;
        }
        
        return {child1, child2};
    }
    
private:
    std::vector<Point2D> src_;
    std::vector<Point2D> tgt_;
    Box init_box_;
    SolverConfig cfg_;  // ← 添加这个成员变量
};

} // namespace BnBSolver2D

#endif // BNB_SOLVER_2D_HPP