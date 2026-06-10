// lap_solver.hpp
// 线性分配问题 (LAP) 求解器工具箱
// 封装 JVC 算法，提供简洁的接口

#ifndef LAP_SOLVER_HPP
#define LAP_SOLVER_HPP

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>

namespace LAPSolver {

// ==================== 枚举定义 ====================

enum class Mode {
    MINIMIZE,   // 最小化总代价
    MAXIMIZE    // 最大化总代价
};

// ==================== 核心求解函数 ====================

/**
 * @brief 求解线性分配问题
 * 
 * @param cost      n×m 代价矩阵（n 行 m 列，n <= m）
 * @param mode      最小化或最大化
 * @param rowsol    输出：每行匹配的列索引
 * @return double   最优总代价
 */
inline double solve(const std::vector<std::vector<double>>& cost,
                    Mode mode,
                    std::vector<int>& rowsol) {
    int n = cost.size();      // 行数（源点数）
    int m = cost[0].size();   // 列数（目标点数）
    
    if (n == 0 || m == 0) return 0.0;
    
    // 扩展成方阵（如果 n < m）
    int dim = std::max(n, m);
    std::vector<std::vector<double>> square(dim, std::vector<double>(dim, 0.0));
    
    // 填充实际代价
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            square[i][j] = cost[i][j];
    
    // 虚拟行/列填 0（表示不匹配）
    // 虚拟行（n 到 dim-1）：不存在的源点，匹配代价 0
    // 虚拟列（m 到 dim-1）：在扩展时自然为 0
    
    // 处理最大化：取负
    std::vector<std::vector<double>> work = square;
    if (mode == Mode::MAXIMIZE) {
        for (int i = 0; i < dim; ++i)
            for (int j = 0; j < dim; ++j)
                work[i][j] = -square[i][j];
    }
    
    // ========== Jonker-Volgenant 算法实现 ==========
    // 辅助数组
    std::vector<double> u(dim, 0.0);
    std::vector<double> v(dim, 0.0);
    std::vector<int> matches(dim, 0);
    std::vector<int> free_rows;
    std::vector<double> d(dim, 0.0);
    std::vector<int> pred(dim, 0);
    std::vector<int> collist(dim, 0);
    std::vector<int> colsol(dim, -1);
    rowsol.assign(dim, -1);
    
    const double INF = 1e30;
    const double EPS = 1e-9;
    
    // 列规约
    for (int j = dim - 1; j >= 0; --j) {
        double dmin = work[0][j];
        int imin = 0;
        for (int i = 1; i < dim; ++i) {
            if (work[i][j] < dmin) {
                dmin = work[i][j];
                imin = i;
            }
        }
        v[j] = dmin;
        matches[imin]++;
        if (matches[imin] == 1) {
            rowsol[imin] = j;
            colsol[j] = imin;
        } else if (v[j] < v[rowsol[imin]]) {
            int j1 = rowsol[imin];
            rowsol[imin] = j;
            colsol[j] = imin;
            colsol[j1] = -1;
        } else {
            colsol[j] = -1;
        }
    }
    
    // 转移规约
    for (int i = 0; i < dim; ++i) {
        if (matches[i] == 0) {
            free_rows.push_back(i);
        } else if (matches[i] == 1) {
            int j1 = rowsol[i];
            double min_val = INF;
            for (int j = 0; j < dim; ++j) {
                double val = work[i][j] - v[j];
                if (j != j1 && val < min_val) min_val = val;
            }
            if (min_val < INF) v[j1] -= min_val;
        }
    }
    
    // 增广行规约
    for (int loop = 0; loop < 2; ++loop) {
        std::vector<int> new_free;
        for (int idx = 0; idx < (int)free_rows.size(); ++idx) {
            int i = free_rows[idx];
            double dmin = INF, dsubmin = INF;
            int j1 = -1, j2 = -1;
            for (int j = 0; j < dim; ++j) {
                double val = work[i][j] - v[j];
                if (val < dmin) {
                    dsubmin = dmin;
                    dmin = val;
                    j2 = j1;
                    j1 = j;
                } else if (val < dsubmin) {
                    dsubmin = val;
                    j2 = j;
                }
            }
            int i0 = (j1 >= 0) ? colsol[j1] : -1;
            if (dsubmin - dmin > EPS) {
                if (j1 >= 0) v[j1] -= (dsubmin - dmin);
            } else {
                if (i0 >= 0) {
                    j1 = j2;
                    i0 = colsol[j2];
                }
            }
            rowsol[i] = j1;
            if (j1 >= 0) colsol[j1] = i;
            if (i0 >= 0) new_free.push_back(i0);
        }
        free_rows = new_free;
    }
    
    // Dijkstra 增广
    for (int f = 0; f < (int)free_rows.size(); ++f) {
        int freerow = free_rows[f];
        for (int j = 0; j < dim; ++j) {
            d[j] = work[freerow][j] - v[j];
            pred[j] = freerow;
            collist[j] = j;
        }
        int low = 0, up = 0;
        int endofpath = -1;
        bool found = false;
        while (!found) {
            if (up == low) {
                double dmin = d[collist[up]];
                up++;
                for (int k = up; k < dim; ++k) {
                    int j = collist[k];
                    double h = d[j];
                    if (h < dmin || std::abs(h - dmin) < EPS) {
                        if (h < dmin) {
                            up = low;
                            dmin = h;
                        }
                        std::swap(collist[k], collist[up]);
                        up++;
                    }
                }
                for (int k = low; k < up; ++k) {
                    if (colsol[collist[k]] < 0) {
                        endofpath = collist[k];
                        found = true;
                        break;
                    }
                }
            }
            if (!found) {
                int j1 = collist[low];
                low++;
                int i = colsol[j1];
                double h = work[i][j1] - v[j1] - d[j1];
                for (int k = up; k < dim; ++k) {
                    int j = collist[k];
                    double v2 = work[i][j] - v[j] - h;
                    if (v2 < d[j]) {
                        pred[j] = i;
                        if (std::abs(v2 - d[j1]) < EPS) {
                            if (colsol[j] < 0) {
                                endofpath = j;
                                found = true;
                                break;
                            } else {
                                std::swap(collist[k], collist[up]);
                                up++;
                            }
                        }
                        d[j] = v2;
                    }
                }
            }
        }
        for (int k = 0; k < low; ++k) {
            int j1 = collist[k];
            v[j1] += d[j1] - d[endofpath];
        }
        while (true) {
            int i = pred[endofpath];
            colsol[endofpath] = i;
            int j1 = endofpath;
            endofpath = rowsol[i];
            rowsol[i] = j1;
            if (i == freerow) break;
        }
    }
    
    // 计算总代价
    double total = 0.0;
    for (int i = 0; i < n; ++i) {
        int j = rowsol[i];
        if (j >= 0 && j < m) {
            total += cost[i][j];
        }
    }
    
    // 截断 rowsol 到实际行数
    rowsol.resize(n);
    
    return total;
}

/**
 * @brief 简化版：最小化，不关心匹配结果
 */
inline double solve(const std::vector<std::vector<double>>& cost) {
    std::vector<int> dummy;
    return solve(cost, Mode::MINIMIZE, dummy);
}

/**
 * @brief 简化版：只返回匹配结果
 */
inline double solve(const std::vector<std::vector<double>>& cost,
                    std::vector<int>& rowsol) {
    return solve(cost, Mode::MINIMIZE, rowsol);
}

} // namespace LAPSolver

#endif // LAP_SOLVER_HPP