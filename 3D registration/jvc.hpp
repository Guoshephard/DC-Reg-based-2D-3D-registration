// jvc.hpp
// Jonker-Volgenant (JVC) 算法求解线性分配问题
// 纯 C++11 实现，无第三方依赖

#ifndef JVC_HPP
#define JVC_HPP

#include <vector>
#include <cmath>
#include <limits>

namespace JVC {

// 搜索方向枚举
enum class SearchParam {
    Min,  // 最小化
    Max   // 最大化
};

/**
 * @brief 求解线性分配问题 (Jonker-Volgenant 算法)
 * 
 * @param cost      输入：n×n 代价矩阵 (vector of vector)
 * @param n         矩阵维度
 * @param sp        搜索方向 (Min 或 Max)
 * @param infValue  无穷大值（禁止匹配的代价）
 * @param resolution 数值精度容差
 * @param rowsol    输出：每行匹配的列索引，大小 n
 * @param lapcost   输出：最小总代价
 */
inline void JVCdense(
    const std::vector<std::vector<double>>& cost,
    int n,
    SearchParam sp,
    double infValue,
    double resolution,
    std::vector<int>& rowsol,
    double& lapcost
) {
    // 复制并处理代价矩阵（如果需要最大化，取负）
    std::vector<std::vector<double>> c(n, std::vector<double>(n, 0.0));
    if (sp == SearchParam::Max) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                c[i][j] = -cost[i][j];
    } else {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                c[i][j] = cost[i][j];
    }

    // 辅助数组
    std::vector<double> u(n, 0.0);      // 行势
    std::vector<double> v(n, 0.0);      // 列势
    std::vector<int> matches(n, 0);     // 每行匹配计数
    std::vector<int> free_rows;          // 未匹配的行
    std::vector<double> d(n, 0.0);       // 距离
    std::vector<int> pred(n, 0);         // 前驱
    std::vector<int> collist(n, 0);      // 列列表
    std::vector<int> colsol(n, -1);      // 每列匹配的行
    rowsol.assign(n, -1);                // 每行匹配的列

    // ========== 列规约 ==========
    for (int j = n - 1; j >= 0; --j) {
        double dmin = c[0][j];
        int imin = 0;
        for (int i = 1; i < n; ++i) {
            if (c[i][j] < dmin) {
                dmin = c[i][j];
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

    // ========== 转移规约 ==========
    for (int i = 0; i < n; ++i) {
        if (matches[i] == 0) {
            free_rows.push_back(i);
        } else if (matches[i] == 1) {
            int j1 = rowsol[i];
            double min_val = std::numeric_limits<double>::max();
            for (int j = 0; j < n; ++j) {
                double val = c[i][j] - v[j];
                if (j != j1 && val < min_val) min_val = val;
            }
            if (min_val < std::numeric_limits<double>::max()) {
                v[j1] = v[j1] - min_val;
            }
        }
    }

    // ========== 增广行规约（两轮） ==========
    for (int loop = 0; loop < 2; ++loop) {
        std::vector<int> new_free;
        for (int idx = 0; idx < (int)free_rows.size(); ++idx) {
            int i = free_rows[idx];

            // 找最小和次小代价
            double dmin = std::numeric_limits<double>::max();
            double dsubmin = std::numeric_limits<double>::max();
            int j1 = -1, j2 = -1;
            for (int j = 0; j < n; ++j) {
                double val = c[i][j] - v[j];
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
            if ((dsubmin - dmin) > resolution) {
                if (j1 >= 0) v[j1] = v[j1] - (dsubmin - dmin);
            } else {
                if (i0 >= 0) {
                    j1 = j2;
                    i0 = colsol[j2];
                }
            }

            rowsol[i] = j1;
            if (j1 >= 0) colsol[j1] = i;
            if (i0 >= 0) {
                new_free.push_back(i0);
            }
        }
        free_rows = new_free;
    }

    // ========== 对每个未匹配行进行 Dijkstra 增广 ==========
    for (int f = 0; f < (int)free_rows.size(); ++f) {
        int freerow = free_rows[f];

        // 初始化距离
        for (int j = 0; j < n; ++j) {
            d[j] = c[freerow][j] - v[j];
            pred[j] = freerow;
            collist[j] = j;
        }

        int low = 0, up = 0;
        int endofpath = -1;
        bool unassignedfound = false;

        while (!unassignedfound) {
            if (up == low) {
                int last = low - 1;
                double dmin = d[collist[up]];
                up++;
                for (int k = up; k < n; ++k) {
                    int j = collist[k];
                    double h = d[j];
                    if (h < dmin || std::abs(h - dmin) < resolution) {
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
                        unassignedfound = true;
                        break;
                    }
                }
            }

            if (!unassignedfound) {
                int j1 = collist[low];
                low++;
                int i = colsol[j1];
                double h = c[i][j1] - v[j1] - d[j1];

                for (int k = up; k < n; ++k) {
                    int j = collist[k];
                    double v2 = c[i][j] - v[j] - h;
                    if (v2 < d[j]) {
                        pred[j] = i;
                        if (std::abs(v2 - d[j1]) < resolution) {
                            if (colsol[j] < 0) {
                                endofpath = j;
                                unassignedfound = true;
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

        // 更新列势
        for (int k = 0; k <= low - 1; ++k) {
            int j1 = collist[k];
            v[j1] = v[j1] + d[j1] - d[endofpath];
        }

        // 更新匹配路径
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
    lapcost = 0.0;
    for (int i = 0; i < n; ++i) {
        int j = rowsol[i];
        if (j >= 0) {
            double val = cost[i][j];
            if (std::abs(val - infValue) > resolution) {
                lapcost += val;
            }
        }
    }
}

} // namespace JVC

#endif // JVC_HPP