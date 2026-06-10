# DC-Reg: 2D Point Cloud Registration

> **Status**: 2D version completed. 3D version coming soon.

This is a C++ implementation of DC-Reg, a globally optimal point cloud registration method using DC decomposition and Branch-and-Bound.

## Paper
Lian et al., "DC-Reg: Globally Optimal Point Cloud Registration via Tight Bounding with Difference of Convex Programming", 2026.

## Features
- Global optimization via Branch-and-Bound
- Tight lower bound via DC decomposition
- Linear assignment solved by JVC/Hungarian algorithm

## Current Status

| Version | Status | Description |
|---------|--------|-------------|
| 2D Similarity | ✅ Completed | Rotation + scale + translation |
| 3D Rigid | 🚧 In progress | Will use RIF for decoupling |

## Files
| File | Description |
|------|-------------|
| `lap_solver.hpp` | LAP solver (JVC/Hungarian) |
| `dc_decomp_2d.hpp` | DC decomposition and lower bound |
| `bnb_solver_2d.hpp` | Branch-and-Bound framework |
| `dc_reg_2d.hpp` | Unified interface |
| `test.cpp` | Example usage |

## Compile and Run

```bash
g++ test.cpp -o test.exe && ./test.exe
