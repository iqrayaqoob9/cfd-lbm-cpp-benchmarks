# Coupled 2D D2Q9 Lattice Boltzmann Solver (C++ & Python)

Compiled C++ (`-O3`) double-distribution D2Q9 Lattice Boltzmann Method (LBM) solver for incompressible lid-driven cavity flow and passive scalar heat transfer (`Pr = 0.71`) across `Re = 100`, `400`, and `1000`, validated against Ghia, Ghia & Shin (1982).

## Numerical Setup
- **Grid:** Uniform `129 x 129` lattice
- **Momentum (`f`):** Moving top lid (`u = U0, v = 0`) with momentum-corrected bounce-back; stationary no-slip walls on left, right, and bottom
- **Thermal (`g`, `Pr = 0.71`):** Hot top lid (`T = 1.0`), cold bottom wall (`T = 0.0`), adiabatic vertical walls

## Build & Run
    g++ -O3 cavity_multi_re.cpp -o cavity_multi_re
    ./cavity_multi_re 100 20000
    ./cavity_multi_re 400 30000
    ./cavity_multi_re 1000 45000
    python3 plot_separate.py

## Streamlines (`Re = 100, 400, 1000`)
| `Re = 100` | `Re = 400` | `Re = 1000` |
| :---: | :---: | :---: |
| ![Streamlines Re=100](streamlines_Re100.png) | ![Streamlines Re=400](streamlines_Re400.png) | ![Streamlines Re=1000](streamlines_Re1000.png) |

## Isotherms (`Re = 100, 400, 1000`, `Pr = 0.71`)
| `Re = 100` | `Re = 400` | `Re = 1000` |
| :---: | :---: | :---: |
| ![Isotherms Re=100](isotherms_Re100.png) | ![Isotherms Re=400](isotherms_Re400.png) | ![Isotherms Re=1000](isotherms_Re1000.png) |

## Benchmark Validation (Ghia et al., 1982)
![Centerline velocity comparison](cavity_re_comparison.png)
