# 2D Incompressible Convection & Multigrid Solver (Fortran + OpenMP)

A 2D vorticity–streamfunction Navier–Stokes solver in Fortran with a recursive multigrid V-cycle Poisson solver, OpenMP parallelization, optional 2nd-order upwind advection, RK2/RK4 time integration, and support for both **Rayleigh–Bénard convection** (free-slip and no-slip walls) and the **lid-driven cavity**.

## Mathematical Formulation

The solver uses the streamfunction–vorticity convention consistent with the original formulation:

$$v_x = \frac{\partial S}{\partial y}, \qquad v_y = -\frac{\partial S}{\partial x}, \qquad \nabla^2 S = W = \frac{\partial v_x}{\partial y} - \frac{\partial v_y}{\partial x}$$

- **Rayleigh–Bénard mode (`mode = 'rayleigh_benard'`):**
  $$\frac{\partial T}{\partial t} + \mathbf{v}\cdot\nabla T = \nabla^2 T, \qquad \frac{\partial W}{\partial t} + \mathbf{v}\cdot\nabla W = \mathrm{Pr}\,\nabla^2 W - \mathrm{Pr}\,\mathrm{Ra}\,\frac{\partial T}{\partial x}$$
  Boundary conditions: $T = 1$ (bottom), $T = 0$ (top), $\partial T/\partial x = 0$ (sidewalls); $S = 0$ on all walls; $W = 0$ (`bc_type = 'free_slip'`) or Thom's first-order wall vorticity (`bc_type = 'no_slip'`).
- **Lid-driven cavity mode (`mode = 'lid_driven_cavity'`):**
  $$\frac{\partial W}{\partial t} + \mathbf{v}\cdot\nabla W = \frac{1}{\mathrm{Re}}\,\nabla^2 W$$
  No-slip walls with moving top lid $v_x = u_{\text{lid}}$ enforced via Thom's formula $W_{i,n_y} = 2(S_{i,n_y-1} + h u_{\text{lid}})/h^2$.

## Repository Structure

```text
├── CMakeLists.txt                  # CMake build (OpenMP optional, CTest integration)
├── Makefile                        # Standalone Make build (OPENMP=0/1, DEBUG=0/1)
├── src/
│   ├── convection_solver.f90       # Core module (serial + OpenMP-parallel + extended BCs/Helmholtz)
│   ├── main.f90                    # Finite-Pr Rayleigh–Bénard & lid-driven cavity driver
│   ├── potential_flow_main.f90     # Standalone 2D potential-flow driver reusing MG Poisson
│   └── stokes_convection_main.f90  # Standalone Pr -> inf Stokes/mantle convection driver
├── tests/
│   └── test_poisson_mms.f90        # MMS Poisson, Helmholtz, periodic, Dirichlet, parity, and upwind tests
├── configs/
│   ├── rayleigh_benard.nml              # Free-slip Rayleigh–Bénard config
│   ├── rayleigh_benard_noslip.nml       # No-slip Rayleigh–Bénard config (upwind2 + RK2)
│   ├── rayleigh_benard_periodic.nml     # Periodic-x Rayleigh–Bénard config
│   ├── rayleigh_benard_highpr.nml       # High-Pr Rayleigh–Bénard config (IMEX implicit viscosity)
│   ├── differentially_heated_cavity.nml # Side-heated natural convection config
│   ├── lid_driven_cavity.nml            # Lid-driven cavity config (Re = 100, a_dif = 0.05)
│   └── stokes_convection.nml            # Infinite-Pr Stokes convection config
├── dynamic_data/
│   └── plot_dynamic.py             # Preserved T_*.dat -> temperature.gif generator
└── scripts/
    ├── contour.py                  # Preserved static contour (T, W, S) + vmax(t) plot
    └── plot_mms.py                 # Plots MMS error convergence and V-cycle counts
```

## Design: Preserving the Original Implementation

Inside `src/convection_solver.f90`, the original subroutines remain intact alongside the new wrapped implementations (upgraded only to `wp = real64` for interoperability):

| Component | Original (preserved) | Enhanced / Parallel Wrapper |
|---|---|---|
| Poisson smoother | `iteration_2DPoisson` (GS, per-call alloc) | `iteration_2DPoisson_parallel` (Red-Black GS + OpenMP, zero alloc) |
| Restriction | `restrict` (injection) | `restrict_fullweight` / `restrict_fullweight_parallel` (9-point) |
| Prolongation | `prolongate` | `prolongate_parallel` (OpenMP bilinear) |
| Multigrid V-cycle | `Vcycle_2DPoisson` | `Vcycle_2DPoisson_parallel` (pre-allocated `mg_workspace`) |
| Stencil operators | `calc_2dlaplacian`, `vel_from_psi`, `dir_deriv` | `*_parallel` + `dir_deriv_upwind2_parallel` (2nd-order upwind) |
| Time stepping | `execute_timestep` (Forward Euler) | `execute_timestep_rk2` (Heun), `execute_timestep_rk4` |
| Timestep control | `update_timestep` | `update_timestep_safe` (zero-velocity guard + diffusion cap) |
| Boundary conditions | `enforce_bd` (T) | `enforce_vorticity_bc` (Thom no-slip / moving lid) |

## Building

### CMake (recommended)

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

To build without OpenMP or without `-march=native`:

```bash
cmake -B build -DENABLE_OPENMP=OFF -DENABLE_NATIVE_ARCH=OFF
```

### Makefile

```bash
make                  # Release + OpenMP
make OPENMP=0         # Single-threaded Release
make DEBUG=1          # Bounds checks, warnings, backtrace
make test             # Build and run tests/test_poisson_mms.f90
```

## Running Simulations & Visualization

```bash
# Default legacy parameter file (if present in working directory)
./build/convection_solver

# Explicit config file
OMP_NUM_THREADS=4 ./build/convection_solver configs/rayleigh_benard.nml
OMP_NUM_THREADS=4 ./build/convection_solver configs/lid_driven_cavity.nml
OMP_NUM_THREADS=4 ./build/convection_solver configs/rayleigh_benard_periodic.nml
OMP_NUM_THREADS=4 ./build/convection_solver configs/rayleigh_benard_highpr.nml
OMP_NUM_THREADS=4 ./build/convection_solver configs/differentially_heated_cavity.nml

# Standalone extension drivers reusing convection_solver
./build/potential_flow 129 129
./build/stokes_convection configs/stokes_convection.nml
```

Legacy parameter files containing only `Pr, nx, ny, Ra, a_adv, a_dif, total_time, err, Tinit` continue to work without modification. Set `use_enhanced = .false.` to run the original unparallelized solver path. Optional flags include `bc_type = 'free_slip' | 'no_slip' | 'periodic_x'`, `thermal_bc = 'rayleigh_benard' | 'side_heated'`, `viscous_scheme = 'explicit' | 'implicit'` (IMEX Backward-Euler viscous solve for high `Pr` with `time_scheme = 'euler'`), and `Tinit = 'cosine' | 'random' | 'linear'`.

From the directory containing the generated `.dat` files:

```bash
python3 scripts/contour.py             # Plots T, W, S contours and vmax vs time
python3 dynamic_data/plot_dynamic.py   # Builds temperature.gif from T_XXXXXX.dat in dynamic_data/
```

## Verification

Run the test suite to generate `mms_results.dat`, then plot convergence:

```bash
./build/test_poisson_mms
python3 scripts/plot_mms.py      # Saves mms_convergence.png
```

`test_poisson_mms` verifies:
1. Square-grid MMS Poisson convergence ($N = 17, 33, 65, 129, 257$) comparing original injection+GS against full-weighting+RBGS.
2. Rectangular 2:1 grid MMS Poisson solve (`65 x 33`).
3. Numerical parity between original serial and OpenMP-parallel stencil/grid-transfer operators.
4. Spatial order of `dir_deriv_parallel` ($\mathcal{O}(h)$) vs `dir_deriv_upwind2_parallel` ($\mathcal{O}(h^2)$) on a smooth vortex field.

## Benchmarks (To Be Added)

Strong-scaling timings and V-cycle iteration comparisons across `OMP_NUM_THREADS=1,2,4,8,16` can be added here after running on target hardware.
