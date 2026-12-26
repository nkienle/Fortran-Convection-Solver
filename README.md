# 2D Convection & Multigrid Solver (Fortran + OpenMP)

A 2D incompressible flow solver in vorticity–streamfunction form, with a multigrid Poisson/Helmholtz solver, upwind advection, Euler/RK2/RK4 time stepping, optional implicit viscosity and simple OpenMP parallelization. 

This project is an expansion of a homework code base built throughout the ETH Zürich course "Numerical Modelling in Fortran" by Prof. Paul Tackley. Additions include higher-order methods, parallelism, tests and more general boundary conditions.

![Temperature gif for free-slip Rayleigh-Benard](runs/rayleigh_benard_freeslip/temperature.gif)

## Equations

The solver class `ConvectionSolver2D` advances the general system

$$\frac{\partial W}{\partial t} + \mathbf{v}\cdot\nabla W = \nu\nabla^2 W - \beta\frac{\partial T}{\partial x}, \qquad \frac{\partial T}{\partial t} + \mathbf{v}\cdot\nabla T = \kappa\nabla^2 T, \qquad \nabla^2 S = W,$$

with $v_x = \partial S/\partial y$, $v_y = -\partial S/\partial x$. Note the sign: $W = -\omega$, where $\omega$ is the usual vorticity. A new problem mostly needs only new coefficients and boundary conditions:

| Problem | `nu` | `kappa` | `buoyancy` | Other settings |
|---|---|---|---|---|
| Rayleigh–Bénard convection | $Pr$ | 1 | $PrRa$ | `bc_type` |
| Side-heated cavity | $Pr$ | 1 | $PrRa$ | `bc_type = 'no_slip'`, `thermal_bc = 'side_heated'` |
| Lid-driven cavity | $1/Re$ | – | 0 | `bc_type = 'no_slip'`, `u_lid = 1`, `solve_T = .false.` |

The separate program `stokes_convection` uses the same module for infinite $Pr$, where $\nabla^2 W = Ra\partial T/\partial x$ replaces the vorticity equation.

## Repository Structure

```text
├── src/
│   ├── convection_solver.f90       # Solver class, difference operators, multigrid
│   ├── main.f90                    # Runs any problem described by a config file
│   └── stokes_convection_main.f90  # Infinite-Pr convection
├── tests/test_poisson_mms.f90      # Checks against exact solutions and linear theory
├── configs/                        # One input file per test case
├── runs/                           # Result plots and gifs for each test case                                
├── Summary.pdf                      # Equations, numerics, settings and results
├── scripts/diagnostics.py          # Prints Nusselt number and velocities for comparison
├── scripts/scaling.py              # Times the parallel test case with 1, 2 and 4 threads
└── scripts/plot.py                 # Plots fields, animates snapshots, plots Poisson convergence
```

## Building

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release    # -DENABLE_OPENMP=OFF, -DENABLE_NATIVE_ARCH=OFF
cmake --build build -j
ctest --test-dir build --output-on-failure
```

## Running

```bash
mkdir -p runs/freeslip && cd runs/freeslip      # output goes to the current directory
../../build/convection_solver ../../configs/rayleigh_benard_freeslip.nml
python3 ../../scripts/diagnostics.py            # Nusselt number and velocities
python3 ../../scripts/plot.py                   # fields.png
python3 ../../scripts/plot.py movie             # temperature.gif, needs snapshot_every > 0
```

The two `infinite_prandtl` files should use the program `stokes_convection` instead, which reads `buoyancy` as Ra and only takes forward Euler steps.

Settings are read from the `&inputs` list in the given file (default `parameters.nml`), incomplete inputs keep default values.

Set `OMP_NUM_THREADS` to the number of performance cores. Grids up to 32768 points use one thread. Halving the grid spacing makes a run 8 to 16 times longer.

Implicit viscosity (`viscous_scheme = 'implicit'`, for large $\nu$) needs `time_scheme = 'euler'` and free-slip or periodic sides. `nx - 1` and `ny - 1` must be divisible by 2 until the shorter side has at most 5 points, e.g. 65, 129 or 257 points.

## Verification

`test_poisson_mms` checks

1. second-order convergence and V-cycle counts of the Poisson/Helmholtz solver, for walls and periodic sides,
2. Laplace problems with inhomogeneous boundary values,
3. the order of the upwind schemes and of the time-stepping schemes,
4. boundary conditions and the timestep limit,
5. the growth rate of convection rolls against linear stability theory, with explicit and implicit viscosity,
6. the side-heated and lid-driven cavities against published results,
7. that 1 and 4 threads give the same fields.

It also writes `mms_results.dat` for `scripts/plot.py mms`.

## Results

Each test case has its own input file in `configs/`, with the reference values at the top.

| Input file | Problem | Quantity | Solver | Reference |
|---|---|---|---|---|
| `rayleigh_benard_freeslip` | Ra = 1e5, Pr = 1, free-slip box | Nu, rms velocity | 11.90, 213.9 | 11.74, 213.7 [1] |
| `rayleigh_benard_periodic` | Ra = 1e4, Pr = 1, periodic sides | Nu, rms velocity | 5.04, 43.85 | 4.99, 43.87 [1] |
| `rayleigh_benard_noslip` | Ra = 1e5, Pr = 0.71, no-slip box | Nu, largest $v_x$, $v_y$ | 3.91, 91.8, 100.0 | 3.91, 91.8, 100.1 [2] |
| `low_prandtl_steady` | Ra = 1e4, Pr = 0.1, free-slip box | Nu, rms velocity | 5.12, 1.405 | 5.07, 1.404 [1] |
| `low_prandtl_unsteady` | Ra = 1e6, Pr = 0.025, no-slip box | mean Nu | 5.6 (6.3 on 257²) | 6.28 [3] |
| `high_prandtl` | Ra = 1e4, Pr = 100, implicit viscosity | Nu, rms velocity | 4.92, 42.82 | 4.88, 42.85 [1] |
| `infinite_prandtl_1a` | Ra = 1e4, no inertia | Nu, rms velocity | 4.93, 42.83 | 4.88, 42.87 [4] |
| `infinite_prandtl_1b` | Ra = 1e5, no inertia | Nu, rms velocity | 10.65, 193.3 | 10.54, 193.2 [4] |
| `side_heated_cavity_ra1e4` | Ra = 1e4, Pr = 0.71 | Nu, largest $v_x$, $v_y$ | 2.25, 16.19, 19.56 | 2.24, 16.18, 19.62 [5] |
| `side_heated_cavity_ra1e6` | Ra = 1e6, Pr = 0.71 | Nu, largest $v_x$, $v_y$ | 8.91, 65.61, 219.7 | 8.80, 64.63, 219.4 [5] |
| `lid_driven_cavity_re100` | Re = 100 | smallest $v_x$ | -0.215 | -0.211 [6] |
| `lid_driven_cavity_re1000` | Re = 1000 | smallest $v_x$ | -0.388 | -0.383 [6] |

Nu is the Nusselt number. Velocities are taken on the centre lines of the box. Grids have 65 or 129 points across the height.

The Poisson solver is second-order accurate and needs 7 V-cycles for a relative residual of 1e-10, from 17² to 257² points.

### Parallel scaling

`configs/parallel_scaling.nml` is a wide box at Ra = 1e7 on 1025 × 257 points (all other cases are too small to run in parallel). `python3 ../../scripts/scaling.py`, run from a folder in `runs/`, gives on an Apple M3 with 4 performance cores:

| Threads | Time | Speed-up |
|---|---|---|
| 1 | 11.1 s | 1 |
| 2 | 7.8 s | 1.4 |
| 4 | 6.6 s | 1.7 |

The fields are identical for all thread counts. The speed-up is limited by memory bandwidth: four separate single-thread runs of this case at the same time each take twice as long as one alone, so about 2 is the most this machine allows.

## References

1. B. Wen, D. Goluskin, M. LeDuc, G. P. Chini and C. R. Doering, *J. Fluid Mech.* **905**, R4 (2020).
2. N. Ouertatani, N. Ben Cheikh, B. Ben Beya and T. Lili, *C. R. Mécanique* **336**, 464 (2008).
3. A. Xu, L. Shi and H.-D. Xi, *Phys. Fluids* **31**, 125101 (2019).
4. B. Blankenbach et al., *Geophys. J. Int.* **98**, 23 (1989).
5. G. de Vahl Davis, *Int. J. Numer. Methods Fluids* **3**, 249 (1983).
6. U. Ghia, K. N. Ghia and C. T. Shin, *J. Comput. Phys.* **48**, 387 (1982).
