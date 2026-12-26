# 2D Convection & Multigrid Solver (Fortran + OpenMP)

A 2D incompressible flow solver in vorticity–streamfunction form, with a multigrid Poisson/Helmholtz solver, upwind advection, Euler/RK2/RK4 time stepping, optional implicit viscosity and OpenMP parallelization.

![Temperature, vorticity, streamfunction and largest speed of low-Prandtl-number convection](docs/low_prandtl.png)

*Convection at Pr = 0.025, Ra = 1e5 (`configs/low_prandtl.nml`), plotted with `scripts/plot.py`.*

## Results

| Test case | Quantity | Solver | Reference |
|---|---|---|---|
| Side-heated cavity, Ra = 1e4, 65² | largest $v_x$, $v_y$ on the centre lines | 16.19, 19.56 | 16.18, 19.62 [1] |
| Side-heated cavity, Ra = 1e6, 129² | same | 65.59, 219.7 | 64.63, 219.4 [1] |
| Lid-driven cavity, Re = 100, 65² | smallest $v_x$ on $x = 1/2$ | -0.214 | -0.211 [2] |
| Lid-driven cavity, Re = 1000, 129² | same | -0.388 | -0.383 [2] |
| Infinite-Pr convection, Ra = 1e4, 129² | Nusselt number, rms velocity | 4.90, 42.86 | 4.88, 42.86 [3] |
| Onset of convection, Ra = 1000 | growth rate | 2.61 | 2.62 (linear theory) |

The Poisson solver is second-order accurate and needs 7 V-cycles for a relative residual of 1e-10, from 17² to 257² points.

## Equations

The solver class `ConvectionSolver2D` advances the general system

$$\frac{\partial W}{\partial t} + \mathbf{v}\cdot\nabla W = \nu\,\nabla^2 W - \beta\,\frac{\partial T}{\partial x}, \qquad \frac{\partial T}{\partial t} + \mathbf{v}\cdot\nabla T = \kappa\,\nabla^2 T, \qquad \nabla^2 S = W,$$

with $v_x = \partial S/\partial y$, $v_y = -\partial S/\partial x$. Note the sign: $W = -\omega$, where $\omega$ is the usual vorticity. A new problem mostly needs only new coefficients and boundary conditions:

| Problem | `nu` | `kappa` | `buoyancy` | Other settings |
|---|---|---|---|---|
| Rayleigh–Bénard convection | $Pr$ | 1 | $Pr\,Ra$ | `bc_type` |
| Side-heated cavity | $Pr$ | 1 | $Pr\,Ra$ | `bc_type = 'no_slip'`, `thermal_bc = 'side_heated'` |
| Lid-driven cavity | $1/Re$ | – | 0 | `bc_type = 'no_slip'`, `u_lid = 1`, `solve_T = .false.` |

The separate program `stokes_convection` uses the same module for infinite $Pr$, where $\nabla^2 W = Ra\,\partial T/\partial x$ replaces the vorticity equation.

## Repository Structure

```text
├── src/
│   ├── convection_solver.f90       # Solver class, difference operators, multigrid
│   ├── main.f90                    # Runs any problem described by a config file
│   └── stokes_convection_main.f90  # Infinite-Pr convection
├── tests/test_poisson_mms.f90      # Checks against exact solutions and linear theory
├── configs/                        # Example problems, listed with expected results in Manual.tex
├── Manual.tex                      # Equations, numerics, settings and results
├── docs/                           # Figure for this page
├── scripts/diagnostics.py          # Prints Nusselt number and velocities for comparison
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
OMP_NUM_THREADS=4 ./build/convection_solver configs/rayleigh_benard.nml
./build/stokes_convection configs/stokes_convection.nml     # 'buoyancy' is Ra here, forward Euler only

python3 scripts/diagnostics.py         # from the directory with the .dat files
python3 scripts/plot.py
python3 scripts/plot.py movie          # needs snapshot_every > 0
```

Settings are read from the `&inputs` list in the given file (default `parameters.nml`). Anything left out keeps its default; all settings and defaults are listed at the top of `ConvectionSolver2D`.

Use one thread per performance core. Halving the grid spacing makes a run 8 to 16 times longer.

Implicit viscosity (`viscous_scheme = 'implicit'`, for large $\nu$) needs `time_scheme = 'euler'` and free-slip or periodic sides. `nx - 1` and `ny - 1` must be divisible by 2 until the shorter side has at most 5 points, e.g. 65, 129 or 257 points.

## Verification

`test_poisson_mms` checks

1. second-order convergence and V-cycle counts of the Poisson/Helmholtz solver, for walls and periodic sides,
2. Laplace problems with inhomogeneous boundary values,
3. the order of the upwind schemes and of the time-stepping schemes,
4. boundary conditions and the timestep limit,
5. the growth rate of convection rolls against linear stability theory, with explicit and implicit viscosity,
6. the side-heated and lid-driven cavities against published results.

It also writes `mms_results.dat` for `scripts/plot.py mms`.

## References

1. G. de Vahl Davis, *Int. J. Numer. Methods Fluids* **3**, 249 (1983).
2. U. Ghia, K. N. Ghia and C. T. Shin, *J. Comput. Phys.* **48**, 387 (1982).
3. B. Blankenbach et al., *Geophys. J. Int.* **98**, 23 (1989).
