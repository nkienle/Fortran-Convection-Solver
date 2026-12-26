program stokes_convection
    ! Infinite-Prandtl (Stokes / mantle) convection built from the solver's own pieces:
    !     laplacian(W) = Ra * dT/dx,   laplacian(S) = W,   dT/dt + v.grad(T) = kappa * laplacian(T)
    ! Without inertia W follows T instantly, so only T is stepped in time (forward Euler).
    ! Ra is read as 'buoyancy'. Needs W = 0 on the walls, i.e. free-slip.
    ! Usage: ./stokes_convection [config.nml]
    use convection_solver, only: wp, ConvectionSolver2D, solve_poisson, calc_ddx, enforce_thermal_bc
    implicit none
    type(ConvectionSolver2D) :: solver
    real(wp), allocatable :: rhs(:,:)
    real(wp) :: time
    integer :: step
    logical :: done

    solver%time_scheme = 'euler'
    call solver%read_inputs()
    if (solver%bc_type == 'no_slip' .or. solver%time_scheme /= 'euler') then
        error stop "ERROR: stokes_convection needs free-slip or periodic walls and time_scheme = 'euler'"
    end if
    solver%nu = 0.0_wp      ! W is not stepped, so viscosity must not limit dt
    call solver%initialize()
    allocate(rhs, mold=solver%W)
    time = 0.0_wp
    step = 0

    do
        call calc_ddx(solver%T, solver%h, solver%periodic, rhs)
        rhs = solver%buoyancy * rhs
        call solve_poisson(solver%W, rhs, solver%h, 0.0_wp, solver%err, solver%max_mg_cycles, &
            solver%periodic, solver%mg_ws)
        call solver%update_flow()

        done = time >= solver%total_time * (1.0_wp - 1.0e-12_wp)
        if (done .or. mod(step, solver%log_every) == 0) call solver%write_vmax(time)
        if (solver%snapshot_every > 0) then
            if (mod(step, solver%snapshot_every) == 0) call solver%write_snapshot(step)
        end if
        if (done) exit

        call solver%update_timestep(time)
        call solver%calculate_slopes()
        solver%T = solver%T + solver%dt * solver%dTdt
        call enforce_thermal_bc(solver%T, solver%thermal_bc, solver%periodic)
        time = time + solver%dt
        step = step + 1
    end do

    call solver%write_outputs()

end program stokes_convection
