program convection_lowprandtl
    use convection_solver, only: wp, ConvectionSolver2D
    implicit none
    type(ConvectionSolver2D) :: solver
    real(wp) :: time
    integer :: step

    call solver%read_inputs()
    call solver%initialize()
    time = 0.0_wp
    step = 0

    if (solver%snapshot_every > 0) then
        call solver%write_snapshot(step)
    end if

    call solver%initial_step()
    time = time + solver%dt
    step = step + 1
    if (mod(step, solver%log_every) == 0) call solver%write_vmax(time)
    if (solver%snapshot_every > 0 .and. mod(step, solver%snapshot_every) == 0) then
        call solver%write_snapshot(step)
    end if

    do while (time < solver%total_time - 1.0e-15_wp)
        if (solver%use_enhanced) then
            call solver%solve_poisson_parallel()
            call solver%calculate_velocity_parallel()
            call solver%update_timestep_safe()
            if (time + solver%dt > solver%total_time) then
                solver%dt = solver%total_time - time
            end if
            call solver%calculate_laplacians_parallel()
            call solver%calculate_rhs_parallel()
            call solver%calculate_advection_parallel()

            select case (trim(solver%time_scheme))
            case ('euler')
                call solver%execute_timestep()
            case ('rk2')
                call solver%execute_timestep_rk2()
            case ('rk4')
                call solver%execute_timestep_rk4()
            end select
        else
            call solver%solve_poisson()
            call solver%calculate_velocity()
            call solver%update_timestep()
            call solver%calculate_laplacians()
            call solver%calculate_rhs()
            call solver%calculate_advection()
            call solver%execute_timestep()
        end if

        time = time + solver%dt
        step = step + 1
        if (mod(step, solver%log_every) == 0) call solver%write_vmax(time)
        if (solver%snapshot_every > 0 .and. mod(step, solver%snapshot_every) == 0) then
            call solver%write_snapshot(step)
        end if
    end do

    ! Synchronize streamfunction, velocity, and wall vorticity with final state before saving
    if (solver%use_enhanced) then
        call solver%solve_poisson_parallel()
        call solver%calculate_velocity_parallel()
        solver%Wnew = solver%Wold
    end if

    call solver%write_outputs()
    call solver%cleanup()

end program convection_lowprandtl
