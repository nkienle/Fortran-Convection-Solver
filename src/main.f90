program convection
    ! Runs any problem described by an &inputs namelist.
    ! Usage: ./convection_solver [config.nml]
    use convection_solver, only: wp, ConvectionSolver2D
    implicit none
    type(ConvectionSolver2D) :: solver
    real(wp) :: time
    integer :: step
    logical :: done

    call solver%read_inputs()
    call solver%initialize()
    time = 0.0_wp
    step = 0

    do
        call solver%update_flow()
        done = time >= solver%total_time * (1.0_wp - 1.0e-12_wp)
        if (done .or. mod(step, solver%log_every) == 0) call solver%write_vmax(time)
        if (solver%snapshot_every > 0) then
            if (mod(step, solver%snapshot_every) == 0) call solver%write_snapshot(step)
        end if
        if (done) exit

        call solver%update_timestep(time)
        call solver%execute_timestep()
        time = time + solver%dt
        step = step + 1
    end do

    call solver%write_outputs()

end program convection
