program stokes_convection
    ! Infinite-Prandtl (Stokes / mantle) convection solver reusing
    ! convection_solver's multigrid Poisson solver and stencil operators:
    !     laplacian(W) = Ra * dT/dx       (W = 0 on free-slip walls)
    !     laplacian(S) = W                (S = 0 on all walls)
    !     dT/dt + v . grad(T) = laplacian(T)
    !
    ! Because inertia vanishes as Pr -> infinity, vorticity is solved directly
    ! by a second Poisson solve each step, completely avoiding dt ~ h^2 / Pr.
    ! Usage: ./stokes_convection [config.nml]
    use convection_solver, only: wp, mg_workspace, init_mg_workspace, free_mg_workspace, &
        Vcycle_2DPoisson_parallel, residue_2DPoisson_parallel, &
        calc_2dlaplacian_parallel, vel_from_psi_parallel, &
        dir_deriv_parallel, dir_deriv_upwind2_parallel, enforce_thermal_bc
    implicit none

    real(wp), parameter :: pi_wp = 3.14159265358979323846_wp
    integer :: nx, ny, max_mg_cycles, log_every, step, i, j, u, vmax_u
    real(wp) :: Ra, a_adv, a_dif, total_time, err, h, width, time, dt
    real(wp) :: dt_dif, dt_adv, vmax_x, vmax_y, vmax
    character(len=50) :: Tinit, thermal_bc, advection_scheme
    character(len=256) :: fname
    real(wp), allocatable :: T(:,:), Tnew(:,:), lapT(:,:), advT(:,:)
    real(wp), allocatable :: W(:,:), S(:,:), rhsW(:,:), vx(:,:), vy(:,:)
    type(mg_workspace) :: ws

    namelist / stokes / nx, ny, Ra, a_adv, a_dif, total_time, err, Tinit, &
        thermal_bc, advection_scheme, max_mg_cycles, log_every

    ! Defaults
    nx = 129
    ny = 33
    Ra = 1.0e5_wp
    a_adv = 0.4_wp
    a_dif = 0.2_wp
    total_time = 0.2_wp
    err = 1.0e-6_wp
    Tinit = 'cosine'
    thermal_bc = 'rayleigh_benard'
    advection_scheme = 'upwind2'
    max_mg_cycles = 500
    log_every = 10

    if (command_argument_count() > 0) then
        call get_command_argument(1, fname)
        open(newunit=u, file=trim(fname), status='old', action='read')
        read(u, nml=stokes)
        close(u)
        write(*, nml=stokes)
    end if

    if (nx < 5 .or. ny < 5) stop 'ERROR: nx and ny must be >= 5'
    width = real(nx - 1, wp) / real(ny - 1, wp)
    h = 1.0_wp / real(ny - 1, wp)

    allocate(T(nx, ny), Tnew(nx, ny), lapT(nx, ny), advT(nx, ny))
    allocate(W(nx, ny), S(nx, ny), rhsW(nx, ny), vx(nx, ny), vy(nx, ny))
    W = 0.0_wp
    S = 0.0_wp
    rhsW = 0.0_wp
    vx = 0.0_wp
    vy = 0.0_wp
    lapT = 0.0_wp
    advT = 0.0_wp

    if (trim(Tinit) == 'random') then
        call random_number(T)
    else if (trim(Tinit) == 'linear') then
        do i = 1, nx
            T(i, :) = 1.0_wp - real(i - 1, wp) / real(nx - 1, wp)
        end do
    else
        do i = 1, nx
            T(i, :) = 0.5_wp * (1.0_wp + cos(3.0_wp * pi_wp * real(i - 1, wp) * h / width))
        end do
    end if
    call enforce_thermal_bc(T, nx, ny, thermal_bc)
    Tnew = T

    call init_mg_workspace(ws, nx, ny)
    open(newunit=vmax_u, file='vmax_t.dat', status='replace', action='write')

    time = 0.0_wp
    step = 0
    dt_dif = a_dif * h * h

    do while (time < total_time - 1.0e-15_wp)
        ! 1. Buoyancy RHS: laplacian(W) = Ra * dT/dx
        rhsW = 0.0_wp
        do j = 2, ny - 1
            do i = 2, nx - 1
                rhsW(i, j) = Ra * (T(i + 1, j) - T(i - 1, j)) / (2.0_wp * h)
            end do
        end do

        ! 2. Solve Stokes vorticity & streamfunction with two MG Poisson solves
        call solve_zero_dirichlet(W, rhsW, h, ws, err, max_mg_cycles)
        call solve_zero_dirichlet(S, W, h, ws, err, max_mg_cycles)
        call vel_from_psi_parallel(S, nx, ny, vx, vy, h, h)

        ! 3. Timestep constrained only by thermal diffusion (not Pr!) and advection
        vmax_x = maxval(abs(vx))
        vmax_y = maxval(abs(vy))
        dt_adv = huge(1.0_wp)
        if (vmax_x > 1.0e-14_wp) dt_adv = min(dt_adv, a_adv * h / vmax_x)
        if (vmax_y > 1.0e-14_wp) dt_adv = min(dt_adv, a_adv * h / vmax_y)
        dt = min(dt_dif, dt_adv)
        if (time + dt > total_time) dt = total_time - time

        if (mod(step, log_every) == 0) then
            vmax = maxval(sqrt(vx(2:nx-1, 2:ny-1)**2 + vy(2:nx-1, 2:ny-1)**2))
            write(vmax_u, '(es15.7,1x,es15.7)') time, vmax
        end if

        ! 4. Advance temperature equation
        call calc_2dlaplacian_parallel(T, nx, ny, h, h, lapT)
        if (trim(advection_scheme) == 'upwind2') then
            call dir_deriv_upwind2_parallel(vx, vy, T, nx, ny, h, h, advT)
        else
            call dir_deriv_parallel(vx, vy, T, nx, ny, h, h, advT)
        end if

        Tnew = T + dt * (lapT - advT)
        call enforce_thermal_bc(Tnew, nx, ny, thermal_bc)
        T = Tnew
        time = time + dt
        step = step + 1
    end do

    ! Synchronize final W, S, v with final T
    rhsW = 0.0_wp
    do j = 2, ny - 1
        do i = 2, nx - 1
            rhsW(i, j) = Ra * (T(i + 1, j) - T(i - 1, j)) / (2.0_wp * h)
        end do
    end do
    call solve_zero_dirichlet(W, rhsW, h, ws, err, max_mg_cycles)
    call solve_zero_dirichlet(S, W, h, ws, err, max_mg_cycles)
    call vel_from_psi_parallel(S, nx, ny, vx, vy, h, h)
    vmax = maxval(sqrt(vx(2:nx-1, 2:ny-1)**2 + vy(2:nx-1, 2:ny-1)**2))
    write(vmax_u, '(es15.7,1x,es15.7)') time, vmax
    close(vmax_u)

    write(*, '(a,i0,a,es11.4,a,es11.4)') &
        'Stokes convection done: steps=', step, '  t=', time, '  vmax=', vmax

    open(newunit=u, file='S.dat', status='replace', action='write')
    do j = 1, ny
        write(u, '(*(1x,es15.7))') S(:, j)
    end do
    close(u)
    open(newunit=u, file='Tfinal.dat', status='replace', action='write')
    do j = 1, ny
        write(u, '(*(1x,es15.7))') T(:, j)
    end do
    close(u)
    open(newunit=u, file='Wfinal.dat', status='replace', action='write')
    do j = 1, ny
        write(u, '(*(1x,es15.7))') W(:, j)
    end do
    close(u)

    call free_mg_workspace(ws)
    deallocate(T, Tnew, lapT, advT, W, S, rhsW, vx, vy)

contains

    subroutine solve_zero_dirichlet(field, rhs, h_in, ws_in, tol_in, max_cyc)
        real(wp), intent(inout) :: field(:,:)
        real(wp), intent(in) :: rhs(:,:), h_in, tol_in
        type(mg_workspace), intent(inout) :: ws_in
        integer, intent(in) :: max_cyc
        integer :: n1, n2, cyc
        real(wp) :: rhs_rms, res_rms

        n1 = size(field, 1)
        n2 = size(field, 2)
        rhs_rms = sqrt(sum(rhs(2:n1-1, 2:n2-1)**2) / real((n1 - 2) * (n2 - 2), wp))
        if (rhs_rms <= 1.0e-14_wp) then
            field = 0.0_wp
            return
        end if

        if (ws_in%num_levels > 0) then
            call residue_2DPoisson_parallel(field, rhs, h_in, ws_in%levels(1)%res_f, res_rms)
        else
            res_rms = rhs_rms
        end if
        cyc = 0
        do while (res_rms / rhs_rms > tol_in .and. cyc < max_cyc)
            res_rms = Vcycle_2DPoisson_parallel( &
                field, rhs, h_in, ws_in, 1, 'rbgs_omp', 'fullweight', 1.0_wp)
            cyc = cyc + 1
        end do
    end subroutine solve_zero_dirichlet

end program stokes_convection
