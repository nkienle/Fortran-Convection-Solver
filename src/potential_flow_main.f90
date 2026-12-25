program potential_flow
    ! Example standalone driver reusing convection_solver's multigrid Poisson
    ! solver for 2D incompressible potential flow:
    !     laplacian(phi) = 0,   v = grad(phi)
    ! Default problem: corner stagnation flow phi_ex(x, y) = 0.5 * (x^2 - y^2),
    ! with inhomogeneous Dirichlet boundary conditions supplied on all four walls.
    ! Usage: ./potential_flow [nx ny]
    use convection_solver, only: wp, mg_workspace, init_mg_workspace, free_mg_workspace, &
        solve_poisson_dirichlet
    implicit none

    integer :: nx, ny, i, j, n_cyc, u, max_cycles
    real(wp) :: h, x, y, tol, l2_err, linf_err, div_max
    real(wp), allocatable :: phi(:,:), phi_ex(:,:), rhs(:,:), vx(:,:), vy(:,:)
    type(mg_workspace) :: ws
    character(len=64) :: arg

    nx = 129
    ny = 129
    tol = 1.0e-10_wp
    max_cycles = 200

    if (command_argument_count() >= 2) then
        call get_command_argument(1, arg)
        read(arg, *) nx
        call get_command_argument(2, arg)
        read(arg, *) ny
    else if (command_argument_count() == 1) then
        call get_command_argument(1, arg)
        read(arg, *) nx
        ny = nx
    end if

    if (nx < 5 .or. ny < 5) stop 'ERROR: nx and ny must be >= 5'
    h = 1.0_wp / real(ny - 1, wp)

    allocate(phi(nx, ny), phi_ex(nx, ny), rhs(nx, ny), vx(nx, ny), vy(nx, ny))
    rhs = 0.0_wp
    phi = 0.0_wp

    do j = 1, ny
        y = real(j - 1, wp) * h
        do i = 1, nx
            x = real(i - 1, wp) * h
            phi_ex(i, j) = 0.5_wp * (x * x - y * y)
        end do
    end do

    ! Impose inhomogeneous Dirichlet BCs on all four walls
    phi(1, :)  = phi_ex(1, :)
    phi(nx, :) = phi_ex(nx, :)
    phi(:, 1)  = phi_ex(:, 1)
    phi(:, ny) = phi_ex(:, ny)

    call init_mg_workspace(ws, nx, ny)
    call solve_poisson_dirichlet( &
        phi, rhs, h, ws, tol, max_cycles, n_cyc, &
        smoother='rbgs_omp', restriction='fullweight', omega=1.0_wp)
    call free_mg_workspace(ws)

    ! Compute velocity v = grad(phi) in the interior and verify div(v) = 0
    vx = 0.0_wp
    vy = 0.0_wp
    do j = 2, ny - 1
        do i = 2, nx - 1
            vx(i, j) = (phi(i + 1, j) - phi(i - 1, j)) / (2.0_wp * h)
            vy(i, j) = (phi(i, j + 1) - phi(i, j - 1)) / (2.0_wp * h)
        end do
    end do

    l2_err = sqrt(sum((phi - phi_ex)**2) / real(nx * ny, wp))
    linf_err = maxval(abs(phi - phi_ex))
    div_max = 0.0_wp
    do j = 3, ny - 2
        do i = 3, nx - 2
            div_max = max(div_max, abs( &
                (vx(i + 1, j) - vx(i - 1, j) + vy(i, j + 1) - vy(i, j - 1)) / (2.0_wp * h)))
        end do
    end do

    write(*, '(a,i0,a,i0,a,i0,a,es11.4,a,es11.4,a,es11.4)') &
        'Potential flow (', nx, 'x', ny, '): cycles=', n_cyc, &
        '  L2_err=', l2_err, '  Linf_err=', linf_err, '  max|div v|=', div_max

    open(newunit=u, file='phi.dat', status='replace', action='write')
    do j = 1, ny
        write(u, '(*(1x,es15.7))') phi(:, j)
    end do
    close(u)

    open(newunit=u, file='vx.dat', status='replace', action='write')
    do j = 1, ny
        write(u, '(*(1x,es15.7))') vx(:, j)
    end do
    close(u)

    open(newunit=u, file='vy.dat', status='replace', action='write')
    do j = 1, ny
        write(u, '(*(1x,es15.7))') vy(:, j)
    end do
    close(u)

    deallocate(phi, phi_ex, rhs, vx, vy)

end program potential_flow
