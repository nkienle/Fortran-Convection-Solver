program test_poisson_mms
    ! Checks the solver against exact solutions. Writes mms_results.dat for scripts/plot.py mms.
    use convection_solver
    !$ use omp_lib, only: omp_set_num_threads
    implicit none
    logical :: all_passed = .true.

    call check_square_mms()
    call check_mms_variants()
    call check_laplace(5)
    call check_laplace(65)
    call check_operator_order(periodic=.false.)
    call check_operator_order(periodic=.true.)
    call check_thermal_bc()
    call check_timestep_limit()
    call check_time_order('euler', 1.0_wp)
    call check_time_order('rk2', 2.0_wp)
    call check_time_order('rk4', 4.0_wp)
    call check_growth_rate(1.0_wp, 1000.0_wp, 'explicit', 'rk2')
    ! slow growth: W changes by less than the default err per step, but must still be advanced
    call check_growth_rate(100.0_wp, 800.0_wp, 'implicit', 'euler')
    call check_heated_cavity()
    call check_lid_driven_cavity()
    call check_threads('no_slip', 'explicit', 'rk2')
    call check_threads('periodic_x', 'implicit', 'euler')

    if (.not. all_passed) error stop 'One or more checks FAILED.'
    write(*, '(a)') 'All checks PASSED.'

contains

    subroutine report(ok, text)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: text
        write(*, '(a,2x,a)') merge('ok  ', 'FAIL', ok), text
        all_passed = all_passed .and. ok
    end subroutine report

    subroutine solve_mms(nx, ny, c, periodic, l2, linf, cycles)
        ! (laplacian - c) u = f with a known smooth solution that is zero on the walls
        integer, intent(in) :: nx, ny
        real(wp), intent(in) :: c
        logical, intent(in) :: periodic
        real(wp), intent(out) :: l2, linf
        integer, intent(out) :: cycles
        real(wp) :: u(nx, ny), exact(nx, ny), h, k
        type(mg_workspace) :: ws
        integer :: i, j

        h = 1.0_wp / real(ny - 1, wp)
        k = merge(2.0_wp, 1.0_wp, periodic) * pi / (real(nx - 1, wp) * h)
        do j = 1, ny
            do i = 1, nx
                ! cosine for periodic sides, so that the seam at x = 0 is not a node
                exact(i, j) = merge(cos(k * (i - 1) * h), sin(k * (i - 1) * h), periodic) * sin(pi * (j - 1) * h)
            end do
        end do
        u = 0.0_wp
        call init_mg_workspace(ws, nx, ny)
        call solve_poisson(u, -(k**2 + pi**2 + c) * exact, h, c, 1.0e-10_wp, 100, periodic, ws, cycles)
        l2 = sqrt(sum((u - exact)**2) / size(u))
        linf = maxval(abs(u - exact))
    end subroutine solve_mms

    subroutine check_square_mms()
        integer, parameter :: sizes(5) = [17, 33, 65, 129, 257]
        real(wp) :: l2(5), linf(5), order
        integer :: cycles(5), k, u
        character(len=100) :: text

        open(newunit=u, file='mms_results.dat', status='replace', action='write')
        write(u, '(a)') '# N h cycles l2 linf'
        do k = 1, 5
            call solve_mms(sizes(k), sizes(k), 0.0_wp, .false., l2(k), linf(k), cycles(k))
            write(u, '(i5,1x,es15.7,1x,i5,2(1x,es15.7))') sizes(k), 1.0_wp / (sizes(k) - 1), cycles(k), l2(k), linf(k)
        end do
        close(u)
        order = log(l2(4) / l2(5)) / log(2.0_wp)
        write(text, '(a,f6.3,a,5(1x,i0))') 'Poisson, N=17..257: order=', order, ', cycles=', cycles
        call report(abs(order - 2.0_wp) < 0.1_wp .and. maxval(cycles) <= 10, text)
    end subroutine check_square_mms

    subroutine check_mms_variants()
        call check_variant('Poisson, width 2     ', 2, 1, 0.0_wp, .false.)
        call check_variant('Helmholtz, c = 25    ', 1, 1, 25.0_wp, .false.)
        call check_variant('Poisson, periodic    ', 1, 1, 0.0_wp, .true.)
        call check_variant('Helmholtz, periodic  ', 1, 1, 25.0_wp, .true.)
        call check_variant('Periodic, width 1/4  ', 1, 4, 0.0_wp, .true.)
    end subroutine check_mms_variants

    subroutine check_variant(name, ax, ay, c, periodic)
        character(len=*), intent(in) :: name
        integer, intent(in) :: ax, ay
        real(wp), intent(in) :: c
        logical, intent(in) :: periodic
        real(wp) :: l2(2), linf, order
        integer :: cycles(2)
        character(len=100) :: text

        call solve_mms(32 * ax + 1, 32 * ay + 1, c, periodic, l2(1), linf, cycles(1))
        call solve_mms(64 * ax + 1, 64 * ay + 1, c, periodic, l2(2), linf, cycles(2))
        order = log(l2(1) / l2(2)) / log(2.0_wp)
        write(text, '(2a,f6.3,a,2(1x,i0))') name, ': order=', order, ', cycles=', cycles
        call report(abs(order - 2.0_wp) < 0.1_wp .and. maxval(cycles) <= 10, text)
    end subroutine check_variant

    subroutine check_laplace(n)
        ! zero right-hand side, inhomogeneous boundary values; exact on the five-point stencil
        integer, intent(in) :: n
        real(wp) :: u(n, n), exact(n, n), rhs(n, n), h, error
        type(mg_workspace) :: ws
        integer :: i, j
        character(len=100) :: text

        h = 1.0_wp / real(n - 1, wp)
        do j = 1, n
            do i = 1, n
                exact(i, j) = 0.5_wp * h**2 * real((i - 1)**2 - (j - 1)**2, wp)
            end do
        end do
        u = exact
        u(2:n-1, 2:n-1) = 0.0_wp
        rhs = 0.0_wp
        call init_mg_workspace(ws, n, n)
        call solve_poisson(u, rhs, h, 0.0_wp, 1.0e-10_wp, 100, .false., ws)
        error = maxval(abs(u - exact))
        write(text, '(a,i0,a,es9.2)') 'Laplace with boundary values, N=', n, ': max error=', error
        call report(error < 1.0e-9_wp, text)
    end subroutine check_laplace

    subroutine check_operator_order(periodic)
        logical, intent(in) :: periodic
        real(wp) :: e(3, 2), order(3), h, x, y
        real(wp), allocatable, dimension(:,:) :: vx, vy, f, exact, num
        integer :: k, n, s, i, j, i1
        character(len=100) :: text

        do k = 1, 2
            n = 64 * k + 1
            h = 1.0_wp / real(n - 1, wp)
            allocate(vx(n, n), vy(n, n), f(n, n), exact(n, n), num(n, n))
            do j = 1, n
                y = (j - 1) * h
                do i = 1, n
                    x = (i - 1) * h
                    vx(i, j) = cos(2.0_wp * pi * x) * sin(pi * y)
                    vy(i, j) = -sin(2.0_wp * pi * x) * cos(pi * y)
                    f(i, j) = sin(2.0_wp * pi * x + 1.0_wp) * cos(2.0_wp * pi * y)
                    exact(i, j) = 2.0_wp * pi * (vx(i, j) * cos(2.0_wp * pi * x + 1.0_wp) * cos(2.0_wp * pi * y) &
                                               - vy(i, j) * sin(2.0_wp * pi * x + 1.0_wp) * sin(2.0_wp * pi * y))
                end do
            end do
            ! skip the points next to a wall, where second order drops to first
            i1 = merge(1, 3, periodic)
            do s = 1, 2
                num = 0.0_wp
                call add_advection(vx, vy, f, h, s == 2, periodic, num)
                e(s, k) = sqrt(sum((-num(i1:n+1-i1, 3:n-2) - exact(i1:n+1-i1, 3:n-2))**2) / real(n**2, wp))
            end do
            call diffusion(f, h, 1.0_wp, periodic, num)
            e(3, k) = sqrt(sum((num(i1:n+1-i1, 3:n-2) + 8.0_wp * pi**2 * f(i1:n+1-i1, 3:n-2))**2) / real(n**2, wp))
            deallocate(vx, vy, f, exact, num)
        end do
        order = log(e(:, 1) / e(:, 2)) / log(2.0_wp)
        write(text, '(a,l1,a,3f7.3)') 'Upwind advection and diffusion, periodic=', periodic, ': orders=', order
        call report(order(1) > 0.9_wp .and. all(order(2:3) > 1.9_wp), text)
    end subroutine check_operator_order

    subroutine check_thermal_bc()
        ! f has zero slope at both ends and is quadratic there, so insulated walls must reproduce it
        real(wp), parameter :: f(9) = [2.0_wp, 3.0_wp, 6.0_wp, 7.0_wp, 5.0_wp, 7.0_wp, 6.0_wp, 3.0_wp, 2.0_wp]
        integer, parameter :: n = size(f)
        real(wp) :: T(n, n), exact(n, n)
        logical :: ok

        exact = spread(f, 2, n)     ! varies in x only
        T = exact
        T(1, :) = 0.0_wp
        T(n, :) = 0.0_wp
        call enforce_thermal_bc(T, 'rayleigh_benard', .false.)
        ok = all(T(:, 1) == 1.0_wp) .and. all(T(:, n) == 0.0_wp) &
            .and. all(abs(T(:, 2:n-1) - exact(:, 2:n-1)) < 1.0e-12_wp)

        exact = spread(f, 1, n)     ! varies in y only
        T = exact
        T(:, 1) = 0.0_wp
        T(:, n) = 0.0_wp
        call enforce_thermal_bc(T, 'side_heated', .false.)
        ok = ok .and. all(T(1, :) == 1.0_wp) .and. all(T(n, :) == 0.0_wp) &
            .and. all(abs(T(2:n-1, :) - exact(2:n-1, :)) < 1.0e-12_wp)

        call random_number(T)
        call enforce_thermal_bc(T, 'rayleigh_benard', .true.)
        ok = ok .and. all(T(:, 1) == 1.0_wp) .and. all(T(:, n) == 0.0_wp) .and. all(T(1, :) == T(n, :))
        call report(ok, 'Thermal boundary conditions')
    end subroutine check_thermal_bc

    subroutine check_timestep_limit()
        ! upwind + explicit diffusion is stable for dt * ((|vx| + |vy|) / h + 4 kappa / h^2) <= 1
        type(ConvectionSolver2D) :: solver
        real(wp) :: speed
        logical :: ok
        integer :: k

        solver%nx = 17
        solver%ny = 17
        call solver%initialize()
        ok = .true.
        do k = -2, 8
            speed = 2.0_wp**k / solver%h
            solver%vx = speed
            solver%vy = -speed
            call solver%update_timestep(0.0_wp)
            ok = ok .and. solver%dt * (2.0_wp * speed / solver%h + 4.0_wp / solver%h**2) <= 1.0_wp
        end do
        call solver%update_timestep(solver%total_time - 1.0e-9_wp)
        ok = ok .and. solver%dt <= 1.0001e-9_wp
        call report(ok, 'Timestep is stable and ends at total_time')
    end subroutine check_timestep_limit

    subroutine check_time_order(scheme, expected)
        ! self-convergence of a full nonlinear run at fixed dt
        character(len=*), intent(in) :: scheme
        real(wp), intent(in) :: expected
        type(ConvectionSolver2D), allocatable :: solver
        real(wp) :: W(17, 17, 3), order
        integer :: k, n
        character(len=100) :: text

        do k = 1, 3
            allocate(solver)
            solver%nx = 17
            solver%ny = 17
            solver%buoyancy = 1.0e4_wp
            solver%err = 1.0e-13_wp
            solver%time_scheme = scheme
            call solver%initialize()
            solver%dt = 8.0e-4_wp / 2**k
            do n = 1, 10 * 2**k
                call solver%update_flow()
                call solver%execute_timestep()
            end do
            W(:, :, k) = solver%W
            deallocate(solver)
        end do
        order = log(maxval(abs(W(:,:,1) - W(:,:,2))) / maxval(abs(W(:,:,2) - W(:,:,3)))) / log(2.0_wp)
        write(text, '(3a,f6.3)') 'Time order of ', scheme, ': ', order
        call report(abs(order - expected) < 0.3_wp, text)
    end subroutine check_time_order

    subroutine check_growth_rate(Pr, Ra, viscous_scheme, time_scheme)
        ! growth of a small convection roll between free-slip plates against linear theory:
        ! (sigma + Pr K^2) (sigma + K^2) = Pr Ra k^2 / K^2 with K^2 = k^2 + pi^2, here k = pi
        real(wp), intent(in) :: Pr, Ra
        character(len=*), intent(in) :: viscous_scheme, time_scheme
        type(ConvectionSolver2D) :: solver
        real(wp), parameter :: K2 = 2.0_wp * pi**2, amplitude = 1.0e-6_wp
        real(wp) :: theory, sigma, x, y, W_start
        integer :: i, j
        character(len=100) :: text

        theory = -0.5_wp * (1.0_wp + Pr) * K2 + sqrt((0.5_wp * (1.0_wp - Pr) * K2)**2 + 0.5_wp * Pr * Ra)

        solver%nx = 65
        solver%ny = 33
        solver%nu = Pr
        solver%buoyancy = Pr * Ra
        solver%bc_type = 'periodic_x'
        solver%viscous_scheme = viscous_scheme
        solver%time_scheme = time_scheme
        solver%advection_scheme = 'upwind2'
        call solver%initialize()
        do j = 1, solver%ny
            y = (j - 1) * solver%h
            do i = 1, solver%nx
                x = modulo(i - 1, solver%nx - 1) * solver%h
                solver%T(i, j) = 1.0_wp - y + amplitude * cos(pi * x) * sin(pi * y)
                solver%W(i, j) = amplitude * K2 * (theory + K2) / pi * sin(pi * x) * sin(pi * y)
            end do
        end do

        W_start = maxval(abs(solver%W))
        call run(solver)
        sigma = log(maxval(abs(solver%W)) / W_start) / solver%total_time
        write(text, '(3a,f7.3,a,f7.3)') 'Roll growth rate, ', viscous_scheme, ': ', sigma, ', theory ', theory
        ! sigma is a small difference of terms of size K^2, so that sets the scale of its error
        call report(abs(sigma - theory) < 2.5e-3_wp * K2, text)
    end subroutine check_growth_rate

    subroutine run(solver)
        type(ConvectionSolver2D), intent(inout) :: solver
        real(wp) :: time

        time = 0.0_wp
        do while (time < solver%total_time * (1.0_wp - 1.0e-12_wp))
            call solver%update_flow()
            call solver%update_timestep(time)
            call solver%execute_timestep()
            time = time + solver%dt
        end do
        call solver%update_flow()
    end subroutine run

    subroutine check_heated_cavity()
        ! no-slip and insulated walls: steady benchmark of de Vahl Davis (1983), Pr = 0.71, Ra = 1e4
        real(wp), parameter :: vx_ref = 16.178_wp, vy_ref = 19.617_wp
        type(ConvectionSolver2D) :: solver
        real(wp) :: vx(2), vy(2)    ! peaks on both sides, equal by symmetry
        character(len=100) :: text

        solver%nx = 33
        solver%ny = 33
        solver%nu = 0.71_wp
        solver%buoyancy = 7.1e3_wp
        solver%bc_type = 'no_slip'
        solver%thermal_bc = 'side_heated'
        solver%Tinit = 'linear'
        solver%total_time = 0.3_wp
        call solver%initialize()
        call run(solver)
        vx = [maxval(solver%vx(17, :)), -minval(solver%vx(17, :))]
        vy = [maxval(solver%vy(:, 17)), -minval(solver%vy(:, 17))]
        write(text, '(a,2f7.3,a,2f7.3)') 'Side-heated cavity, Ra=1e4: vx=', vx, ', vy=', vy
        ! an error at a single wall moves the peaks by less than 1 %, but breaks the symmetry
        call report(all(abs([vx / vx_ref, vy / vy_ref] - 1.0_wp) < 0.01_wp) &
            .and. abs(vx(1) / vx(2) - 1.0_wp) < 1.0e-4_wp, text)
    end subroutine check_heated_cavity

    subroutine check_lid_driven_cavity()
        ! moving wall: steady benchmark of Ghia et al. (1982), Re = 100, smallest vx on x = 1/2
        real(wp), parameter :: vx_ref = -0.2109_wp
        type(ConvectionSolver2D) :: solver
        real(wp) :: vx
        character(len=100) :: text

        solver%nx = 33
        solver%ny = 33
        solver%nu = 0.01_wp
        solver%solve_T = .false.
        solver%bc_type = 'no_slip'
        solver%u_lid = 1.0_wp
        solver%total_time = 20.0_wp
        call solver%initialize()
        call run(solver)
        vx = minval(solver%vx(17, :))
        write(text, '(a,f7.4)') 'Lid-driven cavity, Re=100: vx=', vx
        call report(abs(vx / vx_ref - 1.0_wp) < 0.05_wp, text)
    end subroutine check_lid_driven_cavity

    subroutine check_threads(bc_type, viscous_scheme, time_scheme)
        ! 1 and 4 threads must give the same fields, on a grid large enough to run in parallel
        character(len=*), intent(in) :: bc_type, viscous_scheme, time_scheme
        type(ConvectionSolver2D) :: solver(2)
        real(wp) :: error
        integer :: k, n
        character(len=100) :: text

        do k = 1, 2
            !$ call omp_set_num_threads(merge(1, 4, k == 1))
            solver(k)%nx = 257
            solver(k)%ny = 257
            solver(k)%bc_type = bc_type
            solver(k)%viscous_scheme = viscous_scheme
            solver(k)%time_scheme = time_scheme
            call solver(k)%initialize()
            do n = 1, 20
                call solver(k)%update_flow()
                call solver(k)%update_timestep(0.0_wp)
                call solver(k)%execute_timestep()
            end do
        end do
        error = max(maxval(abs(solver(1)%T - solver(2)%T)), &
            maxval(abs(solver(1)%W - solver(2)%W)) / maxval(abs(solver(1)%W)))
        write(text, '(4a,es9.2)') '1 and 4 threads, ', bc_type, ', ', viscous_scheme // ': difference=', error
        call report(error < 1.0e-12_wp, text)
    end subroutine check_threads

end program test_poisson_mms
