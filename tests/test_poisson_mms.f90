program test_poisson_mms
    use convection_solver
    implicit none

    integer, parameter :: n_sizes = 5
    integer, parameter :: sizes(n_sizes) = [17, 33, 65, 129, 257]
    real(wp), parameter :: pi = 3.14159265358979323846_wp
    real(wp), parameter :: rel_tol = 1.0e-10_wp
    integer, parameter :: max_cycles = 100

    real(wp) :: l2_orig(n_sizes), linf_orig(n_sizes), h_vals(n_sizes)
    real(wp) :: l2_fw(n_sizes), linf_fw(n_sizes)
    integer :: cyc_orig(n_sizes), cyc_fw(n_sizes)
    integer :: k, u
    real(wp) :: order_fw, order_orig
    logical :: all_passed

    all_passed = .true.

    write(*, '(a)') '=== 1. MMS Poisson Convergence on [0,1]^2 ==='
    write(*, '(a)') '   N       h       cyc_orig   L2_orig      cyc_fw    L2_fw        order_fw'

    open(newunit=u, file='mms_results.dat', status='replace', action='write')
    write(u, '(a)') '# N h cycles_orig l2_orig linf_orig cycles_fw l2_fw linf_fw'

    do k = 1, n_sizes
        call run_square_mms(sizes(k), h_vals(k), cyc_orig(k), l2_orig(k), linf_orig(k), &
                            cyc_fw(k), l2_fw(k), linf_fw(k))
        if (k == 1) then
            write(*, '(i4,2x,es10.3,2x,i5,4x,es11.4,2x,i5,4x,es11.4,4x,a)') &
                sizes(k), h_vals(k), cyc_orig(k), l2_orig(k), cyc_fw(k), l2_fw(k), '   -'
        else
            order_fw = log(l2_fw(k-1) / l2_fw(k)) / log(2.0_wp)
            write(*, '(i4,2x,es10.3,2x,i5,4x,es11.4,2x,i5,4x,es11.4,4x,f6.3)') &
                sizes(k), h_vals(k), cyc_orig(k), l2_orig(k), cyc_fw(k), l2_fw(k), order_fw
        end if
        write(u, '(i5,1x,es15.7,1x,i5,1x,es15.7,1x,es15.7,1x,i5,1x,es15.7,1x,es15.7)') &
            sizes(k), h_vals(k), cyc_orig(k), l2_orig(k), linf_orig(k), &
            cyc_fw(k), l2_fw(k), linf_fw(k)
    end do
    close(u)

    order_orig = log(l2_orig(n_sizes-1) / l2_orig(n_sizes)) / log(2.0_wp)
    order_fw   = log(l2_fw(n_sizes-1)   / l2_fw(n_sizes))   / log(2.0_wp)
    write(*, '(a,f6.3,a,f6.3)') 'Observed finest-grid order: orig=', order_orig, ', fw+rbgs=', order_fw
    if (order_fw < 1.9_wp .or. order_fw > 2.1_wp) then
        write(*, '(a)') 'FAIL: Full-weighting RBGS V-cycle did not achieve O(h^2) convergence.'
        all_passed = .false.
    end if

    write(*, '(a)') ''
    write(*, '(a)') '=== 2. Rectangular Grid MMS (65 x 33, width = 2.0) ==='
    call check_rectangular_mms(65, 33, all_passed)

    write(*, '(a)') ''
    write(*, '(a)') '=== 3. Serial vs Parallel Operator Parity Checks ==='
    call check_operator_parity(65, 33, all_passed)

    write(*, '(a)') ''
    write(*, '(a)') '=== 4. Advection Operator Order (Upwind1 vs Upwind2) ==='
    call check_upwind_order(all_passed)

    write(*, '(a)') ''
    write(*, '(a)') '=== 5. Inhomogeneous Dirichlet Laplace (Potential Flow) ==='
    call check_dirichlet_laplace(65, 65, all_passed)

    write(*, '(a)') ''
    write(*, '(a)') '=== 6. Helmholtz / Screened Poisson Convergence ==='
    call check_helmholtz_mms(all_passed)

    write(*, '(a)') ''
    write(*, '(a)') '=== 7. Periodic-x Poisson MMS & Operator Order ==='
    call check_periodic_x_mms(all_passed)

    write(*, '(a)') ''
    write(*, '(a)') '=== 8. Extended Thermal Boundary Conditions ==='
    call check_thermal_bc(all_passed)

    if (.not. all_passed) then
        error stop 'One or more verification checks FAILED.'
    end if
    write(*, '(a)') ''
    write(*, '(a)') 'All verification checks PASSED. Results written to mms_results.dat.'

contains

    subroutine run_square_mms(n, h, c_orig, l2_o, li_o, c_fw, l2_f, li_f)
        integer, intent(in) :: n
        real(wp), intent(out) :: h, l2_o, li_o, l2_f, li_f
        integer, intent(out) :: c_orig, c_fw
        real(wp), allocatable :: u_o(:,:), u_f(:,:), u_ex(:,:), rhs(:,:)
        real(wp) :: x, y, rhs_rms, res_rms
        type(mg_workspace) :: ws
        integer :: i, j

        h = 1.0_wp / real(n - 1, wp)
        allocate(u_o(n, n), u_f(n, n), u_ex(n, n), rhs(n, n))

        do j = 1, n
            y = real(j - 1, wp) * h
            do i = 1, n
                x = real(i - 1, wp) * h
                u_ex(i, j) = sin(pi * x) * sin(pi * y)
                rhs(i, j) = -2.0_wp * pi * pi * u_ex(i, j)
            end do
        end do
        rhs_rms = sqrt(sum(rhs(2:n-1, 2:n-1)**2) / real((n - 2) * (n - 2), wp))

        ! Original V-cycle (injection + lexicographical GS, alpha = 0.7)
        u_o = 0.0_wp
        c_orig = 0
        res_rms = rhs_rms
        do while (res_rms / rhs_rms > rel_tol .and. c_orig < max_cycles)
            res_rms = Vcycle_2DPoisson(u_o, rhs, h)
            c_orig = c_orig + 1
        end do
        l2_o = sqrt(sum((u_o - u_ex)**2) / real(n * n, wp))
        li_o = maxval(abs(u_o - u_ex))

        ! Enhanced V-cycle (full-weighting + RBGS-OMP, omega = 1.0)
        call init_mg_workspace(ws, n, n)
        u_f = 0.0_wp
        c_fw = 0
        res_rms = rhs_rms
        do while (res_rms / rhs_rms > rel_tol .and. c_fw < max_cycles)
            res_rms = Vcycle_2DPoisson_parallel( &
                u_f, rhs, h, ws, 1, 'rbgs_omp', 'fullweight', 1.0_wp)
            c_fw = c_fw + 1
        end do
        l2_f = sqrt(sum((u_f - u_ex)**2) / real(n * n, wp))
        li_f = maxval(abs(u_f - u_ex))
        call free_mg_workspace(ws)

        deallocate(u_o, u_f, u_ex, rhs)
    end subroutine run_square_mms

    subroutine check_rectangular_mms(nx, ny, passed)
        integer, intent(in) :: nx, ny
        logical, intent(inout) :: passed
        real(wp), allocatable :: u_num(:,:), u_ex(:,:), rhs(:,:)
        type(mg_workspace) :: ws
        real(wp) :: h, x, y, rhs_rms, res_rms, l2_err
        integer :: i, j, cyc

        h = 1.0_wp / real(ny - 1, wp)
        allocate(u_num(nx, ny), u_ex(nx, ny), rhs(nx, ny))
        do j = 1, ny
            y = real(j - 1, wp) * h
            do i = 1, nx
                x = real(i - 1, wp) * h
                u_ex(i, j) = sin(0.5_wp * pi * x) * sin(pi * y)
                rhs(i, j) = -1.25_wp * pi * pi * u_ex(i, j)
            end do
        end do
        rhs_rms = sqrt(sum(rhs(2:nx-1, 2:ny-1)**2) / real((nx - 2) * (ny - 2), wp))

        call init_mg_workspace(ws, nx, ny)
        u_num = 0.0_wp
        cyc = 0
        res_rms = rhs_rms
        do while (res_rms / rhs_rms > rel_tol .and. cyc < max_cycles)
            res_rms = Vcycle_2DPoisson_parallel( &
                u_num, rhs, h, ws, 1, 'rbgs_omp', 'fullweight', 1.0_wp)
            cyc = cyc + 1
        end do
        l2_err = sqrt(sum((u_num - u_ex)**2) / real(nx * ny, wp))
        call free_mg_workspace(ws)

        write(*, '(a,i3,a,es10.3,a,es11.4)') '  cycles=', cyc, '  rel_res=', res_rms/rhs_rms, '  L2_err=', l2_err
        if (res_rms / rhs_rms > rel_tol .or. l2_err > 1.0e-3_wp) then
            write(*, '(a)') '  FAIL: Rectangular grid MMS check exceeded tolerance.'
            passed = .false.
        end if
        deallocate(u_num, u_ex, rhs)
    end subroutine check_rectangular_mms

    subroutine check_operator_parity(nx, ny, passed)
        integer, intent(in) :: nx, ny
        logical, intent(inout) :: passed
        real(wp), allocatable :: S(:,:), phi(:,:), vx1(:,:), vy1(:,:), vx2(:,:), vy2(:,:)
        real(wp), allocatable :: a1(:,:), a2(:,:), res1(:,:), res2(:,:), c(:,:), f1(:,:), f2(:,:)
        real(wp) :: h, x, y, diff_lap, diff_vel, diff_adv, diff_res, diff_pro, res_rms
        integer :: i, j, ncx, ncy

        h = 1.0_wp / real(ny - 1, wp)
        ncx = 1 + (nx - 1) / 2
        ncy = 1 + (ny - 1) / 2
        allocate(S(nx, ny), phi(nx, ny), vx1(nx, ny), vy1(nx, ny), vx2(nx, ny), vy2(nx, ny))
        allocate(a1(nx, ny), a2(nx, ny), res1(nx, ny), res2(nx, ny))
        allocate(c(ncx, ncy), f1(nx, ny), f2(nx, ny))

        do j = 1, ny
            y = real(j - 1, wp) * h
            do i = 1, nx
                x = real(i - 1, wp) * h
                S(i, j) = sin(pi * x) * sin(pi * y)
                phi(i, j) = cos(2.0_wp * pi * x) * sin(2.0_wp * pi * y)
            end do
        end do
        do j = 1, ncy
            do i = 1, ncx
                c(i, j) = sin(pi * real(i - 1, wp) / real(ncx - 1, wp)) * &
                          sin(pi * real(j - 1, wp) / real(ncy - 1, wp))
            end do
        end do

        call calc_2dlaplacian(phi, nx, ny, h, h, a1)
        call calc_2dlaplacian_parallel(phi, nx, ny, h, h, a2)
        diff_lap = maxval(abs(a1 - a2))

        call vel_from_psi(S, nx, ny, vx1, vy1, h, h)
        call vel_from_psi_parallel(S, nx, ny, vx2, vy2, h, h)
        diff_vel = max(maxval(abs(vx1 - vx2)), maxval(abs(vy1 - vy2)))

        call dir_deriv(vx1, vy1, phi, nx, ny, h, h, a1)
        call dir_deriv_parallel(vx2, vy2, phi, nx, ny, h, h, a2)
        diff_adv = maxval(abs(a1 - a2))

        call residue_2DPoisson(S, phi, h, res1)
        call residue_2DPoisson_parallel(S, phi, h, res2, res_rms)
        diff_res = maxval(abs(res1 - res2))

        call prolongate(c, f1)
        call prolongate_parallel(c, f2)
        diff_pro = maxval(abs(f1 - f2))

        write(*, '(a,es10.2,a,es10.2,a,es10.2)') &
            '  max|diff|: lap=', diff_lap, '  vel=', diff_vel, '  adv=', diff_adv
        write(*, '(a,es10.2,a,es10.2)') '             res=', diff_res, '  prolongate=', diff_pro

        if (max(diff_lap, diff_vel, diff_adv, diff_res, diff_pro) > 1.0e-12_wp) then
            write(*, '(a)') '  FAIL: Serial vs parallel operator mismatch.'
            passed = .false.
        end if
        deallocate(S, phi, vx1, vy1, vx2, vy2, a1, a2, res1, res2, c, f1, f2)
    end subroutine check_operator_parity

    subroutine check_upwind_order(passed)
        logical, intent(inout) :: passed
        integer, parameter :: n_list(2) = [65, 129]
        real(wp) :: e1(2), e2(2), h, x, y, ord1, ord2
        real(wp), allocatable :: vx(:,:), vy(:,:), phi(:,:), exact(:,:), num1(:,:), num2(:,:)
        integer :: idx, n, i, j

        do idx = 1, 2
            n = n_list(idx)
            h = 1.0_wp / real(n - 1, wp)
            allocate(vx(n, n), vy(n, n), phi(n, n), exact(n, n), num1(n, n), num2(n, n))
            do j = 1, n
                y = real(j - 1, wp) * h
                do i = 1, n
                    x = real(i - 1, wp) * h
                    vx(i, j) = cos(pi * x) * sin(pi * y)
                    vy(i, j) = -sin(pi * x) * cos(pi * y)
                    phi(i, j) = sin(2.0_wp * pi * x) * cos(2.0_wp * pi * y)
                    exact(i, j) = vx(i, j) * (2.0_wp * pi * cos(2.0_wp * pi * x) * cos(2.0_wp * pi * y)) + &
                                  vy(i, j) * (-2.0_wp * pi * sin(2.0_wp * pi * x) * sin(2.0_wp * pi * y))
                end do
            end do
            call dir_deriv_parallel(vx, vy, phi, n, n, h, h, num1)
            call dir_deriv_upwind2_parallel(vx, vy, phi, n, n, h, h, num2)
            ! Measure strictly inside nodes where 2nd-order stencil fits
            e1(idx) = sqrt(sum((num1(3:n-2, 3:n-2) - exact(3:n-2, 3:n-2))**2) / real((n-4)*(n-4), wp))
            e2(idx) = sqrt(sum((num2(3:n-2, 3:n-2) - exact(3:n-2, 3:n-2))**2) / real((n-4)*(n-4), wp))
            deallocate(vx, vy, phi, exact, num1, num2)
        end do

        ord1 = log(e1(1) / e1(2)) / log(2.0_wp)
        ord2 = log(e2(1) / e2(2)) / log(2.0_wp)
        write(*, '(a,f6.3,a,f6.3)') '  L2 interior order: upwind1=', ord1, ', upwind2=', ord2
        if (ord1 < 0.85_wp .or. ord2 < 1.85_wp) then
            write(*, '(a)') '  FAIL: Upwind operator orders below expected threshold.'
            passed = .false.
        end if
    end subroutine check_upwind_order

    subroutine check_dirichlet_laplace(nx, ny, passed)
        integer, intent(in) :: nx, ny
        logical, intent(inout) :: passed
        real(wp), allocatable :: u(:,:), u_ex(:,:), rhs(:,:)
        type(mg_workspace) :: ws
        real(wp) :: h, x, y, l2_err
        integer :: i, j, cyc

        h = 1.0_wp / real(ny - 1, wp)
        allocate(u(nx, ny), u_ex(nx, ny), rhs(nx, ny))
        rhs = 0.0_wp
        u = 0.0_wp
        do j = 1, ny
            y = real(j - 1, wp) * h
            do i = 1, nx
                x = real(i - 1, wp) * h
                u_ex(i, j) = 0.5_wp * (x * x - y * y)
            end do
        end do
        u(1, :)  = u_ex(1, :)
        u(nx, :) = u_ex(nx, :)
        u(:, 1)  = u_ex(:, 1)
        u(:, ny) = u_ex(:, ny)

        call init_mg_workspace(ws, nx, ny)
        call solve_poisson_dirichlet(u, rhs, h, ws, rel_tol, max_cycles, cyc)
        call free_mg_workspace(ws)

        l2_err = sqrt(sum((u - u_ex)**2) / real(nx * ny, wp))
        write(*, '(a,i3,a,es11.4)') '  cycles=', cyc, '  L2_err=', l2_err
        if (l2_err > 1.0e-8_wp .or. cyc >= max_cycles) then
            write(*, '(a)') '  FAIL: Inhomogeneous Dirichlet Laplace solve exceeded tolerance.'
            passed = .false.
        end if
        deallocate(u, u_ex, rhs)
    end subroutine check_dirichlet_laplace

    subroutine check_helmholtz_mms(passed)
        logical, intent(inout) :: passed
        integer, parameter :: n_list(2) = [33, 65]
        real(wp), parameter :: c_diag = 25.0_wp
        real(wp) :: errs(2), h, x, y, ord
        integer :: cycs(2), idx, n, i, j
        real(wp), allocatable :: u(:,:), u_ex(:,:), rhs(:,:)
        type(mg_workspace) :: ws

        do idx = 1, 2
            n = n_list(idx)
            h = 1.0_wp / real(n - 1, wp)
            allocate(u(n, n), u_ex(n, n), rhs(n, n))
            u = 0.0_wp
            do j = 1, n
                y = real(j - 1, wp) * h
                do i = 1, n
                    x = real(i - 1, wp) * h
                    u_ex(i, j) = sin(pi * x) * sin(pi * y)
                    rhs(i, j) = (-2.0_wp * pi * pi - c_diag) * u_ex(i, j)
                end do
            end do
            call init_mg_workspace(ws, n, n)
            call solve_helmholtz_parallel(u, rhs, h, c_diag, ws, rel_tol, max_cycles, cycs(idx))
            call free_mg_workspace(ws)
            errs(idx) = sqrt(sum((u - u_ex)**2) / real(n * n, wp))
            deallocate(u, u_ex, rhs)
        end do

        ord = log(errs(1) / errs(2)) / log(2.0_wp)
        write(*, '(a,i2,a,i2,a,es10.3,a,f6.3)') &
            '  cycles(33,65)=', cycs(1), ',', cycs(2), '  L2(65)=', errs(2), '  order=', ord
        if (ord < 1.9_wp .or. ord > 2.1_wp) then
            write(*, '(a)') '  FAIL: Helmholtz MMS convergence did not achieve O(h^2).'
            passed = .false.
        end if
    end subroutine check_helmholtz_mms

    subroutine check_periodic_x_mms(passed)
        logical, intent(inout) :: passed
        integer, parameter :: n_list(2) = [33, 65]
        real(wp) :: errs(2), h, x, y, ord, seam_diff
        integer :: cycs(2), idx, n, i, j
        real(wp), allocatable :: u(:,:), u_ex(:,:), rhs(:,:), lap(:,:)
        type(mg_workspace) :: ws

        seam_diff = 0.0_wp
        do idx = 1, 2
            n = n_list(idx)
            h = 1.0_wp / real(n - 1, wp)
            allocate(u(n, n), u_ex(n, n), rhs(n, n), lap(n, n))
            u = 0.0_wp
            do j = 1, n
                y = real(j - 1, wp) * h
                do i = 1, n
                    x = real(i - 1, wp) * h
                    ! Shifted phase so x=0 is non-zero and truly tests wrap-around coupling
                    u_ex(i, j) = cos(2.0_wp * pi * x) * sin(pi * y)
                    rhs(i, j) = -5.0_wp * pi * pi * u_ex(i, j)
                end do
            end do
            call init_mg_workspace(ws, n, n)
            call solve_helmholtz_parallel( &
                u, rhs, h, 0.0_wp, ws, rel_tol, max_cycles, cycs(idx), periodic_x=.true.)
            call free_mg_workspace(ws)
            errs(idx) = sqrt(sum((u - u_ex)**2) / real(n * n, wp))
            seam_diff = max(seam_diff, maxval(abs(u(1, :) - u(n, :))))
            call calc_2dlaplacian_parallel(u_ex, n, n, h, h, lap, periodic_x=.true.)
            seam_diff = max(seam_diff, maxval(abs(lap(1, :) - lap(n, :))))
            deallocate(u, u_ex, rhs, lap)
        end do

        ord = log(errs(1) / errs(2)) / log(2.0_wp)
        write(*, '(a,i2,a,i2,a,es10.3,a,f6.3,a,es9.2)') &
            '  cycles(33,65)=', cycs(1), ',', cycs(2), '  L2(65)=', errs(2), &
            '  order=', ord, '  seam_diff=', seam_diff
        if (ord < 1.9_wp .or. ord > 2.1_wp .or. seam_diff > 1.0e-12_wp) then
            write(*, '(a)') '  FAIL: Periodic-x MMS check failed.'
            passed = .false.
        end if
    end subroutine check_periodic_x_mms

    subroutine check_thermal_bc(passed)
        logical, intent(inout) :: passed
        integer, parameter :: nx = 9, ny = 9
        real(wp) :: T(nx, ny), err_bc
        integer :: i, j

        do j = 1, ny
            do i = 1, nx
                T(i, j) = real(i + 10 * j, wp)
            end do
        end do
        call enforce_thermal_bc(T, nx, ny, 'side_heated')
        err_bc = max(maxval(abs(T(1, :) - 1.0_wp)), maxval(abs(T(nx, :))))
        err_bc = max(err_bc, maxval(abs(T(:, 1) - T(:, 2))), maxval(abs(T(:, ny) - T(:, ny - 1))))

        do j = 1, ny
            do i = 1, nx
                T(i, j) = real(i + 10 * j, wp)
            end do
        end do
        call enforce_thermal_bc(T, nx, ny, 'rayleigh_benard', periodic_x=.true.)
        err_bc = max(err_bc, maxval(abs(T(:, 1) - 1.0_wp)), maxval(abs(T(:, ny))))
        err_bc = max(err_bc, maxval(abs(T(1, :) - T(nx, :))))

        write(*, '(a,es10.2)') '  max BC error=', err_bc
        if (err_bc > 1.0e-14_wp) then
            write(*, '(a)') '  FAIL: Extended thermal BC check failed.'
            passed = .false.
        end if
    end subroutine check_thermal_bc

end program test_poisson_mms
