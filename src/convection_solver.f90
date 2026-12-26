module convection_solver

    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    private

    integer, parameter, public :: wp = real64               ! precision toggle
    real(wp), parameter, public :: pi = acos(-1.0_wp)
    real(wp), parameter :: omega = 1.15_wp                  ! relaxation factor of the multigrid smoother
    integer, parameter :: omp_threshold = 32768             ! run loops in parallel above this many points

    public :: ConvectionSolver2D
    public :: mg_workspace, init_mg_workspace, solve_poisson
    public :: calc_ddx, vel_from_psi, diffusion, add_advection
    public :: enforce_thermal_bc, write_field

    ! one multigrid level: solution (or correction), right-hand side, residual
    type :: mg_level
        real(wp), allocatable :: u(:,:), rhs(:,:), res(:,:)
    end type mg_level

    ! pre-allocated multigrid levels
    type :: mg_workspace
        type(mg_level), allocatable :: levels(:)
    end type mg_workspace

    ! general streamfunction-vorticity + temperature system, with W = laplacian(S) = -omega:
    !   dW/dt + v.grad(W) = nu * laplacian(W) - buoyancy * dT/dx
    !   dT/dt + v.grad(T) = kappa * laplacian(T)
    !   vx = dS/dy,  vy = -dS/dx
    type :: ConvectionSolver2D

        ! grid and timestepping parameters
        integer :: nx = 257, ny = 65                        ! grid size (nx-1, ny-1 repeatedly divisible by 2)
        real(wp) :: a_adv = 0.4_wp, a_dif = 0.2_wp          ! timestep factors for advection / diffusion
        real(wp) :: total_time = 0.1_wp                     ! end time
        character(len=20) :: time_scheme = 'rk2'            ! 'euler', 'rk2', or 'rk4'
        character(len=20) :: viscous_scheme = 'explicit'    ! 'explicit' or 'implicit' (backward Euler)
        character(len=20) :: advection_scheme = 'upwind2'   ! 'upwind1' or 'upwind2'
        real(wp) :: h = 0.0_wp, dt = 0.0_wp                 ! grid spacing (height 1) and timestep

        ! dimensionless coefficients (e.g. nu = Pr, kappa = 1, buoyancy = Pr*Ra)
        real(wp) :: nu = 1.0_wp, kappa = 1.0_wp, buoyancy = 1.0e6_wp
        logical :: solve_T = .true.                         ! advance temperature field T

        ! boundary and initial conditions
        character(len=20) :: bc_type = 'free_slip'          ! 'free_slip', 'no_slip', or 'periodic_x'
        character(len=20) :: thermal_bc = 'rayleigh_benard' ! 'rayleigh_benard' or 'side_heated'
        character(len=20) :: Tinit = 'cosine'               ! 'cosine', 'random', or 'linear'
        real(wp) :: u_lid = 0.0_wp                          ! top wall speed (requires 'no_slip')
        logical :: periodic = .false.                       ! for periodic sides

        ! multigrid
        real(wp) :: err = 1.0e-3_wp                         ! relative residual tolerance
        integer :: max_mg_cycles = 500                      ! limit on V-cycles per solve

        ! output
        integer :: log_every = 1                            ! write vmax_t.dat every N steps
        integer :: snapshot_every = 0                       ! save T and S snapshots every N steps (0 = off)
        character(len=256) :: snapshot_dir = 'dynamic_data' ! directory in which snapshots are stored
        integer, private :: vmax_unit = -1                  ! file number for vmax_t.dat (-1 if closed)

        ! arrays for state and related derivatives
        real(wp), allocatable :: T(:,:), W(:,:), S(:,:), vx(:,:), vy(:,:)
        real(wp), allocatable :: dTdt(:,:), dWdt(:,:)
        real(wp), allocatable, private :: T0(:,:), W0(:,:), Tnew(:,:), Wnew(:,:), dTdx(:,:)
        type(mg_workspace) :: mg_ws

    contains

        procedure, public :: read_inputs
        procedure, public :: initialize
        procedure, public :: update_flow
        procedure, public :: update_timestep
        procedure, public :: calculate_slopes
        procedure, public :: execute_timestep
        procedure, public :: write_vmax
        procedure, public :: write_snapshot
        procedure, public :: write_outputs

    end type ConvectionSolver2D

contains

    subroutine read_inputs(this)
        ! reads solver parameters from the namelist file named on the command line
        ! (uses parameters.nml if no file is provided), incomplete namelists keep default values
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: nx, ny, snapshot_every, max_mg_cycles, log_every, u
        real(wp) :: nu, kappa, buoyancy, u_lid, a_adv, a_dif, total_time, err
        character(len=20) :: Tinit, bc_type, thermal_bc, advection_scheme, time_scheme, viscous_scheme
        logical :: solve_T
        character(len=256) :: fname, snapshot_dir

        namelist / inputs / nx, ny, nu, kappa, buoyancy, solve_T, a_adv, a_dif, total_time, &
            err, Tinit, bc_type, thermal_bc, viscous_scheme, u_lid, advection_scheme, &
            time_scheme, snapshot_every, snapshot_dir, max_mg_cycles, log_every
        
        ! copy default values
        nx = this%nx
        ny = this%ny
        nu = this%nu
        kappa = this%kappa
        buoyancy = this%buoyancy
        solve_T = this%solve_T
        a_adv = this%a_adv
        a_dif = this%a_dif
        total_time = this%total_time
        err = this%err
        Tinit = this%Tinit
        bc_type = this%bc_type
        thermal_bc = this%thermal_bc
        viscous_scheme = this%viscous_scheme
        u_lid = this%u_lid
        advection_scheme = this%advection_scheme
        time_scheme = this%time_scheme
        snapshot_every = this%snapshot_every
        snapshot_dir = this%snapshot_dir
        max_mg_cycles = this%max_mg_cycles
        log_every = this%log_every

        fname = 'parameters.nml'
        if (command_argument_count() > 0) call get_command_argument(1, fname)
        open(newunit=u, file=trim(fname), status='old', action='read')
        read(u, nml=inputs)
        close(u)
        write(*, nml=inputs)

        ! copy file values
        this%nx = nx
        this%ny = ny
        this%nu = nu
        this%kappa = kappa
        this%buoyancy = buoyancy
        this%solve_T = solve_T
        this%a_adv = a_adv
        this%a_dif = a_dif
        this%total_time = total_time
        this%err = err
        this%Tinit = Tinit
        this%bc_type = bc_type
        this%thermal_bc = thermal_bc
        this%viscous_scheme = viscous_scheme
        this%u_lid = u_lid
        this%advection_scheme = advection_scheme
        this%time_scheme = time_scheme
        this%snapshot_every = snapshot_every
        this%snapshot_dir = snapshot_dir
        this%max_mg_cycles = max_mg_cycles
        this%log_every = log_every

    end subroutine read_inputs

    subroutine validate_inputs(this)
        class(ConvectionSolver2D), intent(in) :: this
        logical :: implicit

        implicit = this%viscous_scheme == 'implicit'

        call check(min(this%nx, this%ny) >= 3, 'nx and ny must be >= 3')
        call check(min(this%a_adv, this%a_dif) > 0.0_wp, 'a_adv and a_dif must be positive')
        call check(min(this%nu, this%kappa) >= 0.0_wp, 'nu and kappa must be non-negative')
        call check(this%err > 0.0_wp, 'err must be positive')
        call check(this%max_mg_cycles >= 1, 'max_mg_cycles must be >= 1')
        call check(this%log_every >= 1, 'log_every must be >= 1')
        call check(this%snapshot_every >= 0, 'snapshot_every must be >= 0')

        call check(any(this%bc_type == [character(20) :: 'free_slip', 'no_slip', 'periodic_x']), &
            "bc_type must be 'free_slip', 'no_slip', or 'periodic_x'")
        call check(any(this%thermal_bc == [character(20) :: 'rayleigh_benard', 'side_heated']), &
            "thermal_bc must be 'rayleigh_benard' or 'side_heated'")
        call check(any(this%Tinit == [character(20) :: 'cosine', 'random', 'linear']), &
            "Tinit must be 'cosine', 'random', or 'linear'")
        call check(any(this%advection_scheme == [character(20) :: 'upwind1', 'upwind2']), &
            "advection_scheme must be 'upwind1' or 'upwind2'")
        call check(any(this%time_scheme == [character(20) :: 'euler', 'rk2', 'rk4']), &
            "time_scheme must be 'euler', 'rk2', or 'rk4'")
        call check(implicit .or. this%viscous_scheme == 'explicit', &
            "viscous_scheme must be 'explicit' or 'implicit'")

        call check(this%bc_type == 'no_slip' .or. this%u_lid == 0.0_wp, "u_lid requires bc_type = 'no_slip'")
        call check(this%bc_type /= 'periodic_x' .or. this%thermal_bc == 'rayleigh_benard', &
            "bc_type = 'periodic_x' requires thermal_bc = 'rayleigh_benard'")
        call check(.not. implicit .or. (this%time_scheme == 'euler' .and. this%nu > 0.0_wp), &
            "viscous_scheme = 'implicit' requires time_scheme = 'euler' and nu > 0")
        ! Thom's wall vorticity lags one step behind, which is unstable for nu*dt >> h^2
        call check(.not. implicit .or. this%bc_type /= 'no_slip', &
            "viscous_scheme = 'implicit' cannot be combined with bc_type = 'no_slip'")

    contains

        subroutine check(ok, msg)
            logical, intent(in) :: ok
            character(len=*), intent(in) :: msg
            if (.not. ok) error stop 'ERROR: ' // msg
        end subroutine check

    end subroutine validate_inputs

    subroutine initialize(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, nx, ny
        real(wp) :: x, waves

        call validate_inputs(this)

        nx = this%nx
        ny = this%ny
        this%h = 1.0_wp / real(ny - 1, wp)
        this%periodic = this%bc_type == 'periodic_x'

        ! initialize state arrays
        allocate(this%T(nx, ny), this%W(nx, ny), this%S(nx, ny), this%vx(nx, ny), this%vy(nx, ny), &
            this%dTdt(nx, ny), this%dWdt(nx, ny), source=0.0_wp)
        allocate(this%T0(nx, ny), this%W0(nx, ny), this%Tnew(nx, ny), this%Wnew(nx, ny), &
            this%dTdx(nx, ny), source=0.0_wp)
        call init_mg_workspace(this%mg_ws, nx, ny)
        if (this%snapshot_every > 0) call execute_command_line('mkdir -p "' // trim(this%snapshot_dir) // '"')

        if (this%solve_T) then
            ! periodic sides need a whole number of waves
            waves = merge(2.0_wp, 1.5_wp, this%periodic)
            do i = 1, nx
                x = real(i - 1, wp) / real(nx - 1, wp)
                if (this%Tinit == 'cosine') this%T(i, :) = 0.5_wp * (1.0_wp + cos(2.0_wp * pi * waves * x))
                if (this%Tinit == 'linear') this%T(i, :) = 1.0_wp - x
            end do
            if (this%Tinit == 'random') call random_number(this%T)
            call enforce_thermal_bc(this%T, this%thermal_bc, this%periodic)
        end if

    end subroutine initialize

    ! -----------------------------------------------------------------------
    ! Timestepping
    ! -----------------------------------------------------------------------

    subroutine update_flow(this)
        ! get S from W (enforce no-slip wall vorticity), then get v from S
        class(ConvectionSolver2D), intent(inout) :: this

        call solve_poisson(this%S, this%W, this%h, 0.0_wp, this%err, this%max_mg_cycles, &
            this%periodic, this%mg_ws)
        if (this%bc_type == 'no_slip') call enforce_vorticity_bc(this%W, this%S, this%h, this%u_lid)
        call vel_from_psi(this%S, this%h, this%periodic, this%vx, this%vy)
        this%vx(2:this%nx-1, this%ny) = this%u_lid      ! zero unless there is a moving lid

    end subroutine update_flow

    subroutine update_timestep(this, time)
        ! update the timestep size, maintaining stability and not stepping beyond total_time
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), intent(in) :: time
        real(wp) :: diffusivity, rate, vmax
        integer :: i, j

        vmax = 0.0_wp
        !$omp parallel do default(shared) private(i, j) reduction(max:vmax) &
        !$omp& if(this%nx * this%ny > omp_threshold) schedule(static)
        do j = 1, this%ny
            !$omp simd reduction(max:vmax)
            do i = 1, this%nx
                vmax = max(vmax, abs(this%vx(i, j)) + abs(this%vy(i, j)))
            end do
        end do
        !$omp end parallel do

        diffusivity = merge(0.0_wp, this%nu, this%viscous_scheme == 'implicit')
        if (this%solve_T) diffusivity = max(diffusivity, this%kappa)
        rate = vmax / (this%a_adv * this%h) + diffusivity / (this%a_dif * this%h**2)

        this%dt = min(1.0_wp / max(rate, 10.0_wp), this%total_time - time)

    end subroutine update_timestep

    subroutine calculate_slopes(this)
        ! dT/dt and dW/dt from the current T, W and velocity (without viscosity if that is implicit)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp) :: nu
        logical :: second_order

        nu = merge(0.0_wp, this%nu, this%viscous_scheme == 'implicit')
        second_order = this%advection_scheme == 'upwind2'

        call diffusion(this%W, this%h, nu, this%periodic, this%dWdt)
        call add_advection(this%vx, this%vy, this%W, this%h, second_order, this%periodic, this%dWdt)
        if (this%solve_T) then
            call calc_ddx(this%T, this%h, this%periodic, this%dTdx)
            call axpy(-this%buoyancy, this%dTdx, this%dWdt)

            call diffusion(this%T, this%h, this%kappa, this%periodic, this%dTdt)
            call add_advection(this%vx, this%vy, this%T, this%h, second_order, this%periodic, this%dTdt)
        end if

    end subroutine calculate_slopes

    subroutine execute_timestep(this)
        ! Explicit Runge-Kutta step or implicit (backward) Euler
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), allocatable :: a(:), b(:)
        real(wp) :: c
        integer :: s

        select case (this%time_scheme)
        case ('euler')
            a = [0.0_wp]
            b = [1.0_wp]
        case ('rk2')
            a = [0.0_wp, 1.0_wp]
            b = [0.5_wp, 0.5_wp]
        case ('rk4')
            a = [0.0_wp, 0.5_wp, 0.5_wp, 1.0_wp]
            b = [1.0_wp, 2.0_wp, 2.0_wp, 1.0_wp] / 6.0_wp
        end select

        if (size(b) > 1) then
            this%T0 = this%T
            this%W0 = this%W
        end if
        this%Tnew = this%T
        this%Wnew = this%W
        do s = 1, size(b)
            if (s > 1) then
                this%T = this%T0
                this%W = this%W0
                call axpy(a(s) * this%dt, this%dTdt, this%T)
                call axpy(a(s) * this%dt, this%dWdt, this%W)
                if (this%solve_T) call enforce_thermal_bc(this%T, this%thermal_bc, this%periodic)
                call this%update_flow()
            end if
            call this%calculate_slopes()
            call axpy(b(s) * this%dt, this%dTdt, this%Tnew)
            call axpy(b(s) * this%dt, this%dWdt, this%Wnew)
        end do

        call swap(this%T, this%Tnew)
        if (this%solve_T) call enforce_thermal_bc(this%T, this%thermal_bc, this%periodic)

        if (this%viscous_scheme == 'implicit') then
            ! backward Euler viscosity: (laplacian - c) W = -c * Wnew, starting from the old W
            c = 1.0_wp / (this%nu * this%dt)
            this%Wnew = -c * this%Wnew
            call solve_poisson(this%W, this%Wnew, this%h, c, this%err, this%max_mg_cycles, &
                this%periodic, this%mg_ws)
        else
            call swap(this%W, this%Wnew)
        end if

    end subroutine execute_timestep

    subroutine axpy(a, x, y)
        ! y = y + a * x
        real(wp), intent(in) :: a
        real(wp), contiguous, intent(in) :: x(:,:)
        real(wp), contiguous, intent(inout) :: y(:,:)
        integer :: j

        !$omp parallel do default(shared) private(j) if(size(y) > omp_threshold) schedule(static)
        do j = 1, size(y, 2)
            y(:, j) = y(:, j) + a * x(:, j)
        end do
        !$omp end parallel do

    end subroutine axpy

    subroutine swap(x, y)
        ! exchanges two arrays without copying them
        real(wp), allocatable, intent(inout) :: x(:,:), y(:,:)
        real(wp), allocatable :: tmp(:,:)

        call move_alloc(x, tmp)
        call move_alloc(y, x)
        call move_alloc(tmp, y)

    end subroutine swap

    ! -----------------------------------------------------------------------
    ! Output
    ! -----------------------------------------------------------------------

    subroutine write_vmax(this, time)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), intent(in) :: time

        if (this%vmax_unit == -1) then
            open(newunit=this%vmax_unit, file='vmax_t.dat', status='replace', action='write')
        end if
        write(this%vmax_unit, '(es15.7,1x,es15.7)') time, sqrt(maxval( &
            this%vx(2:this%nx-1, 2:this%ny-1)**2 + this%vy(2:this%nx-1, 2:this%ny-1)**2))

    end subroutine write_vmax

    subroutine write_snapshot(this, step)
        class(ConvectionSolver2D), intent(in) :: this
        integer, intent(in) :: step
        character(len=10) :: suffix

        write(suffix, '(i6.6, ".dat")') step
        call write_field(trim(this%snapshot_dir) // '/T_' // suffix, this%T)
        call write_field(trim(this%snapshot_dir) // '/S_' // suffix, this%S)

    end subroutine write_snapshot

    subroutine write_outputs(this)
        class(ConvectionSolver2D), intent(inout) :: this

        if (this%vmax_unit /= -1) close(this%vmax_unit)
        this%vmax_unit = -1
        call write_field('S.dat', this%S)
        call write_field('Tfinal.dat', this%T)
        call write_field('Wfinal.dat', this%W)

    end subroutine write_outputs

    subroutine write_field(fname, field)
        ! one line per grid row, bottom row first
        character(len=*), intent(in) :: fname
        real(wp), intent(in) :: field(:,:)
        integer :: j, u

        open(newunit=u, file=fname, status='replace', action='write')
        do j = 1, size(field, 2)
            write(u, '(*(1x,es15.7))') field(:, j)
        end do
        close(u)

    end subroutine write_field

    ! -----------------------------------------------------------------------
    ! Boundary conditions
    ! -----------------------------------------------------------------------

    elemental function insulated(T1, T2) result(T_wall)
        ! wall value with zero normal derivative (one-sided, second order), from the next two points
        real(wp), intent(in) :: T1, T2
        real(wp) :: T_wall

        T_wall = (4.0_wp * T1 - T2) / 3.0_wp

    end function insulated

    subroutine enforce_thermal_bc(T, thermal_bc, periodic)
        !   'rayleigh_benard': T=1 bottom, T=0 top, insulated (or periodic) sides
        !   'side_heated'    : T=1 left, T=0 right, insulated top and bottom
        real(wp), intent(inout) :: T(:,:)
        character(len=*), intent(in) :: thermal_bc
        logical, intent(in) :: periodic
        integer :: nx, ny

        nx = size(T, 1)
        ny = size(T, 2)

        if (thermal_bc == 'side_heated') then
            T(:, 1)  = insulated(T(:, 2), T(:, 3))
            T(:, ny) = insulated(T(:, ny-1), T(:, ny-2))
            T(1, :)  = 1.0_wp
            T(nx, :) = 0.0_wp
        else
            if (periodic) then
                T(nx, :) = T(1, :)
            else
                T(1, :)  = insulated(T(2, :), T(3, :))
                T(nx, :) = insulated(T(nx-1, :), T(nx-2, :))
            end if
            T(:, 1)  = 1.0_wp
            T(:, ny) = 0.0_wp
        end if

    end subroutine enforce_thermal_bc

    subroutine enforce_vorticity_bc(W, S, h, u_lid)
        ! Thom's first-order wall vorticity for W = laplacian(S), with S = 0 on all four walls.
        ! Corners enter no stencil and stay zero.
        real(wp), intent(in) :: S(:,:), h, u_lid
        real(wp), intent(inout) :: W(:,:)
        integer :: nx, ny

        nx = size(W, 1)
        ny = size(W, 2)

        W(1, 2:ny-1)  = 2.0_wp * S(2, 2:ny-1) / h**2
        W(nx, 2:ny-1) = 2.0_wp * S(nx-1, 2:ny-1) / h**2
        W(2:nx-1, 1)  = 2.0_wp * S(2:nx-1, 2) / h**2
        W(2:nx-1, ny) = 2.0_wp * (S(2:nx-1, ny-1) + h * u_lid) / h**2

    end subroutine enforce_vorticity_bc

    ! -----------------------------------------------------------------------
    ! Finite difference operators
    ! -----------------------------------------------------------------------

    subroutine zero_edges(f)
        real(wp), contiguous, intent(inout) :: f(:,:)

        f(1, :) = 0.0_wp
        f(size(f, 1), :) = 0.0_wp
        f(:, 1) = 0.0_wp
        f(:, size(f, 2)) = 0.0_wp

    end subroutine zero_edges

    subroutine calc_ddx(T, h, periodic, dTdx)
        real(wp), contiguous, intent(in) :: T(:,:)
        real(wp), intent(in) :: h
        logical, intent(in) :: periodic
        real(wp), contiguous, intent(out) :: dTdx(:,:)
        real(wp) :: inv_2h
        integer :: nx, ny, i, j

        nx = size(T, 1)
        ny = size(T, 2)
        inv_2h = 0.5_wp / h
        call zero_edges(dTdx)

        !$omp parallel do default(shared) private(i, j) if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                dTdx(i, j) = inv_2h * (T(i+1, j) - T(i-1, j))
            end do
            if (periodic) then
                dTdx(1, j) = inv_2h * (T(2, j) - T(nx-1, j))
                dTdx(nx, j) = dTdx(1, j)
            end if
        end do
        !$omp end parallel do

    end subroutine calc_ddx

    subroutine vel_from_psi(S, h, periodic, vx, vy)
        ! vx = dS/dy, vy = -dS/dx
        real(wp), contiguous, intent(in) :: S(:,:)
        real(wp), intent(in) :: h
        logical, intent(in) :: periodic
        real(wp), contiguous, intent(out) :: vx(:,:), vy(:,:)
        real(wp) :: inv_2h
        integer :: ny, j

        ny = size(S, 2)
        inv_2h = 0.5_wp / h
        call calc_ddx(S, h, periodic, vy) ! reuse existing d/dx logic for dS/dx
        call zero_edges(vx)

        !$omp parallel do default(shared) private(j) if(size(S) > omp_threshold) schedule(static)
        do j = 2, ny - 1
            vx(:, j) = inv_2h * (S(:, j+1) - S(:, j-1))
            vy(:, j) = -vy(:, j)
        end do
        !$omp end parallel do

    end subroutine vel_from_psi

    subroutine diffusion(f, h, diffusivity, periodic, dfdt)
        ! dfdt = diffusivity * laplacian(f) in the interior, zero on walls
        real(wp), contiguous, intent(in) :: f(:,:)
        real(wp), intent(in) :: h, diffusivity
        logical, intent(in) :: periodic
        real(wp), contiguous, intent(out) :: dfdt(:,:)
        real(wp) :: dif
        integer :: nx, ny, i, j

        nx = size(f, 1)
        ny = size(f, 2)
        dif = diffusivity / h**2
        call zero_edges(dfdt)

        !$omp parallel do default(shared) private(i, j) if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                dfdt(i, j) = dif * (f(i-1, j) + f(i+1, j) + f(i, j-1) + f(i, j+1) - 4.0_wp * f(i, j))
            end do
            if (periodic) then
                dfdt(1, j) = dif * (f(nx-1, j) + f(2, j) + f(1, j-1) + f(1, j+1) - 4.0_wp * f(1, j))
                dfdt(nx, j) = dfdt(1, j)
            end if
        end do
        !$omp end parallel do

    end subroutine diffusion

    subroutine add_advection(vx, vy, f, h, second_order, periodic, dfdt)
        ! dfdt = dfdt - v.grad(f) in the interior, with first or second order upwinding.
        ! Per direction, with f1 and f2 the first and second neighbour on the side the flow comes from:
        !   first order:   |v| (f - f1) / h
        !   second order:  |v| (3 f - 4 f1 + f2) / 2h  =  |v| (f - f1 + (f - 2 f1 + f2) / 2) / h
        ! Ghost points outside a wall are extrapolated linearly. The last bracket is then zero,
        ! so second order drops to first order there without a branch in the loop.
        real(wp), contiguous, intent(in) :: vx(:,:), vy(:,:), f(:,:)
        real(wp), intent(in) :: h
        logical, intent(in) :: second_order, periodic
        real(wp), contiguous, intent(inout) :: dfdt(:,:)
        real(wp) :: row(-1:size(f, 1)+2), below(size(f, 1)), above(size(f, 1))  ! rows j, j-2, j+2
        real(wp) :: w, inv_h, west, east, south, north
        integer :: nx, ny, i1, i, j

        nx = size(f, 1)
        ny = size(f, 2)
        i1 = merge(1, 2, periodic)
        w = merge(0.5_wp, 0.0_wp, second_order)
        inv_h = 1.0_wp / h

        !$omp parallel do default(shared) private(i, j, row, below, above, west, east, south, north) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            row(1:nx) = f(:, j)
            if (periodic) then
                row(-1:0) = f(nx-2:nx-1, j)
                row(nx+1) = f(2, j)
            else
                row(0) = 2.0_wp * row(1) - row(2)
                row(nx+1) = 2.0_wp * row(nx) - row(nx-1)
            end if
            if (j > 2) then
                below = f(:, j-2)
            else
                below = 2.0_wp * f(:, 1) - f(:, 2)
            end if
            if (j < ny - 1) then
                above = f(:, j+2)
            else
                above = 2.0_wp * f(:, ny) - f(:, ny-1)
            end if

            !$omp simd private(west, east, south, north)
            do i = i1, nx - 1
                west  = row(i) - row(i-1) + w * (row(i) - 2.0_wp * row(i-1) + row(i-2))
                east  = row(i) - row(i+1) + w * (row(i) - 2.0_wp * row(i+1) + row(i+2))
                south = row(i) - f(i, j-1) + w * (row(i) - 2.0_wp * f(i, j-1) + below(i))
                north = row(i) - f(i, j+1) + w * (row(i) - 2.0_wp * f(i, j+1) + above(i))
                dfdt(i, j) = dfdt(i, j) - inv_h * ( &
                    max(vx(i, j), 0.0_wp) * west + max(-vx(i, j), 0.0_wp) * east &
                  + max(vy(i, j), 0.0_wp) * south + max(-vy(i, j), 0.0_wp) * north)
            end do
            if (periodic) dfdt(nx, j) = dfdt(1, j)
        end do
        !$omp end parallel do

    end subroutine add_advection

    ! -----------------------------------------------------------------------
    ! Multigrid solver for (laplacian - c) u = rhs
    ! -----------------------------------------------------------------------

    subroutine init_mg_workspace(ws, nx, ny)
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: nx, ny
        integer :: lev, cx, cy

        if (allocated(ws%levels)) deallocate(ws%levels)

        ! halve the grid until the shorter side has at most 5 points
        cx = nx
        cy = ny
        lev = 1
        do while (min(cx, cy) > 5)
            if (mod(cx, 2) == 0 .or. mod(cy, 2) == 0) then
                error stop 'ERROR: nx-1 and ny-1 must be divisible by 2 on every multigrid level'
            end if
            cx = (cx + 1) / 2
            cy = (cy + 1) / 2
            lev = lev + 1
        end do

        allocate(ws%levels(lev))
        do lev = 1, size(ws%levels)
            cx = (nx - 1) / 2**(lev - 1) + 1
            cy = (ny - 1) / 2**(lev - 1) + 1
            allocate(ws%levels(lev)%u(cx, cy), ws%levels(lev)%rhs(cx, cy), ws%levels(lev)%res(cx, cy))
        end do

    end subroutine init_mg_workspace

    subroutine solve_poisson(u, rhs, h, c, tol, max_cycles, periodic, ws, n_cycles)
        ! Solves (laplacian - c) u = rhs by V-cycles, starting from u.
        ! The wall values of u are its Dirichlet boundary values and are kept.
        ! ws must have been initialised for the size of u.
        real(wp), contiguous, intent(inout) :: u(:,:)
        real(wp), contiguous, intent(in) :: rhs(:,:)
        real(wp), intent(in) :: h, c, tol
        integer, intent(in) :: max_cycles
        logical, intent(in) :: periodic
        type(mg_workspace), intent(inout) :: ws
        integer, intent(out), optional :: n_cycles
        real(wp) :: res, res_old, ref
        integer :: n

        !$omp parallel workshare if(size(u) > omp_threshold)
        ws%levels(1)%u = u
        ws%levels(1)%rhs = rhs
        !$omp end parallel workshare
        call residue_2DPoisson(ws%levels(1)%u, ws%levels(1)%rhs, h, c, periodic, ws%levels(1)%res, res)

        ! Converge relative to the right-hand side. In an implicit step (c > 0) that is dominated by
        ! the old field, so converge the change over the step instead. Laplace problems have rhs = 0.
        ref = interior_rms(rhs, periodic)
        if (c > 0.0_wp .or. ref == 0.0_wp) ref = res

        n = 0
        do while (res > tol * ref .and. n < max_cycles)
            res_old = res
            call Vcycle_2DPoisson(ws, 1, h, c, periodic)
            call residue_2DPoisson(ws%levels(1)%u, ws%levels(1)%rhs, h, c, periodic, ws%levels(1)%res, res)
            n = n + 1
            if (res >= res_old) exit    ! round-off level reached
        end do
        if (.not. res <= huge(res)) error stop 'ERROR: solution is not finite, try smaller a_adv and a_dif'
        if (n == max_cycles .and. res > tol * ref) error stop 'ERROR: multigrid did not reach err in max_mg_cycles'

        u = ws%levels(1)%u
        if (present(n_cycles)) n_cycles = n

    end subroutine solve_poisson

    recursive subroutine Vcycle_2DPoisson(ws, lev, h, c, periodic)
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: lev
        real(wp), intent(in) :: h, c
        logical, intent(in) :: periodic
        real(wp) :: res, res_start
        integer :: i, j

        associate (fine => ws%levels(lev))

            if (lev == size(ws%levels)) then
                ! coarsest grid: smooth until converged
                call residue_2DPoisson(fine%u, fine%rhs, h, c, periodic, fine%res, res_start)
                do i = 1, 1000
                    call iteration_2DPoisson(fine%u, fine%rhs, h, c, periodic)
                    call residue_2DPoisson(fine%u, fine%rhs, h, c, periodic, fine%res, res)
                    if (res <= 1.0e-3_wp * res_start) exit
                end do
                return
            end if

            call iteration_2DPoisson(fine%u, fine%rhs, h, c, periodic)
            call iteration_2DPoisson(fine%u, fine%rhs, h, c, periodic)
            call residue_2DPoisson(fine%u, fine%rhs, h, c, periodic, fine%res, res)

            ! solve for the error on the coarse grid and subtract it
            associate (coarse => ws%levels(lev + 1))
                call restrict(fine%res, periodic, coarse%rhs)
                coarse%u = 0.0_wp
                call Vcycle_2DPoisson(ws, lev + 1, 2.0_wp * h, c, periodic)
                call prolongate(coarse%u, fine%res)
            end associate
            !$omp parallel do default(shared) private(j) if(size(fine%u) > omp_threshold) schedule(static)
            do j = 2, size(fine%u, 2) - 1
                fine%u(:, j) = fine%u(:, j) - fine%res(:, j)
            end do
            !$omp end parallel do

            call iteration_2DPoisson(fine%u, fine%rhs, h, c, periodic)
            call iteration_2DPoisson(fine%u, fine%rhs, h, c, periodic)

        end associate

    end subroutine Vcycle_2DPoisson

    subroutine iteration_2DPoisson(u, f, h, c, periodic)
        ! One red-black Gauss-Seidel sweep. Points of one colour only depend on the other colour,
        ! so each half-sweep is free of data races.
        real(wp), contiguous, intent(inout) :: u(:,:)
        real(wp), contiguous, intent(in) :: f(:,:)
        real(wp), intent(in) :: h, c
        logical, intent(in) :: periodic
        real(wp) :: keep, new, h2
        integer :: nx, ny, i, j, colour

        nx = size(u, 1)
        ny = size(u, 2)
        h2 = h**2
        keep = 1.0_wp - omega
        new = omega / (4.0_wp + c * h2)

        !$omp parallel default(shared) private(i, j, colour) if(nx * ny > omp_threshold)
        do colour = 0, 1
            !$omp do schedule(static)
            do j = 2, ny - 1
                if (periodic .and. mod(1 + j, 2) == colour) then
                    u(1, j) = keep * u(1, j) + new * &
                        (u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1) - h2 * f(1, j))
                    u(nx, j) = u(1, j)
                end if
                do i = 2 + mod(j + colour, 2), nx - 1, 2
                    u(i, j) = keep * u(i, j) + new * &
                        (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - h2 * f(i, j))
                end do
            end do
            !$omp end do
        end do
        !$omp end parallel

    end subroutine iteration_2DPoisson

    subroutine residue_2DPoisson(u, rhs, h, c, periodic, res, res_rms)
        ! res = (laplacian - c) u - rhs and its root mean square over the unknowns
        real(wp), contiguous, intent(in) :: u(:,:), rhs(:,:)
        real(wp), intent(in) :: h, c
        logical, intent(in) :: periodic
        real(wp), contiguous, intent(out) :: res(:,:)
        real(wp), intent(out) :: res_rms
        real(wp) :: off, diag, total
        integer :: nx, ny, i, j

        nx = size(u, 1)
        ny = size(u, 2)
        off = 1.0_wp / h**2
        diag = 4.0_wp * off + c
        total = 0.0_wp

        call zero_edges(res)
        !$omp parallel do default(shared) private(i, j) reduction(+:total) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            !$omp simd reduction(+:total)
            do i = 2, nx - 1
                res(i, j) = off * (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1)) - diag * u(i, j) - rhs(i, j)
                total = total + res(i, j)**2
            end do
            if (periodic) then
                res(1, j) = off * (u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1)) - diag * u(1, j) - rhs(1, j)
                res(nx, j) = res(1, j)
                total = total + res(1, j)**2
            end if
        end do
        !$omp end parallel do
        res_rms = sqrt(total / real((nx - merge(1, 2, periodic)) * (ny - 2), wp))

    end subroutine residue_2DPoisson

    function interior_rms(f, periodic) result(rms)
        ! root mean square over the unknowns (periodic column nx repeats column 1)
        real(wp), contiguous, intent(in) :: f(:,:)
        logical, intent(in) :: periodic
        real(wp) :: rms
        integer :: nx, ny, i1, i, j

        nx = size(f, 1)
        ny = size(f, 2)
        i1 = merge(1, 2, periodic)
        rms = 0.0_wp
        !$omp parallel do default(shared) private(i, j) reduction(+:rms) if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            !$omp simd reduction(+:rms)
            do i = i1, nx - 1
                rms = rms + f(i, j)**2
            end do
        end do
        !$omp end parallel do
        rms = sqrt(rms / real((nx - i1) * (ny - 2), wp))

    end function interior_rms

    subroutine restrict(fine, periodic, coarse)
        ! 9-point full weighting, 1/16 * [1 2 1; 2 4 2; 1 2 1]; zero on walls
        real(wp), contiguous, intent(in) :: fine(:,:)
        logical, intent(in) :: periodic
        real(wp), contiguous, intent(out) :: coarse(:,:)
        integer :: i, j, ncx, ncy, fi, fj, fw

        ncx = size(coarse, 1)
        ncy = size(coarse, 2)
        call zero_edges(coarse)

        !$omp parallel do default(shared) private(i, j, fi, fj, fw) if(ncx * ncy > omp_threshold) schedule(static)
        do j = 2, ncy - 1
            fj = 2 * j - 1
            do i = merge(1, 2, periodic), ncx - 1
                fi = 2 * i - 1
                fw = merge(size(fine, 1) - 1, fi - 1, i == 1)   ! left neighbour, wrapping around
                coarse(i, j) = 0.25_wp * fine(fi, fj) &
                    + 0.125_wp * (fine(fw, fj) + fine(fi+1, fj) + fine(fi, fj-1) + fine(fi, fj+1)) &
                    + 0.0625_wp * (fine(fw, fj-1) + fine(fi+1, fj-1) + fine(fw, fj+1) + fine(fi+1, fj+1))
            end do
            if (periodic) coarse(ncx, j) = coarse(1, j)
        end do
        !$omp end parallel do

    end subroutine restrict

    subroutine prolongate(coarse, fine)
        ! bilinear interpolation
        real(wp), contiguous, intent(in) :: coarse(:,:)
        real(wp), contiguous, intent(out) :: fine(:,:)
        integer :: i, j, nx, ny

        nx = size(fine, 1)
        ny = size(fine, 2)

        ! rows that exist on the coarse grid, then the rows in between
        !$omp parallel default(shared) private(i, j) if(nx * ny > omp_threshold)
        !$omp do schedule(static)
        do j = 1, ny, 2
            fine(1:nx:2, j) = coarse(:, (j + 1) / 2)
            do i = 2, nx - 1, 2
                fine(i, j) = 0.5_wp * (fine(i-1, j) + fine(i+1, j))
            end do
        end do
        !$omp end do
        !$omp do schedule(static)
        do j = 2, ny - 1, 2
            fine(:, j) = 0.5_wp * (fine(:, j-1) + fine(:, j+1))
        end do
        !$omp end do
        !$omp end parallel

    end subroutine prolongate

end module convection_solver
