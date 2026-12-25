module convection_solver

    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    private

    integer, parameter, public :: wp = real64   ! precision toggle
    integer, parameter :: omp_threshold = 32768 ! use parallel implementations above this
    real(wp), parameter :: pi_wp = 3.14159265358979323846_wp

    public :: ConvectionSolver2D
    public :: mg_level, mg_workspace
    public :: init_mg_workspace, free_mg_workspace
    
    public :: enforce_bd, enforce_thermal_bc, calc_2dlaplacian, vel_from_psi, dir_deriv
    public :: Vcycle_2DPoisson, iteration_2DPoisson, residue_2DPoisson
    public :: restrict, prolongate
    public :: enforce_vorticity_bc
    public :: calc_2dlaplacian_parallel, vel_from_psi_parallel
    public :: dir_deriv_parallel, dir_deriv_upwind2_parallel
    public :: Vcycle_2DPoisson_parallel, iteration_2DPoisson_parallel
    public :: residue_2DPoisson_parallel
    public :: solve_poisson_dirichlet, solve_helmholtz_parallel
    public :: restrict_parallel, restrict_fullweight, restrict_fullweight_parallel
    public :: prolongate_parallel

    ! one multigrid level
    type :: mg_level
        integer :: nx = 0, ny = 0
        real(wp), allocatable :: res_f(:,:), corr_f(:,:)    ! fine residual and correction
        real(wp), allocatable :: res_c(:,:), corr_c(:,:)    ! coarse residual and correction
    end type mg_level

    ! pre-allocated buffers for all multigrid levels
    type :: mg_workspace
        integer :: num_levels = 0
        integer :: nx_root = 0, ny_root = 0
        type(mg_level), allocatable :: levels(:)
    end type mg_workspace

    type :: ConvectionSolver2D

        ! grid and timestepping parameters
        integer :: nx = 257, ny = 65                        ! grid size (2^k + 1 for multigrid)
        real(wp) :: a_adv = 0.4_wp, a_dif = 0.2_wp          ! CFL numbers for advection / diffusion
        real(wp) :: total_time = 0.1_wp, err = 1.0e-3_wp    ! end time and rel. error tolerance
        character(len=50) :: Tinit = 'cosine'               ! 'cosine', 'random', or 'linear'

        ! physical coefficients for the general vorticity-streamfunction + scalar system:
        !   dW/dt + v.grad(W) = nu * lap(W) - buoyancy * dT/dx
        !   dT/dt + v.grad(T) = kappa * lap(T)   (when solve_T is .true.)
        real(wp) :: nu = 1.0_wp                             ! vorticity diffusivity (e.g. Pr or 1/Re)
        real(wp) :: kappa = 1.0_wp                          ! scalar diffusivity
        real(wp) :: buoyancy = 1.0e6_wp                     ! buoyancy coupling (e.g. Pr*Ra, or 0)
        logical :: solve_T = .true.                         ! advance temperature field T

        ! boundary condition and solver scheme options
        character(len=50) :: bc_type = 'free_slip'          ! 'free_slip', 'no_slip', or 'periodic_x'
        character(len=50) :: thermal_bc = 'rayleigh_benard' ! 'rayleigh_benard' or 'side_heated'
        character(len=20) :: viscous_scheme = 'explicit'    ! 'explicit' or IMEX 'implicit'
        real(wp) :: u_lid = 0.0_wp                          ! top lid speed (requires 'no_slip')
        logical :: use_enhanced = .true.                    ! for using parallel implementations
        character(len=20) :: mg_smoother = 'rbgs_omp'       ! 'gs' (Gauss-Seidel) or 'rbgs_omp' (parallel, red-black GS)
        character(len=20) :: mg_restriction = 'fullweight'  ! 'injection' or 'fullweight'
        character(len=20) :: advection_scheme = 'upwind1'   ! 'upwind1' or 'upwind2'
        character(len=20) :: time_scheme = 'euler'          ! 'euler', 'rk2', or 'rk4'
        real(wp) :: mg_omega = 1.0_wp                       ! relaxation factor for rbgs_omp
        integer :: snapshot_every = 0                       ! save T snapshot every N steps (0 = off)
        character(len=256) :: snapshot_dir = 'dynamic_data' ! directory in which T snapshots are stored
        integer :: max_mg_cycles = 500                      ! limit V-cycles per solve
        integer :: log_every = 1                            ! write vmax_t.dat every N steps

        ! grid and time variables
        real(wp) :: h = 0.0_wp, dx = 0.0_wp, dy = 0.0_wp, width = 0.0_wp ! spacing (Ly = 1) and Lx
        real(wp) :: dt = 0.0_wp
        integer :: vmax_unit = -1       ! file number for vmax_t.dat (-1 if closed)
        integer :: last_mg_cycles = 0   ! number of V-cycles used by last solve

        ! arrays for T, W, S, V and updates
        real(wp), allocatable :: Told(:,:), Tnew(:,:), lapT(:,:), v_dot_dT(:,:)
        real(wp), allocatable :: S(:,:), vx(:,:), vy(:,:), rhs(:,:) ! rhs = buoyancy * dT/dx
        real(wp), allocatable :: Wold(:,:), Wnew(:,:), lapW(:,:), v_dot_dW(:,:)

        ! pre-allocated multigrid workspace
        type(mg_workspace) :: mg_ws

        ! pre-allocated Runge-Kutta buffers
        real(wp), allocatable :: rk_T_stage(:,:), rk_W_stage(:,:), rk_S_stage(:,:)
        real(wp), allocatable :: rk_vx(:,:), rk_vy(:,:)
        real(wp), allocatable :: rk_lapT(:,:), rk_lapW(:,:), rk_rhs(:,:)
        real(wp), allocatable :: rk_advT(:,:), rk_advW(:,:)
        real(wp), allocatable :: rk_kT1(:,:), rk_kW1(:,:), rk_kT2(:,:), rk_kW2(:,:)
        real(wp), allocatable :: rk_kT3(:,:), rk_kW3(:,:), rk_kT4(:,:), rk_kW4(:,:)
        real(wp), allocatable :: rhs_helm(:,:)

    contains

        ! setup
        procedure, public :: read_inputs
        procedure, public :: initialize
        procedure, public :: initial_step

        ! main timestepping logic
        procedure, public :: solve_poisson
        procedure, public :: calculate_velocity
        procedure, public :: update_timestep
        procedure, public :: calculate_laplacians
        procedure, public :: calculate_rhs
        procedure, public :: calculate_advection
        procedure, public :: execute_timestep

        ! enhanced and parallel timestepping logic
        procedure, public :: solve_poisson_parallel
        procedure, public :: calculate_velocity_parallel
        procedure, public :: update_timestep_safe
        procedure, public :: calculate_laplacians_parallel
        procedure, public :: calculate_rhs_parallel
        procedure, public :: calculate_advection_parallel
        procedure, public :: execute_timestep_rk2
        procedure, public :: execute_timestep_rk4
        procedure, private :: compute_rhs_stage
        procedure, private :: solve_poisson_field_parallel

        ! output and cleanup
        procedure, public :: write_vmax
        procedure, public :: write_snapshot
        procedure, public :: write_outputs
        procedure, public :: cleanup

    end type ConvectionSolver2D

contains

    subroutine read_inputs(this)
        ! reads general solver parameters from a namelist file
        ! problem drivers can instead set nu, kappa, buoyancy, solve_T, u_lid directly
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: nx, ny, snapshot_every, max_mg_cycles, log_every, u
        real(wp) :: nu, kappa, buoyancy, u_lid, a_adv, a_dif, total_time, err, mg_omega
        character(len=50) :: Tinit, bc_type, thermal_bc
        character(len=20) :: mg_smoother, mg_restriction, advection_scheme, time_scheme, viscous_scheme
        logical :: solve_T, use_enhanced
        character(len=256) :: fname, snapshot_dir

        namelist / inputs / nx, ny, nu, kappa, buoyancy, solve_T, a_adv, a_dif, total_time, &
            err, Tinit, bc_type, thermal_bc, viscous_scheme, u_lid, use_enhanced, mg_smoother, &
            mg_restriction, advection_scheme, time_scheme, mg_omega, snapshot_every, &
            snapshot_dir, max_mg_cycles, log_every

        ! initialize locals from defaults so namelists missing some inputs keep defaults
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
        use_enhanced = this%use_enhanced
        mg_smoother = this%mg_smoother
        mg_restriction = this%mg_restriction
        advection_scheme = this%advection_scheme
        time_scheme = this%time_scheme
        mg_omega = this%mg_omega
        snapshot_every = this%snapshot_every
        snapshot_dir = this%snapshot_dir
        max_mg_cycles = this%max_mg_cycles
        log_every = this%log_every
        fname = 'parameters.nml'

        if (command_argument_count() > 0) then
            call get_command_argument(1, fname)
        end if
        open(newunit=u, file=trim(fname), status='old', action='read')
        read(u, nml=inputs)
        close(u)
        write(*, nml=inputs)

        ! copy inputs into solver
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
        this%use_enhanced = use_enhanced
        this%mg_smoother = mg_smoother
        this%mg_restriction = mg_restriction
        this%advection_scheme = advection_scheme
        this%time_scheme = time_scheme
        this%mg_omega = mg_omega
        this%snapshot_every = snapshot_every
        this%snapshot_dir = snapshot_dir
        this%max_mg_cycles = max_mg_cycles
        this%log_every = log_every

        call validate_inputs(this)

    end subroutine read_inputs

    subroutine validate_inputs(this)
        class(ConvectionSolver2D), intent(in) :: this

        if (this%nx < 3 .or. this%ny < 3) stop 'ERROR: nx and ny must be >= 3'
        if (this%a_adv <= 0.0_wp .or. this%a_dif <= 0.0_wp) stop 'ERROR: a_adv and a_dif must be positive'
        if (this%nu < 0.0_wp .or. this%kappa < 0.0_wp) stop 'ERROR: nu and kappa must be non-negative'
        if (this%err <= 0.0_wp) stop 'ERROR: err tolerance must be positive'
        if (this%max_mg_cycles < 1) stop 'ERROR: max_mg_cycles must be >= 1'
        if (this%log_every < 1) stop 'ERROR: log_every must be >= 1'
        if (this%snapshot_every < 0) stop 'ERROR: snapshot_every must be >= 0'

        select case (trim(this%bc_type))
        case ('free_slip', 'no_slip', 'periodic_x')
            continue
        case default
            stop "ERROR: bc_type must be 'free_slip', 'no_slip', or 'periodic_x'"
        end select

        select case (trim(this%thermal_bc))
        case ('rayleigh_benard', 'side_heated')
            continue
        case default
            stop "ERROR: thermal_bc must be 'rayleigh_benard' or 'side_heated'"
        end select

        select case (trim(this%viscous_scheme))
        case ('explicit', 'implicit')
            continue
        case default
            stop "ERROR: viscous_scheme must be 'explicit' or 'implicit'"
        end select

        if (trim(this%bc_type) /= 'no_slip' .and. abs(this%u_lid) > 0.0_wp) then
            stop "ERROR: non-zero u_lid requires bc_type = 'no_slip'"
        end if

        if (this%solve_T .and. trim(this%bc_type) == 'periodic_x' .and. &
            trim(this%thermal_bc) /= 'rayleigh_benard') then
            stop "ERROR: bc_type = 'periodic_x' requires thermal_bc = 'rayleigh_benard'"
        end if

        if (trim(this%viscous_scheme) == 'implicit') then
            if (trim(this%time_scheme) /= 'euler') then
                stop "ERROR: viscous_scheme = 'implicit' requires time_scheme = 'euler'"
            end if
            if (this%nu <= 0.0_wp) then
                stop "ERROR: viscous_scheme = 'implicit' requires nu > 0"
            end if
        end if

        select case (trim(this%mg_smoother))
        case ('gs', 'rbgs_omp')
            continue
        case default
            stop "ERROR: mg_smoother must be 'gs' or 'rbgs_omp'"
        end select

        select case (trim(this%mg_restriction))
        case ('injection', 'fullweight')
            continue
        case default
            stop "ERROR: mg_restriction must be 'injection' or 'fullweight'"
        end select

        select case (trim(this%advection_scheme))
        case ('upwind1', 'upwind2')
            continue
        case default
            stop "ERROR: advection_scheme must be 'upwind1' or 'upwind2'"
        end select

        select case (trim(this%time_scheme))
        case ('euler', 'rk2', 'rk4')
            continue
        case default
            stop "ERROR: time_scheme must be 'euler', 'rk2', or 'rk4'"
        end select

        if (.not. this%use_enhanced) then
            if (.not. this%solve_T .or. &
                abs(this%u_lid) > 0.0_wp .or. &
                trim(this%bc_type) /= 'free_slip' .or. &
                trim(this%thermal_bc) /= 'rayleigh_benard' .or. &
                trim(this%viscous_scheme) /= 'explicit' .or. &
                trim(this%time_scheme) /= 'euler') then
                stop 'ERROR: Extended BC/implicit/RK/isothermal options require use_enhanced = .true.'
            end if
        end if

    end subroutine validate_inputs

    subroutine initialize(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, nx, ny
        real(wp) :: vmax_init, diff_max

        call validate_inputs(this)

        ! initialize grid variables
        this%width = real(this%nx - 1, wp) / real(this%ny - 1, wp)
        this%h = 1.0_wp / real(this%ny - 1, wp)
        this%dx = this%h
        this%dy = this%h
        nx = this%nx
        ny = this%ny

        ! initialize T related arrays (kept zero when solve_T is .false.)
        allocate(this%Told(nx, ny), this%Tnew(nx, ny), this%lapT(nx, ny), this%v_dot_dT(nx, ny))
        if (this%solve_T) then
            if (trim(this%Tinit) == 'random') then
                call random_number(this%Told)
            else if (trim(this%Tinit) == 'cosine') then
                do i = 1, nx
                    this%Told(i, :) = 0.5_wp * &
                        (1.0_wp + cos(3.0_wp * pi_wp * real(i - 1, wp) * this%h / this%width))
                end do
            else if (trim(this%Tinit) == 'linear') then
                do i = 1, nx
                    this%Told(i, :) = 1.0_wp - real(i - 1, wp) / real(nx - 1, wp)
                end do
            else
                stop "Invalid Tinit: choose 'random', 'cosine', or 'linear'"
            end if
            call enforce_thermal_bc(this%Told, nx, ny, this%thermal_bc, &
                periodic_x=(trim(this%bc_type) == 'periodic_x'))
        else
            this%Told = 0.0_wp
        end if
        this%Tnew = this%Told
        this%lapT = 0.0_wp
        this%v_dot_dT = 0.0_wp

        ! initialize W related arrays
        allocate(this%Wold(nx, ny), this%Wnew(nx, ny), this%lapW(nx, ny), this%v_dot_dW(nx, ny))
        this%Wold = 0.0_wp
        this%Wnew = 0.0_wp
        this%lapW = 0.0_wp
        this%v_dot_dW = 0.0_wp

        ! initialize remaining arrays
        allocate(this%S(nx, ny), this%vx(nx, ny), this%vy(nx, ny), this%rhs(nx, ny))
        this%S = 0.0_wp
        this%vx = 0.0_wp
        this%vy = 0.0_wp
        this%rhs = 0.0_wp
        
        ! implement no slip condition for moving top
        if (trim(this%bc_type) == 'no_slip' .and. abs(this%u_lid) > 0.0_wp) then
            this%vx(2:nx-1, ny) = this%u_lid
        end if

        ! set initial timestep
        if (trim(this%viscous_scheme) == 'implicit') then
            if (this%solve_T .and. this%kappa > 0.0_wp) then
                this%dt = this%a_dif * (this%h ** 2) / this%kappa
            else
                this%dt = min(0.1_wp, this%a_adv * this%h / max(1.0e-6_wp, abs(this%u_lid)))
            end if
        else
            diff_max = this%nu
            if (this%solve_T) diff_max = max(diff_max, this%kappa)
            if (diff_max > 0.0_wp) then
                this%dt = this%a_dif * (this%h ** 2) / diff_max
            else
                this%dt = min(0.1_wp, this%a_adv * this%h / max(1.0e-6_wp, abs(this%u_lid)))
            end if
        end if

        ! pre-allocate multigrid workspace once
        if (this%use_enhanced) then
            call init_mg_workspace(this%mg_ws, nx, ny)
        end if

        ! pre-allocate implicit Helmholtz RHS buffer 
        if (trim(this%viscous_scheme) == 'implicit') then
            allocate(this%rhs_helm(nx, ny))
            this%rhs_helm = 0.0_wp
        end if

        ! pre-allocate Runge-Kutta scratch buffers
        if (trim(this%time_scheme) == 'rk2' .or. trim(this%time_scheme) == 'rk4') then
            allocate(this%rk_T_stage(nx, ny), this%rk_W_stage(nx, ny), this%rk_S_stage(nx, ny))
            allocate(this%rk_vx(nx, ny), this%rk_vy(nx, ny))
            allocate(this%rk_lapT(nx, ny), this%rk_lapW(nx, ny), this%rk_rhs(nx, ny))
            allocate(this%rk_advT(nx, ny), this%rk_advW(nx, ny))
            allocate(this%rk_kT1(nx, ny), this%rk_kW1(nx, ny))
            allocate(this%rk_kT2(nx, ny), this%rk_kW2(nx, ny))
            if (trim(this%time_scheme) == 'rk4') then
                allocate(this%rk_kT3(nx, ny), this%rk_kW3(nx, ny))
                allocate(this%rk_kT4(nx, ny), this%rk_kW4(nx, ny))
            end if
        end if

        ! set up file output to track vmax vs t
        if (this%snapshot_every > 0) then
            call execute_command_line('mkdir -p "' // trim(this%snapshot_dir) // '"')
        end if
        open(newunit=this%vmax_unit, file='vmax_t.dat', status='replace', action='write')
        vmax_init = maxval(sqrt(this%vx(2:nx-1, 2:ny-1)**2 + this%vy(2:nx-1, 2:ny-1)**2))
        write(this%vmax_unit, '(es15.7,1x,es15.7)') 0.0_wp, vmax_init

    end subroutine initialize

    subroutine initial_step(this)
        class(ConvectionSolver2D), intent(inout) :: this
        logical :: is_per

        is_per = (trim(this%bc_type) == 'periodic_x')

        ! wall vorticity for no-slip walls
        if (trim(this%bc_type) == 'no_slip') then
            this%S = 0.0_wp
            call enforce_vorticity_bc(this%Wold, this%S, this%nx, this%ny, this%h, this%u_lid)
            if (this%nu > 0.0_wp .and. abs(this%u_lid) > 0.0_wp) then
                call calc_2dlaplacian_parallel(this%Wold, this%nx, this%ny, this%dx, this%dy, this%lapW)
                this%Wold(2:this%nx-1, 2:this%ny-1) = this%Wold(2:this%nx-1, 2:this%ny-1) + &
                    this%dt * this%nu * this%lapW(2:this%nx-1, 2:this%ny-1)
            end if
            if (abs(this%u_lid) > 0.0_wp) this%vx(2:this%nx-1, this%ny) = this%u_lid
        end if

        ! do initial timestep for scalar T and buoyancy forcing (v = 0 in interior)
        if (this%solve_T) then
            if (this%use_enhanced) then
                call calc_2dlaplacian_parallel(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT, &
                    periodic_x=is_per)
            else
                call calc_2dlaplacian(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT)
            end if
            call this%calculate_rhs_parallel()

            this%Told = this%Told + this%dt * this%kappa * this%lapT
            call enforce_thermal_bc(this%Told, this%nx, this%ny, this%thermal_bc, periodic_x=is_per)
            this%Wold = this%Wold - this%dt * this%rhs
            if (is_per) this%Wold(this%nx, :) = this%Wold(1, :)
        else
            this%rhs = 0.0_wp
        end if

        this%Tnew = this%Told
        this%Wnew = this%Wold

    end subroutine initial_step

    subroutine solve_poisson(this)
        class(ConvectionSolver2D), intent(inout) :: this

        ! Poisson solve to get S from W
        real(wp) :: residue_rms, rhs_rms
        rhs_rms = sqrt(sum(this%Wold**2) / real(this%nx * this%ny, wp))
        residue_rms = rhs_rms

        if (rhs_rms <= 1.0e-14_wp) then
            this%S = 0.0_wp
            return
        end if

        do while (residue_rms / rhs_rms > this%err)
            residue_rms = Vcycle_2DPoisson(this%S, this%Wold, this%h)
        end do

    end subroutine solve_poisson

    subroutine calculate_velocity(this)
        class(ConvectionSolver2D), intent(inout) :: this

        ! calculate velocity field
        call vel_from_psi(this%S, this%nx, this%ny, this%vx, this%vy, this%dx, this%dy)

    end subroutine calculate_velocity

    subroutine update_timestep(this)
        class(ConvectionSolver2D), intent(inout) :: this

        ! update timestepping variables
        this%dt = min(this%dt, this%a_adv * &
            min(this%dx / maxval(abs(this%vx)), this%dy / maxval(abs(this%vy))))

    end subroutine update_timestep

    subroutine calculate_laplacians(this)
        class(ConvectionSolver2D), intent(inout) :: this

        ! calculate T and W laplacian
        call calc_2dlaplacian(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT)
        call calc_2dlaplacian(this%Wold, this%nx, this%ny, this%dx, this%dy, this%lapW)

    end subroutine calculate_laplacians

    subroutine calculate_rhs(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: nx, ny
        nx = this%nx
        ny = this%ny

        ! calculate rhs = buoyancy * dT/dx using central FD
        if (.not. this%solve_T .or. this%buoyancy == 0.0_wp) then
            this%rhs = 0.0_wp
            return
        end if
        this%rhs(2:nx-1, 2:ny-1) = this%buoyancy * (this%Told(3:nx, 2:ny-1) - &
                                                    this%Told(1:nx-2, 2:ny-1)) / (2.0_wp * this%h)

    end subroutine calculate_rhs

    subroutine calculate_advection(this)
        class(ConvectionSolver2D), intent(inout) :: this

        ! calculate advective term v*gradT and v*gradW (upwinding)
        if (this%solve_T) then
            call dir_deriv(this%vx, this%vy, this%Told, this%nx, this%ny, this%dx, this%dy, this%v_dot_dT)
        end if
        call dir_deriv(this%vx, this%vy, this%Wold, this%nx, this%ny, this%dx, this%dy, this%v_dot_dW)

    end subroutine calculate_advection

    subroutine execute_timestep(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny, n_cyc, i_lo
        real(wp) :: alpha_w
        logical :: is_per

        nx = this%nx
        ny = this%ny
        is_per = (trim(this%bc_type) == 'periodic_x')
        i_lo = merge(1, 2, is_per)

        ! advance scalar T if active
        if (this%solve_T) then
            this%Tnew = this%Told + this%dt * (this%kappa * this%lapT - this%v_dot_dT)
            if (this%use_enhanced) then
                call enforce_thermal_bc(this%Tnew, nx, ny, this%thermal_bc, periodic_x=is_per)
            else
                call enforce_bd(this%Tnew, nx, ny)
            end if
            this%Told = this%Tnew
        end if

        ! copy wall vorticity from latest Poisson solve before updating interior
        this%Wnew = this%Wold

        if (trim(this%viscous_scheme) == 'implicit') then
            ! solve (laplacian - alpha_w*I) W_new = -alpha_w * (W_old - dt * explicit)
            alpha_w = 1.0_wp / (this%dt * this%nu)
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = i_lo, nx - 1
                    this%rhs_helm(i, j) = -alpha_w * (this%Wold(i, j) - &
                        this%dt * (this%v_dot_dW(i, j) + this%rhs(i, j)))
                end do
            end do
            !$omp end parallel do
            if (is_per) this%rhs_helm(nx, :) = this%rhs_helm(1, :)
            call solve_helmholtz_parallel( &
                this%Wnew, this%rhs_helm, this%h, alpha_w, this%mg_ws, &
                this%err, this%max_mg_cycles, n_cyc, &
                this%mg_smoother, this%mg_restriction, this%mg_omega, &
                preserve_bc=(trim(this%bc_type) == 'no_slip'), periodic_x=is_per)
            this%last_mg_cycles = n_cyc
        else
            this%Wnew(i_lo:nx-1, 2:ny-1) = this%Wold(i_lo:nx-1, 2:ny-1) + this%dt * ( &
                this%nu * this%lapW(i_lo:nx-1, 2:ny-1) - &
                this%v_dot_dW(i_lo:nx-1, 2:ny-1) - &
                this%rhs(i_lo:nx-1, 2:ny-1))
            if (is_per) this%Wnew(nx, :) = this%Wnew(1, :)
        end if

        this%Wold = this%Wnew

    end subroutine execute_timestep

    ! -----------------------------------------------------------------------
    ! Enhanced / OpenMP-parallel wrapped type-bound routines
    ! -----------------------------------------------------------------------

    subroutine solve_poisson_field_parallel(this, S_field, W_field)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), intent(inout) :: S_field(:,:), W_field(:,:)
        real(wp) :: rhs_rms, residue_rms, sum_sq
        integer :: nx, ny, i, j, cyc, i_lo, n_pts
        logical :: is_per

        nx = this%nx
        ny = this%ny
        is_per = (trim(this%bc_type) == 'periodic_x')
        ! periodic_x treats i=1 as unique and mirrors it onto i=nx
        i_lo = merge(1, 2, is_per)
        n_pts = (nx - i_lo) * (ny - 2)

        ! Ensure workspace matches current grid dimensions
        if (.not. allocated(this%mg_ws%levels) .or. &
            this%mg_ws%nx_root /= nx .or. this%mg_ws%ny_root /= ny) then
            call init_mg_workspace(this%mg_ws, nx, ny)
        end if

        sum_sq = 0.0_wp
        !$omp parallel do default(shared) private(i, j) reduction(+:sum_sq) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = i_lo, nx - 1
                sum_sq = sum_sq + W_field(i, j) * W_field(i, j)
            end do
        end do
        !$omp end parallel do
        rhs_rms = sqrt(sum_sq / real(n_pts, wp))

        if (rhs_rms <= 1.0e-14_wp) then
            ! skip MG when vorticity is ~0, still refresh no-slip wall BC
            S_field = 0.0_wp
            this%last_mg_cycles = 0
            if (trim(this%bc_type) == 'no_slip') then
                call enforce_vorticity_bc(W_field, S_field, nx, ny, this%h, this%u_lid)
            end if
            return
        end if

        ! Compute initial residual to benefit from warm-starting
        if (this%mg_ws%num_levels > 0) then
            call residue_2DPoisson_parallel( &
                S_field, W_field, this%h, this%mg_ws%levels(1)%res_f, residue_rms, &
                periodic_x=is_per)
        else
            residue_rms = rhs_rms
        end if

        cyc = 0
        do while (residue_rms / rhs_rms > this%err .and. cyc < this%max_mg_cycles)
            residue_rms = Vcycle_2DPoisson_parallel( &
                S_field, W_field, this%h, this%mg_ws, 1, &
                this%mg_smoother, this%mg_restriction, this%mg_omega, &
                periodic_x=is_per)
            cyc = cyc + 1
        end do
        this%last_mg_cycles = cyc

        ! Keep wall vorticity consistent with the updated streamfunction for no-slip walls
        if (trim(this%bc_type) == 'no_slip') then
            call enforce_vorticity_bc(W_field, S_field, nx, ny, this%h, this%u_lid)
        end if

    end subroutine solve_poisson_field_parallel

    subroutine solve_poisson_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this

        call this%solve_poisson_field_parallel(this%S, this%Wold)

    end subroutine solve_poisson_parallel

    subroutine calculate_velocity_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this

        call vel_from_psi_parallel(this%S, this%nx, this%ny, this%vx, this%vy, this%dx, this%dy, &
            periodic_x=(trim(this%bc_type) == 'periodic_x'))
        if (trim(this%bc_type) == 'no_slip' .and. abs(this%u_lid) > 0.0_wp) then
            this%vx(2:this%nx-1, this%ny) = this%u_lid
        end if

    end subroutine calculate_velocity_parallel

    subroutine update_timestep_safe(this)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp) :: dt_dif, dt_adv, diff_max, vmax_x, vmax_y

        if (trim(this%viscous_scheme) == 'implicit') then
            ! W diffusion is implicit; keep only explicit scalar diffusion limit
            if (this%solve_T .and. this%kappa > 0.0_wp) then
                dt_dif = this%a_dif * (this%h ** 2) / this%kappa
            else
                dt_dif = 0.1_wp
            end if
        else
            diff_max = this%nu
            if (this%solve_T) diff_max = max(diff_max, this%kappa)
            if (diff_max > 0.0_wp) then
                dt_dif = this%a_dif * (this%h ** 2) / diff_max
            else
                dt_dif = 0.1_wp
            end if
        end if

        vmax_x = maxval(abs(this%vx))
        vmax_y = maxval(abs(this%vy))
        dt_adv = huge(1.0_wp)
        if (vmax_x > 1.0e-14_wp) dt_adv = min(dt_adv, this%a_adv * this%dx / vmax_x)
        if (vmax_y > 1.0e-14_wp) dt_adv = min(dt_adv, this%a_adv * this%dy / vmax_y)

        this%dt = min(dt_dif, dt_adv)

    end subroutine update_timestep_safe

    subroutine calculate_laplacians_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this
        logical :: is_per

        is_per = (trim(this%bc_type) == 'periodic_x')
        if (this%solve_T) then
            call calc_2dlaplacian_parallel(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT, &
                periodic_x=is_per)
        end if
        call calc_2dlaplacian_parallel(this%Wold, this%nx, this%ny, this%dx, this%dy, this%lapW, &
            periodic_x=is_per)

    end subroutine calculate_laplacians_parallel

    subroutine calculate_rhs_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny
        real(wp) :: coeff
        logical :: is_per

        nx = this%nx
        ny = this%ny
        is_per = (trim(this%bc_type) == 'periodic_x')

        if (.not. this%solve_T .or. this%buoyancy == 0.0_wp) then
            this%rhs = 0.0_wp
            return
        end if

        coeff = this%buoyancy / (2.0_wp * this%h)
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                this%rhs(i, j) = coeff * (this%Told(i+1, j) - this%Told(i-1, j))
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            do j = 2, ny - 1
                this%rhs(1, j)  = coeff * (this%Told(2, j) - this%Told(nx - 1, j))
                this%rhs(nx, j) = this%rhs(1, j)
            end do
        end if

    end subroutine calculate_rhs_parallel

    subroutine calculate_advection_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this
        logical :: is_per

        is_per = (trim(this%bc_type) == 'periodic_x')
        if (trim(this%advection_scheme) == 'upwind2') then
            if (this%solve_T) then
                call dir_deriv_upwind2_parallel( &
                    this%vx, this%vy, this%Told, this%nx, this%ny, this%dx, this%dy, this%v_dot_dT, &
                    periodic_x=is_per)
            end if
            call dir_deriv_upwind2_parallel( &
                this%vx, this%vy, this%Wold, this%nx, this%ny, this%dx, this%dy, this%v_dot_dW, &
                periodic_x=is_per)
        else
            if (this%solve_T) then
                call dir_deriv_parallel( &
                    this%vx, this%vy, this%Told, this%nx, this%ny, this%dx, this%dy, this%v_dot_dT, &
                    periodic_x=is_per)
            end if
            call dir_deriv_parallel( &
                this%vx, this%vy, this%Wold, this%nx, this%ny, this%dx, this%dy, this%v_dot_dW, &
                periodic_x=is_per)
        end if

    end subroutine calculate_advection_parallel

    subroutine compute_rhs_stage(this, T_stage, W_stage, S_stage, vx_stage, vy_stage, dT_dt, dW_dt)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), intent(in) :: T_stage(:,:)
        real(wp), intent(inout) :: W_stage(:,:), S_stage(:,:)
        real(wp), intent(out) :: vx_stage(:,:), vy_stage(:,:), dT_dt(:,:), dW_dt(:,:)
        integer :: i, j, nx, ny, i_lo
        real(wp) :: coeff
        logical :: is_per

        nx = this%nx
        ny = this%ny
        is_per = (trim(this%bc_type) == 'periodic_x')
        i_lo = merge(1, 2, is_per)

        ! also updates W_stage wall vorticity for no-slip BCs
        call this%solve_poisson_field_parallel(S_stage, W_stage)
        call vel_from_psi_parallel(S_stage, nx, ny, vx_stage, vy_stage, this%dx, this%dy, &
            periodic_x=is_per)
        if (trim(this%bc_type) == 'no_slip' .and. abs(this%u_lid) > 0.0_wp) then
            vx_stage(2:nx-1, ny) = this%u_lid
        end if

        call calc_2dlaplacian_parallel(W_stage, nx, ny, this%dx, this%dy, this%rk_lapW, &
            periodic_x=is_per)
        if (trim(this%advection_scheme) == 'upwind2') then
            call dir_deriv_upwind2_parallel(vx_stage, vy_stage, W_stage, nx, ny, this%dx, this%dy, &
                this%rk_advW, periodic_x=is_per)
        else
            call dir_deriv_parallel(vx_stage, vy_stage, W_stage, nx, ny, this%dx, this%dy, &
                this%rk_advW, periodic_x=is_per)
        end if

        dT_dt = 0.0_wp
        dW_dt = 0.0_wp

        if (.not. this%solve_T) then
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = i_lo, nx - 1
                    dW_dt(i, j) = this%nu * this%rk_lapW(i, j) - this%rk_advW(i, j)
                end do
            end do
            !$omp end parallel do
            if (is_per) dW_dt(nx, 2:ny-1) = dW_dt(1, 2:ny-1)
            return
        end if

        call calc_2dlaplacian_parallel(T_stage, nx, ny, this%dx, this%dy, this%rk_lapT, &
            periodic_x=is_per)
        if (trim(this%advection_scheme) == 'upwind2') then
            call dir_deriv_upwind2_parallel(vx_stage, vy_stage, T_stage, nx, ny, this%dx, this%dy, &
                this%rk_advT, periodic_x=is_per)
        else
            call dir_deriv_parallel(vx_stage, vy_stage, T_stage, nx, ny, this%dx, this%dy, &
                this%rk_advT, periodic_x=is_per)
        end if

        coeff = this%buoyancy / (2.0_wp * this%h)
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                this%rk_rhs(i, j) = coeff * (T_stage(i+1, j) - T_stage(i-1, j))
                dT_dt(i, j) = this%kappa * this%rk_lapT(i, j) - this%rk_advT(i, j)
                dW_dt(i, j) = this%nu * this%rk_lapW(i, j) - this%rk_advW(i, j) - this%rk_rhs(i, j)
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            do j = 2, ny - 1
                this%rk_rhs(1, j) = coeff * (T_stage(2, j) - T_stage(nx - 1, j))
                dT_dt(1, j) = this%kappa * this%rk_lapT(1, j) - this%rk_advT(1, j)
                dW_dt(1, j) = this%nu * this%rk_lapW(1, j) - this%rk_advW(1, j) - this%rk_rhs(1, j)
                dT_dt(nx, j) = dT_dt(1, j)
                dW_dt(nx, j) = dW_dt(1, j)
            end do
        end if

    end subroutine compute_rhs_stage

    subroutine execute_timestep_rk2(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny, i_lo
        real(wp) :: half_dt
        logical :: is_per

        nx = this%nx
        ny = this%ny
        is_per = (trim(this%bc_type) == 'periodic_x')
        i_lo = merge(1, 2, is_per)
        half_dt = 0.5_wp * this%dt

        ! Stage 1 reuses laplacians, rhs, and advection already evaluated at t_n
        this%rk_kT1 = 0.0_wp
        this%rk_kW1 = 0.0_wp
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = i_lo, nx - 1
                if (this%solve_T) then
                    this%rk_kT1(i, j) = this%kappa * this%lapT(i, j) - this%v_dot_dT(i, j)
                end if
                this%rk_kW1(i, j) = this%nu * this%lapW(i, j) - this%v_dot_dW(i, j) - this%rhs(i, j)
            end do
        end do
        !$omp end parallel do
        if (is_per) then
            if (this%solve_T) this%rk_kT1(nx, 2:ny-1) = this%rk_kT1(1, 2:ny-1)
            this%rk_kW1(nx, 2:ny-1) = this%rk_kW1(1, 2:ny-1)
        end if

        ! Predictor state
        if (this%solve_T) then
            this%rk_T_stage = this%Told + this%dt * this%rk_kT1
            call enforce_thermal_bc(this%rk_T_stage, nx, ny, this%thermal_bc, periodic_x=is_per)
        end if
        this%rk_W_stage = this%Wold + this%dt * this%rk_kW1
        if (is_per) this%rk_W_stage(nx, :) = this%rk_W_stage(1, :)
        ! warm-start stage Poisson solve from t_n
        this%rk_S_stage = this%S

        ! Stage 2 (Heun's method)
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT2, this%rk_kW2)

        if (this%solve_T) then
            this%Tnew = this%Told + half_dt * (this%rk_kT1 + this%rk_kT2)
            call enforce_thermal_bc(this%Tnew, nx, ny, this%thermal_bc, periodic_x=is_per)
            this%Told = this%Tnew
        end if
        this%Wnew = this%Wold + half_dt * (this%rk_kW1 + this%rk_kW2)
        if (is_per) this%Wnew(nx, :) = this%Wnew(1, :)
        this%Wold = this%Wnew

    end subroutine execute_timestep_rk2

    subroutine execute_timestep_rk4(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny, i_lo
        real(wp) :: half_dt, sixth_dt
        logical :: is_per

        nx = this%nx
        ny = this%ny
        is_per = (trim(this%bc_type) == 'periodic_x')
        i_lo = merge(1, 2, is_per)
        half_dt = 0.5_wp * this%dt
        sixth_dt = this%dt / 6.0_wp

        ! Stage 1 reuses laplacians, rhs, and advection already evaluated at t_n
        this%rk_kT1 = 0.0_wp
        this%rk_kW1 = 0.0_wp
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = i_lo, nx - 1
                if (this%solve_T) then
                    this%rk_kT1(i, j) = this%kappa * this%lapT(i, j) - this%v_dot_dT(i, j)
                end if
                this%rk_kW1(i, j) = this%nu * this%lapW(i, j) - this%v_dot_dW(i, j) - this%rhs(i, j)
            end do
        end do
        !$omp end parallel do
        if (is_per) then
            if (this%solve_T) this%rk_kT1(nx, 2:ny-1) = this%rk_kT1(1, 2:ny-1)
            this%rk_kW1(nx, 2:ny-1) = this%rk_kW1(1, 2:ny-1)
        end if

        ! Stage 2
        if (this%solve_T) then
            this%rk_T_stage = this%Told + half_dt * this%rk_kT1
            call enforce_thermal_bc(this%rk_T_stage, nx, ny, this%thermal_bc, periodic_x=is_per)
        end if
        this%rk_W_stage = this%Wold + half_dt * this%rk_kW1
        if (is_per) this%rk_W_stage(nx, :) = this%rk_W_stage(1, :)
        ! warm-start stage Poisson solve from t_n
        this%rk_S_stage = this%S
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT2, this%rk_kW2)

        ! Stage 3
        if (this%solve_T) then
            this%rk_T_stage = this%Told + half_dt * this%rk_kT2
            call enforce_thermal_bc(this%rk_T_stage, nx, ny, this%thermal_bc, periodic_x=is_per)
        end if
        this%rk_W_stage = this%Wold + half_dt * this%rk_kW2
        if (is_per) this%rk_W_stage(nx, :) = this%rk_W_stage(1, :)
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT3, this%rk_kW3)

        ! Stage 4
        if (this%solve_T) then
            this%rk_T_stage = this%Told + this%dt * this%rk_kT3
            call enforce_thermal_bc(this%rk_T_stage, nx, ny, this%thermal_bc, periodic_x=is_per)
        end if
        this%rk_W_stage = this%Wold + this%dt * this%rk_kW3
        if (is_per) this%rk_W_stage(nx, :) = this%rk_W_stage(1, :)
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT4, this%rk_kW4)

        if (this%solve_T) then
            this%Tnew = this%Told + sixth_dt * ( &
                this%rk_kT1 + 2.0_wp * this%rk_kT2 + 2.0_wp * this%rk_kT3 + this%rk_kT4)
            call enforce_thermal_bc(this%Tnew, nx, ny, this%thermal_bc, periodic_x=is_per)
            this%Told = this%Tnew
        end if
        this%Wnew = this%Wold + sixth_dt * ( &
            this%rk_kW1 + 2.0_wp * this%rk_kW2 + 2.0_wp * this%rk_kW3 + this%rk_kW4)
        if (is_per) this%Wnew(nx, :) = this%Wnew(1, :)
        this%Wold = this%Wnew

    end subroutine execute_timestep_rk4

    ! -----------------------------------------------------------------------
    ! Output and cleanup routines
    ! -----------------------------------------------------------------------

    subroutine write_vmax(this, time)
        class(ConvectionSolver2D), intent(in) :: this
        real(wp), intent(in) :: time
        integer :: nx, ny
        real(wp) :: vmax

        nx = this%nx
        ny = this%ny
        vmax = maxval(sqrt(this%vx(2:nx-1, 2:ny-1)**2 + this%vy(2:nx-1, 2:ny-1)**2))
        write(this%vmax_unit, '(es15.7,1x,es15.7)') time, vmax

    end subroutine write_vmax

    subroutine write_snapshot(this, step)
        class(ConvectionSolver2D), intent(in) :: this
        integer, intent(in) :: step
        integer :: j, u
        character(len=320) :: fname

        write(fname, '(a, "/T_", i6.6, ".dat")') trim(this%snapshot_dir), step
        open(newunit=u, file=trim(fname), status='replace', action='write')
        do j = 1, this%ny
            write(u, '(*(1x,es15.7))') this%Tnew(:, j)
        end do
        close(u)

    end subroutine write_snapshot

    subroutine write_outputs(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: j, u

        if (this%vmax_unit >= 0) then
            close(this%vmax_unit)
            this%vmax_unit = -1
        end if

        ! write final streamfunction S to file
        open(newunit=u, file='S.dat', status='replace', action='write')
        do j = 1, this%ny
            write(u, '(*(1x,es15.7))') this%S(:, j)
        end do
        close(u)

        ! write final T array to file
        open(newunit=u, file='Tfinal.dat', status='replace', action='write')
        do j = 1, this%ny
            write(u, '(*(1x,es15.7))') this%Tnew(:, j)
        end do
        close(u)

        ! write final W array to file
        open(newunit=u, file='Wfinal.dat', status='replace', action='write')
        do j = 1, this%ny
            write(u, '(*(1x,es15.7))') this%Wnew(:, j)
        end do
        close(u)

    end subroutine write_outputs

    subroutine cleanup(this)
        class(ConvectionSolver2D), intent(inout) :: this

        if (this%vmax_unit >= 0) then
            close(this%vmax_unit)
            this%vmax_unit = -1
        end if
        call free_mg_workspace(this%mg_ws)

    end subroutine cleanup

    ! -----------------------------------------------------------------------
    ! Boundary conditions
    ! -----------------------------------------------------------------------

    subroutine enforce_bd(T, nx, ny)
        implicit none
        integer, intent(in) :: nx, ny
        real(wp), intent(inout) :: T(:,:)

        T(1, :) = T(2, :)
        T(nx, :) = T(nx - 1, :)
        T(:, 1) = 1.0_wp
        T(:, ny) = 0.0_wp

    end subroutine enforce_bd

    subroutine enforce_thermal_bc(T, nx, ny, thermal_bc, periodic_x)
        ! Extended thermal boundary conditions keeping original enforce_bd intact.
        !   thermal_bc = 'rayleigh_benard': T=1 bottom, T=0 top, adiabatic sidewalls (or periodic in x)
        !   thermal_bc = 'side_heated'    : T=1 left, T=0 right, adiabatic top/bottom
        implicit none
        integer, intent(in) :: nx, ny
        real(wp), intent(inout) :: T(:,:)
        character(len=*), intent(in) :: thermal_bc
        logical, intent(in), optional :: periodic_x
        logical :: is_per

        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x

        if (is_per) then
            T(:, 1)  = 1.0_wp
            T(:, ny) = 0.0_wp
            T(nx, :) = T(1, :)
            return
        end if

        select case (trim(thermal_bc))
        case ('rayleigh_benard')
            call enforce_bd(T, nx, ny)
        case ('side_heated')
            T(1, :)  = 1.0_wp
            T(nx, :) = 0.0_wp
            T(:, 1)  = T(:, 2)
            T(:, ny) = T(:, ny - 1)
        case default
            stop "ERROR: thermal_bc must be 'rayleigh_benard' or 'side_heated'"
        end select

    end subroutine enforce_thermal_bc

    subroutine enforce_vorticity_bc(W, S, nx, ny, h, u_lid)
        ! Thom's first-order wall vorticity for W = +laplacian(S),
        ! vx = +dS/dy, vy = -dS/dx, with S = 0 on all four walls.
        implicit none
        integer, intent(in) :: nx, ny
        real(wp), intent(in) :: S(:,:), h, u_lid
        real(wp), intent(inout) :: W(:,:)
        integer :: i, j
        real(wp) :: inv_h2

        inv_h2 = 1.0_wp / (h * h)

        ! Left and right stationary no-slip walls (v_y = 0)
        do j = 2, ny - 1
            W(1, j) = 2.0_wp * S(2, j) * inv_h2
            W(nx, j) = 2.0_wp * S(nx - 1, j) * inv_h2
        end do

        ! Bottom stationary wall (v_x = 0) and top wall (v_x = u_lid)
        do i = 2, nx - 1
            W(i, 1) = 2.0_wp * S(i, 2) * inv_h2
            W(i, ny) = 2.0_wp * (S(i, ny - 1) + h * u_lid) * inv_h2
        end do

        ! Corner values do not enter interior 5-point stencils; zero for clean plots
        W(1, 1) = 0.0_wp
        W(nx, 1) = 0.0_wp
        W(1, ny) = 0.0_wp
        W(nx, ny) = 0.0_wp

    end subroutine enforce_vorticity_bc

    ! -----------------------------------------------------------------------
    ! Original stencil & multigrid routines (preserved algorithmically)
    ! -----------------------------------------------------------------------

    subroutine calc_2dlaplacian(T, nx, ny, dx, dy, lap)
        implicit none
        integer, intent(in) :: nx, ny
        real(wp), intent(in) :: T(:,:), dx, dy
        real(wp), intent(out) :: lap(:,:)
        integer :: i, j

        lap = 0.0_wp

        do j = 2, ny - 1
            do i = 2, nx - 1
                lap(i, j) = (T(i-1, j) + T(i+1, j) - 2.0_wp * T(i, j)) / dx**2 &
                          + (T(i, j-1) + T(i, j+1) - 2.0_wp * T(i, j)) / dy**2
            end do
        end do

    end subroutine calc_2dlaplacian

    subroutine vel_from_psi(S, nx, ny, vx, vy, dx, dy)
        implicit none
        real(wp), intent(in) :: S(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: vx(:,:), vy(:,:)
        integer :: i, j

        ! velocity zero at boundary
        vx = 0.0_wp
        vy = 0.0_wp
        do j = 2, ny - 1
            do i = 2, nx - 1
                vx(i, j) = (S(i, j + 1) - S(i, j - 1)) / (2.0_wp * dy)
                vy(i, j) = -(S(i + 1, j) - S(i - 1, j)) / (2.0_wp * dx)
            end do
        end do

    end subroutine vel_from_psi

    subroutine dir_deriv(vx, vy, T, nx, ny, dx, dy, v_dot_dT)
        implicit none
        real(wp), intent(in) :: vx(:,:), vy(:,:), T(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: v_dot_dT(:,:)
        integer :: i, j

        v_dot_dT = 0.0_wp

        do j = 2, ny - 1
            do i = 2, nx - 1

                ! use upwind derivative
                if (vx(i, j) > 0.0_wp) then
                    v_dot_dT(i, j) = v_dot_dT(i, j) + vx(i, j) * (T(i, j) - T(i - 1, j)) / dx
                else if (vx(i, j) < 0.0_wp) then
                    v_dot_dT(i, j) = v_dot_dT(i, j) + vx(i, j) * (T(i + 1, j) - T(i, j)) / dx
                end if

                if (vy(i, j) > 0.0_wp) then
                    v_dot_dT(i, j) = v_dot_dT(i, j) + vy(i, j) * (T(i, j) - T(i, j - 1)) / dy
                else if (vy(i, j) < 0.0_wp) then
                    v_dot_dT(i, j) = v_dot_dT(i, j) + vy(i, j) * (T(i, j + 1) - T(i, j)) / dy
                end if
                ! for v = 0 there is no contribution to v_dot_dT

            end do
        end do

    end subroutine dir_deriv

    recursive function Vcycle_2DPoisson(u_f, rhs, h) result(resV)
        implicit none
        real(wp) :: resV
        real(wp), intent(inout) :: u_f(:,:)
        real(wp), intent(in) :: rhs(:,:), h
        integer :: nx, ny, nxc, nyc, i
        real(wp), allocatable :: res_c(:,:), corr_c(:,:), res_f(:,:), corr_f(:,:)
        real(wp) :: alpha, res_rms

        alpha = 0.7_wp
        nx = size(u_f, 1)
        ny = size(u_f, 2)
        if (nx - 1 /= 2 * ((nx - 1) / 2) .or. ny - 1 /= 2 * ((ny - 1) / 2)) then
            stop 'ERROR:not a power of 2'
        end if
        nxc = 1 + (nx - 1) / 2
        nyc = 1 + (ny - 1) / 2

        if (min(nx, ny) > 5) then

            allocate(res_f(nx, ny), corr_f(nx, ny), corr_c(nxc, nyc), res_c(nxc, nyc))

            !---------- take 2 iterations on the fine grid--------------
            res_rms = iteration_2DPoisson(u_f, rhs, h, alpha)
            res_rms = iteration_2DPoisson(u_f, rhs, h, alpha)

            !---------- restrict the residue to the coarse grid --------
            call residue_2DPoisson(u_f, rhs, h, res_f)
            call restrict(res_f, res_c)

            !---------- solve for the coarse grid correction -----------
            corr_c = 0.0_wp
            res_rms = Vcycle_2DPoisson(corr_c, res_c, h * 2.0_wp)

            !---- prolongate (interpolate) the correction to the fine grid
            call prolongate(corr_c, corr_f)

            !---------- correct the fine-grid solution -----------------
            u_f = u_f - corr_f

            !---------- two more smoothing iterations on the fine grid---
            res_rms = iteration_2DPoisson(u_f, rhs, h, alpha)
            res_rms = iteration_2DPoisson(u_f, rhs, h, alpha)

            deallocate(res_f, corr_f, res_c, corr_c)

        else

            !----- coarsest level (min(nx,ny) <= 5): iterate to get 'exact' solution
            do i = 1, 100
                res_rms = iteration_2DPoisson(u_f, rhs, h, alpha)
            end do

        end if

        resV = res_rms

    end function Vcycle_2DPoisson

    function iteration_2DPoisson(u, f, h, alpha) result(res_rms)
        implicit none
        real(wp), intent(inout) :: u(:,:)
        real(wp), intent(in) :: f(:,:), h, alpha
        real(wp) :: res_rms, Rij
        integer :: nx, ny, i, j
        real(wp), allocatable :: res(:,:)

        nx = size(u, 1)
        ny = size(u, 2)
        allocate(res(nx, ny))

        ! set zero BC
        u(1, :)  = 0.0_wp
        u(nx, :) = 0.0_wp
        u(:, 1)  = 0.0_wp
        u(:, ny) = 0.0_wp

        ! use Gauss-Seidel for update
        do j = 2, ny - 1
            do i = 2, nx - 1
                Rij = u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j) - h**2 * f(i, j)
                u(i, j) = u(i, j) + alpha * Rij / 4.0_wp
            end do
        end do

        call residue_2DPoisson(u, f, h, res)
        res_rms = sqrt(sum(res(2:nx-1, 2:ny-1)**2) / real((nx - 2) * (ny - 2), wp))

        deallocate(res)

    end function iteration_2DPoisson

    subroutine residue_2DPoisson(u, f, h, res)
        implicit none
        real(wp), intent(in) :: u(:,:), f(:,:), h
        real(wp), intent(out) :: res(:,:)
        integer :: nx, ny, i, j

        nx = size(u, 1)
        ny = size(u, 2)

        res = 0.0_wp

        do j = 2, ny - 1
            do i = 2, nx - 1
                res(i, j) = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j)) / h**2 - f(i, j)
            end do
        end do

    end subroutine residue_2DPoisson

    subroutine restrict(fine, coarse)
        implicit none
        real(wp), intent(in) :: fine(:,:)
        real(wp), intent(out) :: coarse(:,:)
        integer :: i, j

        ! copy only every other point from fine into coarse
        do j = 1, size(coarse, 2)
            do i = 1, size(coarse, 1)
                coarse(i, j) = fine(2*i-1, 2*j-1)
            end do
        end do

    end subroutine restrict

    subroutine prolongate(coarse, fine)
        implicit none
        real(wp), intent(in) :: coarse(:,:)
        real(wp), intent(out) :: fine(:,:)
        integer :: ncx, ncy, i, j

        ncx = size(coarse, 1)
        ncy = size(coarse, 2)
        fine = 0.0_wp

        ! copy matching coarse to fine
        do j = 1, ncy
            do i = 1, ncx
                fine(2*i-1, 2*j-1) = coarse(i, j)
            end do
        end do

        ! linear interpolation for rest (ignore boundary)
        do j = 1, ncy - 1
            do i = 1, ncx - 1
                fine(2*i, 2*j-1) = (coarse(i, j) + coarse(i+1, j)) / 2.0_wp
                fine(2*i-1, 2*j) = (coarse(i, j) + coarse(i, j+1)) / 2.0_wp
                fine(2*i, 2*j) = (coarse(i, j) + coarse(i+1, j) + coarse(i, j+1) + coarse(i+1, j+1)) / 4.0_wp
            end do
        end do

        ! remaining points on boundary (not relevant for zero BC, but for tests)
        i = ncx
        do j = 1, ncy - 1
            fine(2*i-1, 2*j) = (coarse(i, j) + coarse(i, j+1)) / 2.0_wp
        end do
        j = ncy
        do i = 1, ncx - 1
            fine(2*i, 2*j-1) = (coarse(i, j) + coarse(i+1, j)) / 2.0_wp
        end do

    end subroutine prolongate

    ! -----------------------------------------------------------------------
    ! Enhanced / OpenMP-parallel stencil & multigrid routines
    ! -----------------------------------------------------------------------

    subroutine init_mg_workspace(ws, nx, ny)
        implicit none
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: nx, ny
        integer :: cx, cy, nxc, nyc, nlev, lev

        call free_mg_workspace(ws)

        ! Count required levels down to min(cx, cy) <= 5
        cx = nx
        cy = ny
        nlev = 0
        do while (min(cx, cy) > 5)
            if (mod(cx - 1, 2) /= 0 .or. mod(cy - 1, 2) /= 0) then
                stop 'ERROR: grid size - 1 must be divisible by 2 at every multigrid level'
            end if
            nlev = nlev + 1
            cx = 1 + (cx - 1) / 2
            cy = 1 + (cy - 1) / 2
        end do

        ws%num_levels = nlev
        ws%nx_root = nx
        ws%ny_root = ny
        if (nlev == 0) return

        allocate(ws%levels(nlev))
        cx = nx
        cy = ny
        do lev = 1, nlev
            nxc = 1 + (cx - 1) / 2
            nyc = 1 + (cy - 1) / 2
            ws%levels(lev)%nx = cx
            ws%levels(lev)%ny = cy
            allocate(ws%levels(lev)%res_f(cx, cy))
            allocate(ws%levels(lev)%corr_f(cx, cy))
            allocate(ws%levels(lev)%res_c(nxc, nyc))
            allocate(ws%levels(lev)%corr_c(nxc, nyc))
            cx = nxc
            cy = nyc
        end do

    end subroutine init_mg_workspace

    subroutine free_mg_workspace(ws)
        implicit none
        type(mg_workspace), intent(inout) :: ws

        if (allocated(ws%levels)) deallocate(ws%levels)
        ws%num_levels = 0
        ws%nx_root = 0
        ws%ny_root = 0

    end subroutine free_mg_workspace

    subroutine calc_2dlaplacian_parallel(T, nx, ny, dx, dy, lap, periodic_x)
        implicit none
        integer, intent(in) :: nx, ny
        real(wp), intent(in) :: T(:,:), dx, dy
        real(wp), intent(out) :: lap(:,:)
        logical, intent(in), optional :: periodic_x
        integer :: i, j
        real(wp) :: inv_dx2, inv_dy2
        logical :: is_per

        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x

        inv_dx2 = 1.0_wp / (dx * dx)
        inv_dy2 = 1.0_wp / (dy * dy)

        lap(:, 1)  = 0.0_wp
        lap(:, ny) = 0.0_wp
        if (.not. is_per) then
            lap(1, :)  = 0.0_wp
            lap(nx, :) = 0.0_wp
        end if

        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                lap(i, j) = (T(i-1, j) + T(i+1, j) - 2.0_wp * T(i, j)) * inv_dx2 &
                          + (T(i, j-1) + T(i, j+1) - 2.0_wp * T(i, j)) * inv_dy2
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            ! wrap-around column i=1, mirrored to i=nx
            do j = 2, ny - 1
                lap(1, j) = (T(nx-1, j) + T(2, j) - 2.0_wp * T(1, j)) * inv_dx2 &
                          + (T(1, j-1) + T(1, j+1) - 2.0_wp * T(1, j)) * inv_dy2
                lap(nx, j) = lap(1, j)
            end do
        end if

    end subroutine calc_2dlaplacian_parallel

    subroutine vel_from_psi_parallel(S, nx, ny, vx, vy, dx, dy, periodic_x)
        implicit none
        real(wp), intent(in) :: S(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: vx(:,:), vy(:,:)
        logical, intent(in), optional :: periodic_x
        integer :: i, j
        real(wp) :: inv_2dx, inv_2dy
        logical :: is_per

        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x

        inv_2dx = 1.0_wp / (2.0_wp * dx)
        inv_2dy = 1.0_wp / (2.0_wp * dy)

        vx(:, 1)  = 0.0_wp
        vx(:, ny) = 0.0_wp
        vy(:, 1)  = 0.0_wp
        vy(:, ny) = 0.0_wp
        if (.not. is_per) then
            vx(1, :)  = 0.0_wp
            vx(nx, :) = 0.0_wp
            vy(1, :)  = 0.0_wp
            vy(nx, :) = 0.0_wp
        end if

        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                vx(i, j) = (S(i, j + 1) - S(i, j - 1)) * inv_2dy
                vy(i, j) = -(S(i + 1, j) - S(i - 1, j)) * inv_2dx
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            do j = 2, ny - 1
                vx(1, j)  = (S(1, j + 1) - S(1, j - 1)) * inv_2dy
                vy(1, j)  = -(S(2, j) - S(nx - 1, j)) * inv_2dx
                vx(nx, j) = vx(1, j)
                vy(nx, j) = vy(1, j)
            end do
        end if

    end subroutine vel_from_psi_parallel

    subroutine dir_deriv_parallel(vx, vy, T, nx, ny, dx, dy, v_dot_dT, periodic_x)
        implicit none
        real(wp), intent(in) :: vx(:,:), vy(:,:), T(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: v_dot_dT(:,:)
        logical, intent(in), optional :: periodic_x
        integer :: i, j
        real(wp) :: inv_dx, inv_dy, val
        logical :: is_per

        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x

        inv_dx = 1.0_wp / dx
        inv_dy = 1.0_wp / dy

        v_dot_dT(:, 1)  = 0.0_wp
        v_dot_dT(:, ny) = 0.0_wp
        if (.not. is_per) then
            v_dot_dT(1, :)  = 0.0_wp
            v_dot_dT(nx, :) = 0.0_wp
        end if

        !$omp parallel do default(shared) private(i, j, val) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                val = 0.0_wp
                if (vx(i, j) > 0.0_wp) then
                    val = val + vx(i, j) * (T(i, j) - T(i - 1, j)) * inv_dx
                else if (vx(i, j) < 0.0_wp) then
                    val = val + vx(i, j) * (T(i + 1, j) - T(i, j)) * inv_dx
                end if

                if (vy(i, j) > 0.0_wp) then
                    val = val + vy(i, j) * (T(i, j) - T(i, j - 1)) * inv_dy
                else if (vy(i, j) < 0.0_wp) then
                    val = val + vy(i, j) * (T(i, j + 1) - T(i, j)) * inv_dy
                end if
                v_dot_dT(i, j) = val
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            do j = 2, ny - 1
                val = 0.0_wp
                if (vx(1, j) > 0.0_wp) then
                    val = val + vx(1, j) * (T(1, j) - T(nx - 1, j)) * inv_dx
                else if (vx(1, j) < 0.0_wp) then
                    val = val + vx(1, j) * (T(2, j) - T(1, j)) * inv_dx
                end if

                if (vy(1, j) > 0.0_wp) then
                    val = val + vy(1, j) * (T(1, j) - T(1, j - 1)) * inv_dy
                else if (vy(1, j) < 0.0_wp) then
                    val = val + vy(1, j) * (T(1, j + 1) - T(1, j)) * inv_dy
                end if
                v_dot_dT(1, j)  = val
                v_dot_dT(nx, j) = val
            end do
        end if

    end subroutine dir_deriv_parallel

    subroutine dir_deriv_upwind2_parallel(vx, vy, T, nx, ny, dx, dy, v_dot_dT, periodic_x)
        ! Second-order linear upwind with automatic 1st-order fallback
        ! on the ring of nodes immediately adjacent to non-periodic boundaries.
        implicit none
        real(wp), intent(in) :: vx(:,:), vy(:,:), T(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: v_dot_dT(:,:)
        logical, intent(in), optional :: periodic_x
        integer :: i, j, im1, im2, ip1, ip2
        real(wp) :: inv_dx, inv_2dx, inv_dy, inv_2dy, val
        logical :: is_per

        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x

        inv_dx  = 1.0_wp / dx
        inv_2dx = 0.5_wp * inv_dx
        inv_dy  = 1.0_wp / dy
        inv_2dy = 0.5_wp * inv_dy

        v_dot_dT(:, 1)  = 0.0_wp
        v_dot_dT(:, ny) = 0.0_wp
        if (.not. is_per) then
            v_dot_dT(1, :)  = 0.0_wp
            v_dot_dT(nx, :) = 0.0_wp
        end if

        !$omp parallel do default(shared) private(i, j, val) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                val = 0.0_wp
                if (vx(i, j) > 0.0_wp) then
                    if (i >= 3) then
                        val = val + vx(i, j) * (3.0_wp * T(i, j) - 4.0_wp * T(i - 1, j) + T(max(1, i - 2), j)) * inv_2dx
                    else
                        val = val + vx(i, j) * (T(i, j) - T(i - 1, j)) * inv_dx
                    end if
                else if (vx(i, j) < 0.0_wp) then
                    if (i <= nx - 2) then
                        val = val + vx(i, j) * (-3.0_wp * T(i, j) + 4.0_wp * T(i + 1, j) - T(min(nx, i + 2), j)) * inv_2dx
                    else
                        val = val + vx(i, j) * (T(i + 1, j) - T(i, j)) * inv_dx
                    end if
                end if

                if (vy(i, j) > 0.0_wp) then
                    if (j >= 3) then
                        val = val + vy(i, j) * (3.0_wp * T(i, j) - 4.0_wp * T(i, j - 1) + T(i, max(1, j - 2))) * inv_2dy
                    else
                        val = val + vy(i, j) * (T(i, j) - T(i, j - 1)) * inv_dy
                    end if
                else if (vy(i, j) < 0.0_wp) then
                    if (j <= ny - 2) then
                        val = val + vy(i, j) * (-3.0_wp * T(i, j) + 4.0_wp * T(i, j + 1) - T(i, min(ny, j + 2))) * inv_2dy
                    else
                        val = val + vy(i, j) * (T(i, j + 1) - T(i, j)) * inv_dy
                    end if
                end if
                v_dot_dT(i, j) = val
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            ! Recompute the three wrap-around columns (i=1, 2, nx-1) with periodic 2nd-order stencils
            do j = 2, ny - 1
                do i = 1, nx - 1
                    if (i > 2 .and. i < nx - 1) cycle
                    im1 = merge(nx - 1, i - 1, i == 1)
                    im2 = mod(i - 3 + (nx - 1), nx - 1) + 1
                    ip1 = merge(1, i + 1, i == nx - 1)
                    ip2 = mod(i + 1, nx - 1) + 1

                    val = 0.0_wp
                    if (vx(i, j) > 0.0_wp) then
                        val = val + vx(i, j) * (3.0_wp * T(i, j) - 4.0_wp * T(im1, j) + T(im2, j)) * inv_2dx
                    else if (vx(i, j) < 0.0_wp) then
                        val = val + vx(i, j) * (-3.0_wp * T(i, j) + 4.0_wp * T(ip1, j) - T(ip2, j)) * inv_2dx
                    end if

                    if (vy(i, j) > 0.0_wp) then
                        if (j >= 3) then
                            val = val + vy(i, j) * (3.0_wp * T(i, j) - 4.0_wp * T(i, j - 1) + T(i, max(1, j - 2))) * inv_2dy
                        else
                            val = val + vy(i, j) * (T(i, j) - T(i, j - 1)) * inv_dy
                        end if
                    else if (vy(i, j) < 0.0_wp) then
                        if (j <= ny - 2) then
                            val = val + vy(i, j) * (-3.0_wp * T(i, j) + 4.0_wp * T(i, j + 1) - T(i, min(ny, j + 2))) * inv_2dy
                        else
                            val = val + vy(i, j) * (T(i, j + 1) - T(i, j)) * inv_dy
                        end if
                    end if
                    v_dot_dT(i, j) = val
                end do
                v_dot_dT(nx, j) = v_dot_dT(1, j)
            end do
        end if

    end subroutine dir_deriv_upwind2_parallel

    subroutine residue_2DPoisson_parallel(u, f, h, res, res_rms, helmholtz_c, periodic_x)
        implicit none
        real(wp), intent(in) :: u(:,:), f(:,:), h
        real(wp), intent(out) :: res(:,:)
        real(wp), intent(out), optional :: res_rms
        real(wp), intent(in), optional :: helmholtz_c
        logical, intent(in), optional :: periodic_x
        integer :: nx, ny, i, j, i_lo, n_pts
        real(wp) :: inv_h2, c_diag, diag_inv_h2, r, sum_sq
        logical :: is_per

        nx = size(u, 1)
        ny = size(u, 2)
        inv_h2 = 1.0_wp / (h * h)
        c_diag = 0.0_wp
        if (present(helmholtz_c)) c_diag = helmholtz_c
        diag_inv_h2 = 4.0_wp * inv_h2 + c_diag
        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x
        i_lo = merge(1, 2, is_per)
        n_pts = (nx - i_lo) * (ny - 2)

        res(:, 1)  = 0.0_wp
        res(:, ny) = 0.0_wp
        if (.not. is_per) then
            res(1, :)  = 0.0_wp
            res(nx, :) = 0.0_wp
        end if

        if (present(res_rms)) then
            sum_sq = 0.0_wp
            !$omp parallel do default(shared) private(i, j, r) reduction(+:sum_sq) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                if (is_per) then
                    r = (u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1)) * inv_h2 &
                        - diag_inv_h2 * u(1, j) - f(1, j)
                    res(1, j)  = r
                    res(nx, j) = r
                    sum_sq = sum_sq + r * r
                end if
                do i = 2, nx - 1
                    r = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1)) * inv_h2 &
                        - diag_inv_h2 * u(i, j) - f(i, j)
                    res(i, j) = r
                    sum_sq = sum_sq + r * r
                end do
            end do
            !$omp end parallel do
            res_rms = sqrt(sum_sq / real(n_pts, wp))
        else
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                if (is_per) then
                    res(1, j) = (u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1)) * inv_h2 &
                                - diag_inv_h2 * u(1, j) - f(1, j)
                    res(nx, j) = res(1, j)
                end if
                do i = 2, nx - 1
                    res(i, j) = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1)) * inv_h2 &
                                - diag_inv_h2 * u(i, j) - f(i, j)
                end do
            end do
            !$omp end parallel do
        end if

    end subroutine residue_2DPoisson_parallel

    function iteration_2DPoisson_parallel( &
            u, f, h, alpha, res_out, compute_res, preserve_bc, helmholtz_c, periodic_x) result(res_rms)
        ! Red-Black Gauss-Seidel smoother parallelized with a single fused OpenMP region.
        ! Supports optional:
        !   res_out     : fills residual array in the same pass
        !   compute_res : skip residual pass when .false. and res_out is absent (default .true.)
        !   preserve_bc : keep Dirichlet values on u's boundary intact (default .false.)
        !   helmholtz_c : solves (laplacian - c*I) u = f when c > 0 (default 0.0)
        !   periodic_x  : periodic boundary in x over unique nodes i=1..nx-1 (default .false.)
        implicit none
        real(wp), intent(inout) :: u(:,:)
        real(wp), intent(in) :: f(:,:), h, alpha
        real(wp), intent(out), optional :: res_out(:,:)
        logical, intent(in), optional :: compute_res, preserve_bc, periodic_x
        real(wp), intent(in), optional :: helmholtz_c
        real(wp) :: res_rms
        real(wp) :: h2, inv_h2, c_diag, diag, diag_inv_h2, fac, rij, r, sum_sq
        integer :: nx, ny, i, j, color, i_start, i_lo, n_pts
        logical :: do_res, keep_bc, is_per

        nx = size(u, 1)
        ny = size(u, 2)
        h2 = h * h
        inv_h2 = 1.0_wp / h2

        c_diag = 0.0_wp
        if (present(helmholtz_c)) c_diag = helmholtz_c
        ! shifted diagonal for (laplacian - c*I) u = f (c = 0 is Poisson)
        diag = 4.0_wp + c_diag * h2
        diag_inv_h2 = 4.0_wp * inv_h2 + c_diag
        fac = alpha / diag

        keep_bc = .false.
        if (present(preserve_bc)) keep_bc = preserve_bc
        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x
        do_res = .true.
        if (present(compute_res)) do_res = compute_res .or. present(res_out)

        i_lo = merge(1, 2, is_per)
        n_pts = (nx - i_lo) * (ny - 2)

        ! Enforce homogeneous Dirichlet BCs unless caller preserves boundary values
        if (.not. keep_bc) then
            u(:, 1)  = 0.0_wp
            u(:, ny) = 0.0_wp
            if (.not. is_per) then
                u(1, :)  = 0.0_wp
                u(nx, :) = 0.0_wp
            end if
        end if
        if (is_per) u(nx, :) = u(1, :)

        if (do_res .and. present(res_out)) then
            res_out(:, 1)  = 0.0_wp
            res_out(:, ny) = 0.0_wp
            if (.not. is_per) then
                res_out(1, :)  = 0.0_wp
                res_out(nx, :) = 0.0_wp
            end if
        end if

        sum_sq = 0.0_wp

        ! Single parallel region avoids repeated fork/join overhead per sweep
        !$omp parallel default(shared) private(i, j, color, i_start, rij, r) &
        !$omp& if(nx * ny > omp_threshold)
        ! two-color RBGS: even (color=0) then odd (color=1) nodes
        do color = 0, 1
            if (.not. is_per) then
                !$omp do schedule(static)
                do j = 2, ny - 1
                    i_start = 2 + mod(j + color, 2)
                    do i = i_start, nx - 1, 2
                        rij = u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - diag * u(i, j) - h2 * f(i, j)
                        u(i, j) = u(i, j) + fac * rij
                    end do
                end do
                !$omp end do
            else
                ! nx - 1 is even on multigrid grids, so i=1 and i=nx-1 always have opposite colors
                !$omp do schedule(static)
                do j = 2, ny - 1
                    i_start = 1 + mod(1 + j + color, 2)
                    if (i_start == 1) then
                        rij = u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1) - diag * u(1, j) - h2 * f(1, j)
                        u(1, j) = u(1, j) + fac * rij
                        i_start = 3
                    end if
                    do i = i_start, nx - 2, 2
                        rij = u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - diag * u(i, j) - h2 * f(i, j)
                        u(i, j) = u(i, j) + fac * rij
                    end do
                    if (mod(nx - 1 + j, 2) == color) then
                        rij = u(nx-2, j) + u(1, j) + u(nx-1, j-1) + u(nx-1, j+1) - diag * u(nx-1, j) - h2 * f(nx-1, j)
                        u(nx-1, j) = u(nx-1, j) + fac * rij
                    end if
                end do
                !$omp end do
            end if
        end do

        ! skip residual pass when caller ignores res_rms
        if (do_res) then
            if (present(res_out)) then
                !$omp do schedule(static) reduction(+:sum_sq)
                do j = 2, ny - 1
                    if (is_per) then
                        r = (u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1)) * inv_h2 &
                            - diag_inv_h2 * u(1, j) - f(1, j)
                        res_out(1, j)  = r
                        res_out(nx, j) = r
                        sum_sq = sum_sq + r * r
                    end if
                    do i = 2, nx - 1
                        r = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1)) * inv_h2 &
                            - diag_inv_h2 * u(i, j) - f(i, j)
                        res_out(i, j) = r
                        sum_sq = sum_sq + r * r
                    end do
                end do
                !$omp end do
            else
                !$omp do schedule(static) reduction(+:sum_sq)
                do j = 2, ny - 1
                    if (is_per) then
                        r = (u(nx-1, j) + u(2, j) + u(1, j-1) + u(1, j+1)) * inv_h2 &
                            - diag_inv_h2 * u(1, j) - f(1, j)
                        sum_sq = sum_sq + r * r
                    end if
                    do i = 2, nx - 1
                        r = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1)) * inv_h2 &
                            - diag_inv_h2 * u(i, j) - f(i, j)
                        sum_sq = sum_sq + r * r
                    end do
                end do
                !$omp end do
            end if
        end if
        !$omp end parallel

        if (is_per) u(nx, :) = u(1, :)

        if (do_res) then
            res_rms = sqrt(sum_sq / real(n_pts, wp))
        else
            res_rms = 0.0_wp
        end if

    end function iteration_2DPoisson_parallel

    subroutine restrict_parallel(fine, coarse)
        implicit none
        real(wp), intent(in) :: fine(:,:)
        real(wp), intent(out) :: coarse(:,:)
        integer :: i, j, ncx, ncy

        ncx = size(coarse, 1)
        ncy = size(coarse, 2)

        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(ncx * ncy > omp_threshold) schedule(static)
        do j = 1, ncy
            do i = 1, ncx
                coarse(i, j) = fine(2*i-1, 2*j-1)
            end do
        end do
        !$omp end parallel do

    end subroutine restrict_parallel

    subroutine restrict_fullweight(fine, coarse)
        ! 9-point full-weighting restriction: 1/16 * [1 2 1; 2 4 2; 1 2 1].
        ! Boundary values are set to zero (matching homogeneous Dirichlet correction BCs).
        implicit none
        real(wp), intent(in) :: fine(:,:)
        real(wp), intent(out) :: coarse(:,:)
        integer :: i, j, ncx, ncy, fi, fj

        ncx = size(coarse, 1)
        ncy = size(coarse, 2)

        coarse(1, :)   = 0.0_wp
        coarse(ncx, :) = 0.0_wp
        coarse(:, 1)   = 0.0_wp
        coarse(:, ncy) = 0.0_wp

        do j = 2, ncy - 1
            fj = 2 * j - 1
            do i = 2, ncx - 1
                fi = 2 * i - 1
                coarse(i, j) = 0.25_wp * fine(fi, fj) &
                    + 0.125_wp * (fine(fi-1, fj) + fine(fi+1, fj) + fine(fi, fj-1) + fine(fi, fj+1)) &
                    + 0.0625_wp * (fine(fi-1, fj-1) + fine(fi+1, fj-1) + fine(fi-1, fj+1) + fine(fi+1, fj+1))
            end do
        end do

    end subroutine restrict_fullweight

    subroutine restrict_fullweight_parallel(fine, coarse, periodic_x)
        ! OpenMP-parallel 9-point full-weighting restriction.
        implicit none
        real(wp), intent(in) :: fine(:,:)
        real(wp), intent(out) :: coarse(:,:)
        logical, intent(in), optional :: periodic_x
        integer :: i, j, ncx, ncy, fi, fj, nfx
        logical :: is_per

        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x
        nfx = size(fine, 1)
        ncx = size(coarse, 1)
        ncy = size(coarse, 2)

        coarse(:, 1)   = 0.0_wp
        coarse(:, ncy) = 0.0_wp
        if (.not. is_per) then
            coarse(1, :)   = 0.0_wp
            coarse(ncx, :) = 0.0_wp
        end if

        !$omp parallel do default(shared) private(i, j, fi, fj) &
        !$omp& if(ncx * ncy > omp_threshold) schedule(static)
        do j = 2, ncy - 1
            fj = 2 * j - 1
            do i = 2, ncx - 1
                fi = 2 * i - 1
                coarse(i, j) = 0.25_wp * fine(fi, fj) &
                    + 0.125_wp * (fine(fi-1, fj) + fine(fi+1, fj) + fine(fi, fj-1) + fine(fi, fj+1)) &
                    + 0.0625_wp * (fine(fi-1, fj-1) + fine(fi+1, fj-1) + fine(fi-1, fj+1) + fine(fi+1, fj+1))
            end do
        end do
        !$omp end parallel do

        if (is_per) then
            ! wrap-around coarse column i=1, mirrored to i=ncx
            do j = 2, ncy - 1
                fj = 2 * j - 1
                coarse(1, j) = 0.25_wp * fine(1, fj) &
                    + 0.125_wp * (fine(nfx-1, fj) + fine(2, fj) + fine(1, fj-1) + fine(1, fj+1)) &
                    + 0.0625_wp * (fine(nfx-1, fj-1) + fine(2, fj-1) + fine(nfx-1, fj+1) + fine(2, fj+1))
                coarse(ncx, j) = coarse(1, j)
            end do
        end if

    end subroutine restrict_fullweight_parallel

    subroutine prolongate_parallel(coarse, fine)
        implicit none
        real(wp), intent(in) :: coarse(:,:)
        real(wp), intent(out) :: fine(:,:)
        integer :: ncx, ncy, i, j

        ncx = size(coarse, 1)
        ncy = size(coarse, 2)

        ! Single parallel region for disjoint coarse-copy and bilinear interpolation loops
        !$omp parallel default(shared) private(i, j) &
        !$omp& if(ncx * ncy > omp_threshold)
        !$omp do schedule(static)
        do j = 1, ncy
            do i = 1, ncx
                fine(2*i-1, 2*j-1) = coarse(i, j)
            end do
        end do
        !$omp end do nowait

        !$omp do schedule(static)
        do j = 1, ncy - 1
            do i = 1, ncx - 1
                fine(2*i, 2*j-1) = 0.5_wp * (coarse(i, j) + coarse(i+1, j))
                fine(2*i-1, 2*j) = 0.5_wp * (coarse(i, j) + coarse(i, j+1))
                fine(2*i, 2*j)   = 0.25_wp * (coarse(i, j) + coarse(i+1, j) + coarse(i, j+1) + coarse(i+1, j+1))
            end do
        end do
        !$omp end do
        !$omp end parallel

        ! Remaining boundary edge nodes
        i = ncx
        do j = 1, ncy - 1
            fine(2*i-1, 2*j) = 0.5_wp * (coarse(i, j) + coarse(i, j+1))
        end do
        j = ncy
        do i = 1, ncx - 1
            fine(2*i, 2*j-1) = 0.5_wp * (coarse(i, j) + coarse(i+1, j))
        end do

    end subroutine prolongate_parallel

    recursive function Vcycle_2DPoisson_parallel( &
            u_f, rhs, h, ws, level_idx, smoother, restriction, omega, &
            preserve_bc, helmholtz_c, periodic_x) result(resV)
        implicit none
        real(wp) :: resV
        real(wp), intent(inout) :: u_f(:,:)
        real(wp), intent(in) :: rhs(:,:), h, omega
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: level_idx
        character(len=*), intent(in) :: smoother, restriction
        logical, intent(in), optional :: preserve_bc, periodic_x
        real(wp), intent(in), optional :: helmholtz_c
        integer :: nx, ny, i, j, i_lo, n_pts
        real(wp) :: res_rms, coarse_rhs_rms, coarse_tol, c_diag
        logical :: keep_bc, is_per

        nx = size(u_f, 1)
        ny = size(u_f, 2)
        ! keep Dirichlet BCs on finest level only; coarse corrections stay zero on boundary
        keep_bc = .false.
        if (present(preserve_bc)) keep_bc = preserve_bc .and. (level_idx == 1)
        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x
        c_diag = 0.0_wp
        if (present(helmholtz_c)) c_diag = helmholtz_c
        i_lo = merge(1, 2, is_per)
        n_pts = (nx - i_lo) * (ny - 2)

        if (min(nx, ny) > 5) then

            !---------- 2 pre-smoothing sweeps (skip unused 1st residual) ------
            if (trim(smoother) == 'rbgs_omp') then
                res_rms = iteration_2DPoisson_parallel( &
                    u_f, rhs, h, omega, compute_res=.false., preserve_bc=keep_bc, &
                    helmholtz_c=c_diag, periodic_x=is_per)
                res_rms = iteration_2DPoisson_parallel( &
                    u_f, rhs, h, omega, ws%levels(level_idx)%res_f, &
                    preserve_bc=keep_bc, helmholtz_c=c_diag, periodic_x=is_per)
            else
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                call residue_2DPoisson_parallel( &
                    u_f, rhs, h, ws%levels(level_idx)%res_f, &
                    helmholtz_c=c_diag, periodic_x=is_per)
            end if

            !---------- restrict residual to coarse grid -------------------------
            if (trim(restriction) == 'fullweight') then
                call restrict_fullweight_parallel( &
                    ws%levels(level_idx)%res_f, ws%levels(level_idx)%res_c, periodic_x=is_per)
            else
                call restrict_parallel(ws%levels(level_idx)%res_f, ws%levels(level_idx)%res_c)
            end if

            !---------- solve coarse grid error equation (homogeneous BCs) -------
            ws%levels(level_idx)%corr_c = 0.0_wp
            res_rms = Vcycle_2DPoisson_parallel( &
                ws%levels(level_idx)%corr_c, ws%levels(level_idx)%res_c, &
                h * 2.0_wp, ws, level_idx + 1, smoother, restriction, omega, &
                preserve_bc=.false., helmholtz_c=c_diag, periodic_x=is_per)

            !---------- prolongate correction and update fine solution -----------
            call prolongate_parallel(ws%levels(level_idx)%corr_c, ws%levels(level_idx)%corr_f)

            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = i_lo, nx - 1
                    u_f(i, j) = u_f(i, j) - ws%levels(level_idx)%corr_f(i, j)
                end do
            end do
            !$omp end parallel do
            if (is_per) u_f(nx, 2:ny-1) = u_f(1, 2:ny-1)

            !---------- 2 post-smoothing sweeps (only root needs final residual) -
            if (trim(smoother) == 'rbgs_omp') then
                res_rms = iteration_2DPoisson_parallel( &
                    u_f, rhs, h, omega, compute_res=.false., preserve_bc=keep_bc, &
                    helmholtz_c=c_diag, periodic_x=is_per)
                res_rms = iteration_2DPoisson_parallel( &
                    u_f, rhs, h, omega, compute_res=(level_idx == 1), preserve_bc=keep_bc, &
                    helmholtz_c=c_diag, periodic_x=is_per)
            else
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
            end if

        else

            ! Coarsest level: solve accurately with early exit once converged
            coarse_rhs_rms = sqrt(sum(rhs(i_lo:nx-1, 2:ny-1)**2) / real(n_pts, wp))
            if (coarse_rhs_rms <= 1.0e-30_wp .and. .not. keep_bc) then
                u_f = 0.0_wp
                resV = 0.0_wp
                return
            end if
            coarse_tol = 1.0e-12_wp * max(coarse_rhs_rms, 1.0_wp)
            res_rms = max(coarse_rhs_rms, 1.0_wp)

            do i = 1, 100
                if (trim(smoother) == 'rbgs_omp') then
                    res_rms = iteration_2DPoisson_parallel( &
                        u_f, rhs, h, omega, preserve_bc=keep_bc, &
                        helmholtz_c=c_diag, periodic_x=is_per)
                else
                    res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                end if
                ! Laplace RHS can be 0, so rescale tolerance by initial residual
                if (i == 1 .and. keep_bc) coarse_tol = 1.0e-12_wp * max(coarse_rhs_rms, res_rms)
                if (res_rms <= coarse_tol) exit
            end do

        end if

        resV = res_rms

    end function Vcycle_2DPoisson_parallel

    subroutine solve_poisson_dirichlet( &
            u, rhs, h, ws, tol, max_cycles, n_cycles, smoother, restriction, omega, periodic_x)
        ! Solve laplacian(u) = rhs with inhomogeneous Dirichlet BCs supplied on u's boundary.
        ! Safe for pure Laplace problems (rhs = 0) because convergence scales by max(rhs_rms, res0_rms).
        implicit none
        real(wp), intent(inout) :: u(:,:)
        real(wp), intent(in) :: rhs(:,:), h, tol
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: max_cycles
        integer, intent(out) :: n_cycles
        character(len=*), intent(in), optional :: smoother, restriction
        real(wp), intent(in), optional :: omega
        logical, intent(in), optional :: periodic_x

        call solve_helmholtz_parallel( &
            u, rhs, h, 0.0_wp, ws, tol, max_cycles, n_cycles, &
            smoother, restriction, omega, preserve_bc=.true., periodic_x=periodic_x)

    end subroutine solve_poisson_dirichlet

    subroutine solve_helmholtz_parallel( &
            u, rhs, h, c_diag, ws, tol, max_cycles, n_cycles, &
            smoother, restriction, omega, preserve_bc, periodic_x)
        ! Solve (laplacian - c_diag * I) u = rhs via multigrid V-cycles.
        implicit none
        real(wp), intent(inout) :: u(:,:)
        real(wp), intent(in) :: rhs(:,:), h, c_diag, tol
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: max_cycles
        integer, intent(out) :: n_cycles
        character(len=*), intent(in), optional :: smoother, restriction
        real(wp), intent(in), optional :: omega
        logical, intent(in), optional :: preserve_bc, periodic_x

        integer :: nx, ny, i_lo, n_pts
        real(wp) :: rhs_rms, res_rms, scale_rms, om
        logical :: keep_bc, is_per
        character(len=20) :: sm, rst

        nx = size(u, 1)
        ny = size(u, 2)
        sm = 'rbgs_omp'
        if (present(smoother)) sm = smoother
        rst = 'fullweight'
        if (present(restriction)) rst = restriction
        om = 1.0_wp
        if (present(omega)) om = omega
        keep_bc = .false.
        if (present(preserve_bc)) keep_bc = preserve_bc
        is_per = .false.
        if (present(periodic_x)) is_per = periodic_x

        if (.not. allocated(ws%levels) .or. ws%nx_root /= nx .or. ws%ny_root /= ny) then
            call init_mg_workspace(ws, nx, ny)
        end if

        i_lo = merge(1, 2, is_per)
        n_pts = (nx - i_lo) * (ny - 2)
        rhs_rms = sqrt(sum(rhs(i_lo:nx-1, 2:ny-1)**2) / real(n_pts, wp))

        if (ws%num_levels > 0) then
            call residue_2DPoisson_parallel( &
                u, rhs, h, ws%levels(1)%res_f, res_rms, helmholtz_c=c_diag, periodic_x=is_per)
        else
            res_rms = rhs_rms
        end if

        ! scale by max with initial residual so pure Laplace (rhs = 0) works
        scale_rms = max(rhs_rms, res_rms)
        if (scale_rms <= 1.0e-30_wp) then
            n_cycles = 0
            return
        end if

        n_cycles = 0
        do while (res_rms / scale_rms > tol .and. n_cycles < max_cycles)
            res_rms = Vcycle_2DPoisson_parallel( &
                u, rhs, h, ws, 1, sm, rst, om, &
                preserve_bc=keep_bc, helmholtz_c=c_diag, periodic_x=is_per)
            n_cycles = n_cycles + 1
        end do

    end subroutine solve_helmholtz_parallel

end module convection_solver
