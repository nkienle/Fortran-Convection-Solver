module convection_solver

    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    private

    integer, parameter, public :: wp = real64
    integer, parameter :: omp_threshold = 1024
    real(wp), parameter :: pi_wp = 3.14159265358979323846_wp

    public :: ConvectionSolver2D
    public :: mg_level, mg_workspace
    public :: init_mg_workspace, free_mg_workspace
    
    public :: enforce_bd, calc_2dlaplacian, vel_from_psi, dir_deriv
    public :: Vcycle_2DPoisson, iteration_2DPoisson, residue_2DPoisson
    public :: restrict, prolongate
    public :: enforce_vorticity_bc
    public :: calc_2dlaplacian_parallel, vel_from_psi_parallel
    public :: dir_deriv_parallel, dir_deriv_upwind2_parallel
    public :: Vcycle_2DPoisson_parallel, iteration_2DPoisson_parallel
    public :: residue_2DPoisson_parallel
    public :: restrict_parallel, restrict_fullweight, restrict_fullweight_parallel
    public :: prolongate_parallel

    type :: mg_level
        integer :: nx = 0, ny = 0
        real(wp), allocatable :: res_f(:,:), corr_f(:,:)
        real(wp), allocatable :: res_c(:,:), corr_c(:,:)
    end type mg_level

    type :: mg_workspace
        integer :: num_levels = 0
        integer :: nx_root = 0, ny_root = 0
        type(mg_level), allocatable :: levels(:)
    end type mg_workspace

    type :: ConvectionSolver2D

        ! input parameter members with default values
        integer :: nx = 257, ny = 65
        real(wp) :: Ra = 1.0e6_wp, Pr = 1.0_wp
        real(wp) :: a_adv = 0.4_wp, a_dif = 0.2_wp
        real(wp) :: total_time = 0.1_wp, err = 1.0e-3_wp
        character(len=50) :: Tinit = 'cosine'

        ! optional extended parameters
        character(len=50) :: mode = 'rayleigh_benard'   ! which PDE system to solve
        character(len=50) :: bc_type = 'free_slip'
        real(wp) :: Re = 100.0_wp
        real(wp) :: u_lid = 1.0_wp
        logical :: use_enhanced = .true.    ! for using parallel implementations
        character(len=20) :: mg_smoother = 'rbgs_omp'
        character(len=20) :: mg_restriction = 'fullweight'
        character(len=20) :: advection_scheme = 'upwind1'
        character(len=20) :: time_scheme = 'euler'
        real(wp) :: mg_omega = 1.0_wp
        integer :: snapshot_every = 0
        character(len=256) :: snapshot_dir = 'dynamic_data'
        integer :: max_mg_cycles = 500
        integer :: log_every = 1

        ! grid and time variable members
        real(wp) :: h = 0.0_wp, dx = 0.0_wp, dy = 0.0_wp, width = 0.0_wp
        real(wp) :: dt = 0.0_wp
        integer :: vmax_unit = -1
        integer :: last_mg_cycles = 0

        ! arrays for T, W, S, V and updates
        real(wp), allocatable :: Told(:,:), Tnew(:,:), lapT(:,:), v_dot_dT(:,:)
        real(wp), allocatable :: S(:,:), vx(:,:), vy(:,:), rhs(:,:)
        real(wp), allocatable :: Wold(:,:), Wnew(:,:), lapW(:,:), v_dot_dW(:,:)

        ! pre-allocated multigrid workspace (used by Vcycle_2DPoisson_parallel)
        type(mg_workspace) :: mg_ws

        ! pre-allocated Runge-Kutta scratch buffers (allocated only for rk2 / rk4)
        real(wp), allocatable :: rk_T_stage(:,:), rk_W_stage(:,:), rk_S_stage(:,:)
        real(wp), allocatable :: rk_vx(:,:), rk_vy(:,:)
        real(wp), allocatable :: rk_lapT(:,:), rk_lapW(:,:), rk_rhs(:,:)
        real(wp), allocatable :: rk_advT(:,:), rk_advW(:,:)
        real(wp), allocatable :: rk_kT1(:,:), rk_kW1(:,:), rk_kT2(:,:), rk_kW2(:,:)
        real(wp), allocatable :: rk_kT3(:,:), rk_kW3(:,:), rk_kT4(:,:), rk_kW4(:,:)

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
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: nx, ny, snapshot_every, max_mg_cycles, log_every, u
        real(wp) :: Pr, Ra, Re, u_lid, a_adv, a_dif, total_time, err, mg_omega
        character(len=50) :: Tinit, mode, bc_type
        character(len=20) :: mg_smoother, mg_restriction, advection_scheme, time_scheme
        logical :: use_enhanced
        character(len=256) :: fname, snapshot_dir

        namelist / inputs / Pr, nx, ny, Ra, a_adv, a_dif, total_time, err, Tinit, &
            mode, bc_type, Re, u_lid, use_enhanced, mg_smoother, mg_restriction, &
            advection_scheme, time_scheme, mg_omega, snapshot_every, snapshot_dir, &
            max_mg_cycles, log_every

        ! Initialize local variables from object defaults so legacy namelists
        ! omitting new keys retain valid default values.
        nx = this%nx
        ny = this%ny
        Pr = this%Pr
        Ra = this%Ra
        a_adv = this%a_adv
        a_dif = this%a_dif
        total_time = this%total_time
        err = this%err
        Tinit = this%Tinit
        mode = this%mode
        bc_type = this%bc_type
        Re = this%Re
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
        fname = 'lowPrandt_parameters.txt'

        if (command_argument_count() > 0) then
            call get_command_argument(1, fname)
        end if
        open(newunit=u, file=trim(fname), status='old', action='read')
        read(u, nml=inputs)
        close(u)
        write(*, nml=inputs)

        ! copy input parameters into the object
        this%nx = nx
        this%ny = ny
        this%Pr = Pr
        this%Ra = Ra
        this%a_adv = a_adv
        this%a_dif = a_dif
        this%total_time = total_time
        this%err = err
        this%Tinit = Tinit
        this%mode = mode
        this%bc_type = bc_type
        this%Re = Re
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
        if (this%a_adv <= 0.0_wp .or. this%a_dif <= 0.0_wp) then
            stop 'ERROR: a_adv and a_dif must be positive'
        end if
        if (this%err <= 0.0_wp) stop 'ERROR: err tolerance must be positive'
        if (this%max_mg_cycles < 1) stop 'ERROR: max_mg_cycles must be >= 1'
        if (this%log_every < 1) stop 'ERROR: log_every must be >= 1'
        if (this%snapshot_every < 0) stop 'ERROR: snapshot_every must be >= 0'

        select case (trim(this%mode))
        case ('rayleigh_benard', 'lid_driven_cavity')
            continue
        case default
            stop "ERROR: mode must be 'rayleigh_benard' or 'lid_driven_cavity'"
        end select

        select case (trim(this%bc_type))
        case ('free_slip', 'no_slip')
            continue
        case default
            stop "ERROR: bc_type must be 'free_slip' or 'no_slip'"
        end select

        if (trim(this%mode) == 'lid_driven_cavity' .and. this%Re <= 0.0_wp) then
            stop 'ERROR: Re must be positive for lid_driven_cavity'
        end if

        if (trim(this%mode) == 'rayleigh_benard' .and. this%Pr <= 0.0_wp) then
            stop 'ERROR: Pr must be positive for rayleigh_benard'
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
            if (trim(this%mode) /= 'rayleigh_benard' .or. &
                trim(this%bc_type) /= 'free_slip' .or. &
                trim(this%time_scheme) /= 'euler') then
                stop 'ERROR: Extended mode/BC/RK options require use_enhanced = .true.'
            end if
        end if

    end subroutine validate_inputs

    subroutine initialize(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, nx, ny
        real(wp) :: vmax_init

        ! initialize grid variables
        if (this%nx < 3 .or. this%ny < 3) stop 'invalid inputs'
        this%width = real(this%nx - 1, wp) / real(this%ny - 1, wp)
        this%h = 1.0_wp / real(this%ny - 1, wp)
        this%dx = this%h
        this%dy = this%h
        nx = this%nx
        ny = this%ny

        ! initialize T related arrays
        allocate(this%Told(nx, ny), this%Tnew(nx, ny), this%lapT(nx, ny), this%v_dot_dT(nx, ny))
        if (trim(this%mode) == 'rayleigh_benard') then
            if (trim(this%Tinit) == 'random') then
                call random_number(this%Told)
            else if (trim(this%Tinit) == 'cosine') then
                do i = 1, nx
                    this%Told(i, :) = 0.5_wp * &
                        (1.0_wp + cos(3.0_wp * pi_wp * real(i - 1, wp) * this%h / this%width))
                end do
            else
                stop "Invalid Tinit: choose 'random' or 'cosine'"
            end if
            call enforce_bd(this%Told, nx, ny)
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

        if (trim(this%mode) == 'lid_driven_cavity') then
            this%vx(2:nx-1, ny) = this%u_lid
            this%dt = this%a_dif * (this%h ** 2) * this%Re
        else
            this%dt = this%a_dif * (this%h ** 2) / max(1.0_wp, this%Pr)
        end if

        ! pre-allocate multigrid workspace once when using enhanced solver
        if (this%use_enhanced) then
            call init_mg_workspace(this%mg_ws, nx, ny)
        end if

        ! pre-allocate Runge-Kutta scratch buffers once if needed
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

        if (trim(this%mode) == 'lid_driven_cavity') then
            ! Seed top-lid vorticity via Thom's formula (with S = 0) and diffuse one step
            this%S = 0.0_wp
            call enforce_vorticity_bc(this%Wold, this%S, this%nx, this%ny, this%h, this%u_lid)
            call calc_2dlaplacian_parallel(this%Wold, this%nx, this%ny, this%dx, this%dy, this%lapW)
            this%Wold(2:this%nx-1, 2:this%ny-1) = this%Wold(2:this%nx-1, 2:this%ny-1) + &
                this%dt * (1.0_wp / this%Re) * this%lapW(2:this%nx-1, 2:this%ny-1)
            this%Wnew = this%Wold
            this%vx(2:this%nx-1, this%ny) = this%u_lid
            return
        end if

        ! do initial timestep for W = S = vx = vy = 0 (Rayleigh-Benard)
        if (this%use_enhanced) then
            call calc_2dlaplacian_parallel(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT)
        else
            call calc_2dlaplacian(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT)
        end if
        this%rhs(2:this%nx-1, 2:this%ny-1) = &
            this%Ra * (this%Told(3:this%nx, 2:this%ny-1) - &
                    this%Told(1:this%nx-2, 2:this%ny-1)) / (2.0_wp * this%h)

        this%Told = this%Told + this%dt * this%lapT
        call enforce_bd(this%Told, this%nx, this%ny)
        this%Wold = this%Wold - this%dt * this%Pr * this%rhs
        this%Tnew = this%Told
        this%Wnew = this%Wold

    end subroutine initial_step

    ! -----------------------------------------------------------------------
    ! Original type-bound timestepping routines (preserved logic)
    ! -----------------------------------------------------------------------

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

        ! calculate rhs = Ra * dT/dx using central FD, is 0 at sides by BC of T
        this%rhs(2:nx-1, 2:ny-1) = this%Ra * (this%Told(3:nx, 2:ny-1) - &
                                              this%Told(1:nx-2, 2:ny-1)) / (2.0_wp * this%h)

    end subroutine calculate_rhs

    subroutine calculate_advection(this)
        class(ConvectionSolver2D), intent(inout) :: this

        ! calculate advective term v*gradT and v*gradW (upwinding)
        call dir_deriv(this%vx, this%vy, this%Told, this%nx, this%ny, this%dx, this%dy, this%v_dot_dT)
        call dir_deriv(this%vx, this%vy, this%Wold, this%nx, this%ny, this%dx, this%dy, this%v_dot_dW)

    end subroutine calculate_advection

    subroutine execute_timestep(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: nx, ny
        real(wp) :: nu

        nx = this%nx
        ny = this%ny

        if (trim(this%mode) == 'lid_driven_cavity') then
            nu = 1.0_wp / this%Re
            this%Wnew(2:nx-1, 2:ny-1) = this%Wold(2:nx-1, 2:ny-1) + &
                this%dt * (nu * this%lapW(2:nx-1, 2:ny-1) - this%v_dot_dW(2:nx-1, 2:ny-1))
            this%Wold = this%Wnew
            return
        end if

        ! do timestep for T and W (Rayleigh-Benard)
        this%Tnew = this%Told + this%dt * (this%lapT - this%v_dot_dT)
        this%Wnew = this%Wold + this%dt * (this%Pr * this%lapW - this%v_dot_dW - this%Pr * this%rhs)

        call enforce_bd(this%Tnew, nx, ny)
        this%Told = this%Tnew
        this%Wold = this%Wnew

    end subroutine execute_timestep

    ! -----------------------------------------------------------------------
    ! Enhanced / OpenMP-parallel wrapped type-bound routines
    ! -----------------------------------------------------------------------

    subroutine solve_poisson_field_parallel(this, S_field, W_field)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), intent(inout) :: S_field(:,:), W_field(:,:)
        real(wp) :: rhs_rms, residue_rms, sum_sq, lid_v
        integer :: nx, ny, i, j, cyc

        nx = this%nx
        ny = this%ny

        ! Ensure workspace matches current grid dimensions
        if (.not. allocated(this%mg_ws%levels) .or. &
            this%mg_ws%nx_root /= nx .or. this%mg_ws%ny_root /= ny) then
            call init_mg_workspace(this%mg_ws, nx, ny)
        end if

        sum_sq = 0.0_wp
        !$omp parallel do default(shared) private(i, j) reduction(+:sum_sq) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                sum_sq = sum_sq + W_field(i, j) * W_field(i, j)
            end do
        end do
        !$omp end parallel do
        rhs_rms = sqrt(sum_sq / real((nx - 2) * (ny - 2), wp))

        if (rhs_rms <= 1.0e-14_wp) then
            S_field = 0.0_wp
            this%last_mg_cycles = 0
            if (trim(this%mode) == 'lid_driven_cavity') then
                call enforce_vorticity_bc(W_field, S_field, nx, ny, this%h, this%u_lid)
            else if (trim(this%bc_type) == 'no_slip') then
                call enforce_vorticity_bc(W_field, S_field, nx, ny, this%h, 0.0_wp)
            end if
            return
        end if

        ! Compute initial residual to benefit from warm-starting
        if (this%mg_ws%num_levels > 0) then
            call residue_2DPoisson_parallel(S_field, W_field, this%h, this%mg_ws%levels(1)%res_f, residue_rms)
        else
            residue_rms = rhs_rms
        end if

        cyc = 0
        do while (residue_rms / rhs_rms > this%err .and. cyc < this%max_mg_cycles)
            residue_rms = Vcycle_2DPoisson_parallel( &
                S_field, W_field, this%h, this%mg_ws, 1, &
                this%mg_smoother, this%mg_restriction, this%mg_omega)
            cyc = cyc + 1
        end do
        this%last_mg_cycles = cyc

        ! Keep wall vorticity consistent with the updated streamfunction for no-slip walls
        if (trim(this%mode) == 'lid_driven_cavity') then
            lid_v = this%u_lid
            call enforce_vorticity_bc(W_field, S_field, nx, ny, this%h, lid_v)
        else if (trim(this%bc_type) == 'no_slip') then
            call enforce_vorticity_bc(W_field, S_field, nx, ny, this%h, 0.0_wp)
        end if

    end subroutine solve_poisson_field_parallel

    subroutine solve_poisson_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this

        call this%solve_poisson_field_parallel(this%S, this%Wold)

    end subroutine solve_poisson_parallel

    subroutine calculate_velocity_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this

        call vel_from_psi_parallel(this%S, this%nx, this%ny, this%vx, this%vy, this%dx, this%dy)
        if (trim(this%mode) == 'lid_driven_cavity') then
            this%vx(2:this%nx-1, this%ny) = this%u_lid
        end if

    end subroutine calculate_velocity_parallel

    subroutine update_timestep_safe(this)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp) :: dt_dif, dt_adv, vmax_x, vmax_y

        if (trim(this%mode) == 'lid_driven_cavity') then
            dt_dif = this%a_dif * (this%h ** 2) * this%Re
        else
            dt_dif = this%a_dif * (this%h ** 2) / max(1.0_wp, this%Pr)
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

        if (trim(this%mode) == 'rayleigh_benard') then
            call calc_2dlaplacian_parallel(this%Told, this%nx, this%ny, this%dx, this%dy, this%lapT)
        end if
        call calc_2dlaplacian_parallel(this%Wold, this%nx, this%ny, this%dx, this%dy, this%lapW)

    end subroutine calculate_laplacians_parallel

    subroutine calculate_rhs_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny
        real(wp) :: coeff

        nx = this%nx
        ny = this%ny

        if (trim(this%mode) == 'lid_driven_cavity') then
            this%rhs = 0.0_wp
            return
        end if

        coeff = this%Ra / (2.0_wp * this%h)
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                this%rhs(i, j) = coeff * (this%Told(i+1, j) - this%Told(i-1, j))
            end do
        end do
        !$omp end parallel do

    end subroutine calculate_rhs_parallel

    subroutine calculate_advection_parallel(this)
        class(ConvectionSolver2D), intent(inout) :: this

        if (trim(this%advection_scheme) == 'upwind2') then
            if (trim(this%mode) == 'rayleigh_benard') then
                call dir_deriv_upwind2_parallel( &
                    this%vx, this%vy, this%Told, this%nx, this%ny, this%dx, this%dy, this%v_dot_dT)
            end if
            call dir_deriv_upwind2_parallel( &
                this%vx, this%vy, this%Wold, this%nx, this%ny, this%dx, this%dy, this%v_dot_dW)
        else
            if (trim(this%mode) == 'rayleigh_benard') then
                call dir_deriv_parallel( &
                    this%vx, this%vy, this%Told, this%nx, this%ny, this%dx, this%dy, this%v_dot_dT)
            end if
            call dir_deriv_parallel( &
                this%vx, this%vy, this%Wold, this%nx, this%ny, this%dx, this%dy, this%v_dot_dW)
        end if

    end subroutine calculate_advection_parallel

    subroutine compute_rhs_stage(this, T_stage, W_stage, S_stage, vx_stage, vy_stage, dT_dt, dW_dt)
        class(ConvectionSolver2D), intent(inout) :: this
        real(wp), intent(in) :: T_stage(:,:)
        real(wp), intent(inout) :: W_stage(:,:), S_stage(:,:)
        real(wp), intent(out) :: vx_stage(:,:), vy_stage(:,:), dT_dt(:,:), dW_dt(:,:)
        integer :: i, j, nx, ny
        real(wp) :: coeff, nu

        nx = this%nx
        ny = this%ny

        call this%solve_poisson_field_parallel(S_stage, W_stage)
        call vel_from_psi_parallel(S_stage, nx, ny, vx_stage, vy_stage, this%dx, this%dy)
        if (trim(this%mode) == 'lid_driven_cavity') then
            vx_stage(2:nx-1, ny) = this%u_lid
        end if

        call calc_2dlaplacian_parallel(W_stage, nx, ny, this%dx, this%dy, this%rk_lapW)
        if (trim(this%advection_scheme) == 'upwind2') then
            call dir_deriv_upwind2_parallel(vx_stage, vy_stage, W_stage, nx, ny, this%dx, this%dy, this%rk_advW)
        else
            call dir_deriv_parallel(vx_stage, vy_stage, W_stage, nx, ny, this%dx, this%dy, this%rk_advW)
        end if

        dT_dt = 0.0_wp
        dW_dt = 0.0_wp

        if (trim(this%mode) == 'lid_driven_cavity') then
            nu = 1.0_wp / this%Re
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    dW_dt(i, j) = nu * this%rk_lapW(i, j) - this%rk_advW(i, j)
                end do
            end do
            !$omp end parallel do
            return
        end if

        call calc_2dlaplacian_parallel(T_stage, nx, ny, this%dx, this%dy, this%rk_lapT)
        if (trim(this%advection_scheme) == 'upwind2') then
            call dir_deriv_upwind2_parallel(vx_stage, vy_stage, T_stage, nx, ny, this%dx, this%dy, this%rk_advT)
        else
            call dir_deriv_parallel(vx_stage, vy_stage, T_stage, nx, ny, this%dx, this%dy, this%rk_advT)
        end if

        coeff = this%Ra / (2.0_wp * this%h)
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                this%rk_rhs(i, j) = coeff * (T_stage(i+1, j) - T_stage(i-1, j))
                dT_dt(i, j) = this%rk_lapT(i, j) - this%rk_advT(i, j)
                dW_dt(i, j) = this%Pr * this%rk_lapW(i, j) - this%rk_advW(i, j) - this%Pr * this%rk_rhs(i, j)
            end do
        end do
        !$omp end parallel do

    end subroutine compute_rhs_stage

    subroutine execute_timestep_rk2(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny
        real(wp) :: nu, half_dt

        nx = this%nx
        ny = this%ny
        half_dt = 0.5_wp * this%dt

        ! Stage 1 reuses laplacians, rhs, and advection already evaluated at t_n
        this%rk_kT1 = 0.0_wp
        this%rk_kW1 = 0.0_wp
        if (trim(this%mode) == 'lid_driven_cavity') then
            nu = 1.0_wp / this%Re
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    this%rk_kW1(i, j) = nu * this%lapW(i, j) - this%v_dot_dW(i, j)
                end do
            end do
            !$omp end parallel do
        else
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    this%rk_kT1(i, j) = this%lapT(i, j) - this%v_dot_dT(i, j)
                    this%rk_kW1(i, j) = this%Pr * this%lapW(i, j) - this%v_dot_dW(i, j) - this%Pr * this%rhs(i, j)
                end do
            end do
            !$omp end parallel do
        end if

        ! Predictor state
        this%rk_T_stage = this%Told + this%dt * this%rk_kT1
        if (trim(this%mode) == 'rayleigh_benard') call enforce_bd(this%rk_T_stage, nx, ny)
        this%rk_W_stage = this%Wold + this%dt * this%rk_kW1
        this%rk_S_stage = this%S

        ! Stage 2 (Heun's method)
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT2, this%rk_kW2)

        if (trim(this%mode) == 'rayleigh_benard') then
            this%Tnew = this%Told + half_dt * (this%rk_kT1 + this%rk_kT2)
            call enforce_bd(this%Tnew, nx, ny)
            this%Told = this%Tnew
        end if
        this%Wnew = this%Wold + half_dt * (this%rk_kW1 + this%rk_kW2)
        this%Wold = this%Wnew

    end subroutine execute_timestep_rk2

    subroutine execute_timestep_rk4(this)
        class(ConvectionSolver2D), intent(inout) :: this
        integer :: i, j, nx, ny
        real(wp) :: nu, half_dt, sixth_dt

        nx = this%nx
        ny = this%ny
        half_dt = 0.5_wp * this%dt
        sixth_dt = this%dt / 6.0_wp

        ! Stage 1 reuses laplacians, rhs, and advection already evaluated at t_n
        this%rk_kT1 = 0.0_wp
        this%rk_kW1 = 0.0_wp
        if (trim(this%mode) == 'lid_driven_cavity') then
            nu = 1.0_wp / this%Re
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    this%rk_kW1(i, j) = nu * this%lapW(i, j) - this%v_dot_dW(i, j)
                end do
            end do
            !$omp end parallel do
        else
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    this%rk_kT1(i, j) = this%lapT(i, j) - this%v_dot_dT(i, j)
                    this%rk_kW1(i, j) = this%Pr * this%lapW(i, j) - this%v_dot_dW(i, j) - this%Pr * this%rhs(i, j)
                end do
            end do
            !$omp end parallel do
        end if

        ! Stage 2
        this%rk_T_stage = this%Told + half_dt * this%rk_kT1
        if (trim(this%mode) == 'rayleigh_benard') call enforce_bd(this%rk_T_stage, nx, ny)
        this%rk_W_stage = this%Wold + half_dt * this%rk_kW1
        this%rk_S_stage = this%S
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT2, this%rk_kW2)

        ! Stage 3
        this%rk_T_stage = this%Told + half_dt * this%rk_kT2
        if (trim(this%mode) == 'rayleigh_benard') call enforce_bd(this%rk_T_stage, nx, ny)
        this%rk_W_stage = this%Wold + half_dt * this%rk_kW2
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT3, this%rk_kW3)

        ! Stage 4
        this%rk_T_stage = this%Told + this%dt * this%rk_kT3
        if (trim(this%mode) == 'rayleigh_benard') call enforce_bd(this%rk_T_stage, nx, ny)
        this%rk_W_stage = this%Wold + this%dt * this%rk_kW3
        call this%compute_rhs_stage( &
            this%rk_T_stage, this%rk_W_stage, this%rk_S_stage, &
            this%rk_vx, this%rk_vy, this%rk_kT4, this%rk_kW4)

        if (trim(this%mode) == 'rayleigh_benard') then
            this%Tnew = this%Told + sixth_dt * ( &
                this%rk_kT1 + 2.0_wp * this%rk_kT2 + 2.0_wp * this%rk_kT3 + this%rk_kT4)
            call enforce_bd(this%Tnew, nx, ny)
            this%Told = this%Tnew
        end if
        this%Wnew = this%Wold + sixth_dt * ( &
            this%rk_kW1 + 2.0_wp * this%rk_kW2 + 2.0_wp * this%rk_kW3 + this%rk_kW4)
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

    subroutine calc_2dlaplacian_parallel(T, nx, ny, dx, dy, lap)
        implicit none
        integer, intent(in) :: nx, ny
        real(wp), intent(in) :: T(:,:), dx, dy
        real(wp), intent(out) :: lap(:,:)
        integer :: i, j
        real(wp) :: inv_dx2, inv_dy2

        inv_dx2 = 1.0_wp / (dx * dx)
        inv_dy2 = 1.0_wp / (dy * dy)

        lap(1, :)  = 0.0_wp
        lap(nx, :) = 0.0_wp
        lap(:, 1)  = 0.0_wp
        lap(:, ny) = 0.0_wp

        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                lap(i, j) = (T(i-1, j) + T(i+1, j) - 2.0_wp * T(i, j)) * inv_dx2 &
                          + (T(i, j-1) + T(i, j+1) - 2.0_wp * T(i, j)) * inv_dy2
            end do
        end do
        !$omp end parallel do

    end subroutine calc_2dlaplacian_parallel

    subroutine vel_from_psi_parallel(S, nx, ny, vx, vy, dx, dy)
        implicit none
        real(wp), intent(in) :: S(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: vx(:,:), vy(:,:)
        integer :: i, j
        real(wp) :: inv_2dx, inv_2dy

        inv_2dx = 1.0_wp / (2.0_wp * dx)
        inv_2dy = 1.0_wp / (2.0_wp * dy)

        vx(1, :)  = 0.0_wp
        vx(nx, :) = 0.0_wp
        vx(:, 1)  = 0.0_wp
        vx(:, ny) = 0.0_wp
        vy(1, :)  = 0.0_wp
        vy(nx, :) = 0.0_wp
        vy(:, 1)  = 0.0_wp
        vy(:, ny) = 0.0_wp

        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                vx(i, j) = (S(i, j + 1) - S(i, j - 1)) * inv_2dy
                vy(i, j) = -(S(i + 1, j) - S(i - 1, j)) * inv_2dx
            end do
        end do
        !$omp end parallel do

    end subroutine vel_from_psi_parallel

    subroutine dir_deriv_parallel(vx, vy, T, nx, ny, dx, dy, v_dot_dT)
        implicit none
        real(wp), intent(in) :: vx(:,:), vy(:,:), T(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: v_dot_dT(:,:)
        integer :: i, j
        real(wp) :: inv_dx, inv_dy, val

        inv_dx = 1.0_wp / dx
        inv_dy = 1.0_wp / dy

        v_dot_dT(1, :)  = 0.0_wp
        v_dot_dT(nx, :) = 0.0_wp
        v_dot_dT(:, 1)  = 0.0_wp
        v_dot_dT(:, ny) = 0.0_wp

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

    end subroutine dir_deriv_parallel

    subroutine dir_deriv_upwind2_parallel(vx, vy, T, nx, ny, dx, dy, v_dot_dT)
        ! Second-order linear upwind with automatic 1st-order fallback
        ! on the ring of nodes immediately adjacent to the domain boundary.
        implicit none
        real(wp), intent(in) :: vx(:,:), vy(:,:), T(:,:), dx, dy
        integer, intent(in) :: nx, ny
        real(wp), intent(out) :: v_dot_dT(:,:)
        integer :: i, j
        real(wp) :: inv_dx, inv_2dx, inv_dy, inv_2dy, val

        inv_dx  = 1.0_wp / dx
        inv_2dx = 0.5_wp * inv_dx
        inv_dy  = 1.0_wp / dy
        inv_2dy = 0.5_wp * inv_dy

        v_dot_dT(1, :)  = 0.0_wp
        v_dot_dT(nx, :) = 0.0_wp
        v_dot_dT(:, 1)  = 0.0_wp
        v_dot_dT(:, ny) = 0.0_wp

        !$omp parallel do default(shared) private(i, j, val) &
        !$omp& if(nx * ny > omp_threshold) schedule(static)
        do j = 2, ny - 1
            do i = 2, nx - 1
                val = 0.0_wp
                if (vx(i, j) > 0.0_wp) then
                    if (i >= 3) then
                        val = val + vx(i, j) * (3.0_wp * T(i, j) - 4.0_wp * T(i - 1, j) + T(i - 2, j)) * inv_2dx
                    else
                        val = val + vx(i, j) * (T(i, j) - T(i - 1, j)) * inv_dx
                    end if
                else if (vx(i, j) < 0.0_wp) then
                    if (i <= nx - 2) then
                        val = val + vx(i, j) * (-3.0_wp * T(i, j) + 4.0_wp * T(i + 1, j) - T(i + 2, j)) * inv_2dx
                    else
                        val = val + vx(i, j) * (T(i + 1, j) - T(i, j)) * inv_dx
                    end if
                end if

                if (vy(i, j) > 0.0_wp) then
                    if (j >= 3) then
                        val = val + vy(i, j) * (3.0_wp * T(i, j) - 4.0_wp * T(i, j - 1) + T(i, j - 2)) * inv_2dy
                    else
                        val = val + vy(i, j) * (T(i, j) - T(i, j - 1)) * inv_dy
                    end if
                else if (vy(i, j) < 0.0_wp) then
                    if (j <= ny - 2) then
                        val = val + vy(i, j) * (-3.0_wp * T(i, j) + 4.0_wp * T(i, j + 1) - T(i, j + 2)) * inv_2dy
                    else
                        val = val + vy(i, j) * (T(i, j + 1) - T(i, j)) * inv_dy
                    end if
                end if
                v_dot_dT(i, j) = val
            end do
        end do
        !$omp end parallel do

    end subroutine dir_deriv_upwind2_parallel

    subroutine residue_2DPoisson_parallel(u, f, h, res, res_rms)
        implicit none
        real(wp), intent(in) :: u(:,:), f(:,:), h
        real(wp), intent(out) :: res(:,:)
        real(wp), intent(out), optional :: res_rms
        integer :: nx, ny, i, j
        real(wp) :: inv_h2, r, sum_sq

        nx = size(u, 1)
        ny = size(u, 2)
        inv_h2 = 1.0_wp / (h * h)

        res(1, :)  = 0.0_wp
        res(nx, :) = 0.0_wp
        res(:, 1)  = 0.0_wp
        res(:, ny) = 0.0_wp

        if (present(res_rms)) then
            sum_sq = 0.0_wp
            !$omp parallel do default(shared) private(i, j, r) reduction(+:sum_sq) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    r = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j)) * inv_h2 - f(i, j)
                    res(i, j) = r
                    sum_sq = sum_sq + r * r
                end do
            end do
            !$omp end parallel do
            res_rms = sqrt(sum_sq / real((nx - 2) * (ny - 2), wp))
        else
            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    res(i, j) = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j)) * inv_h2 - f(i, j)
                end do
            end do
            !$omp end parallel do
        end if

    end subroutine residue_2DPoisson_parallel

    function iteration_2DPoisson_parallel(u, f, h, alpha, res_out) result(res_rms)
        ! Red-Black Gauss-Seidel smoother parallelized with OpenMP.
        ! Eliminates the per-iteration heap allocation of iteration_2DPoisson.
        ! When res_out is supplied, the residual field is filled in the same pass.
        implicit none
        real(wp), intent(inout) :: u(:,:)
        real(wp), intent(in) :: f(:,:), h, alpha
        real(wp), intent(out), optional :: res_out(:,:)
        real(wp) :: res_rms
        real(wp) :: h2, inv_h2, fac, rij, r, sum_sq
        integer :: nx, ny, i, j, color, i_start

        nx = size(u, 1)
        ny = size(u, 2)
        h2 = h * h
        inv_h2 = 1.0_wp / h2
        fac = 0.25_wp * alpha

        ! Enforce homogeneous Dirichlet BCs
        u(1, :)  = 0.0_wp
        u(nx, :) = 0.0_wp
        u(:, 1)  = 0.0_wp
        u(:, ny) = 0.0_wp

        ! Two-color sweep: color=0 updates even (i+j), color=1 updates odd (i+j)
        do color = 0, 1
            !$omp parallel do default(shared) private(i, j, i_start, rij) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                i_start = 2 + mod(j + color, 2)
                do i = i_start, nx - 1, 2
                    rij = u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j) - h2 * f(i, j)
                    u(i, j) = u(i, j) + fac * rij
                end do
            end do
            !$omp end parallel do
        end do

        ! Compute RMS residual without any temporary allocation
        sum_sq = 0.0_wp
        if (present(res_out)) then
            res_out(1, :)  = 0.0_wp
            res_out(nx, :) = 0.0_wp
            res_out(:, 1)  = 0.0_wp
            res_out(:, ny) = 0.0_wp
            !$omp parallel do default(shared) private(i, j, r) reduction(+:sum_sq) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    r = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j)) * inv_h2 - f(i, j)
                    res_out(i, j) = r
                    sum_sq = sum_sq + r * r
                end do
            end do
            !$omp end parallel do
        else
            !$omp parallel do default(shared) private(i, j, r) reduction(+:sum_sq) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    r = (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1) - 4.0_wp * u(i, j)) * inv_h2 - f(i, j)
                    sum_sq = sum_sq + r * r
                end do
            end do
            !$omp end parallel do
        end if

        res_rms = sqrt(sum_sq / real((nx - 2) * (ny - 2), wp))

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

    subroutine restrict_fullweight_parallel(fine, coarse)
        ! OpenMP-parallel 9-point full-weighting restriction.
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

    end subroutine restrict_fullweight_parallel

    subroutine prolongate_parallel(coarse, fine)
        implicit none
        real(wp), intent(in) :: coarse(:,:)
        real(wp), intent(out) :: fine(:,:)
        integer :: ncx, ncy, i, j

        ncx = size(coarse, 1)
        ncy = size(coarse, 2)

        ! Copy coarse nodes onto odd-odd fine indices (disjoint across iterations)
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(ncx * ncy > omp_threshold) schedule(static)
        do j = 1, ncy
            do i = 1, ncx
                fine(2*i-1, 2*j-1) = coarse(i, j)
            end do
        end do
        !$omp end parallel do

        ! Bilinear interpolation for edge and cell-center fine nodes
        !$omp parallel do default(shared) private(i, j) &
        !$omp& if(ncx * ncy > omp_threshold) schedule(static)
        do j = 1, ncy - 1
            do i = 1, ncx - 1
                fine(2*i, 2*j-1) = 0.5_wp * (coarse(i, j) + coarse(i+1, j))
                fine(2*i-1, 2*j) = 0.5_wp * (coarse(i, j) + coarse(i, j+1))
                fine(2*i, 2*j)   = 0.25_wp * (coarse(i, j) + coarse(i+1, j) + coarse(i, j+1) + coarse(i+1, j+1))
            end do
        end do
        !$omp end parallel do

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
            u_f, rhs, h, ws, level_idx, smoother, restriction, omega) result(resV)
        implicit none
        real(wp) :: resV
        real(wp), intent(inout) :: u_f(:,:)
        real(wp), intent(in) :: rhs(:,:), h, omega
        type(mg_workspace), intent(inout) :: ws
        integer, intent(in) :: level_idx
        character(len=*), intent(in) :: smoother, restriction
        integer :: nx, ny, i, j
        real(wp) :: res_rms, coarse_rhs_rms, coarse_tol

        nx = size(u_f, 1)
        ny = size(u_f, 2)

        if (min(nx, ny) > 5) then

            !---------- 2 pre-smoothing sweeps (fill res_f on 2nd RBGS sweep) ----
            if (trim(smoother) == 'rbgs_omp') then
                res_rms = iteration_2DPoisson_parallel(u_f, rhs, h, omega)
                res_rms = iteration_2DPoisson_parallel(u_f, rhs, h, omega, ws%levels(level_idx)%res_f)
            else
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                call residue_2DPoisson_parallel(u_f, rhs, h, ws%levels(level_idx)%res_f)
            end if

            !---------- restrict residual to coarse grid -------------------------
            if (trim(restriction) == 'fullweight') then
                call restrict_fullweight_parallel(ws%levels(level_idx)%res_f, ws%levels(level_idx)%res_c)
            else
                call restrict_parallel(ws%levels(level_idx)%res_f, ws%levels(level_idx)%res_c)
            end if

            !---------- solve coarse grid error equation -------------------------
            ws%levels(level_idx)%corr_c = 0.0_wp
            res_rms = Vcycle_2DPoisson_parallel( &
                ws%levels(level_idx)%corr_c, ws%levels(level_idx)%res_c, &
                h * 2.0_wp, ws, level_idx + 1, smoother, restriction, omega)

            !---------- prolongate correction and update fine solution -----------
            call prolongate_parallel(ws%levels(level_idx)%corr_c, ws%levels(level_idx)%corr_f)

            !$omp parallel do default(shared) private(i, j) &
            !$omp& if(nx * ny > omp_threshold) schedule(static)
            do j = 2, ny - 1
                do i = 2, nx - 1
                    u_f(i, j) = u_f(i, j) - ws%levels(level_idx)%corr_f(i, j)
                end do
            end do
            !$omp end parallel do

            !---------- 2 post-smoothing sweeps ----------------------------------
            if (trim(smoother) == 'rbgs_omp') then
                res_rms = iteration_2DPoisson_parallel(u_f, rhs, h, omega)
                res_rms = iteration_2DPoisson_parallel(u_f, rhs, h, omega)
            else
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
            end if

        else

            ! Coarsest level: solve accurately with early exit once converged
            coarse_rhs_rms = sqrt(sum(rhs(2:nx-1, 2:ny-1)**2) / real((nx - 2) * (ny - 2), wp))
            if (coarse_rhs_rms <= 1.0e-30_wp) then
                u_f = 0.0_wp
                resV = 0.0_wp
                return
            end if
            coarse_tol = 1.0e-12_wp * coarse_rhs_rms
            res_rms = coarse_rhs_rms

            do i = 1, 100
                if (trim(smoother) == 'rbgs_omp') then
                    res_rms = iteration_2DPoisson_parallel(u_f, rhs, h, omega)
                else
                    res_rms = iteration_2DPoisson(u_f, rhs, h, 0.7_wp)
                end if
                if (res_rms <= coarse_tol) exit
            end do

        end if

        resV = res_rms

    end function Vcycle_2DPoisson_parallel

end module convection_solver
