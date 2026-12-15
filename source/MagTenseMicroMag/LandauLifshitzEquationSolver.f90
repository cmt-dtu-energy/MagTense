! #if USE_MATLAB
! include 'mkl_blas.f90'
! #endif

!include 'mkl_vml.f90'
    module LandauLifshitzSolution
    use ODE_Solvers
    use EnergyMinimizer
    use integrationDataTypes
    use MKL_SPBLAS
    use MKL_DFTI
 !   use MKL_VML
    use BLAS95
#if USE_MATLAB        
    use MagTenseMicroMagIO
#else
    use MagTenseMicroMagPyIO
#endif
    use MicroMagParameters
    use UTIL_CALL
    use UTIL_MICROMAG
    use DemagAuxFunctions
    use DemagConvolution
    use DemagFieldGetSolution
    use TileTetrahedronPairTensor
    use FortranCuda
    !use, intrinsic :: omp_lib
    use omp_lib
    use IO_GENERAL
    use iso_fortran_env
    use ExchangeOperator

#if USE_CDFMM
    use DipFmmDemag
#endif

    use trace_mod
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none          

    !>Module variables
    !>The problem and the solution of the solve in progress. They point at the structures of the
    !>caller for the duration of SolveLandauLifshitzEquation, which works on them in place: a
    !>private copy held every per-cell array of the problem a second time.
    type(MicroMagSolution),pointer :: gb_solution => null()
    type(MicroMagProblem),pointer :: gb_problem => null()
    
    !>Work arrays, allocated on first use: the effective field by a field evaluation that does not sum
    !>straight into the caller's array (see computeHeff), the rest by the Landau-Lifshitz right-hand side
    real(DP),dimension(:),allocatable :: crossX,crossY,crossZ   !>Cross product terms
real(DP),dimension(:),allocatable :: HeffX,HeffY,HeffZ      !>Effective fields
    real(DP),dimension(:),allocatable :: HeffX2,HeffY2,HeffZ2      !>Effective fields
    real(DP),dimension(:),allocatable :: gb_cellVol             !>Cell volumes [m^3], filled on first use by computeEnergies
    type(DemagConvolutionPlan) :: gb_demagConv                  !>FFT kernel of the demag convolution (DemagApproximationConvolution only)
    integer :: n_feval_count = 0                                !>Effective-field evaluations since the last reset (see relaxAtField)
    !>The energy terms that the minimizer's field evaluation formed in the pass that summed the field
    !>(see fieldSumAndEnergies), valid until the next field evaluation that does not form them
    real(DP),dimension(5) :: gb_E_fused = 0.0_DP
    logical :: gb_E_fused_valid = .false.
    !>Which anisotropy term the problem has, found on first use in a solve: -1 not yet known, 0 none,
    !>1 uniaxial (K0), 2 the general expansion (Kfact_arr)
    integer :: gb_aniso_kind = -1
    !>The uniform applied field that HhX/HhY/HhZ were last filled with (static solvers); the fill is
    !>skipped while the field has not changed
    real(DP),dimension(3) :: gb_hext_filled = 0.0_DP
    logical :: gb_hext_filled_valid = .false.
    !>History of the secant predictor (min_predictor): the two most recent converged equilibria and
    !>the applied fields they were found at. pred_n counts how many of the two slots are filled.
    real(DP),dimension(:),allocatable :: pred_m1, pred_m2      !>Last and second-last converged equilibrium
    real(DP),dimension(3) :: pred_H1 = 0.0_DP, pred_H2 = 0.0_DP !>Applied fields of pred_m1 and pred_m2 [A/m]
    integer :: pred_n = 0                                       !>Filled history slots (0, 1 or 2)
    real(DP) :: pred_tau = 0.0_DP                               !>Last minimizer step length, the warm start of the next field (0: none)
    real(DP),dimension(:),allocatable :: pred_u                 !>Lowest Hessian eigenvector of the previous field, the Lanczos start vector of the next
    real(DP),parameter :: pred_ratio_max = 2.0_DP               !>Largest field-step ratio the extrapolation is taken at
    real(DP),parameter :: pred_dm_max = 0.5_DP                  !>Largest per-cell displacement |dm| the extrapolation is taken at
    !>Adaptive field loop: the weight Ms_i V_i / sum(Ms V) of every cell in the mean magnetisation that
    !>dM and the sign-change test are measured on, and the minimizer short-circuit of the current
    !>trial (limit 0: off) with the weighted mean of the last accepted state as its reference
    real(DP),dimension(:),allocatable :: gb_metric_w
    real(DP) :: gb_abort_dM = 0.0_DP
    real(DP),dimension(3) :: gb_abort_ref = 0.0_DP
    logical :: gb_exch_gpu = .false.                            !>The exchange field is computed on the GPU (see initExchangeGpu)
    logical :: gb_exch_host_released = .false.                  !>The host copy of the exchange operator was released after its upload (see releaseHostExchange)
    logical :: gb_dmi_gpu = .false.                             !>The DMI field is added on the GPU with the exchange field
    logical :: gb_demag_gpu = .false.                           !>The FFT demag convolution is computed on the GPU (see initDemagConvKernel)
    integer,parameter :: par_grain = 16384                      !>Cells per task of the taskloops over the cells (see computeHeff)
    real(DP),dimension(:),allocatable :: gb_exch_diag           !>Diagonal of the exchange operator A_exch, read once for the minimizer's preconditioner
    !>The Zhang-Li operator A_stt as 1-based CSR (row pointers, columns, values), for the fused
    !>product in addSTTField
    integer,dimension(:),allocatable :: gb_stt_ptr, gb_stt_col
    real(DP),dimension(:),allocatable :: gb_stt_val

    private :: gb_solution,gb_problem,crossX,crossY,crossZ,HeffX,HeffY,HeffZ,HeffX2,HeffY2,HeffZ2,gb_cellVol,gb_demagConv,n_feval_count
    private :: pred_m1,pred_m2,pred_H1,pred_H2,pred_n,pred_tau,pred_u,pred_ratio_max,pred_dm_max
    private :: gb_metric_w,gb_abort_dM,gb_abort_ref,gb_exch_gpu,gb_dmi_gpu,gb_demag_gpu,par_grain,gb_exch_diag
    private :: gb_exch_host_released
    private :: gb_stt_ptr,gb_stt_col,gb_stt_val
    private :: gb_E_fused,gb_E_fused_valid,gb_aniso_kind,gb_hext_filled,gb_hext_filled_valid

    contains
    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> @param[inout] prob data structure containing the problem to be solved
    !> @param[inout] sol data structure containing the solution    
    !>-----------------------------------------
    subroutine SolveLandauLifshitzEquation( prob, sol )
    !DEC$ ATTRIBUTES ALIAS:"solvelandaulifshitzequation_" :: SolveLandauLifshitzEquation
    type(MicroMagProblem),intent(inout),target :: prob   !> The problem data structure
    type(MicroMagSolution),intent(inout),target :: sol   !> The solution data structure
    type(MicroMagGridInfo) :: gridinfo                   !> The grid information structure
    integer :: ntot,i,j,k,ind,nt,nt_Hext,stat            !> total no. of tiles (Note from F. Durhuus: n_Hext would make more sense than nt_Hext)
    integer :: n_reject_max
    procedure(dydt_fct), pointer :: fct                  !> Input function pointer for the function to be integrated
    procedure(no_argument_fct), pointer :: fct_thermal   !> Function pointer for the function that updates the stochastic thermal field
    procedure(callback_fct),pointer :: cb_fct            !> Callback function for displaying progress
    real(DP),dimension(:,:,:),allocatable :: M_out       !> Internal buffer for the solution (M) of the applied field being relaxed, on the form (3*ntot,nt,1)
    real(DP) :: A0_max
    real(DP) :: t_step, gamma, kB, alphaLL               !> Parameters needed for thermal factor
    real(DP),dimension(:),allocatable :: volCells        !> Cell volumes
    real(DP),dimension(:,:),allocatable :: Hext_tmp      !> Buffer used when growing problem%Hext for the adaptive solver
    integer :: n_unique_t, i_t, j_t                      !> Counters for the thermal-field redraw interval
    logical :: is_dup_t                                  !> Whether a convergence time coincides with a requested output time
    integer,dimension(:),allocatable :: seed_arr         !> Seed array for the stochastic thermal field
    integer :: seed_n, seed_clock                        !> Size of the seed array and a clock value to seed it from
    character*(100) :: prog_str
    integer(int64) :: full_start, eval_start, eval_end, clock_rate
    real(DP) :: full_seconds, evaluation_seconds, initialization_seconds
    real(DP) :: evaluation_initialization_ratio
    integer, save :: itimer = 0
    call trace%begin( "SolveLandauLifshitzEquation", itimer=itimer, verbose=1 )
    call system_clock(count=full_start, count_rate=clock_rate)
#if USE_CDFMM
    ! A previous solve may have returned through a non-standard path. Begin from
    ! a known state before constructing this solve's fixed-geometry plan.
    call destroyDipFmm()
#endif
    
    write(prog_str,'(A37, A8, A12)') 'MagTense version 3.0.1, compiled on: ', __TIME__, __DATE__ 
    call displayGUIMessage( trim(prog_str) ) 
    
    !The module works on the problem and the solution of the caller in place
    gb_solution => sol
    gb_problem => prob

    !A solve stopped by abortMagTense returns to MATLAB without reaching the deallocations at the
    !end of this routine, so release any module work arrays it left behind before starting
    if ( allocated(crossX) ) deallocate( crossX, crossY, crossZ, HeffX2, HeffY2, HeffZ2 )
    if ( allocated(HeffX) ) deallocate( HeffX, HeffY, HeffZ )
if ( allocated(gb_cellVol) ) deallocate( gb_cellVol )
    !What the previous solve in this process found out about its own problem
    gb_E_fused_valid = .false.
    gb_aniso_kind = -1
    gb_hext_filled_valid = .false.
    call freeDemagConvolution( gb_demagConv ) ! edit by Juliane, jbjbu@dtu.dk
#if USE_CUDA
    if ( gb_demag_gpu ) call cudaDemagConvDestroy()
#endif
    gb_demag_gpu = .false.

    !Calculate the local scaled coefficients for the LLG equation
    !"J" : exchange term
    if (( gb_problem%grid%gridType .eq. gridTypeTetrahedron ) .or. (gb_problem%grid%gridType .eq. gridTypeUnstructuredPrisms)) then
        A0_max = maxval( gb_problem%A0 )
        gb_problem%Jfact = A0_max / ( mu0 * gb_problem%Ms )   ! Normalized by the largest exchange factor, as this is needed in the exchange calculation for the unstructured meshed
    else
        gb_problem%Jfact = gb_problem%A0 / ( mu0 * gb_problem%Ms )
    endif
    !"D" : Dzyaloshinskii-Moriya term, mu0 Ms H = A_dmi m (see addDMIField). Whether there is a DMI
    !operator is known once the interaction matrices are built; without one it is released there
    gb_problem%Dfact = 1.0_DP / ( mu0 * gb_problem%Ms )
!Spin-orbit torque: H_D sigma per cell (see addSOTField)
    call setupSOT( gb_problem )
    !Slonczewski torque: b_J and the unit fixed-layer direction per cell (see addSloncField)
    call setupSlonc( gb_problem )

    !"M" : demagnetization term
    gb_problem%Mfact = gb_problem%Ms
    !"K" : anisotropy term
    !TODO - is this correct or should it be allocated first????
    gb_problem%Kfact = gb_problem%K0 / ( mu0 * gb_problem%Ms )
    
    ntot = gb_problem%grid%nx * gb_problem%grid%ny * gb_problem%grid%nz
    allocate( gb_solution%pts(ntot,3) )
    
    !Analyze the mesh, if needed
    call prepareExchangeMesh( gb_problem, gb_solution )

    if (( gb_problem%grid%gridType .eq. gridTypeTetrahedron ) .or. (gb_problem%grid%gridType .eq. gridTypeUnstructuredPrisms)) then
        do i=1,gb_problem%grid%nx
            gb_solution%pts( i, 1 ) = gb_problem%grid%pts( i, 1 )
            gb_solution%pts( i, 2 ) = gb_problem%grid%pts( i, 2 )
            gb_solution%pts( i, 3 ) = gb_problem%grid%pts( i, 3 )
        end do
    endif   
    
    if ( gb_problem%grid%gridType .eq. gridTypeUniform ) then
        !Setup the grid
        call setupGrid( gb_problem%grid )
        
        !Set up the mesh for a uniform grid
        call buildExchangeMaps( gb_problem )
        do k=1,gb_problem%grid%nz
            do j=1,gb_problem%grid%ny
                do i=1,gb_problem%grid%nx
                    ind = i + (j-1) * gb_problem%grid%nx + (k-1) * gb_problem%grid%nx * gb_problem%grid%ny
                    gb_solution%pts(ind,1) = gb_problem%grid%x(i,j,k)
                    gb_solution%pts(ind,2) = gb_problem%grid%y(i,j,k)
                    gb_solution%pts(ind,3) = gb_problem%grid%z(i,j,k)
                end do
            end do
        end do
    endif

    
    call displayGUIMessage( 'Initializing matrices' )
    !Calculate the interaction matrices
    call initializeInteractionMatrices( gb_problem, gb_solution )

    !Per-cell arrays that only the set-up above reads are released before the solve, which holds
    !its largest arrays later: the coordinates of a uniform grid as three 3D arrays (they are in
    !grid%pts and solution%pts as well), the exchange constant and the phases mapped onto the grid
    !(restoreHostExchange maps them again should the operator be rebuilt), and the DMI prefactor of
    !a problem without DMI
    if ( gb_problem%grid%gridType .eq. gridTypeUniform ) then
        if ( allocated(gb_problem%grid%x) ) deallocate( gb_problem%grid%x, gb_problem%grid%y, gb_problem%grid%z )
        if ( allocated(gb_problem%A0_map) ) deallocate( gb_problem%A0_map )
        if ( allocated(gb_problem%phase_map) ) deallocate( gb_problem%phase_map )
    endif
    if ( .not. gb_problem%useDMI .and. allocated(gb_problem%Dfact) ) deallocate( gb_problem%Dfact )

!write(prog_str,'(A37, F8.4, A5)') 'Demagnetization tensor memory usage: ', 6*storage_size(gb_problem%Kxx)*ntot/(8*2**30), ' gigabytes'
    !call displayGUIMessage( trim(prog_str) )    
    
    if ( gb_problem%useDemag .eq. useDemagTrue ) then
        !Copy the demag tensor to CUDA
        if ( gb_problem%useCuda .eq. useCudaTrue ) then
#if USE_CDFMM
          if (gb_problem%use_cdfmm) then
            ! dip-fmm owns its CUDA buffers and handles. The legacy dense/sparse
            ! MagTense CUDA matrices are intentionally not initialised.
            call displayGUIMessage( 'dip-fmm owns the CUDA demag state' )
          else
#endif
            call displayGUIMessage( 'Copying to CUDA' ) 
#if USE_CUDA
            !Initialize the Cuda arrays and load the demag tensors into the GPU memory
            if ( gb_problem%demag_approximation .eq. DemagApproximationConvolution ) then
                !The FFT convolution has no matrices; its kernel went to the GPU in initDemagConvKernel
                continue
            elseif ( ( gb_problem%demag_approximation .eq. DemagApproximationThreshold ) .or. ( gb_problem%demag_approximation .eq. DemagApproximationThresholdFraction ) ) then
                !If the matrices are sparse
                call displayGUIMessage( 'Initializing sparse matrices on CUDA' )
                call cudaInit_sparse( gb_problem%K_s )        
             
            else
                !if the matrices are dense 
                call displayGUIMessage( 'Initializing dense matrices on CUDA' )

                call cudaInit_s( gb_problem%Kxx, gb_problem%Kxy, gb_problem%Kxz, gb_problem%Kyy, gb_problem%Kyz, gb_problem%Kzz )

            !========== optionally dump CUDA version of demag tensor =????? ==================
            !     used for comparing GPU vs. CPU tensor
            !call cudaDumpDemagDense("CUDA_dense_K_matrices.bin")
            !=================================================================================
            endif
#else
            call displayGUIMessage( 'MagTense not compiled with CUDA - exiting!' )
            call abortMagTense( 'MagTense not compiled with CUDA' )
#endif
#if USE_CDFMM
          endif
#endif
        endif
    endif
   
    
    ! Seed the generator behind both stochastic paths: the thermal field drawn by
    ! updateThermalField, and the demagnetisation noise that AddUncertaintyToDemagField draws
    ! from initializeSolution just below. It has to sit above that call - when it lived down in
    ! the thermal-prefactor block it ran after the CV draws and so never affected them - and it
    ! is unconditional, because the CV path is independent of whether a temperature is set.
    ! Without any seeding the compiler default sequence is used, which restarts identically in
    ! every process and keeps advancing between solves in the same process, so runs are neither
    ! reproducible nor independent.
    if ( gb_problem%rng_seed .ne. 0 ) then
        call random_seed( size = seed_n )
        allocate( seed_arr(seed_n) )
        if ( gb_problem%rng_seed .gt. 0 ) then
            ! Deterministic but user-selectable: different seeds give independent runs, and the
            ! same seed reproduces a run exactly.
            do i = 1, seed_n
                seed_arr(i) = gb_problem%rng_seed + 37 * (i-1)
            end do
        else
            ! Seeded from the clock, i.e. a fresh realisation on every run.
            call system_clock( count = seed_clock )
            do i = 1, seed_n
                seed_arr(i) = seed_clock + 37 * (i-1)
            end do
        endif
        call random_seed( put = seed_arr )
        deallocate( seed_arr )
    endif

    call displayGUIMessage( 'Initializing solution' )
    !Initialize the solution, i.e. allocate various arrays
    call initializeSolution( gb_problem, gb_solution )
         
    !Set the initial values for m (remember that M is organized such that mx = m(1:ntot), my = m(ntot+1:2*ntot), mz = m(2*ntot+1:3*ntot)
    allocate(gb_solution%t_out(size(gb_problem%t)))
    gb_solution%t_out = 0.
        
    
    call displayGUIMessage( 'Running solution' )
    
    !Do the solution
    fct => dmdt_fct
    fct_thermal => updateThermal_wrapper
    cb_fct => displayGUIProgressMessage
    
    gb_solution%HextInd = 1
    
    !Number of timesteps (for each field value, right?)
    nt = size( gb_problem%t )

    !Whether to include the thermal field
    !If the temperature is nonzero anywhere, include stochastic field and normalise magnetisation every timestep
    if (any(gb_problem%temperature > 1.0e-15)) then
        gb_problem%includeThermal = .true.
        call displayGUIMessage( 'Including thermal noise' )
    else
        gb_problem%includeThermal = .false.
    end if
        
    !The minimizer has no notion of a stochastic field: it looks for a stationary point of the energy,
    !which a thermal run never reaches.
    if ( gb_problem%includeThermal .and. gb_problem%solver .eq. MicroMagSolverMinimizer ) then
        call displayGUIMessage( 'MagTense: the energy minimizer (''Explicit'') cannot be combined with a finite ' // &
                                'temperature - use ''ExplicitLL'' (Python solver=''explicit_ll'')' )
        call abortMagTense( 'SolveLandauLifshitzEquation: minimizer with thermal field' )
    endif

    if ( gb_problem%solver .eq. MicroMagSolverExplicit .or. gb_problem%solver .eq. MicroMagSolverMinimizer ) then
        !Go through several different applied fields and find the equilibrium solution for each of them.
        !The minimizer reads the field table exactly as the explicit solver does - one constant field
        !per row - and differs only in how the equilibrium at each of them is found.
        nt_Hext = size(gb_problem%Hext, 1)          !The no. of applied fields to consider
        if (gb_problem%adaptiveHext) then
            ! Allocate one extra slot for the initial starting field and state
            nt_Hext = gb_problem%maxHextSteps + 1

            !SolveAdaptiveHextLoop records the field of every accepted step in gb_problem%Hext, and
            !the accepted-step index runs up to maxHextSteps + 1. The array that came in from
            !Matlab/Python is sized by the caller and has no relation to maxHextSteps, so it has to
            !be grown here - otherwise the last step writes past the end of it.
            if ( size(gb_problem%Hext, 1) .lt. nt_Hext ) then
                allocate( Hext_tmp(nt_Hext, 4) )
                Hext_tmp = 0.
                Hext_tmp(1:size(gb_problem%Hext,1),:) = gb_problem%Hext
                call move_alloc( Hext_tmp, gb_problem%Hext )
            endif
        endif
    else if ( gb_problem%solver .eq. MicroMagSolverDynamic ) then
        !Simply do a time evolution as specified in the problem
        nt_Hext = 1
    endif

    !The thermal prefactor is read by updateThermalField, for every solver type, and only there:
    !the field is drawn only with includeThermal, so the prefactor is allocated only then.
    if ( allocated(gb_problem%Tfact) ) deallocate( gb_problem%Tfact )
    if (gb_problem%includeThermal) then
        allocate( gb_problem%Tfact(ntot) )
! Calculate the prefactor for the thermal magnetic field
        ! The stochastic field is redrawn once per element of the time array that the ODE driver
        ! actually steps on, and that array is the union of the requested output times t and the
        ! convergence-check times t_conv (see MagTense_ODE_RKSuite, which merges the two with
        ! simple_unique before integrating). Deriving the interval from t alone overestimates it
        ! whenever t_conv contributes times of its own, and the field then decorrelates faster than
        ! the prefactor below assumes, i.e. the system runs at an effective temperature that is too
        ! high by the ratio of the two spacings.
        n_unique_t = nt
        do i_t = 1, size(gb_problem%t_conv)
            is_dup_t = .false.
            do j_t = 1, nt
                if ( gb_problem%t_conv(i_t) .eq. gb_problem%t(j_t) ) then
                    is_dup_t = .true.
                    exit
                endif
            end do
            !Also skip a convergence time that duplicates an earlier convergence time
            if ( .not. is_dup_t ) then
                do j_t = 1, i_t-1
                    if ( gb_problem%t_conv(i_t) .eq. gb_problem%t_conv(j_t) ) then
                        is_dup_t = .true.
                        exit
                    endif
                end do
            endif
            if ( .not. is_dup_t ) n_unique_t = n_unique_t + 1
        end do
        t_step = ( gb_problem%t(nt) - gb_problem%t(1) ) / max( n_unique_t-1, 1 )    ! Timestep [s] (assumed constant)
        gamma = gb_problem%gamma          ! Precession constant of the LL equation [m/(A*s)]
        ! Damping constant of the LL equation [m/(A*s)]. The prefactor is fixed for the whole solve,
        ! so a tabulated damping (alpha0 = 0) is taken at the first time
        alphaLL = alpha( gb_problem%t(1), gb_problem )
        if ( gb_problem%alpha0 .eq. 0 ) then
            if ( any( gb_problem%alpha(:,2) .ne. gb_problem%alpha(1,2) ) ) then
                call displayGUIMessage( 'Thermal field uses the damping at the first time' )
            endif
        endif
        kB = 1.380649 * 1e-23             ! The Boltzmann constant [J/K] (CODATA 2018, exact by definition)

        ! Get cell volumes
        allocate( volCells(ntot) )
        if (gb_problem%grid%gridType /= gridTypeUniform) then
            volCells = gb_problem%grid%abc(:,1) * gb_problem%grid%abc(:,2) * gb_problem%grid%abc(:,3)
        else
            volCells = gb_problem%grid%dx * gb_problem%grid%dy * gb_problem%grid%dz
        end if
        ! Fluctuation-dissipation for the Landau-Lifshitz form that is integrated,
        !   dm/dt = -gamma m x (H + Ht) - alpha m x ( m x (H + Ht) ).
        ! A white field Ht of variance sigma**2 per component diffuses m at the rate
        ! ( gamma**2 + alpha**2 ) sigma**2 dt / 2, while the damping relaxes it with mobility alpha,
        ! so the Boltzmann distribution at T requires
        !   sigma**2 = 2 kB T alpha / ( mu0 ( gamma**2 + alpha**2 ) Ms V dt ).
        ! With the Gilbert parameters, gamma = gamma0/(1+aG**2) and alpha = aG gamma0/(1+aG**2),
        ! alpha / ( gamma**2 + alpha**2 ) = aG / gamma0, which is Brown's result. Unlike a Gilbert
        ! damping recovered from alpha and gamma, it holds for any alpha/gamma, including gamma = 0.
        if ( gamma**2 + alphaLL**2 .gt. 0.0_DP ) then
            gb_problem%Tfact = sqrt( 2*kB * gb_problem%temperature * alphaLL &
                                     / ( mu0 * ( gamma**2 + alphaLL**2 ) * volCells * gb_problem%Ms * t_step ) )
        else
            ! Neither precession nor damping: the field cannot act on m
            gb_problem%Tfact = 0
        endif
        deallocate( volCells )
        !print *, "Finished calculating thermal prefactor"
        !print *, 'Tfact', gb_problem%Tfact(1)   ! Just for debugging
    end if

    !One slot: the field loops move the result of each applied field into gb_solution%M_out before
    !the next field is relaxed, so a slot per field would only hold every saved state a second time
    allocate(M_out(3*ntot,nt,1))
    !The states handed back: every output time of every applied field, or, to save memory, only
    !the last output time of every field or of the last field (saveM). A fields-returning run
    !needs them all.
    if ( gb_problem%useReturnHall .eq. useReturnHallTrue ) gb_problem%saveM = saveMAll
    select case ( gb_problem%saveM )
    case ( saveMFinal )
        allocate(gb_solution%M_out(1,ntot,nt_Hext,3))
    case ( saveMLast )
        allocate(gb_solution%M_out(1,ntot,1,3))
    case default
        gb_problem%saveM = saveMAll
        allocate(gb_solution%M_out(size(gb_problem%t),ntot,nt_Hext,3))
    end select
    if ( allocated(gb_solution%M_avg) ) deallocate( gb_solution%M_avg )
    allocate( gb_solution%M_avg(nt_Hext,3) )
    gb_solution%M_avg = 0.
    !Zero the returned arrays rather than relying on the solve loop to fill them. With
    !dummy_run set that loop is skipped entirely and these were copied out to the caller as
    !whatever happened to be in memory. It also covers the adaptive solver, which fills only
    !the slots it accepts and leaves the tail of M_out untouched.
    M_out = 0.
    gb_solution%M_out = 0.
    !Energies and relaxation diagnostics, one entry per applied field. min_status = -1 marks a field
    !relaxed by the Landau-Lifshitz time integration; the minimizer overwrites it.
    allocate( gb_solution%E_out(nt,nt_Hext,5), gb_solution%n_feval(nt_Hext), gb_solution%min_iter(nt_Hext), &
              gb_solution%min_torque(nt_Hext), gb_solution%min_status(nt_Hext), gb_solution%min_eig(nt_Hext) )
    gb_solution%E_out = 0.
    gb_solution%n_feval = 0
    gb_solution%min_iter = 0
    gb_solution%min_torque = 0.
    gb_solution%min_status = -1
    gb_solution%min_eig = ieee_value( 1.0_DP, ieee_quiet_nan )
    !Allocate the arrays for the different fields
    !Only if these are to be returned are they saved at every time step
    if (gb_problem%useReturnHall .eq. useReturnHallTrue) then
        call displayGUIMessage( 'useReturnHall is True ' )
        allocate(gb_solution%H_exc(size(gb_problem%t),ntot,nt_Hext,3))
        allocate(gb_solution%H_ext(size(gb_problem%t),ntot,nt_Hext,3))
        allocate(gb_solution%H_dem(size(gb_problem%t),ntot,nt_Hext,3))
        allocate(gb_solution%H_ani(size(gb_problem%t),ntot,nt_Hext,3))  
    else
        call displayGUIMessage( 'useReturnHall is False ' )
        allocate(gb_solution%H_exc(1,1,1,3))
        allocate(gb_solution%H_ext(1,1,1,3))
        allocate(gb_solution%H_dem(1,1,1,3))
        allocate(gb_solution%H_ani(1,1,1,3))
        gb_solution%H_exc(:,:,:,:) = 0
        gb_solution%H_ext(:,:,:,:) = 0
        gb_solution%H_dem(:,:,:,:) = 0
        gb_solution%H_ani(:,:,:,:) = 0
    endif

    ! Everything before this boundary is one-time solver initialization. The
    ! timed evaluation phase contains the actual ODE solve and all effective
    ! field evaluations, but excludes construction of the dense tensor/FMM plan.
    call system_clock(count=eval_start)
    initialization_seconds = real(eval_start - full_start, DP) / real(clock_rate, DP)
    write(prog_str,'(A,F12.6,A)') 'Initialization took: ', initialization_seconds, ' seconds'
    call displayGUIMessage(trim(prog_str))

    !loop over the range of applied fields
    if ( gb_problem%dummy_run .eq. 1) then
       call displayGUIMessage( 'Performing dummy run - skipping time evolution ' )
       eval_end = eval_start
    else 

        !CALL SYSTEM_CLOCK(c1)
    if (gb_problem%adaptiveHext) call checkAdaptiveHextInput()

    !$omp parallel default(shared)
    !$omp master
        
      if (gb_problem%adaptiveHext) then
          n_reject_max = max(100, 10 * gb_problem%maxHextSteps)
          call SolveAdaptiveHextLoop(fct, fct_thermal, cb_fct, M_out, ntot, nt, n_reject_max)
      else
          call SolveFixedHextLoop(fct, fct_thermal, cb_fct, M_out, ntot, nt, nt_Hext)
      endif

      !$omp end master
      !$omp end parallel

      if (gb_problem%adaptiveHext) then
          nt_Hext = gb_problem%nHextAccepted
      endif

      call system_clock(count=eval_end)


      !clean up
      if (allocated(crossX)) deallocate(crossX)
      if (allocated(crossY)) deallocate(crossY)
      if (allocated(crossZ)) deallocate(crossZ)
      if (allocated(HeffX)) deallocate(HeffX)
      if (allocated(HeffY)) deallocate(HeffY)
      if (allocated(HeffZ)) deallocate(HeffZ)
      if (allocated(HeffX2)) deallocate(HeffX2)
      if (allocated(HeffY2)) deallocate(HeffY2)
      if (allocated(HeffZ2)) deallocate(HeffZ2)
      if (allocated(M_out)) deallocate(M_out)
      
      !clean up
      if (gb_problem%CV > 0) then
          deallocate(gb_solution%u1, gb_solution%u2, gb_solution%u3, gb_solution%u4, gb_solution%u5, gb_solution%u6)
      endif
      
      !clean-up. The descriptor only exists for the FFT demag approximations
      if ( associated(gb_problem%desc_hndl_FFT_M_H) ) stat = DftiFreeDescriptor(gb_problem%desc_hndl_FFT_M_H)
  end if

    evaluation_seconds = real(eval_end - eval_start, DP) / real(clock_rate, DP)
    full_seconds = initialization_seconds + evaluation_seconds
    if (initialization_seconds > tiny(1.0_DP)) then
        evaluation_initialization_ratio = evaluation_seconds / initialization_seconds
    else
        evaluation_initialization_ratio = 0.0_DP
    end if

    call displayGUIMessage('Finished simulation:')
    write(prog_str,'(A,F12.6,A)') 'Full time: ', full_seconds, ' seconds'
    call displayGUIMessage(trim(prog_str))
    write(prog_str,'(A,F12.6,A)') 'Evaluation time: ', evaluation_seconds, ' seconds'
    call displayGUIMessage(trim(prog_str))
    write(prog_str,'(A,F12.6,A)') 'Initialization time: ', initialization_seconds, ' seconds'
    call displayGUIMessage(trim(prog_str))
    write(prog_str,'(A,F12.6)') 'Eval/init ratio: ', evaluation_initialization_ratio
    call displayGUIMessage(trim(prog_str))

#if USE_CDFMM
    call destroyDipFmm()
#endif

    !The cell volumes are cached by computeEnergies for the grid of this solve; the next solve in the
    !same process may use another grid
    if ( allocated(gb_cellVol) ) deallocate( gb_cellVol )
    if ( allocated(gb_metric_w) ) deallocate( gb_metric_w )
    gb_abort_dM = 0.0_DP

    !The FFT kernel of the demag convolution, if one was built
    call freeDemagConvolution( gb_demagConv ) ! edit by Juliane, jbjbu@dtu.dk

    #if USE_CUDA
      if ( gb_problem%useCuda .eq. useCudaTrue ) then
          call cudaDestroy()
      endif
      if ( gb_exch_gpu ) call cudaExchangeDestroy()
      if ( gb_demag_gpu ) call cudaDemagConvDestroy()
    #endif
    gb_demag_gpu = .false.
    gb_exch_gpu = .false.
    gb_dmi_gpu = .false.
    !sol and prob hold the final state already; the module must not reach them after the return
    nullify( gb_solution, gb_problem )


    call trace%end( "SolveLandauLifshitzEquation", itimer=itimer, verbose=1 )
    end subroutine SolveLandauLifshitzEquation


    subroutine SolveFixedHextLoop(fct, fct_thermal, cb_fct, M_out, ntot, nt, nt_Hext)
    procedure(dydt_fct), pointer :: fct
    procedure(no_argument_fct), pointer :: fct_thermal
    procedure(callback_fct),pointer :: cb_fct
    real(DP),dimension(:,:,:),intent(inout) :: M_out
    integer,intent(in) :: ntot, nt, nt_Hext
    integer :: i
    character*(100) :: prog_str

      call predictorReset()
      do i=1,nt_Hext
          !Applied field
          gb_solution%HextInd = i
          !Secant predictor: extrapolate the two previous equilibria to this field (no-op unless enabled)
          call predictorStart( gb_problem%Hext(i,2:4), gb_problem%m0, ntot )

          if (gb_problem%solver .eq. MicroMagSolverExplicit .or. gb_problem%solver .eq. MicroMagSolverMinimizer) then
              write(prog_str,'(A20, I5, A8, I5, A6, F6.2, A7)') 'External Field nr.: ', i, ' out of ', nt_Hext, ' i.e. ', real(i)/real(nt_Hext)*100,'% done'
              call displayGUIMessage( trim(prog_str) )
          endif

          ! This is where the equilibrium at the current field is found, either by integrating the LLG
          ! equation in time or by the energy minimizer - see relaxAtField.
          ! For the time integration: fct is a pointer to the dmdt_fct function which returns time derivatives of the normalised magnetic moments
          ! With m0 as initial condition, integrate from t(1) to t(nt) with effective field updated at each time coordinate t, then store result in t_out and M_out.
          ! t_conv is time coordinates where convergence is tested when computing equilibrium structure (explicit solver rather than dynamic). Also included in t_out.
          ! When thermal noise is included (includeThermal = .true.) the magnetisation is normalised each timestep to prevent thermal drift
          call relaxAtField( fct, fct_thermal, cb_fct, M_out(:,:,1), ntot, nt, i )

          !The initial state of the next solution is the previous solution result
          gb_problem%m0 = M_out(:,nt,1)
          call predictorRecord( gb_problem%Hext(i,2:4), M_out(:,nt,1), gb_solution%min_status(i), ntot )

          !Store the solution
          call storeFieldState( M_out(:,:,1), ntot, nt, i )

          call StoreHeffComponents ( gb_problem, gb_solution, M_out(:,:,1) )
      enddo

      gb_problem%nHextAccepted = nt_Hext
    end subroutine SolveFixedHextLoop

    !>-----------------------------------------
    !> Checks the input of the adaptive hysteresis loop. Called before the parallel region of the
    !> field loop, since abortMagTense must not be called from inside a parallel region.
    !>-----------------------------------------
    subroutine checkAdaptiveHextInput()

      if (gb_problem%maxHextSteps <= 0) then
          call abortMagTense( 'Adaptive hysteresis requires maxHextSteps > 0' )
      endif
      if (gb_problem%dH_initial <= 0.0_DP .or. gb_problem%dH_min <= 0.0_DP .or. gb_problem%dH_max <= 0.0_DP) then
          call abortMagTense( 'Adaptive hysteresis requires positive dH_initial, dH_min and dH_max' )
      endif
      if (gb_problem%dH_min > gb_problem%dH_max) then
          call abortMagTense( 'Adaptive hysteresis requires dH_min <= dH_max' )
      endif
      if (gb_problem%dH_grow <= 1.0_DP .or. gb_problem%dH_shrink <= 0.0_DP .or. gb_problem%dH_shrink >= 1.0_DP) then
          call abortMagTense( 'Adaptive hysteresis requires dH_grow > 1 and 0 < dH_shrink < 1 (per-step limits of the step change)' )
      endif
      if (sqrt(sum((gb_problem%H_end - gb_problem%H_start)**2)) <= tiny(1.0_DP)) then
          call abortMagTense( 'Adaptive hysteresis requires H_start and H_end to differ' )
      endif

    end subroutine checkAdaptiveHextInput


    subroutine SolveAdaptiveHextLoop(fct, fct_thermal, cb_fct, M_out, ntot, nt, n_reject_max)
    !>-----------------------------------------
    !> Adaptive stepping of the applied field from H_start to H_end. Every trial step is a full
    !> relaxation from the last accepted equilibrium; the change of the moment-weighted mean
    !> magnetisation dM = |<m>_trial - <m>_accepted|, <m> = sum_i Ms_i V_i m_i / sum_i Ms_i V_i,
    !> decides whether the trial is accepted and how long the next step is (target tracking):
    !>
    !>   - the minimizer abandons a trial above dH_min as soon as its mean has moved by
    !>     dM_abort x dM_reject (short-circuit, status 3), and the trial is rejected like a dM
    !>     rejection, without relaxing it to the end or through the LL fallback first;
    !>   - reject and bisect towards the accepted state when dM > dM_reject, when the mean
    !>     magnetisation along the sweep changes sign and the step is above switch_refine_dH, or when
    !>     the minimizer did not converge (status 2); nothing is rejected once dH is at dH_min, so a
    !>     switching event is resolved to dH_min and accepted there;
    !>   - the rejected trial of a switching event is kept as a bracket: the step never passes the
    !>     field that is known to have switched, the refinement ends as soon as the bracket is dH_min
    !>     wide, and the step length from before the switch is restored right after it;
    !>   - after an acceptance the step is scaled by 0.9 dM_target / dM, clamped per step to
    !>     [dH_shrink, dH_grow], floored at dH_min and capped at dH_max;
    !>   - an approaching instability shortens the step before dM shows it: for the minimizer the
    !>     lowest Hessian eigenvalue (min_saddle_check = 2), once it has fallen below half its maximum
    !>     on the current branch, is extrapolated as lambda^2 linear in the field (the saddle-node law)
    !>     and the step is capped at 0.9 of the predicted distance; for the time integration a 3x jump
    !>     of the field evaluations of a relaxation halves the next step;
    !>   - a field the minimizer accepted while stuck within min_stall_mult * min_tol (min_status 4)
    !>     counts as converged, and the next step is capped at min_stall_dH_factor times the last one;
    !>   - a time integration that ran out of its window (min_status -2) is accepted and flagged, not
    !>     retried: the slow relaxation is a property of the field, not of the step, and a retry costs
    !>     another full window (tested: it doubled the cost and left more fields unconverged).
    !>
    !> dM_min is not used by this controller and is kept only for interface compatibility.
    !>-----------------------------------------
    procedure(dydt_fct), pointer :: fct
    procedure(no_argument_fct), pointer :: fct_thermal
    procedure(callback_fct),pointer :: cb_fct
    real(DP),dimension(:,:,:),intent(inout) :: M_out
    integer,intent(in) :: ntot, nt, n_reject_max
    integer :: i_acc, i_trial, n_reject, n_reject_total
    real(DP) :: H_delta(3), H_dir(3), H_current(3), H_trial(3), H_remaining(3)
    real(DP) :: H_distance, remaining_distance, dH, dH_initial, dH_step, dH_initial_T, dH_T, dH_step_T, dM, m_parallel_before, m_parallel_trial
    !The last accepted state. The state before a trial is the same state, and the trial is read
    !where relaxAtField left it, in the last column of M_out: neither is copied.
    real(DP),dimension(:),allocatable :: m_accepted
logical :: reject_step, reached_end, sign_change, switch_reject, nonconv_reject, trial_converged, switched, short_circuit
    real(DP) :: bracket_dH, dH_pre_switch, factor, lam_prev, lam_acc, lam_max, s_prev, s_acc, slope, d_sw, nfev_prev
    integer :: n_rej_dM, n_rej_sign, n_rej_conv, n_floor_accept, n_unconverged_acc, n_rej_abort, n_stall_acc
    real(DP), parameter :: ctrl_safety = 0.9_DP       !>Aim slightly below dM_target
    real(DP), parameter :: ctrl_exponent = 1.0_DP     !>dM is about linear in dH between switching events
    real(DP), parameter :: ind_fraction = 0.9_DP      !>Fraction of the predicted distance to the instability the step may take
    real(DP), parameter :: ind_gate = 0.5_DP          !>The eigenvalue must have fallen to this fraction of its branch maximum first
    real(DP), parameter :: ll_cost_ratio = 3.0_DP     !>Relaxation-cost jump that halves the step for the time integration
    real(DP), parameter :: bracket_void = 0.25_DP     !>A bracket narrower than this fraction of dH_min is dropped
    character*(256) :: prog_str

      !The input was validated by checkAdaptiveHextInput before the parallel region was entered
      H_delta = gb_problem%H_end - gb_problem%H_start
      H_distance = sqrt(sum(H_delta**2))

      H_dir = H_delta / H_distance
      H_current = gb_problem%H_start
      dH_initial = gb_problem%dH_initial
      dH = dH_initial
      allocate(m_accepted(3*ntot))
m_accepted = gb_problem%m0
      call setMetricWeights( ntot )
      gb_abort_dM = 0.0_DP

      ! Relax the starting state at H_start and store it in the first slot. Every trial step's dM is
      ! measured against the last accepted state, so that state has to be an equilibrium: an m0 far
      ! from equilibrium at H_start (e.g. m0 along a field well away from the easy axis, below the
      ! anisotropy field) makes the first step look like a switch, is rejected down to dH_min and
      ! leaves the rest of the sweep there. Relaxing an m0 that is already an equilibrium is cheap.
      i_acc = 1
      gb_solution%HextInd = i_acc
      gb_problem%Hext(i_acc,1) = 0.0_DP
      gb_problem%Hext(i_acc,2:4) = H_current
      gb_problem%m0 = m_accepted
      write(prog_str,'(A,3F10.6)') 'Relaxing at H_start, mu0 H [T] = ', mu0*H_current(1), mu0*H_current(2), mu0*H_current(3)
      call displayGUIMessage( trim(prog_str) )

      call predictorReset()
      call relaxAtField( fct, fct_thermal, cb_fct, M_out(:,:,1), ntot, nt, i_acc )

      m_accepted = M_out(:,nt,1)
      gb_problem%m0 = m_accepted
      call predictorRecord( H_current, m_accepted, gb_solution%min_status(i_acc), ntot )
      call storeFieldState( M_out(:,:,1), ntot, nt, i_acc )
      call StoreHeffComponents ( gb_problem, gb_solution, M_out(:,:,1) )

      n_reject = 0
      n_reject_total = 0
      reached_end = .false.
      bracket_dH = -1.0_DP
      dH_pre_switch = -1.0_DP
      lam_prev = -1.0_DP
      lam_max = -1.0_DP
      s_prev = 0.0_DP
      nfev_prev = real(gb_solution%n_feval(i_acc), DP)
      n_rej_dM = 0
      n_rej_abort = 0
      n_rej_sign = 0
      n_rej_conv = 0
      n_floor_accept = 0
      n_unconverged_acc = 0
      n_stall_acc = 0

      do while (.not. reached_end .and. i_acc < gb_problem%maxHextSteps + 1)
          remaining_distance = dot_product(gb_problem%H_end - H_current, H_dir)
          if (remaining_distance <= max(1.0e-12_DP * H_distance, tiny(1.0_DP))) exit

          i_trial = i_acc + 1
          !Inside the bracket of a switching event the step never passes the field that is known to
          !have switched; once the bracket is dH_min wide (or narrower) the trial lands on it and is
          !accepted there, which ends the refinement without a further rejected relaxation.
          if (bracket_dH > 0.0_DP) then
              if (bracket_dH < bracket_void * gb_problem%dH_min) then
                  !The trial that defined the bracket switched, but the states accepted since then did
                  !not, and the bracket has shrunk below anything the sweep can resolve: the switch was a
                  !path effect of the larger step. Drop the bracket rather than step by a sliver.
                  bracket_dH = -1.0_DP
                  dH_pre_switch = -1.0_DP
              else
                  dH = min(dH, bracket_dH)
              endif
          endif
          H_trial = H_current + min(dH, remaining_distance) * H_dir
          if (remaining_distance <= dH) H_trial = gb_problem%H_end
          dH_step = sqrt(sum((H_trial - H_current)**2))
          dH_initial_T = mu0 * dH_initial
          dH_T = mu0 * dH
          dH_step_T = mu0 * dH_step

          gb_problem%m0 = m_accepted
!Secant predictor from the accepted history (a rejected trial leaves the history alone,
          !so the retry with a smaller dH gets a proportionally smaller extrapolation)
          call predictorStart( H_trial, gb_problem%m0, ntot )
          gb_solution%HextInd = i_trial
          gb_problem%Hext(i_trial,1) = 0.0_DP
          gb_problem%Hext(i_trial,2:4) = H_trial

          if (n_reject == 0) then
              write(prog_str,'(A31,I5,A10,F8.2,A7)') 'Adaptive External Field nr.: ', i_trial, '   progress ', real(100.0_DP*dot_product(H_trial - gb_problem%H_start, H_dir)/H_distance, DP), '% done'
              call displayGUIMessage( trim(prog_str) )
              write(prog_str,'(A22,3F10.6,A2)') '      mu0 H [T] = ', mu0*H_trial(1), mu0*H_trial(2), mu0*H_trial(3), ' '
              call displayGUIMessage( trim(prog_str) )
              write(prog_str,'(A27,F10.6,A9,F10.6,A13,F10.6)') '      dH_initial [T] = ', dH_initial_T, ' dH [T] = ', dH_T, ' actual [T] = ', dH_step_T
              call displayGUIMessage( trim(prog_str) )
          endif

          !Short-circuit: a trial that can still be rejected (dH above the floor) is abandoned by the
          !minimizer as soon as its mean has moved by dM_abort x dM_reject, before it is relaxed to the
          !end or through the LL fallback. At dH_min nothing is rejected, so it relaxes in full there.
          if (gb_problem%solver .eq. MicroMagSolverMinimizer .and. gb_problem%dM_abort > 0.0_DP .and. &
              dH > gb_problem%dH_min) then
              gb_abort_dM = gb_problem%dM_abort * gb_problem%dM_reject
              gb_abort_ref = weightedMeanMagnetisation(m_accepted, ntot)
else
              gb_abort_dM = 0.0_DP
          endif

          call relaxAtField( fct, fct_thermal, cb_fct, M_out(:,:,1), ntot, nt, i_trial )
          gb_abort_dM = 0.0_DP

          dM = adaptiveStepMetric(m_accepted, M_out(:,nt,1), ntot)

          m_parallel_before = meanMagnetisationAlongField(m_accepted, ntot, H_dir)
          m_parallel_trial = meanMagnetisationAlongField(M_out(:,nt,1), ntot, H_dir)
sign_change = m_parallel_before * m_parallel_trial < 0.0_DP
          short_circuit = (gb_solution%min_status(i_trial) == 3)
          trial_converged = (gb_solution%min_status(i_trial) /= 2 .and. gb_solution%min_status(i_trial) /= -2 &
                             .and. .not. short_circuit)

          !----- accept or reject the trial -----
          reject_step = .false.
          switch_reject = .false.
          nonconv_reject = .false.
          if (dM > gb_problem%dM_reject .and. dH > gb_problem%dH_min) reject_step = .true.
          !An abandoned trial is a large change by construction (it is only armed above dH_min)
          if (short_circuit) reject_step = .true.
          if (gb_problem%use_switch_refine) then
              if (sign_change .and. dH > gb_problem%switch_refine_dH .and. dH > gb_problem%dH_min) then
                  reject_step = .true.
                  switch_reject = .true.
              endif
          endif
          if (gb_solution%min_status(i_trial) == 2 .and. .not. reject_step .and. dH > gb_problem%dH_min) then
              reject_step = .true.
              nonconv_reject = .true.
          endif

          if (reject_step) then
              if (n_reject > 0 .and. dH <= gb_problem%dH_min) then
                  reject_step = .false.
              else
                  if (nonconv_reject) then
                      n_rej_conv = n_rej_conv + 1
                      call displayGUIMessage('   Relaxation did not converge; retrying with a smaller field step')
                  else
                      !The trial switched: keep it as the far end of the bracket and remember the step
                      !length to return to once the switch has been accepted
                      if (bracket_dH < 0.0_DP) dH_pre_switch = dH
                      bracket_dH = dH_step
                      if (short_circuit) then
                          n_rej_abort = n_rej_abort + 1
                      else if (switch_reject) then
                          n_rej_sign = n_rej_sign + 1
                      else
                          n_rej_dM = n_rej_dM + 1
                      endif
                  endif
                  !Bisect towards the accepted state
                  dH = max(0.5_DP * dH, gb_problem%dH_min)
                  dH_T = mu0 * dH
                  write(prog_str,'(A27,F10.6,A4)') '   Retrying with lower dH = ', dH_T, ' T'
                  call displayGUIMessage( trim(prog_str) )
              endif
          endif

          if (reject_step) then
              gb_problem%m0 = m_accepted
n_reject = n_reject + 1
              n_reject_total = n_reject_total + 1
              if (n_reject_total > n_reject_max) then
                  call displayGUIMessage('Adaptive hysteresis stopped after too many rejected field steps')
                  error stop 'Adaptive hysteresis stopped after too many rejected field steps'
              endif
              cycle
          endif

          !----- accept -----
          if (dM > gb_problem%dM_reject .and. dH <= gb_problem%dH_min) then
              call displayGUIMessage('Adaptive hysteresis accepting a large magnetisation change at dH_min')
              n_floor_accept = n_floor_accept + 1
          endif
          if (.not. trial_converged) then
              n_unconverged_acc = n_unconverged_acc + 1
              call displayGUIMessage('Adaptive hysteresis accepting a field whose relaxation did not converge')
          endif
          nfev_prev = real(gb_solution%n_feval(i_acc), DP)

          i_acc = i_trial
          n_reject = 0
          H_current = H_trial
          m_accepted = M_out(:,nt,1)
          gb_problem%m0 = m_accepted
call predictorRecord( H_current, m_accepted, gb_solution%min_status(i_trial), ntot )
          gb_solution%HextInd = i_acc
          gb_problem%Hext(i_acc,1) = 0.0_DP
          gb_problem%Hext(i_acc,2:4) = H_current

          call storeFieldState( M_out(:,:,1), ntot, nt, i_acc )

          call StoreHeffComponents ( gb_problem, gb_solution, M_out(:,:,1) )

          H_remaining = gb_problem%H_end - H_current
          reached_end = sqrt(sum(H_remaining**2)) <= max(1.0e-10_DP * H_distance, 1.0e-9_DP)

          !----- step control for the next trial -----
          !A switching event (dM above dM_reject accepted at the floor, or the trial that landed on
          !the bracket end) restores the pre-switch step; otherwise the step is scaled towards
          !dM_target, clamped to [dH_shrink, dH_grow] per step, floored at dH_min and capped at dH_max.
          switched = (dM > gb_problem%dM_reject) .or. sign_change
          s_acc = dot_product(H_current - gb_problem%H_start, H_dir)
          if (switched) then
              if (dH_pre_switch > 0.0_DP) then
                  dH = min(max(dH_pre_switch, gb_problem%dH_min), gb_problem%dH_max)
              else
                  dH = min(dH * gb_problem%dH_grow, gb_problem%dH_max)
              endif
              bracket_dH = -1.0_DP
              dH_pre_switch = -1.0_DP
              lam_prev = -1.0_DP
              lam_max = -1.0_DP
          else
              if (bracket_dH > 0.0_DP) then
                  bracket_dH = bracket_dH - dH_step
                  !Landed on (or past) the far end without switching: the bracket is void
                  if (bracket_dH <= bracket_void * gb_problem%dH_min) then
                      bracket_dH = -1.0_DP
                      dH_pre_switch = -1.0_DP
                  endif
              endif
              if (dM > 0.0_DP) then
                  factor = (ctrl_safety * gb_problem%dM_target / dM)**ctrl_exponent
              else
                  factor = gb_problem%dH_grow
              endif
              factor = min(max(factor, gb_problem%dH_shrink), gb_problem%dH_grow)
              !Time integration: a jump in the relaxation cost means the state is approaching an
              !instability (critical slowing down) before the mean magnetisation shows it
              if (gb_problem%solver .ne. MicroMagSolverMinimizer .and. nfev_prev > 0.0_DP) then
                  if (real(gb_solution%n_feval(i_acc), DP) > ll_cost_ratio * nfev_prev) factor = min(factor, 0.5_DP)
              endif
              dH = min(max(dH * factor, gb_problem%dH_min), gb_problem%dH_max)
              !Minimizer: the lowest Hessian eigenvalue goes to zero at the switching field as
              !sqrt(H_sw - H), so lambda^2 extrapolated linearly from the last two accepted states on
              !this branch predicts the distance to the instability; keep the step inside it
              lam_acc = gb_solution%min_eig(i_acc)
              if (gb_problem%solver .eq. MicroMagSolverMinimizer .and. gb_solution%min_status(i_acc) == 0 .and. &
                  ieee_is_finite(lam_acc)) then
                  lam_max = max(lam_max, lam_acc)
                  !Far from the instability the eigenvalue decays roughly exponentially with the field
                  !and the linear extrapolation of lambda^2 predicts the switch far too early; only once
                  !it has fallen well below its maximum on this branch is the sqrt law a fair model
                  if (lam_acc > 0.0_DP .and. lam_prev > 0.0_DP .and. s_acc > s_prev .and. lam_acc < ind_gate * lam_max) then
                      slope = (lam_prev**2 - lam_acc**2) / (s_acc - s_prev)
                      if (slope > 0.0_DP) then
                          d_sw = lam_acc**2 / slope
                          if (ind_fraction * d_sw < dH) then
                              dH = max(ind_fraction * d_sw, gb_problem%dH_min)
                              write(prog_str,'(A,F10.6,A,F10.6,A)') '   Instability predicted ', mu0*d_sw, ' T ahead; dH capped to ', mu0*dH, ' T'
                              call displayGUIMessage( trim(prog_str) )
                          endif
                      endif
                  endif
                  lam_prev = merge(lam_acc, -1.0_DP, lam_acc > 0.0_DP)
              else
                  lam_prev = -1.0_DP
                  lam_max = -1.0_DP
              endif
          endif
          !A field accepted while the minimizer was stuck (status 4) is a hint that the next step is
          !too long for it: cap the next step at min_stall_dH_factor times the one just taken
          if (gb_problem%solver .eq. MicroMagSolverMinimizer .and. gb_solution%min_status(i_acc) == 4) then
              n_stall_acc = n_stall_acc + 1
              if (gb_problem%min_stall_dH_factor * dH_step < dH) then
                  dH = max(gb_problem%min_stall_dH_factor * dH_step, gb_problem%dH_min)
                  write(prog_str,'(A,F10.6,A)') '   Minimizer was stuck at this field; next dH capped to ', mu0*dH, ' T'
                  call displayGUIMessage( trim(prog_str) )
              endif
          endif
          s_prev = s_acc
      enddo

      gb_problem%nHextAccepted = i_acc
      gb_abort_dM = 0.0_DP
      write(prog_str,'(A,I5,A,I4,A,I4,A,I4,A,I4,A,I4,A,I4,A,I4)') 'Adaptive hysteresis summary: accepted ', i_acc, &
          ', rejected (dM) ', n_rej_dM, ', rejected (short-circuit) ', n_rej_abort, ', rejected (sign change) ', n_rej_sign, &
          ', rejected (not converged) ', n_rej_conv, ', switches accepted at dH_min ', n_floor_accept, &
          ', accepted without convergence ', n_unconverged_acc, ', accepted while stuck ', n_stall_acc
      call displayGUIMessage( trim(prog_str) )
      if (.not. reached_end) then
          call displayGUIMessage('Adaptive hysteresis reached maxHextSteps before H_end')
      endif
      deallocate(m_accepted)
end subroutine SolveAdaptiveHextLoop

    !>-----------------------------------------
    !> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> Secant predictor for the applied-field stepping (problem%min_predictor). The equilibrium
    !> changes smoothly with the applied field between switching events, so the start state of
    !> the next field is extrapolated from the two previous equilibria,
    !>     m_start = normalize( m1 + r (m1 - m2) ),   r = (H - H1).(H1 - H2) / |H1 - H2|^2,
    !> which is exact for a linear dependence and costs no field evaluation. The first step of
    !> the minimizer is then taken with the step length the previous field ended with, since a
    !> fixed first rotation overshoots a start that is already close (see minimizeAtField). The ratio r takes
    !> care of non-uniform (adaptive) steps and of a reversal of the sweep direction. The
    !> extrapolation is skipped, and the previous equilibrium used as before, when the history
    !> holds fewer than two converged states, when |r| exceeds pred_ratio_max, or when a cell
    !> would be displaced by more than pred_dm_max - the last two mean that the previous step
    !> was a switching event, which must not be extrapolated. Only the minimizer uses it; the
    !> history is reset at the start of every field loop and whenever a relaxation did not
    !> converge.
    !>-----------------------------------------
    subroutine predictorReset()
        pred_n = 0
        pred_tau = 0.0_DP
        if ( allocated(pred_u) ) deallocate( pred_u )
    end subroutine predictorReset

    !> Records the converged equilibrium m at the applied field H (status 0, 1 or 4, the last
    !> accepted within the stall band); anything else empties the history.
    subroutine predictorRecord( H, m, status, ntot )
    real(DP),dimension(3),intent(in) :: H
    real(DP),dimension(:),intent(in) :: m
    integer,intent(in) :: status, ntot
        if ( gb_problem%min_predictor .eq. 0 .or. gb_problem%solver .ne. MicroMagSolverMinimizer ) return
        if ( status .lt. 0 .or. ( status .gt. 1 .and. status .ne. 4 ) ) then
            pred_n = 0
            return
        endif
        if ( .not. allocated(pred_m1) ) allocate( pred_m1(3*ntot), pred_m2(3*ntot) )
        if ( size(pred_m1) .ne. 3*ntot ) then
            deallocate( pred_m1, pred_m2 )
            allocate( pred_m1(3*ntot), pred_m2(3*ntot) )
            pred_n = 0
        endif
        if ( pred_n .ge. 1 ) then
            pred_m2 = pred_m1
            pred_H2 = pred_H1
        endif
        pred_m1 = m
        pred_H1 = H
        pred_n = min( pred_n + 1, 2 )
    end subroutine predictorRecord

    !> Overwrites m0 with the extrapolated start state for the applied field H when the history
    !> allows it, and leaves it alone otherwise.
    subroutine predictorStart( H, m0, ntot )
    real(DP),dimension(3),intent(in) :: H
    real(DP),dimension(:),intent(inout) :: m0
    integer,intent(in) :: ntot
    real(DP) :: dH2, r, dm_max, nrm
    integer :: i
    character*(256) :: prog_str
        if ( gb_problem%min_predictor .eq. 0 .or. gb_problem%solver .ne. MicroMagSolverMinimizer ) return
        if ( pred_n .lt. 2 ) return
        dH2 = sum( (pred_H1 - pred_H2)**2 )
        if ( dH2 .le. tiny(1.0_DP) ) return
        r = dot_product( H - pred_H1, pred_H1 - pred_H2 ) / dH2
        if ( abs(r) .gt. pred_ratio_max ) return
        dm_max = 0.0_DP
        do i = 1, ntot
            dm_max = max( dm_max, (pred_m1(i) - pred_m2(i))**2 + (pred_m1(ntot+i) - pred_m2(ntot+i))**2 &
                                  + (pred_m1(2*ntot+i) - pred_m2(2*ntot+i))**2 )
        enddo
        dm_max = abs(r) * sqrt( dm_max )
        if ( dm_max .gt. pred_dm_max ) then
            write(prog_str,'(A,F6.3,A)') 'Predictor skipped: largest cell displacement ', dm_max, ' (switching)'
            call displayGUIMessage( trim(prog_str) )
            return
        endif
        m0 = pred_m1 + r * ( pred_m1 - pred_m2 )
        do i = 1, ntot
            nrm = sqrt( m0(i)**2 + m0(ntot+i)**2 + m0(2*ntot+i)**2 )
            if ( nrm .gt. tiny(1.0_DP) ) then
                m0(i) = m0(i) / nrm
                m0(ntot+i) = m0(ntot+i) / nrm
                m0(2*ntot+i) = m0(2*ntot+i) / nrm
            else
                m0(i) = pred_m1(i)
                m0(ntot+i) = pred_m1(ntot+i)
                m0(2*ntot+i) = pred_m1(2*ntot+i)
            endif
        enddo
    end subroutine predictorStart

    !> The magnetic moment per unit total moment of every cell, Ms_i V_i / sum_j Ms_j V_j, the weight
    !> of the cell in the mean magnetisation the adaptive loop works with. A plain average over the
    !> cells would weigh a cell by its count: on a refined (octree) mesh the small tiles of the
    !> refined regions would dominate, and a soft phase of low Ms would count as much as the
    !> material that carries the moment. On a uniform grid of one material both are the same.
    subroutine setMetricWeights( ntot )
    integer,intent(in) :: ntot
    real(DP) :: total
      if ( .not. allocated(gb_cellVol) ) then
          allocate( gb_cellVol(ntot) )
          call cellVolumes( gb_problem, gb_solution, gb_cellVol )
      endif
      if ( allocated(gb_metric_w) ) deallocate( gb_metric_w )
      allocate( gb_metric_w(ntot) )
      gb_metric_w = abs(gb_problem%Ms) * gb_cellVol
      total = sum( gb_metric_w )
      if ( total > 0.0_DP ) then
          gb_metric_w = gb_metric_w / total
      else
          gb_metric_w = 1.0_DP / real(ntot, DP)
      endif
    end subroutine setMetricWeights

    !> Moment-weighted mean magnetisation <m> = sum_i w_i m_i (see setMetricWeights)
    function weightedMeanMagnetisation(m, ntot) result(M_mean)
    real(DP),dimension(:),intent(in) :: m
    integer,intent(in) :: ntot
    real(DP) :: M_mean(3)
      M_mean(1) = sum(gb_metric_w * m(1:ntot))
      M_mean(2) = sum(gb_metric_w * m(ntot+1:2*ntot))
      M_mean(3) = sum(gb_metric_w * m(2*ntot+1:3*ntot))
    end function weightedMeanMagnetisation

    !> dM = |<m>_trial - <m>_before| with the moment-weighted mean
    real(DP) function adaptiveStepMetric(m_before, m_trial, ntot) result(dM_rms)
    real(DP),dimension(:),intent(in) :: m_before, m_trial
    integer,intent(in) :: ntot
      dM_rms = sqrt(sum((weightedMeanMagnetisation(m_trial, ntot) - weightedMeanMagnetisation(m_before, ntot))**2))
    end function adaptiveStepMetric

    real(DP) function meanMagnetisationAlongField(m, ntot, H_dir) result(M_parallel)
    real(DP),dimension(:),intent(in) :: m
    integer,intent(in) :: ntot
    real(DP),dimension(3),intent(in) :: H_dir
      M_parallel = dot_product(weightedMeanMagnetisation(m, ntot), H_dir)
    end function meanMagnetisationAlongField
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Defines the function that gives the derivative dmdt that is to be integrated
    !> in the Landau-Lifshitz equation. This function only works on a uniform grid
    !> @param[in] t the time at which the derivative is requested
    !> @param[in] m array size n holding the m_i values corresponding to the time t
    !> @param[inout] dmdt array size n for the derivatives at the time t
    !---------------------------------------------------------------------------    
    subroutine dmdt_fct ( t, m, dmdt )
        !---- inputs/outputs ----
        real(DP),intent(in)              :: t
        real(DP),dimension(:),intent(in) :: m
        real(DP),dimension(:),intent(inout) :: dmdt

        !---- locals ----
        integer :: ntot
        integer, save :: itimer = 0
        call trace%begin( "dmdt_fct", itimer=itimer, verbose=1 )
        !------------------------------------------
        ntot = gb_problem%grid%nx * gb_problem%grid%ny * gb_problem%grid%nz

        !--------------- effective field at m: fills gb_solution%Mx.. and HeffX/Y/Z ------------------
        call computeHeff( t, m )
        if ( .not. allocated(crossX) ) then
            allocate( crossX(ntot), crossY(ntot), crossZ(ntot) )
            allocate( HeffX2(ntot), HeffY2(ntot), HeffZ2(ntot) )
        endif
!-------------------------------------------------------------
        !--------------- precession m x Heff, damping m x (m x Heff), dm/dt -------------
        call llRhs( gb_solution%Mx, gb_solution%My, gb_solution%Mz, HeffX, HeffY, HeffZ, gb_problem%gamma, &
                    alpha( t, gb_problem ), crossX, crossY, crossZ, HeffX2, HeffY2, HeffZ2, dmdt )
        !---------------------------------------------------------------------
        call trace%end("dmdt_fct", itimer=itimer, verbose=1 )
    end subroutine dmdt_fct

    !>-----------------------------------------
    !> Allocates what a field evaluation needs when it does not sum the field terms straight into
    !> the caller's array (see computeHeff): the module array of the effective field, and the
    !> arrays of the applied, the anisotropy and the thermal field in the solution, zeroed. A
    !> minimizer run that only takes the single pass never has them. The module array is
    !> deallocated at the end of SolveLandauLifshitzEquation.
    !>-----------------------------------------
    subroutine ensureWorkArrays( ntot )
        integer,intent(in) :: ntot
        if ( .not. allocated(HeffX) ) allocate( HeffX(ntot), HeffY(ntot), HeffZ(ntot) )
        call ensureFieldArrays( gb_solution, ntot )
    end subroutine ensureWorkArrays

    !>-----------------------------------------
    !> Allocates and zeroes the arrays of the applied, the anisotropy and the thermal field of the
    !> solution, each where it is not allocated yet.
    !>-----------------------------------------
    subroutine ensureFieldArrays( solution, ntot )
        type(MicroMagSolution),intent(inout) :: solution
        integer,intent(in) :: ntot
        if ( .not. allocated(solution%HhX) ) then
            allocate( solution%HhX(ntot), solution%HhY(ntot), solution%HhZ(ntot) )
            solution%HhX(:) = 0.
            solution%HhY(:) = 0.
            solution%HhZ(:) = 0.
            gb_hext_filled_valid = .false.
        endif
        if ( .not. allocated(solution%HkX) ) then
            allocate( solution%HkX(ntot), solution%HkY(ntot), solution%HkZ(ntot) )
            solution%HkX(:) = 0.
            solution%HkY(:) = 0.
            solution%HkZ(:) = 0.
        endif
        if ( .not. allocated(solution%HtX) ) then
            allocate( solution%HtX(ntot), solution%HtY(ntot), solution%HtZ(ntot) )
            solution%HtX(:) = 0.
            solution%HtY(:) = 0.
            solution%HtZ(:) = 0.
        endif
    end subroutine ensureFieldArrays

    !>-----------------------------------------
    !> Whether a field evaluation for the minimizer can sum the field terms into the caller's array
    !> in one pass (fieldSumAndEnergies): a field that is uniform and constant during the
    !> relaxation, no anisotropy or the uniaxial one, and no thermal field or torque terms.
    !>-----------------------------------------
    logical function singlePassField()
        if ( gb_aniso_kind .lt. 0 ) call findAnisotropyKind( gb_problem )
        singlePassField = gb_problem%solver .eq. MicroMagSolverMinimizer .and. gb_aniso_kind .le. 1 &
                .and. .not. gb_problem%includeThermal &
                .and. .not. ( gb_problem%useSOT .or. gb_problem%useSTT .or. gb_problem%useSlonc )
    end function singlePassField

    !>-----------------------------------------
    !> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> Evaluates the effective field at the magnetization m (mx = m(1:ntot), my = m(ntot+1:2*ntot),
    !> mz = m(2*ntot+1:3*ntot)) and time t. Loads m into gb_solution%Mx/My/Mz, updates every field term
    !> (exchange, applied, anisotropy, demagnetization; the thermal field is whatever the last draw left
    !> in HtX/HtY/HtZ) and sums them into the module arrays HeffX/HeffY/HeffZ.
    !> Every field evaluation in the code goes through here - the Landau-Lifshitz right-hand side, the
    !> energy minimizer and the post-processing of the returned fields - and n_feval_count counts the
    !> calls, which is what makes the cost of the two relaxation methods comparable.
    !> With H3 (the minimizer), the effective field is returned there in the layout of m. Where the
    !> problem allows it (see the comment at fused below) the field terms are then summed straight
    !> into H3 in one pass over the cells, which also evaluates the uniaxial anisotropy field and the
    !> energy terms: the per-cell arrays are several times larger than the caches, so the cost of this
    !> routine outside the demagnetization field is the number of passes over them. The applied field
    !> and the anisotropy field arrays of the solution are not filled in that case, and neither is
    !> HeffX/HeffY/HeffZ - they are not even allocated in a run that only comes this way; the
    !> energies are kept for minimizerEnergy.
!> @param[in] t the time, only used by the dynamic solver to interpolate the applied field
    !> @param[in] m the magnetization, size 3*ntot
    !> @param[inout] H3 optional, the effective field, size 3*ntot
    !>-----------------------------------------
    subroutine computeHeff( t, m, H3 )
        real(DP),intent(in)              :: t
        real(DP),dimension(:),intent(in) :: m
        real(DP),dimension(:),intent(inout),optional :: H3

        integer :: ntot
        logical :: fused
        integer, save :: itimer = 0, itimer_wait = 0
        call trace%begin( "computeHeff", itimer=itimer, verbose=1 )
        !------------------------------------------
        ntot = gb_problem%grid%nx * gb_problem%grid%ny * gb_problem%grid%nz

        n_feval_count = n_feval_count + 1
        if ( gb_aniso_kind .lt. 0 ) call findAnisotropyKind( gb_problem )

        !The single pass covers what singlePassField says. Everything else takes the general route
        !below and is copied into H3 at the end.
        fused = .false.
        if ( present(H3) ) fused = singlePassField()
gb_E_fused_valid = .false.
        if ( .not. fused ) call ensureWorkArrays( ntot )

        !------------- Update magnetisation (load from m)-------------
        !The loops over the cells here and in the callers are taskloops (see splitState)
        call splitState( m, gb_solution%Mx, gb_solution%My, gb_solution%Mz )
        !-------------------------------------------------------------

        !------------ add exchange term -----------------------------
        !$omp task untied default(shared)
        call updateExchangeTerms( gb_problem, gb_solution )
        !on the GPU the exchange product has added the DMI field already
        if ( gb_problem%useDMI .and. .not. gb_dmi_gpu ) call addDMIField( gb_problem, gb_solution )
        !$omp end task
        !-------------------------------------------------------------
        if ( .not. fused ) then
        !-------------- add external field ---------------------------
        !$omp task untied default(shared)
        call updateExternalField( gb_problem, gb_solution, t )
        !$omp end task
        !-------------------------------------------------------------
        !-------------- add anisotropy term --------------------------
        !$omp task untied default(shared)
        call updateAnisotropy(  gb_problem, gb_solution )
        !$omp end task
        !-------------------------------------------------------------
        endif
        !-------------- add demagnetization field --------------------
                ! NOTE - we don't run updateDemagfield as a task as this is the most expensive part
                ! instead, we run this on the main thread and then.
#if USE_CDFMM
        if (gb_problem%use_cdfmm) then
          call updateDemagfieldDipFmm(gb_problem, gb_solution)
        else
#endif
        call updateDemagfield( gb_problem, gb_solution )
#if USE_CDFMM
        endif
#endif
        !-------------------------------------------------------------
        !------------------ wait for all task to finish before calculating the effective field and the dm/dt ----------------
        call trace%begin( "dmdt_fct_taskwait", itimer=itimer_wait, verbose=1 )
        !$omp taskwait
        call trace%end( "dmdt_fct_taskwait", itimer=itimer_wait, verbose=1 )
        !--------------------------------------------------------------------------------------------------------------------
        if ( fused ) then
            !--------------- effective field into H3, anisotropy field and energies, in one pass -------------
            if ( .not. allocated(gb_cellVol) ) then
                allocate( gb_cellVol(ntot) )
                call cellVolumes( gb_problem, gb_solution, gb_cellVol )
            endif
            call fieldSumAndEnergies( gb_aniso_kind .eq. 1, gb_problem%Hext(gb_solution%HextInd,2:4), gb_problem%Ms, gb_cellVol, &
                    gb_problem%Kfact, gb_problem%u_ea, gb_solution%Mx, gb_solution%My, gb_solution%Mz, &
                    gb_solution%HjX, gb_solution%HjY, gb_solution%HjZ, gb_solution%HmX, gb_solution%HmY, gb_solution%HmZ, &
                    H3, gb_E_fused )
            gb_E_fused_valid = .true.
            call trace%end("computeHeff", itimer=itimer, verbose=1 )
            return
        endif
        !--------------- combine to get effective field, Heff -------------
        call sumFieldTerms( gb_solution%HhX, gb_solution%HjX, gb_solution%HmX, gb_solution%HkX, gb_solution%HtX, HeffX )
        call sumFieldTerms( gb_solution%HhY, gb_solution%HjY, gb_solution%HmY, gb_solution%HkY, gb_solution%HtY, HeffY )
        call sumFieldTerms( gb_solution%HhZ, gb_solution%HjZ, gb_solution%HmZ, gb_solution%HkZ, gb_solution%HtZ, HeffZ )
        !the spin-orbit torque depends on m and is not one of the returned field terms
        if ( gb_problem%useSOT ) call addSOTField( t )
        !neither is the spin-transfer torque
        if ( gb_problem%useSTT ) call addSTTField( t )
        !nor the Slonczewski torque
        if ( gb_problem%useSlonc ) call addSloncField( t )
        !-------------------------------------------------------------
        if ( present(H3) ) call joinState( HeffX, HeffY, HeffZ, H3 )
        call trace%end("computeHeff", itimer=itimer, verbose=1 )
    end subroutine computeHeff

    !>-----------------------------------------
    !> Sets gb_aniso_kind for the problem: the uniaxial K0, the general expansion or none, with the
    !> same precedence as updateAnisotropy and computeEnergies had when each of them scanned K0 at
    !> every call.
    !>-----------------------------------------
    subroutine findAnisotropyKind( problem )
    type(MicroMagProblem),intent(in) :: problem
    if ( any(problem%K0 .ne. 0) ) then
        gb_aniso_kind = 1
    else if ( allocated(problem%Kfact_arr) ) then
        gb_aniso_kind = 2
    else
        gb_aniso_kind = 0
    endif
    end subroutine findAnisotropyKind

    !>-----------------------------------------
    !> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> Finds the equilibrium magnetization at the applied field with index i_field, starting from
    !> gb_problem%m0, and stores it in M_out_i (3*ntot, nt) in the layout of the ODE driver: the first
    !> column is the starting state and the last column the final state. The method is chosen by the
    !> solver type - the energy minimizer for MicroMagSolverMinimizer and the Landau-Lifshitz time
    !> integration otherwise - and the number of effective-field evaluations spent is accumulated in
    !> gb_solution%n_feval(i_field), so that the two can be compared on the same problem.
    !>-----------------------------------------
    subroutine relaxAtField( fct, fct_thermal, cb_fct, M_out_i, ntot, nt, i_field )
    procedure(dydt_fct), pointer :: fct
    procedure(no_argument_fct), pointer :: fct_thermal
    procedure(callback_fct),pointer :: cb_fct
    real(DP),dimension(:,:),intent(inout) :: M_out_i
    integer,intent(in) :: ntot, nt, i_field
    integer, save :: itimer = 0

    call trace%begin( "relaxAtField", itimer=itimer, verbose=1 )
    n_feval_count = 0

    if ( gb_problem%solver .eq. MicroMagSolverMinimizer ) then
        call minimizeAtField( fct, fct_thermal, cb_fct, M_out_i, ntot, nt, i_field )
    else
        call MagTense_ODE( fct, gb_problem%t, gb_problem%m0, gb_solution%t_out, M_out_i, gb_problem%includeThermal, fct_thermal, cb_fct, &
                gb_problem%setTimeDisplay, gb_problem%tol, gb_problem%thres_value, gb_problem%useCVODE, gb_problem%t_conv, gb_problem%conv_tol )
        !-1: the time integration stopped because its convergence check passed (or no check was
        !configured, in which case the window is all there is); -2: it ran to the end of the window
        !without passing the check. The adaptive loop treats -2 like a rejected step.
        if ( size(gb_problem%t_conv) > 1 .and. gb_problem%conv_tol > 0.0_DP .and. .not. gb_problem%includeThermal ) then
            gb_solution%min_status(i_field) = merge( -1, -2, ode_last_converged )
        else
            gb_solution%min_status(i_field) = -1
        endif
    endif

    !Accumulated rather than assigned: the adaptive hysteresis loop retries a rejected field step under
    !the same index, and the cost of reaching an accepted state includes those retries.
    gb_solution%n_feval(i_field) = gb_solution%n_feval(i_field) + n_feval_count

    call trace%end( "relaxAtField", itimer=itimer, verbose=1 )
    end subroutine relaxAtField

    !>-----------------------------------------
    !> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> Evaluates the energy terms for the magnetization and the field components currently held in
    !> solution, i.e. right after a call to computeHeff. All four are in J:
    !>   E(1) exchange       -1/2 mu0 sum_i Ms_i V_i m_i . H_exc,i
    !>   E(2) external       -    mu0 sum_i Ms_i V_i m_i . H_ext,i
    !>   E(3) demagnetization -1/2 mu0 sum_i Ms_i V_i m_i . H_dem,i
    !>   E(4) anisotropy     the energy density integrated over the cells.
    !>   E(5) DMI            -1/2 sum_i V_i m_i . (A_dmi m)_i, only with splitDMI; the DMI field is part
    !>                       of H_exc, so without splitDMI its energy is in E(1) and E(5) is zero. The
    !>                       sum of the terms is the same either way. The split costs one more sparse
    !>                       product, which the energy minimizer, needing the sum only, does not pay.
    !> The anisotropy term is evaluated from the polynomial rather than from m . H_ani, because the cubic
    !> and general expansions are not single-degree homogeneous polynomials, for which the half-m.H
    !> shortcut does not hold. For the uniaxial term the constant K0 is included, so that E(4) is
    !> K0 V sin^2(theta) >= 0 as in the standard texts; the general expansion carries no such constant
    !> and is exactly the polynomial documented for K0_arr, plus the cubic K1 and K2 terms.
    !>-----------------------------------------
    subroutine computeEnergies( problem, solution, E, splitDMI )
    type(MicroMagProblem),intent(in) :: problem
    type(MicroMagSolution),intent(in) :: solution
    real(DP),dimension(5),intent(out) :: E
    logical,intent(in),optional :: splitDMI
    integer :: ntot, stat
    real(DP),dimension(:),allocatable :: mx, my, mz, e_an, m3, h3
    real(DP) :: e1, e2, e3
    type(MATRIX_DESCR) :: descr
    integer, save :: itimer = 0

    call trace%begin( "computeEnergies", itimer=itimer, verbose=1 )
    ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz

    if ( .not. allocated(gb_cellVol) ) then
        allocate( gb_cellVol(ntot) )
        call cellVolumes( problem, solution, gb_cellVol )
    endif

    !One pass over the cells for the three field energies and the uniaxial anisotropy (taskloop, see
    !computeHeff); the weight of cell i is w = mu0 Ms_i V_i
    call fieldEnergySums( problem%Ms, gb_cellVol, solution%Mx, solution%My, solution%Mz, &
                          solution%HjX, solution%HjY, solution%HjZ, solution%HhX, solution%HhY, solution%HhZ, &
                          solution%HmX, solution%HmY, solution%HmZ, e1, e2, e3 )
    E(1) = -0.5_DP * e1
    E(2) = -e2
    E(3) = -0.5_DP * e3

    !The DMI energy on its own, taken out of the exchange term
    E(5) = 0.0_DP
    if ( present(splitDMI) ) then
        if ( splitDMI .and. problem%useDMI ) then
            descr%type = SPARSE_MATRIX_TYPE_GENERAL
            descr%mode = SPARSE_FILL_MODE_FULL
            descr%diag = SPARSE_DIAG_NON_UNIT
            allocate( m3(3*ntot), h3(3*ntot) )
            m3(1:ntot) = solution%Mx
            m3(ntot+1:2*ntot) = solution%My
            m3(2*ntot+1:3*ntot) = solution%Mz
            stat = mkl_sparse_d_mv ( SPARSE_OPERATION_NON_TRANSPOSE, 1.0_DP, problem%A_dmi, descr, m3, 0.0_DP, h3 )
            E(5) = -0.5_DP * ( sum( gb_cellVol * m3(1:ntot) * h3(1:ntot) ) &
                             + sum( gb_cellVol * m3(ntot+1:2*ntot) * h3(ntot+1:2*ntot) ) &
                             + sum( gb_cellVol * m3(2*ntot+1:3*ntot) * h3(2*ntot+1:3*ntot) ) )
            E(1) = E(1) - E(5)
            deallocate( m3, h3 )
        endif
    endif

    if ( gb_aniso_kind .lt. 0 ) call findAnisotropyKind( problem )
    if ( gb_aniso_kind .eq. 1 ) then
        !Uniaxial: K0 (1 - (u.m)^2) per unit volume
        E(4) = uniaxialEnergySum( gb_cellVol, problem%K0, problem%u_ea, solution%Mx, solution%My, solution%Mz )
    else if ( gb_aniso_kind .eq. 2 ) then
        !General expansion in the local crystal frame. Kfact_arr is K0_arr/(mu0 Ms) with the cubic K1, K2
        !folded in (see ComputeAnisotropyTerm3D), so w * Kfact_arr is the coefficient in J.
        allocate( mx(ntot), my(ntot), mz(ntot), e_an(ntot) )
        mx = problem%CrystalAxis(:,1,1)*solution%Mx + problem%CrystalAxis(:,1,2)*solution%My + problem%CrystalAxis(:,1,3)*solution%Mz
        my = problem%CrystalAxis(:,2,1)*solution%Mx + problem%CrystalAxis(:,2,2)*solution%My + problem%CrystalAxis(:,2,3)*solution%Mz
        mz = problem%CrystalAxis(:,3,1)*solution%Mx + problem%CrystalAxis(:,3,2)*solution%My + problem%CrystalAxis(:,3,3)*solution%Mz
        e_an = -( problem%Kfact_arr(:,1,1)*mx**2 + problem%Kfact_arr(:,1,2)*my**2 + problem%Kfact_arr(:,1,3)*mz**2 &
                + problem%Kfact_arr(:,2,1)*mx**4 + problem%Kfact_arr(:,2,2)*my**4 + problem%Kfact_arr(:,2,3)*mz**4 &
                + problem%Kfact_arr(:,3,1)*my**2*mz**2 + problem%Kfact_arr(:,3,2)*mz**2*mx**2 + problem%Kfact_arr(:,3,3)*mx**2*my**2 &
                + problem%Kfact_arr(:,4,1)*mx**6 + problem%Kfact_arr(:,4,2)*my**6 + problem%Kfact_arr(:,4,3)*mz**6 &
                + problem%Kfact_arr(:,5,1)*mx**4*(my**2 + mz**2) + problem%Kfact_arr(:,5,2)*my**4*(mz**2 + mx**2) &
                + problem%Kfact_arr(:,5,3)*mz**4*(mx**2 + my**2) &
                + problem%Kfact_arr(:,6,1)*mx**2*my**2*mz**2 )
        E(4) = sum( mu0 * problem%Ms * gb_cellVol * e_an )
        deallocate( mx, my, mz, e_an )
    else
        E(4) = 0.0_DP
    endif

    call trace%end( "computeEnergies", itimer=itimer, verbose=1 )
    end subroutine computeEnergies

    !>-----------------------------------------
    !> Callbacks handed to the generic EnergyMinimizer module: the effective field at a state, and
    !> the energy terms of the state the field was last evaluated at. Both read the module state of
    !> the current problem, which is why they live here and not in the minimizer.
    !>-----------------------------------------
    subroutine minimizerHeff( m, H )
    real(DP),dimension(:),intent(in) :: m
    real(DP),dimension(:),intent(out) :: H
    call computeHeff( 0.0_DP, m, H )
    end subroutine minimizerHeff

    subroutine minimizerEnergy( E )
    real(DP),dimension(5),intent(out) :: E
    !The field evaluation has formed the energies already when it could (see computeHeff)
    if ( gb_E_fused_valid ) then
        E = gb_E_fused
    else
        call computeEnergies( gb_problem, gb_solution, E )
    endif
    end subroutine minimizerEnergy

    !>-----------------------------------------
    !> Diagonal preconditioner of the minimizer at the applied field with index i_field: pc_i =
    !> sqrt( min(d) / d_i ) with d_i a bound on the curvature of cell i in field units - its own
    !> exchange coupling 2 Jfact_i |A_ii|, the anisotropy 2 |Kfact_i|, the applied field and the self
    !> demagnetisation Ms_i. The scale of pc is immaterial (the step lengths absorb it). The square
    !> root: the full Jacobi scaling min(d)/d stalls once the nonlocal demagnetisation field is
    !> included (10k-tetrahedron grain mesh, dip-fmm: torque stuck at 3e-4 at +1 T), while its square
    !> root converges with 8x fewer iterations than plain steps over +1..-4 T (tools/precond_bb_test.py).
    !>-----------------------------------------
    subroutine minimizerPrecond( ntot, i_field, pc )
    integer,intent(in) :: ntot, i_field
    real(DP),dimension(:),allocatable,intent(inout) :: pc
    real(DP),dimension(:),allocatable :: d
    logical :: ok

    if ( .not. allocated(gb_exch_diag) ) then
        allocate( gb_exch_diag(ntot) )
        !releaseHostExchange reads the diagonal before it lets go of the operator, so this only
        !rebuilds it when the minimizer is entered in a run that was set up for another solver
        call restoreHostExchange()
        call exchangeDiagonal( gb_problem%A_exch, gb_exch_diag, ok )
        if ( .not. ok ) then
            gb_exch_diag = 0.0_DP
            call displayGUIMessage( 'Minimizer preconditioner: the exchange operator could not be read; anisotropy and field terms only' )
        endif
    endif
    allocate( d(ntot) )
    d = 2.0_DP * gb_problem%Jfact * abs( gb_exch_diag ) + 2.0_DP * abs( gb_problem%Kfact ) &
        + sqrt( sum( gb_problem%Hext(i_field,2:4)**2 ) ) + gb_problem%Ms
    pc = sqrt( minval( d ) / d )
    deallocate( d )
    end subroutine minimizerPrecond

    !>-----------------------------------------
    !> Copies the Zhang-Li operator A_stt into the 1-based CSR arrays gb_stt_ptr, gb_stt_col and
    !> gb_stt_val, which addSTTField walks row by row. Aborts when the export fails.
    !>-----------------------------------------
    subroutine exportSTTcsr( problem )
    use, intrinsic :: iso_c_binding, only : c_ptr, c_f_pointer
    type(MicroMagProblem),intent(in) :: problem
    integer :: stat, indexing, nrows, ncols, base, i, j, k
    type(c_ptr) :: rs_c, re_c, ci_c, v_c
    integer,pointer :: rs(:), re(:), ci(:)
    real(DP),pointer :: v(:)

    if ( allocated(gb_stt_ptr) ) deallocate( gb_stt_ptr )
    if ( allocated(gb_stt_col) ) deallocate( gb_stt_col )
    if ( allocated(gb_stt_val) ) deallocate( gb_stt_val )
    stat = mkl_sparse_d_export_csr( problem%A_stt, indexing, nrows, ncols, rs_c, re_c, ci_c, v_c )
    if ( stat .ne. SPARSE_STATUS_SUCCESS .or. nrows .ne. size(problem%Ms) ) then
        call abortMagTense( 'exportSTTcsr: the spin-transfer operator could not be read' )
    endif
    base = merge( 1, 0, indexing .eq. SPARSE_INDEX_BASE_ONE )
    call c_f_pointer( rs_c, rs, [nrows] )
    call c_f_pointer( re_c, re, [nrows] )
    call c_f_pointer( ci_c, ci, [maxval(re) - base] )
    call c_f_pointer( v_c, v, [maxval(re) - base] )
    allocate( gb_stt_ptr(nrows+1), gb_stt_col(sum(re - rs)), gb_stt_val(sum(re - rs)) )
    k = 0
    gb_stt_ptr(1) = 1
    do i = 1, nrows
        do j = rs(i) - base + 1, re(i) - base
            k = k + 1
            gb_stt_col(k) = ci(j) - base + 1
            gb_stt_val(k) = v(j)
        enddo
        gb_stt_ptr(i+1) = k + 1
    enddo
    end subroutine exportSTTcsr

    !>-----------------------------------------
    !> The diagonal of the sparse operator A (MKL handle), from its exported CSR, as in cudaExchangeInit.
    !> ok is false when the export fails or A does not have size(d) rows.
    !>-----------------------------------------
    subroutine exchangeDiagonal( A, d, ok )
    use, intrinsic :: iso_c_binding, only : c_ptr, c_f_pointer
    type(sparse_matrix_t),intent(in) :: A
    real(DP),dimension(:),intent(out) :: d
    logical,intent(out) :: ok
    integer :: stat, indexing, nrows, ncols, base, i, j
    type(c_ptr) :: rs_c, re_c, ci_c, v_c
    integer,pointer :: rs(:), re(:), ci(:)
    real(DP),pointer :: v(:)

    d = 0.0_DP
    ok = .false.
    stat = mkl_sparse_d_export_csr( A, indexing, nrows, ncols, rs_c, re_c, ci_c, v_c )
    if ( stat .ne. SPARSE_STATUS_SUCCESS .or. nrows .ne. size(d) ) return
    base = merge( 1, 0, indexing .eq. SPARSE_INDEX_BASE_ONE )
    call c_f_pointer( rs_c, rs, [nrows] )
    call c_f_pointer( re_c, re, [nrows] )
    call c_f_pointer( ci_c, ci, [maxval(re) - base] )
    call c_f_pointer( v_c, v, [maxval(re) - base] )
    do i = 1, nrows
        do j = rs(i) - base + 1, re(i) - base
            if ( ci(j) - base + 1 .eq. i ) d(i) = d(i) + v(j)
        enddo
    enddo
    ok = .true.
    end subroutine exchangeDiagonal

    !>-----------------------------------------
    !> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> Relaxes the magnetization to an energy minimum at the applied field gb_problem%Hext(i_field,:),
    !> starting from gb_problem%m0, with the Barzilai-Borwein minimizer in EnergyMinimizer.f90. This
    !> routine only translates between the problem struct and the generic minimizer: it sets the
    !> tolerances and the field and energy scales, hands over the field and energy callbacks and the
    !> ODE settings the fallback needs, and stores the result in the layout of the ODE driver:
    !> M_out_i(:,1) is the starting state and every later column holds the final state, and
    !> gb_solution%t_out holds the requested output times.
    !>-----------------------------------------
    subroutine minimizeAtField( fct, fct_thermal, cb_fct, M_out_i, ntot, nt, i_field )
    procedure(dydt_fct), pointer :: fct
    procedure(no_argument_fct), pointer :: fct_thermal
    procedure(callback_fct),pointer :: cb_fct
    real(DP),dimension(:,:),intent(inout) :: M_out_i
    integer,intent(in) :: ntot, nt, i_field

    type(MinimizerSettings) :: settings
    type(MinimizerResult) :: result
    real(DP) :: Ms_max
    integer :: j
    character*(256) :: prog_str
    integer, save :: itimer = 0

    call trace%begin( "minimizeAtField", itimer=itimer, verbose=1 )

    !The cell volumes set the energy scale of the watchdog; computeEnergies caches them as well
    if ( .not. allocated(gb_cellVol) ) then
        allocate( gb_cellVol(ntot) )
        call cellVolumes( gb_problem, gb_solution, gb_cellVol )
    endif
    Ms_max = maxval( gb_problem%Ms )

    settings%tol = gb_problem%min_tol
    settings%maxiter = gb_problem%min_maxiter
    settings%maxrot = gb_problem%min_maxrot
    settings%fallback = gb_problem%min_fallback
    settings%saddle_check = gb_problem%min_saddle_check
    settings%stall_window = gb_problem%min_stall_window
    settings%stall_mult = gb_problem%min_stall_mult
    if ( gb_problem%min_precond .ne. 0 ) call minimizerPrecond( ntot, i_field, settings%precond )
    !The eigenvalue check needs the weight of every cell in the energy, Ms_i V_i, to make the
    !Hessian self-adjoint in its inner product
    if ( gb_problem%min_saddle_check .eq. 2 ) then
        settings%weights = gb_problem%Ms * gb_cellVol
        !The soft mode changes little between neighbouring fields, so the eigenvector of the
        !previous field is the Lanczos start vector (a random one otherwise)
        !It is handed over in the result, where the minimizer works on it in place
        if ( allocated(pred_u) ) call move_alloc( pred_u, result%eig_vec )
    endif
    settings%H_scale = Ms_max
    settings%E_scale = 0.5_DP * mu0 * Ms_max**2 * sum( gb_cellVol )
    settings%display_every = max( 1, gb_problem%setTimeDisplay ) * 10
    !With the predictor on, the first step also starts from the step length the previous field
    !ended with (a curvature estimate), see predictorStart
    if ( gb_problem%min_predictor .ne. 0 ) settings%tau_init = pred_tau
    !Short-circuit of the adaptive field loop (set there per trial; 0 everywhere else)
    if ( gb_abort_dM > 0.0_DP .and. allocated(gb_metric_w) ) then
        settings%abort_dM = gb_abort_dM
        settings%abort_ref = gb_abort_ref
        settings%abort_w = gb_metric_w
    endif

    !The minimizer works in the last column of the buffer, where the final state belongs
    call MagTense_Minimize( minimizerHeff, minimizerEnergy, gb_problem%m0, M_out_i(:,nt), ntot, settings, result, cb_fct, &
            fct, fct_thermal, gb_problem%t, gb_problem%tol, gb_problem%thres_value, gb_problem%useCVODE, &
            gb_problem%t_conv, gb_problem%conv_tol, gb_problem%setTimeDisplay )

    !Output in the layout of the ODE driver
    if ( nt .gt. 1 ) M_out_i(:,1) = gb_problem%m0
    do j = 2, nt-1
        M_out_i(:,j) = M_out_i(:,nt)
    end do
gb_solution%t_out = gb_problem%t

    gb_solution%min_iter(i_field) = gb_solution%min_iter(i_field) + result%n_iter
    gb_solution%min_torque(i_field) = result%torque
    gb_solution%min_status(i_field) = result%status
    !An abandoned trial (status 3) is retried closer to the accepted state, whose warm start (the
    !eigenvector and step length of the last accepted field) is kept for it. A state accepted while
    !stuck within the stall band (status 4) is a usable equilibrium and warm-starts the next field.
    if ( gb_problem%min_saddle_check .eq. 2 ) then
        gb_solution%min_eig(i_field) = result%eig_min
        !(result%eig_vec is the vector handed over above unless a check has replaced it)
        if ( ( result%status .le. 1 .or. result%status .eq. 3 .or. result%status .eq. 4 ) .and. allocated(result%eig_vec) ) then
            call move_alloc( result%eig_vec, pred_u )
        endif
    endif
    if ( result%status .le. 1 .or. result%status .eq. 4 ) then
        pred_tau = result%tau_last
    else if ( result%status .ne. 3 ) then
        pred_tau = 0.0_DP
    endif

    !Only the failure is reported; a converged relaxation stays quiet. The report used to sit
    !after the if with the converged message commented out, so on convergence an
    !uninitialised buffer went to displayGUIMessage. Python printed the garbage silently,
    !but in the MEX mxCreateString asserts on non-UTF-8 input and takes MATLAB down.
    if ( result%status .eq. 2 ) then
        write(prog_str,'(A,I7,A,I7,A,ES9.2)') 'Minimizer NOT converged: iter ', result%n_iter, ' feval ', n_feval_count, ' torque/Ms ', result%torque
        call displayGUIMessage( trim(prog_str) )
    endif

    call trace%end( "minimizeAtField", itimer=itimer, verbose=1 )
end subroutine minimizeAtField

    
    !>--------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Calulates the alpha-coefficient for the Landau-Lifshitz equation (can be time dependent)
    !> @param[in] t the time at which to evaluate alpha
    !> @param[in] problem the problem on which the solution is solved
    function alpha( t, problem )
    real(DP) :: alpha
    real(DP),intent(in) :: t
    type(MicroMagProblem),intent(in) :: problem
    
    
    if ( problem%alpha0 .eq. 0 ) then
        !Interpolate to get the applied field at time t
        call interp1_MagTense( problem%alpha(:,1), problem%alpha(:,2), t, size(problem%alpha(:,1)), alpha )
        
    else
        alpha = problem%alpha0
    endif
    
    end function alpha
    
    
    
    !>-----------------------------------------
    !> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2020
    !> @brief
    !> Defines the function that calculates and stores the individual terms
    !> of the effective magnetic field 
    !> @param[in] problem the specification of the problem
    !> @param[in] solution the solution structure where the fields are stored
    !---------------------------------------------------------------------------    
    !>-----------------------------------------
    !> Stores the states of the applied field just relaxed in gb_solution%M_out, as many of them
    !> as gb_problem%saveM asks for. M_i (3*ntot, nt) is the solver's buffer for that field.
    !>-----------------------------------------
    subroutine storeFieldState( M_i, ntot, nt, i_field )
    real(DP),dimension(:,:),intent(in) :: M_i
    integer,intent(in) :: ntot, nt, i_field
    integer :: c, i_slot

    select case ( gb_problem%saveM )
    case ( saveMFinal, saveMLast )
        i_slot = merge( i_field, 1, gb_problem%saveM .eq. saveMFinal )
        do c = 1, 3
            gb_solution%M_out(1,:,i_slot,c) = M_i((c-1)*ntot+1:c*ntot,nt)
        end do
    case default
        do c = 1, 3
            gb_solution%M_out(:,:,i_field,c) = transpose( M_i((c-1)*ntot+1:c*ntot,:) )
        end do
    end select
    end subroutine storeFieldState

    subroutine StoreHeffComponents ( problem, solution, M_i )
    type(MicroMagProblem),intent(in) :: problem
    type(MicroMagSolution),intent(inout) :: solution
    real(DP),dimension(:,:),intent(in) :: M_i           !> The solver's buffer (3*ntot, nt) with the states of the field just relaxed
    integer :: i,j,nt,ntot,j_start,c
    real(DP),dimension(:),allocatable :: h3
    real(DP),dimension(5) :: E4
    logical :: onePass
    integer, save :: itimer = 0

    !This routine fills the returned energies E_outand, when asked for, the H_exc/H_ext/H_dem/H_ani
    !arrays. Note that this is NOT the field update the solver runs on - that is computeHeff, which the
    !integrator calls through dmdt_fct at every right-hand-side evaluation. This routine runs after the
    !relaxation has returned and recomputes the field terms at the output times from the stored
    !solution, because the integrator's last right-hand-side evaluation is at an internal step rather
    !than at the requested output state.
    !The energies at the last output time are always stored, which costs one field evaluation per
    !applied field; the energies and the fields at every output time only when they were asked for.
    call trace%begin( "StoreHeffComponents", itimer=itimer, verbose=1 )

    i = gb_solution%HextInd
    nt = size( gb_problem%t )
    !The states are read from the solver's buffer, which holds the field just relaxed:
    !gb_solution%M_out need not keep every output time (saveM)
    ntot = size( M_i, 1 ) / 3
    if ( problem%useReturnHall .eq. useReturnHallTrue ) then
        j_start = 1
    else
        j_start = nt
    endif
    !A minimizer run whose field evaluations take the single pass (see computeHeff) takes it here
    !as well, with a field array that lives for this call: the general route would allocate the
    !arrays of the applied, the anisotropy and the thermal field and the module array of the
    !effective field, 12 arrays of the size of the mesh, for this one evaluation per applied field.
    !The fields are returned from the general route, and so is the DMI energy on its own.
    onePass = singlePassField() .and. problem%useReturnHall .ne. useReturnHallTrue .and. .not. problem%useDMI
    if ( onePass ) allocate( h3(3*ntot) )

    do j=j_start,nt
        !Calculate the effective field for the values where the magnetization is known
        if ( onePass ) then
            call computeHeff( gb_solution%t_out(j), M_i(:,j), h3 )
            E4 = gb_E_fused
        else
            call computeHeff( gb_solution%t_out(j), M_i(:,j) )
            call computeEnergies( gb_problem, gb_solution, E4, splitDMI=.true. )
        endif
        gb_solution%E_out(j,i,:) = E4

        !The volume-averaged magnetization of the final state (computeEnergies filled gb_cellVol)
        if ( j .eq. nt ) then
            do c = 1, 3
                gb_solution%M_avg(i,c) = sum( gb_problem%Ms * gb_cellVol * M_i((c-1)*ntot+1:c*ntot,j) ) / sum( gb_cellVol )
end do
        endif

        if (gb_problem%useReturnHall .eq. useReturnHallTrue) then
!Store the components of the effective field
            gb_solution%H_exc(j,:,i,1) = gb_solution%HjX
            gb_solution%H_exc(j,:,i,2) = gb_solution%HjY
            gb_solution%H_exc(j,:,i,3) = gb_solution%HjZ
        
            gb_solution%H_ext(j,:,i,1) = gb_solution%HhX
            gb_solution%H_ext(j,:,i,2) = gb_solution%HhY
            gb_solution%H_ext(j,:,i,3) = gb_solution%HhZ
        
            gb_solution%H_dem(j,:,i,1) = gb_solution%HmX
            gb_solution%H_dem(j,:,i,2) = gb_solution%HmY
            gb_solution%H_dem(j,:,i,3) = gb_solution%HmZ
        
            gb_solution%H_ani(j,:,i,1) = gb_solution%HkX
            gb_solution%H_ani(j,:,i,2) = gb_solution%HkY
            gb_solution%H_ani(j,:,i,3) = gb_solution%HkZ
        endif
    end do
    if ( allocated(h3) ) deallocate( h3 )

    call trace%end( "StoreHeffComponents", itimer=itimer, verbose=1 )
end subroutine StoreHeffComponents

    
    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Initializes the solution arrays
    !> @param[in] problem the problem from which the solution is found
    !> @param[inout] solution the solution data structure
    subroutine initializeSolution( problem, solution )
    type(MicroMagProblem),intent(in) :: problem
    type(MicroMagSolution),intent(inout) :: solution
    character*(100) :: prog_str 
    
    integer :: ntot, i
    integer, save :: itimer = 0
    call trace%begin( "initializeSolution", itimer=itimer, verbose=1 )

    !character(50) :: prog_str
    
    if ( problem%problemMode .eq. ProblemModeNew ) then
        !No. of grid points
        ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz
        !Magnetization
        allocate( solution%Mx(ntot), solution%My(ntot), solution%Mz(ntot) )
        solution%Mx(:) = 0.
        solution%My(:) = 0.
        solution%Mz(:) = 0.
        
        !The magnetization in single precision is allocated by updateDemagfield, which is the
        !only one to read it; the arrays of the applied, the anisotropy and the thermal field by
        !the first field evaluation that needs them (ensureFieldArrays). A solution that is
        !reused must not carry them over from a mesh of another size.
        if ( allocated(solution%Mx_s) ) deallocate( solution%Mx_s, solution%My_s, solution%Mz_s )
        if ( allocated(solution%HhX) ) deallocate( solution%HhX, solution%HhY, solution%HhZ )
        if ( allocated(solution%HkX) ) deallocate( solution%HkX, solution%HkY, solution%HkZ )
        if ( allocated(solution%HtX) ) deallocate( solution%HtX, solution%HtY, solution%HtZ )
        gb_hext_filled_valid = .false.

!Exchange effective field
        allocate( solution%HjX(ntot), solution%HjY(ntot), solution%HjZ(ntot) )
        solution%HjX(:) = 0.
        solution%HjY(:) = 0.
        solution%HjZ(:) = 0.
        
!Demag field
        allocate( solution%HmX(ntot), solution%HmY(ntot), solution%HmZ(ntot) )
        solution%HmX(:) = 0.
        solution%HmY(:) = 0.
        solution%HmZ(:) = 0.

        if ( ( problem%demag_approximation .eq. DemagApproximationFFTThreshold ) .or. ( problem%demag_approximation .eq. DemagApproximationFFTThresholdFraction ) ) then
            !allocate the Fourier Transform of the magnetization
            allocate( solution%Mx_FT(ntot), solution%My_FT(ntot), solution%Mz_FT(ntot) )
            allocate( solution%HmX_c(ntot), solution%HmY_c(ntot), solution%HmZ_c(ntot) )
        endif
        
        
    endif
    
    !If a random noise is present initialize the random vectors
    if (problem%CV > 0) then
        call AddUncertaintyToDemagField( problem, solution)
    endif
    
    call trace%end( "initializeSolution", itimer=itimer, verbose=1 )
    end subroutine initializeSolution
    
    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Calculates and returns the exchange terms
    !> @param[in] problem, the struct containing the current problem
    !> @param[inout] solution, struct containing the current solution    
    !>-----------------------------------------
    subroutine updateExchangeTerms( problem, solution )
    type(MicroMagProblem),intent(in) :: problem
    type(MicroMagSolution),intent(inout) :: solution
    
    integer :: stat, ntot
    type(MATRIX_DESCR) :: descr
    real(DP) :: alpha, beta
    real(DP), dimension(:), allocatable :: temp
    integer, save :: itimer = 0

    !Without exchange the operator is identically zero, so the field stays at the zeros that
    !initializeSolution put there and the three sparse products are skipped
    if ( .not. problem%useExchange ) return

    call trace%begin( "updateExchangeTerms", itimer=itimer, verbose=1 )

#if USE_CUDA
    if ( gb_exch_gpu ) then
        call cudaExchangeApply( solution%Mx, solution%My, solution%Mz, solution%HjX, solution%HjY, solution%HjZ, stat )
        if ( stat .eq. 0 ) then
            call trace%end( "updateExchangeTerms", itimer=itimer, verbose=1 )
            return
        endif
        call displayGUIMessage( 'Exchange field on the GPU failed - continuing on the CPU' )
        call cudaExchangeDestroy()
        gb_exch_gpu = .false.
        gb_dmi_gpu = .false.
        call restoreHostExchange()
    endif
#endif

    descr%type = SPARSE_MATRIX_TYPE_GENERAL
    descr%mode = SPARSE_FILL_MODE_FULL
    descr%diag = SPARSE_DIAG_NON_UNIT
    
    alpha = 2.! * solution%Jfact
    beta = 0.
    
    ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz
    allocate(temp(ntot))
    !Effective field in the X-direction. Note that the scalar alpha is multiplied on from the left, such that
    !y = alpha * (A_exch * Mx )
    stat = mkl_sparse_d_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%A_exch, descr, solution%Mx, beta, temp )
    solution%HjX = temp * problem%Jfact
    
    !Effective field in the Y-direction
    stat = mkl_sparse_d_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%A_exch, descr, solution%My, beta, temp )
    solution%HjY = temp * problem%Jfact
    
    !Effective field in the Z-direction
    stat = mkl_sparse_d_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%A_exch, descr, solution%Mz, beta, temp )
    solution%HjZ = temp * problem%Jfact
    
    deallocate(temp)
    

    call trace%end( "updateExchangeTerms", itimer=itimer, verbose=1 )
    end subroutine updateExchangeTerms

    !>-----------------------------------------
    !> @brief
    !> Prepares the spin-orbit torque: sot_S = H_D sigma per cell,
    !>   H_D sigma = hbar theta_SH / ( 2 e mu0 Ms t_F ) ( n x J ),
    !> with n the unit normal from the heavy metal into the ferromagnet and J the current density
    !> in the heavy metal next to the cell. If sot_sigma is given (any entry nonzero) the
    !> polarisation is taken from it instead, H_D sigma = hbar theta_SH |J| / ( 2 e mu0 Ms t_F )
    !> sot_sigma / |sot_sigma|, and sot_n and the direction of J are not used: this lets a user
    !> follow the sign convention of a paper. Sets useSOT. The torque is not the gradient of an
    !> energy, so the energy minimizer is refused.
    !> @param[inout] problem, the struct containing the current problem
    !>-----------------------------------------
    subroutine setupSOT( problem )
    type(MicroMagProblem),intent(inout) :: problem
    real(DP),parameter :: hbar = 1.054571817e-34_DP, qe = 1.602176634e-19_DP
    real(DP) :: nh(3), c, jn, sn
    integer :: i, ntot
    logical :: explicitSigma
    character(len=100) :: prog_str

    problem%useSOT = .false.
    if ( allocated(problem%sot_S) ) deallocate( problem%sot_S )
    if ( .not. allocated(problem%sot_J) ) return
    if ( problem%sot_theta .eq. 0.0_DP .or. .not. any( problem%sot_J .ne. 0.0_DP ) ) return

    ntot = size( problem%Ms )
    if ( size(problem%sot_J,1) .ne. ntot .or. size(problem%sot_J,2) .ne. 3 ) then
        call abortMagTense( 'setupSOT: sot_J must have one row of three components per cell' )
    endif
    if ( problem%sot_tF .le. 0.0_DP ) then
        call abortMagTense( 'setupSOT: the layer thickness sot_tF must be positive' )
    endif
    explicitSigma = .false.
    if ( allocated(problem%sot_sigma) ) explicitSigma = any( problem%sot_sigma .ne. 0.0_DP )
    if ( explicitSigma ) then
        if ( size(problem%sot_sigma,1) .ne. ntot .or. size(problem%sot_sigma,2) .ne. 3 ) then
            call abortMagTense( 'setupSOT: sot_sigma must have one row of three components per cell' )
        endif
    elseif ( norm2( problem%sot_n ) .le. 0.0_DP ) then
        call abortMagTense( 'setupSOT: the normal sot_n is zero' )
    endif
    if ( problem%solver .eq. MicroMagSolverMinimizer ) then
        call displayGUIMessage( 'The spin-orbit torque is not the gradient of an energy:' )
        call displayGUIMessage( 'use the dynamic solver or the LL relaxation (ExplicitLL)' )
        call abortMagTense( 'setupSOT: the energy minimizer cannot be used with a spin-orbit torque' )
    endif

    nh = problem%sot_n / norm2( problem%sot_n )
    c = hbar * problem%sot_theta / ( 2.0_DP * qe * mu0 * problem%sot_tF )
    allocate( problem%sot_S(ntot,3) )
    problem%sot_S = 0.0_DP
    do i = 1, ntot
        if ( problem%Ms(i) .le. 0.0_DP ) cycle
        if ( explicitSigma ) then
            jn = norm2( problem%sot_J(i,:) )
            if ( jn .eq. 0.0_DP ) cycle
            sn = norm2( problem%sot_sigma(i,:) )
            if ( sn .eq. 0.0_DP ) then
                call abortMagTense( 'setupSOT: sot_sigma is zero in a cell that carries a current' )
            endif
            problem%sot_S(i,:) = c / problem%Ms(i) * jn * problem%sot_sigma(i,:) / sn
            cycle
        endif
        problem%sot_S(i,1) = c / problem%Ms(i) * ( nh(2) * problem%sot_J(i,3) - nh(3) * problem%sot_J(i,2) )
        problem%sot_S(i,2) = c / problem%Ms(i) * ( nh(3) * problem%sot_J(i,1) - nh(1) * problem%sot_J(i,3) )
        problem%sot_S(i,3) = c / problem%Ms(i) * ( nh(1) * problem%sot_J(i,2) - nh(2) * problem%sot_J(i,1) )
    enddo
    problem%useSOT = .true.
    write(prog_str,'(A,ES10.3,A,F7.3)') 'Spin-orbit torque: max |H_D| = ', maxval( norm2( problem%sot_S, dim=2 ) ), &
        ' A/m, xi = ', problem%sot_xi
    call displayGUIMessage( trim(prog_str) )
    if ( explicitSigma ) call displayGUIMessage( '    sigma from sot_sigma; sot_n and the direction of sot_J not used' )

    end subroutine setupSOT

    !>-----------------------------------------
    !> @brief
    !> Adds the spin-orbit torque field H_D ( m x sigma ) + xi H_D sigma to the effective field
    !> HeffX/HeffY/HeffZ, for the magnetization in gb_solution; called at the end of computeHeff.
    !> In the Landau-Lifshitz form used here, dm/dt = -gamma m x H - alpha m x ( m x H ), the first
    !> term of the field gives the damping-like torque gamma H_D m x ( sigma x m ) and the second
    !> the field-like torque, each with its correction of relative size alpha/gamma H, as the
    !> Landau-Lifshitz-Gilbert equation with these torques does.
    !> The dynamic solver scales J with the time profile sot_profile; the LL relaxation at a
    !> constant applied field uses a constant J.
    !> @param[in] t the time
    !>-----------------------------------------
    subroutine addSOTField( t )
    real(DP),intent(in) :: t
    real(DP) :: s, xi, Sx, Sy, Sz
    integer :: i, n, c, lo, hi

    s = 1.0_DP
    if ( gb_problem%solver .eq. MicroMagSolverDynamic .and. allocated(gb_problem%sot_profile) ) then
        if ( size(gb_problem%sot_profile,1) .gt. 1 ) then
            call interp1_MagTense( gb_problem%sot_profile(:,1), gb_problem%sot_profile(:,2), t, &
                                   size(gb_problem%sot_profile,1), s )
        elseif ( size(gb_problem%sot_profile,1) .eq. 1 ) then
            s = gb_problem%sot_profile(1,2)
        endif
    endif
    xi = gb_problem%sot_xi
    n = size( HeffX )
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, Sx, Sy, Sz)
        do i = lo, hi
            Sx = s * gb_problem%sot_S(i,1)
            Sy = s * gb_problem%sot_S(i,2)
            Sz = s * gb_problem%sot_S(i,3)
            HeffX(i) = HeffX(i) + gb_solution%My(i) * Sz - gb_solution%Mz(i) * Sy + xi * Sx
            HeffY(i) = HeffY(i) + gb_solution%Mz(i) * Sx - gb_solution%Mx(i) * Sz + xi * Sy
            HeffZ(i) = HeffZ(i) + gb_solution%Mx(i) * Sy - gb_solution%My(i) * Sx + xi * Sz
        enddo
        !$omp end task
    enddo
    !$omp taskwait

    end subroutine addSOTField

    !>-----------------------------------------
    !> @brief
    !> Prepares the Slonczewski spin-transfer torque: slonc_b = hbar J / ( e mu0 Ms d ) [A/m] and
    !> the unit fixed-layer direction slonc_pu per cell. Sets useSlonc. The torque is not the
    !> gradient of an energy, so the energy minimizer is refused.
    !> @param[inout] problem, the struct containing the current problem
    !>-----------------------------------------
    subroutine setupSlonc( problem )
    type(MicroMagProblem),intent(inout) :: problem
    real(DP),parameter :: hbar = 1.054571817e-34_DP, qe = 1.602176634e-19_DP
    real(DP) :: c, pn
    integer :: i, ntot
    character(len=120) :: prog_str

    problem%useSlonc = .false.
    if ( allocated(problem%slonc_b) ) deallocate( problem%slonc_b )
    if ( allocated(problem%slonc_pu) ) deallocate( problem%slonc_pu )
    if ( .not. allocated(problem%slonc_J) ) return
    if ( problem%slonc_P .eq. 0.0_DP .or. .not. any( problem%slonc_J .ne. 0.0_DP ) ) return

    ntot = size( problem%Ms )
    if ( size(problem%slonc_J) .ne. ntot ) then
        call abortMagTense( 'setupSlonc: slonc_J must have one value per cell' )
    endif
    if ( .not. allocated(problem%slonc_fixed) ) then
        call abortMagTense( 'setupSlonc: the fixed-layer direction slonc_fixed is missing' )
    endif
    if ( size(problem%slonc_fixed,1) .ne. ntot .or. size(problem%slonc_fixed,2) .ne. 3 ) then
        call abortMagTense( 'setupSlonc: slonc_fixed must have one row of three components per cell' )
    endif
    if ( problem%slonc_d .le. 0.0_DP ) then
        call abortMagTense( 'setupSlonc: the free layer thickness slonc_d must be positive' )
    endif
    if ( problem%slonc_lambda .le. 0.0_DP ) then
        call abortMagTense( 'setupSlonc: slonc_lambda must be positive' )
    endif
    if ( problem%solver .eq. MicroMagSolverMinimizer ) then
        call displayGUIMessage( 'The Slonczewski torque is not the gradient of an energy:' )
        call displayGUIMessage( 'use the dynamic solver or the LL relaxation (ExplicitLL)' )
        call abortMagTense( 'setupSlonc: the energy minimizer cannot be used with a Slonczewski torque' )
    endif

    c = hbar / ( qe * mu0 * problem%slonc_d )
    allocate( problem%slonc_b(ntot), problem%slonc_pu(ntot,3) )
    problem%slonc_b = 0.0_DP
    problem%slonc_pu = 0.0_DP
    do i = 1, ntot
        if ( problem%slonc_J(i) .eq. 0.0_DP .or. problem%Ms(i) .le. 0.0_DP ) cycle
        pn = norm2( problem%slonc_fixed(i,:) )
        if ( pn .le. 0.0_DP ) then
            call abortMagTense( 'setupSlonc: slonc_fixed is zero in a cell that carries a current' )
        endif
        problem%slonc_pu(i,:) = problem%slonc_fixed(i,:) / pn
        problem%slonc_b(i) = c * problem%slonc_J(i) / problem%Ms(i)
    enddo
    problem%useSlonc = .true.
    write(prog_str,'(A,ES10.3,A)') 'Slonczewski torque: max |b_J| = ', &
        maxval( abs( problem%slonc_b ) ), ' A/m'
    call displayGUIMessage( trim(prog_str) )
    write(prog_str,'(A,F7.3,A,F7.3,A,F7.3)') '    P = ', problem%slonc_P, ', Lambda = ', &
        problem%slonc_lambda, ", eps' = ", problem%slonc_epsp
    call displayGUIMessage( trim(prog_str) )

    end subroutine setupSlonc

    !>-----------------------------------------
    !> @brief
    !> Adds the field of the Slonczewski spin-transfer torque,
    !>   H_SL = b_J [ eps ( m x p ) + eps' p ],
    !>   eps = P Lambda^2 / ( ( Lambda^2 + 1 ) + ( Lambda^2 - 1 ) m . p ),
    !> to the effective field HeffX/HeffY/HeffZ, for the magnetization in gb_solution; called at
    !> the end of computeHeff. In the Gilbert form, dm/dt = -gamma0 m x H + alpha_G m x dm/dt,
    !> the field gives the damping-like torque gamma0 b_J eps m x ( p x m ), which turns m towards
    !> p for b_J > 0, and the field-like torque of a field b_J eps' p; the Landau-Lifshitz form
    !> integrated here then carries the alpha corrections of both, as mumax3 does.
    !> The dynamic solver scales J with the time profile slonc_prof; the LL relaxation at a
    !> constant applied field uses a constant J.
    !> @param[in] t the time
    !>-----------------------------------------
    subroutine addSloncField( t )
    real(DP),intent(in) :: t
    real(DP) :: s, l2, P, ep, b, eps, mp, px, py, pz, mx, my, mz
    integer :: i, n, c, lo, hi

    s = 1.0_DP
    if ( gb_problem%solver .eq. MicroMagSolverDynamic .and. allocated(gb_problem%slonc_prof) ) then
        if ( size(gb_problem%slonc_prof,1) .gt. 1 ) then
            call interp1_MagTense( gb_problem%slonc_prof(:,1), gb_problem%slonc_prof(:,2), t, &
                                   size(gb_problem%slonc_prof,1), s )
        elseif ( size(gb_problem%slonc_prof,1) .eq. 1 ) then
            s = gb_problem%slonc_prof(1,2)
        endif
    endif
    l2 = gb_problem%slonc_lambda**2
    P = gb_problem%slonc_P
    ep = gb_problem%slonc_epsp
    n = size( HeffX )
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, b, px, py, pz, mx, my, mz, mp, eps)
        do i = lo, hi
            b = s * gb_problem%slonc_b(i)
            if ( b .eq. 0.0_DP ) cycle
            px = gb_problem%slonc_pu(i,1)
            py = gb_problem%slonc_pu(i,2)
            pz = gb_problem%slonc_pu(i,3)
            mx = gb_solution%Mx(i)
            my = gb_solution%My(i)
            mz = gb_solution%Mz(i)
            mp = mx * px + my * py + mz * pz
            eps = P * l2 / ( ( l2 + 1.0_DP ) + ( l2 - 1.0_DP ) * mp )
            HeffX(i) = HeffX(i) + b * ( eps * ( my * pz - mz * py ) + ep * px )
            HeffY(i) = HeffY(i) + b * ( eps * ( mz * px - mx * pz ) + ep * py )
            HeffZ(i) = HeffZ(i) + b * ( eps * ( mx * py - my * px ) + ep * pz )
        enddo
        !$omp end task
    enddo
    !$omp taskwait

    end subroutine addSloncField

    !>-----------------------------------------
    !> @brief
    !> Adds the field of the Zhang-Li spin-transfer torque to the effective field HeffX/HeffY/HeffZ,
    !> for the magnetization in gb_solution; called at the end of computeHeff. With
    !> g = ( u . grad ) m = A_stt m, perpendicular to m, the field is
    !>   H_STT = -1/gamma0 ( m x g + beta g ).
    !> In the Gilbert form, dm/dt = -gamma0 m x H + alpha_G m x dm/dt, it gives the two torques
    !> -g + beta m x g. The solver integrates the Landau-Lifshitz form
    !> dm/dt = -gamma m x H - alpha m x ( m x H ) with gamma = gamma0 / ( 1 + alpha_G^2 ) and
    !> alpha = alpha_G gamma0 / ( 1 + alpha_G^2 ), in which the same field gives
    !>   -( 1 + alpha_G beta ) / ( 1 + alpha_G^2 ) g + ( beta - alpha_G ) / ( 1 + alpha_G^2 ) m x g,
    !> the Landau-Lifshitz form of the Zhang-Li torque. gamma0 = gamma + alpha^2 / gamma follows
    !> from the two coefficients of the solver.
    !> The dynamic solver scales J with the time profile stt_profile; the LL relaxation at a
    !> constant applied field uses a constant J.
    !> @param[in] t the time
    !>-----------------------------------------
    subroutine addSTTField( t )
    real(DP),intent(in) :: t
    real(DP) :: s, a, g, c, beta, gx, gy, gz, w
    integer :: i, j, n, b, lo, hi

    s = 1.0_DP
    if ( gb_problem%solver .eq. MicroMagSolverDynamic .and. allocated(gb_problem%stt_profile) ) then
        if ( size(gb_problem%stt_profile,1) .gt. 1 ) then
            call interp1_MagTense( gb_problem%stt_profile(:,1), gb_problem%stt_profile(:,2), t, &
                                   size(gb_problem%stt_profile,1), s )
        elseif ( size(gb_problem%stt_profile,1) .eq. 1 ) then
            s = gb_problem%stt_profile(1,2)
        endif
    endif

    !-s / gamma0
    a = alpha( t, gb_problem )
    g = gb_problem%gamma
    c = -s * g / ( g * g + a * a )
    beta = gb_problem%stt_beta

    !g = A_stt m row by row from the CSR copy (exportSTTcsr), in one pass with the field, in
    !blocks of cells as OpenMP tasks like the other per-cell loops
    n = size( HeffX )
    do b = 1, cellBlocks(n)
        lo = (b-1) * par_grain + 1
        hi = min( b * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, j, gx, gy, gz, w)
        do i = lo, hi
            gx = 0.0_DP
            gy = 0.0_DP
            gz = 0.0_DP
            do j = gb_stt_ptr(i), gb_stt_ptr(i+1) - 1
                w = gb_stt_val(j)
                gx = gx + w * gb_solution%Mx(gb_stt_col(j))
                gy = gy + w * gb_solution%My(gb_stt_col(j))
                gz = gz + w * gb_solution%Mz(gb_stt_col(j))
            enddo
            HeffX(i) = HeffX(i) + c * ( gb_solution%My(i) * gz - gb_solution%Mz(i) * gy + beta * gx )
            HeffY(i) = HeffY(i) + c * ( gb_solution%Mz(i) * gx - gb_solution%Mx(i) * gz + beta * gy )
            HeffZ(i) = HeffZ(i) + c * ( gb_solution%Mx(i) * gy - gb_solution%My(i) * gx + beta * gz )
        enddo
        !$omp end task
    enddo
    !$omp taskwait

    end subroutine addSTTField

    !>-----------------------------------------
    !> @brief
    !> Adds the field of the Dzyaloshinskii-Moriya interaction to the exchange field HjX/HjY/HjZ,
    !> so it has to be called right after updateExchangeTerms. The operator A_dmi (3 ntot x 3 ntot,
    !> built with the exchange operator in ExchangeSushi) acts on [mx; my; mz] and gives mu0 Ms H.
    !> The DMI energy is quadratic in m like the exchange energy, so -1/2 mu0 sum Ms V m . Hj is
    !> then the sum of the two; computeEnergies separates them for the returned energies.
    !> @param[in] problem, the struct containing the current problem
    !> @param[inout] solution, struct containing the current solution
    !>-----------------------------------------
    subroutine addDMIField( problem, solution )
    type(MicroMagProblem),intent(in) :: problem
    type(MicroMagSolution),intent(inout) :: solution

    integer :: stat, ntot
    type(MATRIX_DESCR) :: descr
    real(DP), dimension(:), allocatable :: m3, h3

    descr%type = SPARSE_MATRIX_TYPE_GENERAL
    descr%mode = SPARSE_FILL_MODE_FULL
    descr%diag = SPARSE_DIAG_NON_UNIT

    ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz
    allocate( m3(3*ntot), h3(3*ntot) )
    m3(1:ntot) = solution%Mx
    m3(ntot+1:2*ntot) = solution%My
    m3(2*ntot+1:3*ntot) = solution%Mz
    stat = mkl_sparse_d_mv ( SPARSE_OPERATION_NON_TRANSPOSE, 1.0_DP, problem%A_dmi, descr, m3, 0.0_DP, h3 )
    solution%HjX = solution%HjX + h3(1:ntot) * problem%Dfact
    solution%HjY = solution%HjY + h3(ntot+1:2*ntot) * problem%Dfact
    solution%HjZ = solution%HjZ + h3(2*ntot+1:3*ntot) * problem%Dfact
    deallocate( m3, h3 )

    end subroutine addDMIField

    !>-----------------------------------------
    !> Loops over the cells of the per-evaluation work. computeHeff, the minimizer and the
    !> Landau-Lifshitz right-hand side run on the master thread of the parallel region in
    !> SolveLandauLifshitzEquation, so these loops are split into blocks of par_grain cells, each an
    !> OpenMP task for the other threads of the team (outside a parallel region the tasks run at
    !> once, serially). Explicit tasks rather than taskloops: ifx 2025.2 stops with internal compiler
    !> errors on several of these as taskloops, and one that compiled crashed at run time. Sums are
    !> formed per block and added in block order, so they do not depend on the number of threads.
    !>-----------------------------------------

    !> x = m(1:n), y = m(n+1:2n), z = m(2n+1:3n)
    subroutine splitState( m, x, y, z )
    real(DP),dimension(:),intent(in) :: m
    real(DP),dimension(:),intent(inout) :: x, y, z
    integer :: i, n, c, lo, hi
    n = size(x)
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i)
        do i = lo, hi
            x(i) = m(i)
            y(i) = m(n+i)
            z(i) = m(2*n+i)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine splitState

    !> m = [x; y; z]
    subroutine joinState( x, y, z, m )
    real(DP),dimension(:),intent(in) :: x, y, z
    real(DP),dimension(:),intent(inout) :: m
    integer :: i, n, c, lo, hi
    n = size(x)
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i)
        do i = lo, hi
            m(i) = x(i)
            m(n+i) = y(i)
            m(2*n+i) = z(i)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine joinState

    !> One component of the effective field: H = H_ext + H_exc + H_dem + H_ani + H_th
    subroutine sumFieldTerms( Hh, Hj, Hm, Hk, Ht, H )
    real(DP),dimension(:),intent(in) :: Hh, Hj, Hk, Ht
    real(SP),dimension(:),intent(in) :: Hm
    real(DP),dimension(:),intent(inout) :: H
    integer :: i, n, c, lo, hi
    n = size(H)
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i)
        do i = lo, hi
            H(i) = Hh(i) + Hj(i) + Hm(i) + Hk(i) + Ht(i)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine sumFieldTerms

    !> The Landau-Lifshitz right-hand side dm/dt = -gamma m x H - alpha m x (m x H), keeping the
    !> precession c = m x H and the damping term d = m x (m x H) in the module work arrays
    subroutine llRhs( mx, my, mz, hx, hy, hz, gam, alp, cx, cy, cz, dx, dy, dz, dmdt )
    real(DP),dimension(:),intent(in) :: mx, my, mz, hx, hy, hz
    real(DP),intent(in) :: gam, alp
    real(DP),dimension(:),intent(inout) :: cx, cy, cz, dx, dy, dz, dmdt
    integer :: i, n, c, lo, hi
    n = size(mx)
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i)
        do i = lo, hi
            cx(i) = my(i) * hz(i) - mz(i) * hy(i)
            cy(i) = mz(i) * hx(i) - mx(i) * hz(i)
            cz(i) = mx(i) * hy(i) - my(i) * hx(i)
            dx(i) = my(i) * cz(i) - mz(i) * cy(i)
            dy(i) = mz(i) * cx(i) - mx(i) * cz(i)
            dz(i) = mx(i) * cy(i) - my(i) * cx(i)
            dmdt(i)     = -gam * cx(i) - alp * dx(i)
            dmdt(n+i)   = -gam * cy(i) - alp * dy(i)
            dmdt(2*n+i) = -gam * cz(i) - alp * dz(i)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine llRhs

    !> The sums sum_i w_i m_i . H_i, w_i = mu0 Ms_i V_i, of the exchange (e1), external (e2) and
    !> demagnetization (e3) fields, in one pass
    subroutine fieldEnergySums( Ms, V, mx, my, mz, hjx, hjy, hjz, hhx, hhy, hhz, hmx, hmy, hmz, e1, e2, e3 )
    real(DP),dimension(:),intent(in) :: Ms, V, mx, my, mz, hjx, hjy, hjz, hhx, hhy, hhz
    real(SP),dimension(:),intent(in) :: hmx, hmy, hmz
    real(DP),intent(out) :: e1, e2, e3
    real(DP),dimension(:,:),allocatable :: part
    integer :: i, n, c, lo, hi
    real(DP) :: w
    n = size(mx)
    allocate( part(3,cellBlocks(n)) )
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i, w)
        part(:,c) = 0.0_DP
        do i = lo, hi
            w = mu0 * Ms(i) * V(i)
            part(1,c) = part(1,c) + w * ( mx(i) * hjx(i) + my(i) * hjy(i) + mz(i) * hjz(i) )
            part(2,c) = part(2,c) + w * ( mx(i) * hhx(i) + my(i) * hhy(i) + mz(i) * hhz(i) )
            part(3,c) = part(3,c) + w * ( mx(i) * real(hmx(i),DP) + my(i) * real(hmy(i),DP) + mz(i) * real(hmz(i),DP) )
        end do
        !$omp end task
    end do
    !$omp taskwait
    e1 = sum( part(1,:) )
    e2 = sum( part(2,:) )
    e3 = sum( part(3,:) )
    deallocate( part )
    end subroutine fieldEnergySums

    !> The uniaxial anisotropy energy sum_i V_i K0_i (1 - (u_i . m_i)^2)
    function uniaxialEnergySum( V, K0, u, mx, my, mz ) result( e4 )
    real(DP),dimension(:),intent(in) :: V, K0, mx, my, mz
    real(DP),dimension(:,:),intent(in) :: u
    real(DP) :: e4, mdotu
    real(DP),dimension(:),allocatable :: part
    integer :: i, n, c, lo, hi
    n = size(mx)
    allocate( part(cellBlocks(n)) )
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i, mdotu)
        part(c) = 0.0_DP
        do i = lo, hi
            mdotu = u(i,1) * mx(i) + u(i,2) * my(i) + u(i,3) * mz(i)
            part(c) = part(c) + V(i) * K0(i) * ( 1.0_DP - mdotu**2 )
        end do
        !$omp end task
    end do
    !$omp taskwait
    e4 = sum( part )
    deallocate( part )
    end function uniaxialEnergySum

    !> Uniaxial anisotropy field H_k = 2 Kfact (u . m) u with the easy axis u (n,3) of every cell.
    !> This is 2 Kfact A m with A = u u^T; the six products of A used to be stored per cell and read
    !> here, which was more to read than the three components of u they are made of.
    subroutine uniaxialAnisotropyField( Kf, u, mx, my, mz, hx, hy, hz )
    real(DP),dimension(:),intent(in) :: Kf, mx, my, mz
    real(DP),dimension(:,:),intent(in) :: u
    real(DP),dimension(:),intent(inout) :: hx, hy, hz
    integer :: i, n, c, lo, hi
    real(DP) :: a
    n = size(mx)
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, a)
        do i = lo, hi
            a = 2.0_DP * Kf(i) * ( u(i,1) * mx(i) + u(i,2) * my(i) + u(i,3) * mz(i) )
            hx(i) = a * u(i,1)
            hy(i) = a * u(i,2)
            hz(i) = a * u(i,3)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine uniaxialAnisotropyField

    !> The effective field of the minimizer in one pass over the cells, H = H_ext + H_exc + H_dem + H_ani
    !> in the (3n) layout, for the uniform applied field hext and, with uniaxial set, the uniaxial
    !> anisotropy field 2 Kf (u . m) u, which is evaluated here instead of being stored first. The
    !> same pass forms the energy terms of computeEnergies (in J, see there) from the values it has
    !> in hand; the anisotropy energy V K0 (1 - (u.m)^2) is written as w Kf (1 - (u.m)^2) with the
    !> weight w = mu0 Ms V of the other terms, K0 being mu0 Ms Kf.
    subroutine fieldSumAndEnergies( uniaxial, hext, Ms, V, Kf, u, mx, my, mz, hjx, hjy, hjz, hmx, hmy, hmz, H, E )
    logical,intent(in) :: uniaxial
    real(DP),dimension(3),intent(in) :: hext
    real(DP),dimension(:),intent(in) :: Ms, V, Kf, mx, my, mz, hjx, hjy, hjz
    real(DP),dimension(:,:),intent(in) :: u
    real(SP),dimension(:),intent(in) :: hmx, hmy, hmz
    real(DP),dimension(:),intent(inout) :: H
    real(DP),dimension(5),intent(out) :: E
    real(DP),dimension(:,:),allocatable :: part
    integer :: i, n, c, lo, hi
    real(DP) :: w, um, a, dx, dy, dz, kx, ky, kz

    n = size(mx)
    allocate( part(4,cellBlocks(n)) )
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i, w, um, a, dx, dy, dz, kx, ky, kz)
        part(:,c) = 0.0_DP
        kx = 0.0_DP
        ky = 0.0_DP
        kz = 0.0_DP
        do i = lo, hi
            w = mu0 * Ms(i) * V(i)
            dx = real( hmx(i), DP )
            dy = real( hmy(i), DP )
            dz = real( hmz(i), DP )
            if ( uniaxial ) then
                um = u(i,1) * mx(i) + u(i,2) * my(i) + u(i,3) * mz(i)
                a = 2.0_DP * Kf(i) * um
                kx = a * u(i,1)
                ky = a * u(i,2)
                kz = a * u(i,3)
                part(4,c) = part(4,c) + w * Kf(i) * ( 1.0_DP - um**2 )
            endif
            H(i)     = hext(1) + hjx(i) + dx + kx
            H(n+i)   = hext(2) + hjy(i) + dy + ky
            H(2*n+i) = hext(3) + hjz(i) + dz + kz
            part(1,c) = part(1,c) + w * ( mx(i) * hjx(i) + my(i) * hjy(i) + mz(i) * hjz(i) )
            part(2,c) = part(2,c) + w * ( mx(i) * hext(1) + my(i) * hext(2) + mz(i) * hext(3) )
            part(3,c) = part(3,c) + w * ( mx(i) * dx + my(i) * dy + mz(i) * dz )
        end do
        !$omp end task
    end do
    !$omp taskwait
    E(1) = -0.5_DP * sum( part(1,:) )
    E(2) = -sum( part(2,:) )
    E(3) = -0.5_DP * sum( part(3,:) )
    E(4) = sum( part(4,:) )
    E(5) = 0.0_DP
    deallocate( part )
    end subroutine fieldSumAndEnergies

    !> General anisotropy field from the expansion in the local crystal frame (see updateAnisotropy):
    !> m is rotated into the frame of cell i, the field evaluated there and rotated back
    subroutine generalAnisotropyField( CA, Kf, mx, my, mz, hx, hy, hz )
    real(DP),dimension(:,:,:),intent(in) :: CA, Kf
    real(DP),dimension(:),intent(in) :: mx, my, mz
    real(DP),dimension(:),intent(inout) :: hx, hy, hz
    real(DP) :: x, y, z, x2, y2, z2, hxr, hyr, hzr
    integer :: i, n, c, lo, hi
    n = size(mx)
    do c = 1, cellBlocks(n)
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, x, y, z, x2, y2, z2, hxr, hyr, hzr)
        do i = lo, hi
            x = CA(i,1,1)*mx(i) + CA(i,1,2)*my(i) + CA(i,1,3)*mz(i)
            y = CA(i,2,1)*mx(i) + CA(i,2,2)*my(i) + CA(i,2,3)*mz(i)
            z = CA(i,3,1)*mx(i) + CA(i,3,2)*my(i) + CA(i,3,3)*mz(i)
            x2 = x**2
            y2 = y**2
            z2 = z**2
            hxr = -2*x*( Kf(i,1,1) + 2*Kf(i,2,1)*x2 + Kf(i,3,3)*y2 + Kf(i,3,2)*z2 + 3*Kf(i,4,1)*x2**2 + Kf(i,5,2)*y2**2 &
                       + Kf(i,5,3)*z2**2 + 2*Kf(i,5,1)*x2*y2 + 2*Kf(i,5,1)*x2*z2 + Kf(i,6,1)*y2*z2 )
            hyr = -2*y*( Kf(i,1,2) + 2*Kf(i,2,2)*y2 + Kf(i,3,3)*x2 + Kf(i,3,1)*z2 + 3*Kf(i,4,2)*y2**2 + Kf(i,5,1)*x2**2 &
                       + Kf(i,5,3)*z2**2 + 2*Kf(i,5,2)*x2*y2 + 2*Kf(i,5,2)*y2*z2 + Kf(i,6,1)*x2*z2 )
            hzr = -2*z*( Kf(i,1,3) + 2*Kf(i,2,3)*z2 + Kf(i,3,2)*x2 + Kf(i,3,1)*y2 + 3*Kf(i,4,3)*z2**2 + Kf(i,5,1)*x2**2 &
                       + Kf(i,5,2)*y2**2 + 2*Kf(i,5,3)*x2*z2 + 2*Kf(i,5,3)*y2*z2 + Kf(i,6,1)*x2*y2 )
            hx(i) = - CA(i,1,1)*hxr - CA(i,2,1)*hyr - CA(i,3,1)*hzr
            hy(i) = - CA(i,1,2)*hxr - CA(i,2,2)*hyr - CA(i,3,2)*hzr
            hz(i) = - CA(i,1,3)*hxr - CA(i,2,3)*hyr - CA(i,3,3)*hzr
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine generalAnisotropyField

    !> Number of blocks of par_grain cells that n cells are split into
    pure integer function cellBlocks( n )
    integer,intent(in) :: n
    cellBlocks = max( 1, (n + par_grain - 1) / par_grain )
    end function cellBlocks

    !>-----------------------------------------
    !> @brief
    !> Releases the host copy of the exchange operator (the MKL matrix) once the operator is on
    !> the GPU, on a uniform grid whose operator the solver built itself. Nothing on the host
    !> reads it during a run: the field comes from the GPU, and the diagonal that the minimizer's
    !> preconditioner needs is read here first. Should the GPU fail later, or the diagonal be
    !> asked for after all, restoreHostExchange builds the operator again. The copy of the
    !> matrix that is returned to the caller (solution%gridinfo%Exch_mat_*) is not touched.
    !> MAGTENSE_EXCHANGE_KEEP_HOST=1 keeps the host operator.
    !> @param[inout] problem, the struct containing the current problem
    !> @param[in] solution, the solution struct, with the returned copy of the matrix
    !>-----------------------------------------
    subroutine releaseHostExchange( problem, solution )
    type(MicroMagProblem),intent(inout) :: problem
    type(MicroMagSolution),intent(in) :: solution
    character(len=8) :: env
    integer :: envLen, envStat, stat
    logical :: ok

    gb_exch_host_released = .false.
    if ( allocated(gb_exch_diag) ) deallocate( gb_exch_diag )
    if ( .not. gb_exch_gpu ) return
    if ( problem%grid%gridType .ne. gridTypeUniform .or. .not. problem%useExchange ) return
    if ( problem%passExch .eq. passExchTrue .or. .not. allocated(solution%gridinfo%Exch_mat_r) ) return
    call get_environment_variable( 'MAGTENSE_EXCHANGE_KEEP_HOST', env, length=envLen, status=envStat )
    if ( envStat .eq. 0 .and. envLen .gt. 0 ) then
        if ( env(1:1) .eq. '1' ) return
    endif

    if ( problem%solver .eq. MicroMagSolverMinimizer ) then
        allocate( gb_exch_diag(size(problem%Jfact)) )
        call exchangeDiagonal( problem%A_exch, gb_exch_diag, ok )
        if ( .not. ok ) then
            !Leave it to minimizerPrecond, with the operator still on the host
            deallocate( gb_exch_diag )
            return
        endif
    endif
    stat = mkl_sparse_destroy( problem%A_exch )
    gb_exch_host_released = .true.
    end subroutine releaseHostExchange

    !>-----------------------------------------
    !> @brief
    !> Puts the exchange operator of a uniform grid on the GPU without building it on the host.
    !> The rows are produced one plane of the grid at a time (ExchangeRowsUniformPlane) and the
    !> GPU code keeps each distinct row once, as it does for the operator in CSR form. The CSR
    !> operator is about 84 bytes per cell, is copied twice more on the way to the GPU, and its
    !> 32-bit entry count limits the grid to 674^3 cells; here nothing of that size exists.
    !> The diagonal for the minimizer's preconditioner comes out of the same pass, and the state
    !> afterwards is that of an operator uploaded and released (releaseHostExchange), so a GPU
    !> failure later rebuilds the host operator as before.
    !> Not taken, with done false and nothing changed, when the exchange field is not to run on
    !> the GPU, the grid is not uniform, the operator is passed in or wanted back by the caller,
    !> there is a DMI term, or MAGTENSE_EXCHANGE_DIRECT=0 or MAGTENSE_EXCHANGE_KEEP_HOST=1 is set.
    !> @param[inout] problem the problem, with Jfact set
    !> @param[inout] solution the solution
    !> @param[out] done whether the operator is on the GPU
    !>-----------------------------------------
    subroutine initExchangeGpuDirect( problem, solution, done )
    use ExchangeUniform, only : ExchangeRowsUniformPlane
    type(MicroMagProblem),intent(inout) :: problem
    type(MicroMagSolution),intent(inout) :: solution
    logical,intent(out) :: done
#if USE_CUDA
    integer,parameter :: stride = 7
    integer :: nx, ny, nz, ntot, nplane, k, first, status, envLen, envStat
    integer,dimension(:),allocatable :: len
    integer,dimension(:,:),allocatable :: off
    real(DP),dimension(:,:),allocatable :: val
    real(DP),dimension(:),allocatable :: scale, diag
    real(DP) :: entries
    character(len=8) :: env
    character(len=100) :: prog_str
#endif

    done = .false.
#if USE_CUDA
    if ( problem%useCuda .ne. useCudaTrue ) return
    if ( problem%grid%gridType .ne. gridTypeUniform ) return
    if ( problem%passExch .eq. passExchTrue .or. problem%returnExchMat ) return
    if ( .not. allocated(problem%A0_map) .or. .not. any( problem%A0 .gt. 0.0_DP ) ) return
    if ( allocated(problem%dmi_D) ) then
        if ( any( problem%dmi_D .ne. 0.0_DP ) ) return
    endif
    if ( allocated(problem%dmi_D_bulk) ) then
        if ( any( problem%dmi_D_bulk .ne. 0.0_DP ) ) return
    endif
    nx = problem%grid%nx
    ny = problem%grid%ny
    nz = problem%grid%nz
    !A single cell has no exchange, and two cells along a periodic direction are refused: both
    !are left to the ordinary builder and its messages
    if ( max( nx, ny, nz ) .le. 1 ) return
    if ( ( problem%macrogrid%exchPBC(1) .and. nx .eq. 2 ) .or. ( problem%macrogrid%exchPBC(2) .and. ny .eq. 2 ) &
         .or. ( problem%macrogrid%exchPBC(3) .and. nz .eq. 2 ) ) return
    call get_environment_variable( 'MAGTENSE_EXCHANGE_DIRECT', env, length=envLen, status=envStat )
    if ( envStat .eq. 0 .and. envLen .gt. 0 ) then
        if ( env(1:1) .eq. '0' ) return
    endif
    call get_environment_variable( 'MAGTENSE_EXCHANGE_KEEP_HOST', env, length=envLen, status=envStat )
    if ( envStat .eq. 0 .and. envLen .gt. 0 ) then
        if ( env(1:1) .eq. '1' ) return
    endif

    ntot = nx * ny * nz
    nplane = nx * ny
    call cudaExchangeDictBegin( ntot, stride, status )
    if ( status .ne. 0 ) return

    allocate( len(nplane), off(stride,nplane), val(stride,nplane), scale(nplane), diag(nplane) )
    if ( allocated(gb_exch_diag) ) deallocate( gb_exch_diag )
    if ( problem%solver .eq. MicroMagSolverMinimizer ) allocate( gb_exch_diag(ntot) )
    do k = 1, nz
        first = ( k - 1 ) * nplane
        scale = 2.0_DP * problem%Jfact(first+1:first+nplane)
        call ExchangeRowsUniformPlane( problem, problem%grid, k, scale, len, off, val, diag )
        if ( allocated(gb_exch_diag) ) gb_exch_diag(first+1:first+nplane) = diag
        call cudaExchangeDictRows( first, nplane, len, off, val, status )
        if ( status .ne. 0 ) exit
    enddo
    deallocate( len, off, val, scale, diag )
    if ( status .eq. 0 ) call cudaExchangeDictFinish( status, entries )
    if ( status .ne. 0 ) then
        !Too many distinct rows, or no room on the GPU: the ordinary way decides what happens
        if ( allocated(gb_exch_diag) ) deallocate( gb_exch_diag )
        return
    endif

    problem%useDMI = .false.
    gb_exch_gpu = .true.
    gb_dmi_gpu = .false.
    gb_exch_host_released = .true.
    done = .true.
    select case ( count( [ nx, ny, nz ] .gt. 1 ) )
    case ( 3 )
        call displayGUIMessage( 'Exchange in x,y,z' )
    case default
        call displayGUIMessage( 'Exchange along the directions with more than one cell' )
    end select
    write(prog_str,'(A,ES10.3,A,F6.2,A)') 'Exchange field on the GPU (', entries, ' non-zeros, ', &
        entries / real(ntot,DP), ' per row)'
    call displayGUIMessage( trim(prog_str) )
    write(prog_str,'(A,I0,A)') 'Exchange operator built as ', cudaExchangePatterns(), ' distinct rows, without the matrix'
    call displayGUIMessage( trim(prog_str) )
#endif
    end subroutine initExchangeGpuDirect

    !>-----------------------------------------
    !> @brief
    !> Maps the exchange constant, and the phases when the problem has them, onto the uniform grid
    !> for the builders of the exchange operator (problem%A0_map and problem%phase_map).
    !>-----------------------------------------
    subroutine buildExchangeMaps( problem )
    type(MicroMagProblem),intent(inout) :: problem
    integer :: i, j, k, ind

    if ( allocated(problem%A0_map) ) deallocate( problem%A0_map )
    if ( allocated(problem%phase_map) ) deallocate( problem%phase_map )
    allocate( problem%A0_map(problem%grid%nx,problem%grid%ny,problem%grid%nz) )
    if ( allocated(problem%phase_id) ) allocate( problem%phase_map(problem%grid%nx,problem%grid%ny,problem%grid%nz) )
    do k = 1, problem%grid%nz
        do j = 1, problem%grid%ny
            do i = 1, problem%grid%nx
                ind = i + (j-1) * problem%grid%nx + (k-1) * problem%grid%nx * problem%grid%ny
                problem%A0_map(i,j,k) = problem%A0(ind)
                if ( allocated(problem%phase_id) ) problem%phase_map(i,j,k) = problem%phase_id(ind)
            end do
        end do
    end do
    end subroutine buildExchangeMaps

    !>-----------------------------------------
    !> @brief
    !> Builds the host exchange operator again after releaseHostExchange let go of it: when the
!> GPU has failed and the field continues on the CPU, or when its diagonal is needed.
    !>-----------------------------------------
    subroutine restoreHostExchange()
    use ExchangeUniform, only : ComputeExchangeTerm3D_Uniform

    if ( .not. gb_exch_host_released ) return
    !The builder stores the copy of the matrix for the caller again
    if ( allocated(gb_solution%gridinfo%Exch_mat_r) ) then
        deallocate( gb_solution%gridinfo%Exch_mat_r, gb_solution%gridinfo%Exch_mat_c, gb_solution%gridinfo%Exch_mat_v )
    endif
    !The maps of the exchange constant and the phases were released after the set-up
    call buildExchangeMaps( gb_problem )
    call ComputeExchangeTerm3D_Uniform( gb_problem%grid, gb_problem%A_exch, gb_problem, gb_solution )
    if ( allocated(gb_problem%A0_map) ) deallocate( gb_problem%A0_map )
    if ( allocated(gb_problem%phase_map) ) deallocate( gb_problem%phase_map )
gb_exch_host_released = .false.
    call dropReturnedExchange( gb_problem, gb_solution )
    end subroutine restoreHostExchange

    !>-----------------------------------------
    !> @brief
    !> Frees the copy of the exchange operator that is kept for the caller, when the caller
    !> does not want it back (problem%returnExchMat false). The interfaces then return an empty
    !> matrix. It is about 16 bytes per non-zero, i.e. 112 bytes per cell on a uniform grid.
    !>-----------------------------------------
    subroutine dropReturnedExchange( problem, solution )
    type(MicroMagProblem),intent(in) :: problem
    type(MicroMagSolution),intent(inout) :: solution

    if ( problem%returnExchMat ) return
    if ( allocated(solution%gridinfo%Exch_mat_r) ) deallocate( solution%gridinfo%Exch_mat_r )
    if ( allocated(solution%gridinfo%Exch_mat_c) ) deallocate( solution%gridinfo%Exch_mat_c )
    if ( allocated(solution%gridinfo%Exch_mat_v) ) deallocate( solution%gridinfo%Exch_mat_v )
    solution%gridinfo%Exch_mat_ntot = 0
    end subroutine dropReturnedExchange

    !>-----------------------------------------
    !> @brief
    !> Moves the exchange operator to the GPU in a CUDA run, so that updateExchangeTerms computes
    !> the exchange field there (in FP64, as on the CPU) instead of with three sequential MKL
    !> products. The CPU stays in use when MagTense is built without CUDA, when useCuda is off,
    !> when MAGTENSE_EXCHANGE_GPU=0 and when the upload fails.
    !> @param[in] problem, the struct containing the current problem, with A_exch and Jfact set
    !>-----------------------------------------
    subroutine initExchangeGpu( problem )
    type(MicroMagProblem),intent(in) :: problem
    integer :: status, nnz, dmiStatus, dmiNnz
    character(len=100) :: prog_str

    gb_exch_gpu = .false.
    gb_dmi_gpu = .false.
#if USE_CUDA
    if ( problem%useCuda .ne. useCudaTrue ) return
    call cudaExchangeInit( problem%A_exch, 2.0_DP * problem%Jfact, status, nnz )
    gb_exch_gpu = ( status .eq. 0 )
    !The DMI operator rides along with the exchange operator; without it on the GPU the DMI field
    !is added on the CPU (addDMIField)
    if ( gb_exch_gpu .and. problem%useDMI ) then
        call cudaExchangeInit( problem%A_dmi, [ problem%Dfact, problem%Dfact, problem%Dfact ], dmiStatus, dmiNnz, &
                               dmi=.true. )
        gb_dmi_gpu = ( dmiStatus .eq. 0 )
        if ( gb_dmi_gpu ) then
            write(prog_str,'(A,I0,A)') 'DMI field on the GPU (', dmiNnz, ' non-zeros)'
        else
            write(prog_str,'(A,I3,A)') 'DMI field on the CPU (GPU upload failed, status ', dmiStatus, ')'
        endif
        call displayGUIMessage( trim(prog_str) )
    endif
    select case ( status )
    case ( 0 )
        write(prog_str,'(A,I0,A,F6.2,A)') 'Exchange field on the GPU (', nnz, ' non-zeros, ', &
            real(nnz,DP) / size(problem%Jfact), ' per row)'
        call displayGUIMessage( trim(prog_str) )
        if ( cudaExchangePatterns() .gt. 0 ) then
            write(prog_str,'(A,I0,A)') 'Exchange operator stored as ', cudaExchangePatterns(), ' distinct rows'
            call displayGUIMessage( trim(prog_str) )
        endif
    case ( 1 )
        call displayGUIMessage( 'Exchange field on the CPU (MAGTENSE_EXCHANGE_GPU=0)' )
    case default
        write(prog_str,'(A,I3,A)') 'Exchange field on the CPU (GPU initialization failed, status ', status, ')'
        call displayGUIMessage( trim(prog_str) )
    end select
#endif
    end subroutine initExchangeGpu


    !>-----------------------------------------
    !> @brief
    !> Builds the kernel of the FFT demag convolution (DemagApproximationConvolution) for the plan
    !> that initDemagConvolution has set up without it in gb_demagConv. With useCuda on, the kernel
    !> goes to the GPU one component at a time and the field is from then on computed by
    !> cudaDemagConvApply in updateDemagfield; the host then never holds more than one transformed
    !> component. The CPU version, with all six components on the host, is built when MagTense is
    !> built without CUDA, when useCuda is off, when MAGTENSE_DEMAGCONV_GPU=0 is set and when the
    !> GPU initialization fails (e.g. out of memory).
    !> @param[in] problem the struct containing the problem
    !>-----------------------------------------
    subroutine initDemagConvKernel( problem )
    type(MicroMagProblem),intent(in) :: problem
    integer :: status
    real(DP) :: bytes, imagRatio
    character(len=100) :: prog_str

    gb_demag_gpu = .false.
#if USE_CUDA
    if ( problem%useCuda .eq. useCudaTrue ) then
        call cudaDemagConvInit( gb_demagConv, problem%Ms, status, bytes, imagRatio )
        !The kernel is mirrored exactly, so its transform is real up to the round-off of the FFT
        if ( imagRatio .gt. 1.0e-6_DP ) then
            write(prog_str,'(A,ES8.1,A)') 'Demag convolution: the transformed kernel has an imaginary part of ', imagRatio, ' (relative)'
            call displayGUIMessage( trim(prog_str) )
        endif
        gb_demag_gpu = ( status .eq. 0 )
        select case ( status )
        case ( 0 )
            !The plan keeps only its FFT handle, which is not needed any more. Should the GPU fail
            !later, updateDemagfield builds the CPU version from scratch.
            call freeDemagConvolution( gb_demagConv )
            write(prog_str,'(A,F8.1,A)') 'Demag convolution on the GPU (', bytes / 2.0_DP**20, ' MB)'
            call displayGUIMessage( trim(prog_str) )
        case ( 1 )
            call displayGUIMessage( 'Demag convolution on the CPU (MAGTENSE_DEMAGCONV_GPU=0)' )
        case default
            write(prog_str,'(A,I3,A)') 'Demag convolution on the CPU (GPU initialization failed, status ', status, ')'
            call displayGUIMessage( trim(prog_str) )
        end select
    endif
#endif
    if ( .not. gb_demag_gpu ) call buildDemagConvolutionKernel( gb_demagConv )
    end subroutine initDemagConvKernel

    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Calculates and returns the external field
    !> @param[in] problem, the struct containing the current problem
    !> @param[inout] solution, struct containing the current solution    
    !> @param[in] t the current time
    !>-----------------------------------------
    subroutine updateExternalField( problem, solution, t )
    type(MicroMagProblem),intent(in) :: problem         !> Problem data structure    
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure
    real(DP),intent(in) :: t
    
    real(DP) :: HextX,HextY,HextZ
    integer, save :: itimer = 0 

    call trace%begin( "updateExternalField", itimer=itimer, verbose=1 )
    
    if ( problem%solver .eq. MicroMagSolverExplicit .or. problem%solver .eq. MicroMagSolverMinimizer ) then
         !Assume the field to be constant in time (we are finding the equilibrium solution at a given applied field)
         !The three arrays hold one value each, so they are only written when that value changes
         !(initializeSolution, which allocates them, clears the flag)
        if ( .not. gb_hext_filled_valid .or. any( gb_hext_filled .ne. problem%Hext(solution%HextInd,2:4) ) ) then
            solution%HhX = problem%Hext(solution%HextInd,2)
            solution%HhY = problem%Hext(solution%HextInd,3)
            solution%HhZ = problem%Hext(solution%HextInd,4)
            gb_hext_filled = problem%Hext(solution%HextInd,2:4)
            gb_hext_filled_valid = .true.
        endif

    elseif ( problem%solver .eq. MicroMagSolverDynamic ) then

        !Interpolate to get the applied field at time t
        call interp1_MagTense( problem%Hext(:,1), problem%Hext(:,2), t, size(problem%Hext(:,1)), HextX )
        call interp1_MagTense( problem%Hext(:,1), problem%Hext(:,3), t, size(problem%Hext(:,1)), HextY )
        call interp1_MagTense( problem%Hext(:,1), problem%Hext(:,4), t, size(problem%Hext(:,1)), HextZ )

        solution%HhX = HextX
        solution%HhY = HextY
        solution%HhZ = HextZ
        gb_hext_filled_valid = .false.

    endif

    call trace%end( "updateExternalField", itimer=itimer, verbose=1 )

    end subroutine updateExternalField
    
    !>-----------------------------------------
    !> @author Rasmus Bjørk, rabj@dtu.dk, DTU, 2025
    !> @brief
    !> Calculates and returns the effective field from the anisotropy for a general crystal anisotropy
    !> @param[in] problem, the struct containing the current problem
    !> @param[inout] solution, struct containing the current solution        
    !>-----------------------------------------
    subroutine updateAnisotropy( problem, solution)
    type(MicroMagProblem),intent(in) :: problem         !> Problem data structure    
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure
    
    !real :: prefact                                    !> Multiplicative scalar factor
    type(MATRIX_DESCR) :: descr                         !>descriptor for the sparse matrix-vector multiplication
    integer, save :: itimer = 0, itimer2 = 0

    call trace%begin( "updateAnisotropy", itimer=itimer, verbose=1 )
    
    descr%type = SPARSE_MATRIX_TYPE_GENERAL
    descr%mode = SPARSE_FILL_MODE_FULL
    descr%diag = SPARSE_DIAG_NON_UNIT
       
    ! 3x3 matrix specifying the local coordinate system
    !                             [v1_x v2_x v3_x]
    !problem%CrystalAxis(i,:,:) = [v1_y v2_y v3_y]
    !                             [v1_z v2_z v3_z]
        
    ! The anisotropy matrix is given in the local coordinate system, i.e. the crystal axis,
    ! and is specified according to Eq. (2) in https://doi.org/10.1088/1361-665X/aafff8 but generalized to
    ! independent coordinates:
    !  problem%Kfact_arr(i,:,:) = [alpha1_x   alpha1_y   alpha1_z  ]
    !                             [alpha11_x  alpha11_x  alpha11_x ]
    !                             [alpha12_x  alpha12_y  alpha12_z ]   
    !                             [alpha111_x alpha111_y alpha111_z]   
    !                             [alpha112_x alpha112_y alpha112_z]   
    !                             [alpha123   0          0         ]
    !
    ! In the above matrix notation, a uniaxial anisotropy in the z-direction is given by:
    ! Uniaxial in z = [0 0 Kfact]
    !                 [0 0 0 ]
    !                 [0 0 0 ]
    !                 [0 0 0 ]
    !                 [0 0 0 ]
    !                 [0 0 0 ]
    !
    ! In the above matrix notation, a cubic anisotropy is given by (http://wpage.unina.it/mdaquino/PhD_thesis/main/node13.html):
    ! Cubic in cartesian = [0 0 0]
    !                      [0 0 0]
    !                      [Kfact1 Kfact1 Kfact1]  
    !                      [0 0 0]
    !                      [0 0 0]
    !                      [Kfact2 0 0]
    
    !Both branches loop over blocks of cells as child tasks of the task computeHeff runs this in
    !(see splitState)
    if ( gb_aniso_kind .lt. 0 ) call findAnisotropyKind( problem )
    if ( gb_aniso_kind .eq. 1 ) then
        call uniaxialAnisotropyField( problem%Kfact, problem%u_ea, solution%Mx, solution%My, solution%Mz, &
            solution%Hkx, solution%Hky, solution%Hkz )
    else if ( gb_aniso_kind .eq. 2 ) then
        !General expansion. Without any anisotropy Kfact_arr is not allocated and the field stays
        !at the zeros that initializeSolution put there.
        call trace%begin( "updateAnisotropy_calc", itimer=itimer2, verbose=2 )
        call generalAnisotropyField( problem%CrystalAxis, problem%Kfact_arr, solution%Mx, solution%My, solution%Mz, &
            solution%Hkx, solution%Hky, solution%Hkz )
        call trace%end( "updateAnisotropy_calc", itimer=itimer2, verbose=2 )
    end if
    call trace%end( "updateAnisotropy", itimer=itimer, verbose=1 )

    end subroutine updateAnisotropy    

    !>-----------------------------------------
    !> @author Frederik L. Durhuus, fladu@dtu.dk, DTU, 2026
    !> Lightly edited function from ChatGPT
    !> Fills an array, z, with Gaussian distributed random numbers of mean 0 and standard deviation 1
    !> Uses the Marsaglia polar method to map uniformly distributed random numbers onto a Gaussian distribution
    !> TODO : Put this in some utilities module rather than the core script
    !>-----------------------------------------
    subroutine GenerateGaussianArray(z)
    real, intent(out) :: z(:)

    integer :: n, filled, batch, i
    real, allocatable :: u(:), v(:), s(:), factor(:)
    logical, allocatable :: mask(:)

    n = size(z)
    filled = 0

    ! Batch size: typically similar to output size
    ! Lower limit to avoid efficiency issues and upper limit to avoid excessively large arrays
    batch = min(max(64, n), 8192)

    allocate(u(batch), v(batch), s(batch), factor(batch), mask(batch))

    do while (filled < n)

        ! Generate uniform random numbers
        call random_number(u)
        call random_number(v)

        ! Transform to [-1,1]
        u = 2.0*u - 1.0
        v = 2.0*v - 1.0

        ! Compute radius
        s = u*u + v*v

        ! Acceptance mask
        mask = (s < 1.0) .and. (s > 0.0)

        where(mask)
            factor = sqrt(-2.0*log(s)/s)
        end where

        ! Store accepted numbers
        do i = 1, batch
            if (mask(i)) then
                if (filled < n) then
                    filled = filled + 1
                    z(filled) = u(i)*factor(i)
                end if

                if (filled < n) then
                    filled = filled + 1
                    z(filled) = v(i)*factor(i)
                end if
            end if

            if (filled >= n) exit
        end do

    end do

    deallocate(u,v,s,factor,mask)

    end subroutine GenerateGaussianArray

    !>-----------------------------------------
    !> @author Frederik L. Durhuus, fladu@dtu.dk, DTU, 2026
    !> Calculates and returns the thermal field
    !>-----------------------------------------
    subroutine updateThermalField( problem, solution )
    type(MicroMagProblem),intent(in) :: problem         !> Problem data structure
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure

    integer :: ntot
    real,dimension(:),allocatable :: GaussianArray

    ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz
    call ensureFieldArrays( solution, ntot )
    allocate(GaussianArray(3*ntot))
    call GenerateGaussianArray(GaussianArray)

    solution%HtX = GaussianArray(1:ntot) * problem%Tfact
    solution%HtY = GaussianArray(ntot+1:2*ntot) * problem%Tfact
    solution%HtZ = GaussianArray(2*ntot+1:3*ntot) * problem%Tfact

    end subroutine updateThermalField

    !> Wrapper function so we can construct a pointer for updateThermalField
    !>  and future thermal update functions that does not require any arguments
    subroutine updateThermal_wrapper()
        call updateThermalField( gb_problem, gb_solution)
    end subroutine updateThermal_wrapper


#if USE_CDFMM
subroutine updateDemagfieldDipFmm(problem, solution)
  type(MicroMagProblem), intent(inout) :: problem
  type(MicroMagSolution), intent(inout) :: solution
  integer :: ierr
  character(len=512) :: message
  integer, save :: itimer = 0

  call trace%begin( "updateDemagfieldDipFmm", itimer=itimer, verbose=1 )

  call evaluateDipFmm(problem, solution, ierr, message)
  if (ierr /= 0) then
      ! Evaluation errors are rare and normally indicate a lost CUDA context.
      ! Preserve the Python process and complete the solve with the established
      ! CPU demag implementation instead of invoking STOP/ERROR STOP.
      !$omp taskwait
      call displayGUIMessage('dip-fmm evaluation failed: '//trim(message))
      call displayGUIMessage('Falling back to the regular CPU demag calculation')
      call destroyDipFmm()
      problem%use_cdfmm = .false.
      problem%useCuda = useCudaFalse
      call ComputeDemagfieldTensor(problem)
      call updateDemagfield(problem, solution)
      call trace%end( "updateDemagfieldDipFmm", itimer=itimer, verbose=1 )
      return
  end if

  call applyShapeCorrection(problem, solution)

  if (problem%CV > 0) then
      solution%HmX = solution%HmX + solution%HmX*problem%CV*sqrt(-2d0*log(solution%u1))*cos(2d0*pi*solution%u2)
      solution%HmY = solution%HmY + solution%HmY*problem%CV*sqrt(-2d0*log(solution%u3))*cos(2d0*pi*solution%u4)
      solution%HmZ = solution%HmZ + solution%HmZ*problem%CV*sqrt(-2d0*log(solution%u5))*cos(2d0*pi*solution%u6)
  end if

  call trace%end( "updateDemagfieldDipFmm", itimer=itimer, verbose=1 )
end subroutine updateDemagfieldDipFmm
#endif


    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Calculates and returns the effective demag field
    !> @param[in] problem, the struct containing the current problem
    !> @param[inout] solution, struct containing the current solution        
    !>-----------------------------------------
    subroutine updateDemagfield( problem, solution)
    type(MicroMagProblem),intent(in) :: problem         !> Problem data structure    
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure
    integer :: stat,ntot,i
    type(matrix_descr) :: descr
    real(SP) :: pref,alpha,beta
    complex(kind=4) :: alpha_c, beta_c
    real(SP), dimension(:), allocatable :: temp, mx, my, mz
    real(DP), dimension(:), allocatable :: Hx, Hy, Hz   !> Demag field of the convolution, in double precision
    logical :: convOnGpu                                !> The convolution of this call was done on the GPU
    character*(100) :: prog_str
    integer, save :: itimer = 0

    if ( problem%useDemag .eq. useDemagFalse ) then
        solution%HmX(:) = 0.
        solution%HmY(:) = 0.
        solution%HmZ(:) = 0.
        return
    endif
    
    call trace%begin( "updateDemagfield", itimer=itimer, verbose=1 )
    
    descr%type = SPARSE_MATRIX_TYPE_GENERAL
    descr%mode = SPARSE_FILL_MODE_FULL
    descr%diag = SPARSE_DIAG_NON_UNIT
    
    ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz
    
    ! Convert the magnetization to single precision before the demag calculation
    if ( .not. allocated(solution%Mx_s) ) allocate( solution%Mx_s(ntot), solution%My_s(ntot), solution%Mz_s(ntot) )
    solution%Mx_s = real(solution%Mx, SP)
solution%My_s = real(solution%My, SP)
    solution%Mz_s = real(solution%Mz, SP)

    if ( ( problem%demag_approximation .eq. DemagApproximationThreshold ) .or. ( problem%demag_approximation .eq. DemagApproximationThresholdFraction ) ) then
        if ( problem%useCuda .eq. useCudaFalse ) then
            !Do the matrix multiplications using sparse matrices
            alpha = 1.0
            beta = 0.
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(1)%A, descr, solution%Mx_s, beta, solution%HmX )
            beta = 1.0
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(2)%A, descr, solution%My_s, beta, solution%HmX )
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(3)%A, descr, solution%Mz_s, beta, solution%HmX )
        
           
            beta = 0.
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(2)%A, descr, solution%Mx_s, beta, solution%HmY )
            beta = 1.0
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(4)%A, descr, solution%My_s, beta, solution%HmY )
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(5)%A, descr, solution%Mz_s, beta, solution%HmY )
          
            beta = 0.
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(3)%A, descr, solution%Mx_s, beta, solution%HmZ )
            beta = 1.0
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(5)%A, descr, solution%My_s, beta, solution%HmZ )
            stat = mkl_sparse_s_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha, problem%K_s(6)%A, descr, solution%Mz_s, beta, solution%HmZ )
        
        else
#if USE_CUDA
            !Do the sparse matrix multiplication using CUDA
            !call displayGUIMessage( ' runing cuda demag sparse matrix multiplication' )
            pref = sngl(1 )                              
            call cudaMatrVecMult_sparse( solution%Mx_s, solution%My_s, solution%Mz_s, solution%HmX, solution%HmY, solution%HmZ, pref )
#endif
        endif
    elseif ( problem%demag_approximation .eq. DemagApproximationConvolution ) then ! edit by Juliane, jbjbudtu.dk
        !FFT convolution on the uniform grid or the lattice of a voxelised prism grid
        !(DemagConvolution). The dense path scales the tensor columns by Ms; here the magnetization
        !of each cell, Ms*m, is passed instead
        convOnGpu = .false.
#if USE_CUDA
        if ( gb_demag_gpu ) then
            !On the GPU in single precision (cuFFT); Ms is multiplied on there
            call cudaDemagConvApply( solution%Mx_s, solution%My_s, solution%Mz_s, solution%HmX, solution%HmY, solution%HmZ, stat )
            convOnGpu = ( stat .eq. 0 )
            if ( .not. convOnGpu ) then
                !The kernel of the CPU version was released when the GPU took over, so build it again
                call displayGUIMessage( 'Demag convolution on the GPU failed - continuing on the CPU' )
                call cudaDemagConvDestroy()
                gb_demag_gpu = .false.
                call initDemagConvPlan( problem, .true. )
            endif
        endif
#endif
        if ( .not. convOnGpu ) then
            !On the CPU in double precision (MKL)
            allocate( Hx(ntot), Hy(ntot), Hz(ntot) )
            call applyDemagConvolution( gb_demagConv, problem%Ms * solution%Mx, problem%Ms * solution%My, problem%Ms * solution%Mz, Hx, Hy, Hz )
            solution%HmX = real( Hx, SP )
            solution%HmY = real( Hy, SP )
            solution%HmZ = real( Hz, SP )
            deallocate( Hx, Hy, Hz )
        endif
    elseif ( ( problem%demag_approximation .eq. DemagApproximationFFTThreshold ) .or. ( problem%demag_approximation .eq. DemagApproximationFFTThresholdFraction ) ) then

        if ( problem%useCuda .eq. useCudaFalse ) then
            !====================================================================================
            ! STALE AND UNTESTED - DO NOT RELY ON THE RESULT
            !
            ! This branch is left from an earlier attempt at applying the demag threshold in
            ! Fourier space and has not been maintained or validated since. Two things are known
            ! to be wrong with it:
            !
            !   1. The three assignments that map the back-transformed field onto HmX/HmY/HmZ are
            !      commented out below, so this branch computes HmX_c/HmY_c/HmZ_c and discards
            !      them. HmX/HmY/HmZ therefore keep whatever they held from the previous call,
            !      and the shape correction at the end of this routine accumulates onto that.
            !   2. Even with those assignments restored, the demag tensor is not corrected for a
            !      spatially varying Ms the way the dense and sparse branches are.
            !
            ! The one-time warning is raised in ComputeDemagfieldTensor, where the approximation is
            ! selected, rather than here - this routine runs once per right-hand-side evaluation.
            !====================================================================================

            !fourier transform Mx, My and Mz
            ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz

            !Convert to complex format
            do i=1,ntot
                solution%Mx_FT(i) = cmplx( solution%Mx_s(i), 0. )
                solution%My_FT(i) = cmplx( solution%My_s(i), 0. )
                solution%Mz_FT(i) = cmplx( solution%Mz_s(i), 0. )
            end do
        
            stat = DftiComputeForward( problem%desc_hndl_FFT_M_H, solution%Mx_FT )
            !normalization
            solution%Mx_FT = solution%Mx_FT / ntot
                
            stat = DftiComputeForward( problem%desc_hndl_FFT_M_H, solution%My_FT )
            !normalization
            solution%My_FT = solution%My_FT / ntot
        
            stat = DftiComputeForward( problem%desc_hndl_FFT_M_H, solution%Mz_FT )
            !normalization
            solution%Mz_FT = solution%Mz_FT / ntot
            
            !sparse matrix multiplication with the demag matrices in fourier space...                
            ! use problem%K_s(1..6) with cuda or MKL to do the sparse matrix-vector product with the FFT(M) and subsequently the IFT on the whole thing to get H
        
            !First Hx = Kxx * Mx + Kxy * My + Kxz * Mz
        
            alpha_c = cmplx(1.,0)
            beta_c = cmplx(0.,0.)
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(1)%A, descr, solution%Mx_FT, beta_c, solution%HmX_c )
            beta_c = cmplx(1.0,0.)
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(2)%A, descr, solution%My_FT, beta_c, solution%HmX_c )
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(3)%A, descr, solution%Mz_FT, beta_c, solution%HmX_c )
        
        
            !Fourier transform backwards to get the field
            stat = DftiComputeBackward( problem%desc_hndl_FFT_M_H, solution%HmX_C )
        
            !Get the field
            !solution%HmX = -problem%Mfact * real(solution%HmX_c)
            !call vsmul( ntot, real(solution%HmX_c), -problem%Mfact, solution%HmX )        
        
            !Second Hy = Kyx * Mx + Kyy * My + Kyz * Mz        
            beta_c = cmplx(0.,0.)
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(2)%A, descr, solution%Mx_FT, beta_c, solution%HmY_c )
            beta_c = cmplx(1.0,0.)
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(4)%A, descr, solution%My_FT, beta_c, solution%HmY_c )
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(5)%A, descr, solution%Mz_FT, beta_c, solution%HmY_c )
        
            !Fourier transform backwards to get the field
            stat = DftiComputeBackward( problem%desc_hndl_FFT_M_H, solution%HmY_c )

        
            !Get the field        
            !solution%HmY = -problem%Mfact * real(solution%HmY_c)
            !call vsmul( ntot, real(solution%HmY_c), -problem%Mfact, solution%HmY )
        
        
            !Third Hz = Kzx * Mx + Kzy * My + Kzz * Mz        
            beta_c = cmplx(0.,0.)
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(3)%A, descr, solution%Mx_FT, beta_c, solution%HmZ_c )
            beta_c = cmplx(1.0,0.)
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(5)%A, descr, solution%My_FT, beta_c, solution%HmZ_c )
            stat = mkl_sparse_c_mv ( SPARSE_OPERATION_NON_TRANSPOSE, alpha_c, problem%K_s_c(6)%A, descr, solution%Mz_FT, beta_c, solution%HmZ_c )
        
            !Fourier transform backwards to get the field
            stat = DftiComputeBackward( problem%desc_hndl_FFT_M_H, solution%HmZ_c )
            !finally, get the field out        
           ! solution%HmZ = -problem%Mfact * real(solution%HmZ_c)
            !call vsmul( ntot, real(solution%HmZ_c), -problem%Mfact, solution%HmZ )
        
        else
            !!No CUDA support for this part yet
            call displayGUIMessage( 'CUDA not currently supported with FFT - exiting!' )
            stop
        endif
        
    else        
        !Default way of doing the problem
        if ( problem%useCuda .eq. useCudaFalse ) then
            !Needs to be checked for proper matrix calculation (Kxx is an n x n matrix while Mx should be n x 1 column vector and the result an n x 1 column vector)
            !Note that the demag tensor is symmetric such that Kxy = Kyx and we only store what is needed.
            !======== Hmx ===========
            alpha = 1.
            beta = 0.0
            call gemv( problem%Kxx, solution%Mx_s, solution%HmX, alpha, beta )        
            beta = 1.0
            call gemv( problem%Kxy, solution%My_s, solution%HmX, alpha, beta )
            call gemv( problem%Kxz, solution%Mz_s, solution%HmX, alpha, beta )
            !======= Hmy ==========
            beta = 0.0
            call gemv( problem%Kxy, solution%Mx_s, solution%HmY, alpha, beta )
            beta = 1.0
            call gemv( problem%Kyy, solution%My_s, solution%HmY, alpha, beta )
            call gemv( problem%Kyz, solution%Mz_s, solution%HmY, alpha, beta )
            !======= Hmz =========
            beta = 0.0
            call gemv( problem%Kxz, solution%Mx_s, solution%HmZ, alpha, beta )
            beta = 1.0
            call gemv( problem%Kyz, solution%My_s, solution%HmZ, alpha, beta )
            call gemv( problem%Kzz, solution%Mz_s, solution%HmZ, alpha, beta )
        else
            pref = sngl(1)
#if USE_CUDA
            call cudaMatrVecMult( solution%Mx_s, solution%My_s, solution%Mz_s, solution%HmX, solution%HmY, solution%HmZ, pref )
#endif
        endif 
    endif
        
    !Apply shape correction
    call applyShapeCorrection( problem, solution )

    if (problem%CV > 0) then
        solution%HmX = solution%HmX + solution%HmX*problem%CV*sqrt(-2d0*log(solution%u1))*cos(2d0*pi*solution%u2)
        solution%HmY = solution%HmY + solution%HmY*problem%CV*sqrt(-2d0*log(solution%u3))*cos(2d0*pi*solution%u4)
        solution%HmZ = solution%HmZ + solution%HmZ*problem%CV*sqrt(-2d0*log(solution%u5))*cos(2d0*pi*solution%u6)
    endif
    
    call trace%end( "updateDemagfield", itimer=itimer, verbose=1 )

    end subroutine updateDemagfield


    !>-----------------------------------------
    !> @author Frederik L. Durhuus, fladu@dtu.dk, DTU, 2025
    !> @brief
    !> Adds the macrogeometry/sample shape correction onto the demagnetisation field.
    !> Factored out of updateDemagfield so that the dip-fmm demag path applies exactly the same
    !> correction.
    !> @param[in] problem, the struct containing the problem
    !> @param[inout] solution, struct containing the current solution
    !>-----------------------------------------
    subroutine applyShapeCorrection( problem, solution )
    type(MicroMagProblem),intent(in) :: problem         !> Problem data structure
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure

    integer :: ntot, i, c, lo, hi, nblocks
    real(DP),dimension(3) :: Mavg                       !> Average magnetisation
    real(DP),dimension(:,:),allocatable :: Mblock       !> Sum of the magnetisation over each block of cells

    ntot = problem%grid%nx * problem%grid%ny * problem%grid%nz
    nblocks = cellBlocks(ntot)
    allocate( Mblock(3,nblocks) )

    ! Get average magnetisation
    ! Average across micromagnetic cells, then multiply by the volume fraction of the cells so
    ! non-magnetic regions are included in the volume average. Assumes all cells have the same volume.
    ! Both passes over the cells run in blocks as tasks (see splitState); the task groups wait
    ! for these blocks only, not for the tasks of the other field terms.
    !$omp taskgroup
    do c = 1, nblocks
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, ntot )
        !$omp task default(shared) firstprivate(c, lo, hi)
        Mblock(1,c) = sum(solution%Mx(lo:hi))
        Mblock(2,c) = sum(solution%My(lo:hi))
        Mblock(3,c) = sum(solution%Mz(lo:hi))
        !$omp end task
    end do
    !$omp end taskgroup
    Mavg = 0.0_DP
    do c = 1, nblocks
        Mavg = Mavg + Mblock(:,c)
    end do
    Mavg = Mavg/ntot * problem%VfracOcc

    !$omp taskgroup
    do c = 1, nblocks
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, ntot )
        !$omp task default(shared) firstprivate(lo, hi) private(i)
        do i = lo, hi
            solution%HmX(i) = solution%HmX(i) + problem%Kxx_shape(i) * Mavg(1) * problem%Mfact(i) + problem%Kxy_shape(i) * Mavg(2) * problem%Mfact(i) + problem%Kxz_shape(i) * Mavg(3) * problem%Mfact(i)
            solution%HmY(i) = solution%HmY(i) + problem%Kxy_shape(i) * Mavg(1) * problem%Mfact(i) + problem%Kyy_shape(i) * Mavg(2) * problem%Mfact(i) + problem%Kyz_shape(i) * Mavg(3) * problem%Mfact(i)
            solution%HmZ(i) = solution%HmZ(i) + problem%Kxz_shape(i) * Mavg(1) * problem%Mfact(i) + problem%Kyz_shape(i) * Mavg(2) * problem%Mfact(i) + problem%Kzz_shape(i) * Mavg(3) * problem%Mfact(i)
        end do
        !$omp end task
    end do
    !$omp end taskgroup
    deallocate( Mblock )

    end subroutine applyShapeCorrection


    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Initializes the interaction matrices
    !> @param[inout] problem struct containing the problem information    
    !---------------------------------------------------------------------------   
    subroutine initializeInteractionMatrices( problem, solution )
    type(MicroMagProblem), intent(inout) :: problem         !> Struct containing the grid information
    type(MicroMagSolution),intent(inout) :: solution        !> Solution data structure

    integer, save :: itimer = 0
    logical :: exchDirect
#if USE_CDFMM
    integer :: cdfmm_ierr
    character(len=512) :: cdfmm_message
#endif
    call trace%begin( "initializeInteractionMatrices", itimer=itimer, verbose=1 )
    
    if ( problem%useDemag .eq. useDemagTrue ) then
        !Refuse a macrogeometry whose copies overlap before any tensor is built
        call checkMacrogeometrySpacing( problem )

        !Refuse settings the FFT demag convolution does not support, before anything is built
        if ( problem%demag_approximation .eq. DemagApproximationConvolution ) call checkDemagConvolutionInput( problem ) ! edit by Juliane, jbjbu@dtu.dk

        !Demagnetization tensor matrix
#if USE_CDFMM
        if (problem%use_cdfmm) then
            call initialiseDipFmm(problem, cdfmm_ierr, cdfmm_message)
            if (cdfmm_ierr /= 0) then
                call displayGUIMessage('dip-fmm plan creation failed: '//trim(cdfmm_message))
                ! The dense tensor holds 6 x ntot^2 entries: a fallback for a large mesh
                ! would exhaust the memory instead of reporting the dip-fmm error.
                if (size(problem%grid%pts, dim=1) > 50000) then
                    !abortMagTense rather than error stop: in a MEX an error stop ends MATLAB itself
                    call abortMagTense( 'dip-fmm plan creation failed and the mesh is too large for the dense demag fallback' )
                end if
                call displayGUIMessage('Falling back to the regular demag calculation')
                problem%use_cdfmm = .false.
                call ComputeDemagfieldTensor(problem)
            else if (len_trim(cdfmm_message) > 0) then
                call displayGUIMessage(trim(cdfmm_message))
            end if
        else
#endif
        call ComputeDemagfieldTensor( problem )
#if USE_CDFMM
        endif
#endif
    endif
    

    !Shape correction tensor
    call ComputeShapeCorrectionTensor( problem )

    !Anisotropy matrix
    call ComputeAnisotropyTerm3D( problem )
    
    !Exhange term matrix
    !On a uniform grid with the exchange field on the GPU the operator is handed over row by
    !row and never exists on the host; otherwise it is built, uploaded and released again
    call initExchangeGpuDirect( problem, solution, exchDirect )
    if ( .not. exchDirect ) then
        call ComputeExchangeTerm3D( problem%grid, problem%A_exch, problem, solution )
        call initExchangeGpu( problem )
        call releaseHostExchange( problem, solution )
        call dropReturnedExchange( problem, solution )
    endif

    !Spin-transfer torque: ( u . grad ) per cell (see addSTTField)
    call ComputeSTTOperator( problem )
    if ( problem%useSTT ) call exportSTTcsr( problem )


    call trace%end( "initializeInteractionMatrices", itimer=itimer, verbose=1 )
    end subroutine initializeInteractionMatrices


    !>-----------------------------------------
    !> @author Rasmus Bjørk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> Stops on a macrogeometry whose copies overlap. Neighbouring copies of the simulated domain are
    !> shifted by shiftVec, so along a direction with copies shiftVec is the period and has to be at
    !> least the size of the domain. Equal to grid_L the copies tile space without gaps, larger than
    !> grid_L they model an array of separated particles. A smaller shift puts magnetic material on
    !> top of itself, which is never what was meant and silently corrupts the demagnetisation field.
    !> The usual cause is measuring the period between the centres of the two end cells, (n-1)*dx,
    !> rather than between the outer faces of the domain, n*dx.
    !> The copies are only built on the uniform grid, so that is the only grid type checked.
    !> @param[in] problem the struct containing the problem
    !---------------------------------------------------------------------------
    subroutine checkMacrogeometrySpacing( problem )
    type(MicroMagProblem),intent(in) :: problem         !> Problem data structure

    real(DP),dimension(3) :: L                          !> Size of the simulated domain
    integer :: idim                                     !> Loop counter over the three directions
    character(len=1),dimension(3),parameter :: axisName = [ 'x', 'y', 'z' ]
    character*(100) :: prog_str

    if ( problem%grid%gridType .ne. gridTypeUniform ) return

    L = [ problem%grid%Lx, problem%grid%Ly, problem%grid%Lz ]
    do idim = 1, 3
        !The relative tolerance accepts a shiftVec that equals grid_L up to round-off, as it does
        !when the two are computed in different ways on the calling side
        if ( problem%macrogrid%n_macro(idim) .gt. 0 .and. &
             problem%macrogrid%shiftVec(idim) .lt. L(idim) * ( 1.0_DP - 1.0e-9_DP ) ) then
            call displayGUIMessage( 'MagTense: the periodic copies of the macrogeometry overlap' )
            write(prog_str,'(A,A,A,ES11.4,A,ES11.4,A)') 'MagTense: shiftVec(', axisName(idim), ') = ', &
                problem%macrogrid%shiftVec(idim), ' m < grid_L = ', L(idim), ' m'
            call displayGUIMessage( trim(prog_str) )
            call displayGUIMessage( 'MagTense: shiftVec is the period, the full length of the domain,' )
            call displayGUIMessage( 'MagTense: not the distance between the centres of the end cells.' )
            call displayGUIMessage( 'MagTense: use shiftVec = grid_L for a gapless periodic medium,' )
            call displayGUIMessage( 'MagTense: or larger than grid_L for separated particles.' )
            call abortMagTense( 'checkMacrogeometrySpacing: the macrogeometry copies overlap' )
        endif
    end do

    end subroutine checkMacrogeometrySpacing
    
    !>-----------------------------------------
    !> @author Juliane Bjørn Budde, jbjbu@dtu.dk, DTU, 2026
    !> @brief
    !> Stops on settings that FFT demag convolution (DemagApproximationConvolution) does not support.
    !> Convolution relies on the translation invariance of a uniform grid, so it takes a uniform
    !> grid or a grid of unstructured prisms that is a voxelised solid (equal axis-aligned cells
    !> on one lattice, see findVoxelLattice), but no tetrahedra or graded prisms;
    !> it does not yet include the periodic copies of the macrogeometry and stores no dense demag tensor
    !> that would be written to or read from disk.
    !> Always uses the cell-averaged (Newell, DOI: 10.1029/93JB00694) tensor, from its asymptotic
    !> expansion beyond about 10 cells (see DemagConvolution)
    !> @param[in] problem the struct containing the problem.
    !---------------------------------------------------------------------------
    subroutine checkDemagConvolutionInput( problem )
    type(MicroMagProblem),intent(in) :: problem ! Problem data structure
    integer :: n(3), stat
    real(DP) :: h(3)
    integer,allocatable,dimension(:) :: cellBox
    character(len=80) :: why
    character(len=100) :: prog_str

    if ( problem%grid%gridType .eq. gridTypeUnstructuredPrisms ) then
        call findVoxelLattice( problem%grid%pts, problem%grid%abc, n, h, cellBox, stat, why )
        if ( stat .ne. 0 ) then
            call displayGUIMessage( 'MagTense: the convolution demag approximation needs a prism grid' )
            call displayGUIMessage( 'MagTense: of equal axis-aligned cells on one lattice, but' )
            call displayGUIMessage( 'MagTense: ' // trim(why) )
            call abortMagTense( 'checkDemagConvolutionInput: the prisms are not on one lattice' )
        endif
        write(prog_str,'(A,I0,A,I0,A,I0,A,F5.3,A)') 'Demag convolution on a ', n(1), ' x ', n(2), ' x ', n(3), &
            ' lattice (', real( size(cellBox), DP ) / ( real( n(1), DP ) * n(2) * n(3) ), ' filled)'
        call displayGUIMessage( trim(prog_str) )
    elseif ( problem%grid%gridType .ne. gridTypeUniform ) then
        call displayGUIMessage( 'MagTense: the convolution demag approximation needs a uniform grid' )
        call displayGUIMessage( 'MagTense: or a prism grid of equal axis-aligned cells on one lattice' )
        call abortMagTense( 'checkDemagConvolutionInput: convolution needs a uniform grid' )
    endif
    if ( .not. all( problem%macrogrid%n_macro .eq. 0 ) ) then
        call displayGUIMessage( 'MagTense: the convolution demag approximation does not currently include' )
        call displayGUIMessage( 'MagTense: the periodic copies of the macrogeometry (n_macro)' )
        call abortMagTense( 'checkDemagConvolutionInput: convolution does not support n_macro' )
    endif
    if ( problem%demagTensorReturnState .gt. DemagTensorReturnMemory .or. &
         problem%demagTensorLoadState .gt. DemagTensorReturnMemory ) then
        call displayGUIMessage( 'MagTense: the convolution demag approximation stores no demag tensor' )
        call displayGUIMessage( 'MagTense: that can be written to or read from disk' )
        call abortMagTense( 'checkDemagConvolutionInput: convolution has no tensor file' )
    endif
#if USE_CDFMM
    if ( problem%use_cdfmm ) then
        call displayGUIMessage( 'MagTense: the convolution demag approximation cannot be combined with the FMM (dip-fmm)' )
        call abortMagTense( 'checkDemagConvolutionInput: convolution and FMM both selected' )
    endif
#endif
    if ( problem%useAvgN .ne. useAvgNTrue ) then
        call displayGUIMessage( 'MagTense: the convolution demag approximation always uses the' )
        call displayGUIMessage( 'MagTense: cell-averaged tensor, so useAvgN = 0 is ignored' )
    endif

    end subroutine checkDemagConvolutionInput


    !>-----------------------------------------
    !> @brief
    !> Sets up the plan of the FFT demag convolution (gb_demagConv) for the grid: the uniform grid
    !> itself, or the bounding box of the lattice of a voxelised prism grid with the box index of
    !> every cell (findVoxelLattice; checkDemagConvolutionInput has accepted the grid already)
    !> @param[in] problem the struct containing the problem
    !> @param[in] buildKernel build the kernel on the host now (see initDemagConvolution)
    !>-----------------------------------------
    subroutine initDemagConvPlan( problem, buildKernel )
    type(MicroMagProblem),intent(in) :: problem
    logical,intent(in) :: buildKernel
    integer :: n(3), stat
    real(DP) :: h(3)
    integer,allocatable,dimension(:) :: cellBox
    character(len=80) :: why

    if ( problem%grid%gridType .eq. gridTypeUnstructuredPrisms ) then
        call findVoxelLattice( problem%grid%pts, problem%grid%abc, n, h, cellBox, stat, why )
        !Not reached: checkDemagConvolutionInput has stopped on such a grid. This also runs from the
        !field loop (the GPU fallback in updateDemagfield), inside an OpenMP parallel region, where
        !abortMagTense must not be called
        if ( stat .ne. 0 ) error stop 'initDemagConvPlan: the prisms are not on one lattice'
        call initDemagConvolution( gb_demagConv, n, h, buildKernel=buildKernel, cellBox=cellBox )
    else
        call initDemagConvolution( gb_demagConv, (/ problem%grid%nx, problem%grid%ny, problem%grid%nz /), &
            (/ problem%grid%dx, problem%grid%dy, problem%grid%dz /), buildKernel=buildKernel )
    endif

    end subroutine initDemagConvPlan
    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Sets up the grid for the model. Only uniform grid is supported currently, but this will change in due time
    !> @param[inout] grid the struct that contains the information about the current grid
    !>-----------------------------------------
    
    subroutine setupGrid( grid )
    type(MicroMagGrid),intent(inout) :: grid            !> Grid information to be generated
    integer :: i,j,k,ind
    integer, save :: itimer = 0
    call trace%begin( "setupGrid", itimer=itimer, verbose=1 )
    
    !Setup the grid depending on which type of grid it is
    if ( grid%gridType .eq. gridTypeUniform ) then
         
        !Allocate the grid
        allocate( grid%x(grid%nx,grid%ny,grid%nz),grid%y(grid%nx,grid%ny,grid%nz),grid%z(grid%nx,grid%ny,grid%nz) )
        allocate( grid%dV( grid%nx * grid%ny * grid%nz ) )
        allocate( grid%pts(grid%nx*grid%ny*grid%nz,3) )
        grid%pts(:,:) = 0.
        
        if ( grid%nx .gt. 1 ) then
            grid%dx = grid%Lx / grid%nx
            do i=1,grid%nx
                grid%x(i,:,:) = -grid%Lx/2 + (i-1) * grid%dx + grid%dx/2
            end do
            
        else
            grid%x(:,:,:) = 0.
            grid%dx = grid%Lx
        endif
    
        if ( grid%ny .gt. 1 ) then
            grid%dy = grid%Ly / grid%ny
            do i=1,grid%ny
                grid%y(:,i,:) = -grid%Ly/2 + (i-1) * grid%dy + grid%dy/2
            end do
        else
            grid%y(:,:,:) = 0.
            grid%dy = grid%Ly
        endif

        if ( grid%nz .gt. 1 ) then
            grid%dz = grid%Lz / grid%nz
            do i=1,grid%nz
                grid%z(:,:,i) = -grid%Lz/2 + (i-1) * grid%dz + grid%dz/2
            end do
        else
            grid%z(:,:,:) = 0.
            grid%dz = grid%Lz
        endif

        grid%dV(:) = grid%dx * grid%dy * grid%dz
        do k=1,grid%nz
            do j=1,grid%ny
                do i=1,grid%nx
                    ind  = i + (j-1) * grid%nx + (k-1) * grid%ny * grid%nx
                    grid%pts( ind, 1 ) = grid%x(i,j,k)
                    grid%pts( ind, 2 ) = grid%y(i,j,k)
                    grid%pts( ind, 3 ) = grid%z(i,j,k)
                end do
            end do
        end do
    endif
    call trace%end( "setupGrid", itimer=itimer, verbose=1 )
    end subroutine setupGrid
    
    
    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2022
    !> @brief
    !> Calculates and returns the demag field tensor
    !> The calculations
    !> @param[inout] problem, the struct containing the problem
    
    !>-----------------------------------------
    subroutine ComputeDemagfieldTensor( problem )
    type(MicroMagProblem),intent(inout) :: problem                !> Grid data structure    
    
    type(MagTile),dimension(1) :: tile                            !> Tile representing the current tile under consideration
    real(DP),dimension(:,:),allocatable :: H                      !> The field and the corresponding evaluation point arrays
    integer :: i,j,k,nx,ny,nz,ntot,ind                            !> Internal counters and index variables
    integer :: i_a,j_a,k_a,nx_ave,ny_ave,nz_ave                   !> Internal counters and index variables for avering the demag tensor over the recieving tile
    real(DP),dimension(:),allocatable :: dx,dy,dz
    real(DP), dimension(:,:),allocatable :: pts_arr
    real(DP), dimension(:,:),allocatable :: obs_size_arr          !> Array containing the size of the observation tile for the average prism demag tensor
    real(DP),dimension(:,:,:,:),allocatable :: Nout,Noutave       !> Temporary storage for the demag tensor            
    integer,dimension(4) :: indx_ele
    integer,dimension(4) :: indx_ele_tgt                          !> Node indices of the receiving tetrahedron
    real(DP),dimension(3,4) :: vert_src, vert_tgt                 !> Vertices of the source and receiving tetrahedron
    real(DP),dimension(3,3) :: N_tet                              !> Exact tetrahedron-tetrahedron averaged demag tensor
    integer :: ierr_tet                                           !> Status of the exact tetrahedron-tetrahedron tensor
    integer :: n_tet_pair_err                                     !> Number of element pairs the exact tensor could not evaluate
    real(8) :: tet_stats_t0                                       !> Assembly start (tet-pair-stats measurement)
    character(200) :: tet_err_str
    real :: rate
    !integer :: c1,c2,cr,cm
    character(10) :: prog_str
    integer, save :: itimer = 0
    integer,dimension(3) :: n_macro
    real(DP),dimension(3) :: shiftVec
    
    call trace%begin( "ComputeDemagfieldTensor", itimer=itimer, verbose=1 )
    
    ! First initialize the system_clock
    !call system_clock(count_rate=cr)
    !call system_clock(count_max=cm)
    !rate = REAL(cr)
    
    nx = problem%grid%nx
    ny = problem%grid%ny
    nz = problem%grid%nz
    ntot = nx * ny * nz
    
    !The number of tiles to average the receiving tile over
    nx_ave = problem%N_ave(1)
    ny_ave = problem%N_ave(2)
    nz_ave = problem%N_ave(3)

    !Macrogeometry info (added by F. Durhuus)
    n_macro = problem%macrogrid%n_macro
    shiftVec = problem%macrogrid%shiftVec

    !The FFT convolution keeps only the transformed tensor of every cell offset (DemagConvolution)
    !and none of the dense matrices below. Ms is applied to M in updateDemagfield instead.
    if ( problem%demag_approximation .eq. DemagApproximationConvolution ) then ! edit by Juliane, jbjbu@dtu.dk
        !The kernel is built by initDemagConvKernel: straight onto the GPU with CUDA, on the host otherwise
        call initDemagConvPlan( problem, .false. )
        call initDemagConvKernel( problem )
        call trace%end( "ComputeDemagfieldTensor", itimer=itimer, verbose=1 )
        return
    endif

    !Demag tensor components
    allocate( problem%Kxx(ntot,ntot), problem%Kxy(ntot,ntot), problem%Kxz(ntot,ntot) )
    allocate( problem%Kyy(ntot,ntot), problem%Kyz(ntot,ntot) )
    allocate( problem%Kzz(ntot,ntot) )
        
        
    if ( problem%demagTensorLoadState .gt. DemagTensorReturnMemory ) then
        call loadDemagTensorFromDisk( problem )
    else

        !CALL SYSTEM_CLOCK(c1)
 
        !call omp_set_num_threads(1)               
        if ( problem%grid%gridType .eq. gridTypeUniform ) then
            
            allocate(obs_size_arr(ntot,3))
            obs_size_arr(:,1) = problem%grid%dx
            obs_size_arr(:,2) = problem%grid%dy
            obs_size_arr(:,3) = problem%grid%dz
            
            !for each element find the tensor for all evaluation points (i.e. all elements)    
            !======== NOTE ===============
            ! this parallelization seem to give issues when compiled with matlab in debug mode
            !$OMP PARALLEL DO collapse(3) SHARED(problem, nx, ny, nz, ntot, obs_size_arr, n_macro, shiftVec) PRIVATE(ind, tile, H, Nout, pts_arr) default(none)
            do k=1,nz
                do j=1,ny                
                    do i=1,nx
                        if (problem%useAvgN .eq. useAvgNTrue) then
                            !Setup average N template tile
                            tile(1)%tileType = 8 !(for avgPrism)
                        else
                            !Setup template tile
                            tile(1)%tileType = 2 !(for prism)
                        endif
                        !Dimensions of the tile
                        tile(1)%a = problem%grid%dx
                        tile(1)%b = problem%grid%dy
                        tile(1)%c = problem%grid%dz
                        tile(1)%exploitSymmetry = 0 !0 for no and this is important
                        tile(1)%rotAngles(:) = 0.   !ensure that these are indeed zero
                        tile(1)%M(:) = 0.
                        
                        !Set the center of the tile to be the current point
                        tile(1)%offset(1) = problem%grid%x(i,j,k)
                        tile(1)%offset(2) = problem%grid%y(i,j,k)
                        tile(1)%offset(3) = problem%grid%z(i,j,k)
                        
                        allocate(Nout(1,ntot,3,3))
                        allocate(H(ntot,3))

                        allocate(pts_arr(ntot,3))
                        pts_arr(:,1) =  problem%grid%pts(:,1)
                        pts_arr(:,2) =  problem%grid%pts(:,2)
                        pts_arr(:,3) =  problem%grid%pts(:,3)

                        if (all(n_macro == 0)) then

                            if (problem%useAvgN .eq. useAvgNTrue) then
                                ! Non-periodic, average prism tensor
                                call getFieldFromTiles(tile, H, pts_arr, 1, ntot, Nout, .false., &
                                    Obs_size=obs_size_arr)
                            else
                                ! Non-periodic, point prism tensor
                                call getFieldFromTiles(tile, H, pts_arr, 1, ntot, Nout, .false.)
                            end if

                        else

                            if (problem%useAvgN .eq. useAvgNTrue) then
                                ! Periodic, average prism tensor
                                call getFieldFromTiles_PBC(tile, H, pts_arr, 1, ntot, n_macro, &
                                    shiftVec, Nout, .false., Obs_size=obs_size_arr)
                            else
                                ! Periodic, point prism tensor
                                call getFieldFromTiles_PBC(tile, H, pts_arr, 1, ntot, n_macro, &
                                    shiftVec, Nout, .false.)
                            end if

                        end if
                        !Copy Nout into the proper structure used by the micro mag model
                        ind = (k-1) * nx * ny + (j-1) * nx + i
                    
                        problem%Kxx(:,ind) = sngl(Nout(1,:,1,1))
                        problem%Kxy(:,ind) = sngl(Nout(1,:,1,2))
                        problem%Kxz(:,ind) = sngl(Nout(1,:,1,3))
                    
                        !Not stored due to symmetry  (Kxy = Kyx)
                        !Kyx(ind,:) = Nout(1,:,2,1)
                        problem%Kyy(:,ind) = sngl(Nout(1,:,2,2))
                        problem%Kyz(:,ind) = sngl(Nout(1,:,2,3))
                    
                        !Not stored due to symmetry (Kxz = Kzx)
                        !Kzx(ind,:) = Nout(1,:,3,1)
                        !Not stored due to symmetry (Kyz = Kzy)
                        !Kzy(ind,:) = Nout(1,:,3,2)
                        problem%Kzz(:,ind) = sngl(Nout(1,:,3,3))
                    
                        !Clean up
                        deallocate(pts_arr)
                        deallocate(Nout)
                        deallocate(H)
                    enddo
                enddo
            enddo
            !$OMP END PARALLEL DO

            
            deallocate(obs_size_arr)
        elseif ( problem%grid%gridType .eq. gridTypeTetrahedron ) then

            if ( problem%useAvgN .eq. useAvgNTrue ) then

                !Exact, analytically averaged tetrahedron-source to
                !tetrahedron-target demagnetization tensor. Both the source and
                !the receiving cell are finite tetrahedra here, so the tensor is
                !the one that satisfies < H >_{V_t} = N M rather than the field
                !of the source evaluated at the receiving centroid.
                !
                !The average is analytical, so the nx_ave/ny_ave/nz_ave
                !sub-sampling counts play no role for this grid type.
                !
                !This is markedly more expensive than the centroid evaluation
                !below (sixteen analytical face-pair integrals per element pair
                !instead of four face solutions per point), which is the price
                !of the exact average. Setting useAvgN to false selects the
                !previous centroid behaviour.

                !displayGUIMessage performs Fortran I/O, which must not be called
                !from inside the parallel region, so failures are counted here
                !and reported once the loop has finished.
                n_tet_pair_err = 0
                call tet_pair_stats_reset()
                tet_stats_t0 = omp_get_wtime()

                !$OMP PARALLEL DO SHARED(problem) PRIVATE(ind, i, j, indx_ele, indx_ele_tgt, vert_src, vert_tgt, N_tet, ierr_tet) REDUCTION(+:n_tet_pair_err)
                do i=1,nx
                    indx_ele = problem%grid%elements(:,i)
                    vert_src = problem%grid%nodes(:,indx_ele)

                    ind = i

                    do j=1,ntot
                        indx_ele_tgt = problem%grid%elements(:,j)
                        vert_tgt = problem%grid%nodes(:,indx_ele_tgt)

                        call getN_tensor_tetrahedron_tetrahedron( vert_src, vert_tgt, N_tet, ierr_tet )

                        if ( ierr_tet .ne. tetPairOk ) then
                            n_tet_pair_err = n_tet_pair_err + 1
                        endif

                        problem%Kxx(j,ind) = sngl(N_tet(1,1))
                        problem%Kxy(j,ind) = sngl(N_tet(1,2))
                        problem%Kxz(j,ind) = sngl(N_tet(1,3))

                        !Not stored due to symmetry  (Kxy = Kyx)
                        problem%Kyy(j,ind) = sngl(N_tet(2,2))
                        problem%Kyz(j,ind) = sngl(N_tet(2,3))

                        !Not stored due to symmetry (Kxz = Kzx, Kyz = Kzy)
                        problem%Kzz(j,ind) = sngl(N_tet(3,3))
                    enddo
                enddo
                !$OMP END PARALLEL DO
                call tet_pair_stats_report( omp_get_wtime() - tet_stats_t0 )

                if ( n_tet_pair_err .gt. 0 ) then
                    write(tet_err_str,'(A,I0,A)') 'Exact tetrahedron-tetrahedron demag tensor failed for ', &
                        n_tet_pair_err, ' element pairs - check the mesh for degenerate elements'
                    call displayGUIMessage( trim(tet_err_str) )
                endif

            else

                if (nx_ave*ny_ave*nz_ave > 1) then
                    call displayGUIMessage( 'Averaging the N_tensor not supported for this tile type' )
                endif

                !$OMP PARALLEL DO SHARED(problem) PRIVATE(ind, indx_ele, tile, H, Nout, pts_arr, i)

                !for each tile find the tensor for all evaluation points (i.e. all tiles)
                do i=1,nx
                    !Setup template tile
                    tile(1)%tileType = 5 !(for tetrahedron)
                    tile(1)%exploitSymmetry = 0 !0 for no and this is important
                    tile(1)%rotAngles(:) = 0. !ensure that these are indeed zero
                    tile(1)%M(:) = 0.

                    indx_ele = problem%grid%elements(:,i)
                    tile(1)%vert(:,:) = problem%grid%nodes(:,indx_ele)

                    allocate(Nout(1,ntot,3,3))
                    allocate(H(ntot,3))

                    call getFieldFromTiles( tile, H, problem%grid%pts, 1, ntot, Nout, .false. )

                    !Copy Nout into the proper structure used by the micro mag model
                    ind = i

                    problem%Kxx(:,ind) = sngl(Nout(1,:,1,1))
                    problem%Kxy(:,ind) = sngl(Nout(1,:,1,2))
                    problem%Kxz(:,ind) = sngl(Nout(1,:,1,3))

                    !Not stored due to symmetry  (Kxy = Kyx)
                    !Kyx(ind,:) = Nout(1,:,2,1)
                    problem%Kyy(:,ind) = sngl(Nout(1,:,2,2))
                    problem%Kyz(:,ind) = sngl(Nout(1,:,2,3))

                    !Not stored due to symmetry (Kxz = Kzx)
                    !Kzx(ind,:) = Nout(1,:,3,1)
                    !Not stored due to symmetry (Kyz = Kzy)
                    !Kzy(ind,:) = Nout(1,:,3,2)
                    problem%Kzz(:,ind) = sngl(Nout(1,:,3,3))

                    !Clean up
                    deallocate(Nout)
                    deallocate(H)
                end do

                !$OMP END PARALLEL DO

            endif

        elseif ( problem%grid%gridType .eq. gridTypeUnstructuredPrisms ) then
            !call displayGUIMessage( 'Constructing the Tensormap' )
            !call ConstructDemagTensorMap( problem )
            !call displayGUIMessage( 'Done constructing the Tensormap' )
            !$OMP PARALLEL DO SHARED(problem) PRIVATE(ind, tile, H, Nout,Noutave,dx,dy,dz,pts_arr)
            
            !for each tile find the tensor for all evaluation points (i.e. all tiles)
            do i=1,ntot
                if (problem%useAvgN .eq. useAvgNTrue) then
                    !Setup average N template tile
                    tile(1)%tileType = 8 !(for avgPrism)
                else
                    !Setup template tile
                    tile(1)%tileType = 2 !(for prism)
                endif
                tile(1)%exploitSymmetry = 0 !0 for no and this is important
                tile(1)%rotAngles(:) = 0.   !ensure that these are indeed zero
                tile(1)%M(:) = 0.
            
                !Dimensions of the tile
                tile(1)%a = problem%grid%abc(i,1)
                tile(1)%b = problem%grid%abc(i,2)
                tile(1)%c = problem%grid%abc(i,3)
                
                !Set the center of the tile to be the current point
                tile(1)%offset(1) = problem%grid%pts(i,1)
                tile(1)%offset(2) = problem%grid%pts(i,2)
                tile(1)%offset(3) = problem%grid%pts(i,3)
                
                allocate(Nout(1,ntot,3,3))
                allocate(H(ntot,3))
                
                allocate(Noutave(1,ntot,3,3))
                allocate(dx(ntot))
                allocate(dy(ntot))
                allocate(dz(ntot))
                allocate(pts_arr(ntot,3))
                
                Noutave(1,:,:,:) = 0;

                !Calculate the spacing between the points to do average in
                !Note that abc is the full side length of the tile - it is divided with 2 in the demag tensor calculation to make it compatible to the expression in Smith_2010
                dx = problem%grid%abc(:,1)/(nx_ave+1)
                dy = problem%grid%abc(:,2)/(ny_ave+1)
                dz = problem%grid%abc(:,3)/(nz_ave+1)

                do k_a=1,nz_ave
                    do j_a=1,ny_ave                
                        do i_a=1,nx_ave
                            pts_arr(:,1) =  (problem%grid%pts(:,1)-problem%grid%abc(:,1)/2)+dx(:)*i_a
                            pts_arr(:,2) =  (problem%grid%pts(:,2)-problem%grid%abc(:,2)/2)+dy(:)*j_a
                            pts_arr(:,3) =  (problem%grid%pts(:,3)-problem%grid%abc(:,3)/2)+dz(:)*k_a
                            
                            if (problem%useAvgN .eq. useAvgNTrue) then
                                !Use the average prism tensor
                                call getFieldFromTiles( tile, H, pts_arr, 1, ntot, Nout, .false., obs_size = problem%grid%abc)
                            else
                                !Use the point prism tensor
                                !call getFieldFromTiles( tile, H, problem%grid%pts, 1, ntot, Nout, .false. )
                                call getFieldFromTiles( tile, H, pts_arr, 1, ntot, Nout, .false. )
                            endif

                            Noutave = Noutave+Nout
                        enddo
                    enddo
                enddo
                
                Nout = Noutave/(nx_ave*ny_ave*nz_ave)
                
                !Copy Nout into the proper structure used by the micro mag model
                ind = i
                    
                problem%Kxx(:,ind) = sngl(Nout(1,:,1,1))
                problem%Kxy(:,ind) = sngl(Nout(1,:,1,2))
                problem%Kxz(:,ind) = sngl(Nout(1,:,1,3))
                    
                !Not stored due to symmetry  (Kxy = Kyx)
                !Kyx(ind,:) = Nout(1,:,2,1)
                problem%Kyy(:,ind) = sngl(Nout(1,:,2,2))
                problem%Kyz(:,ind) = sngl(Nout(1,:,2,3))
                    
                !Not stored due to symmetry (Kxz = Kzx)
                !Kzx(ind,:) = Nout(1,:,3,1)
                !Not stored due to symmetry (Kyz = Kzy)
                !Kzy(ind,:) = Nout(1,:,3,2)
                problem%Kzz(:,ind) = sngl(Nout(1,:,3,3))
                
                !Clean up
                deallocate(Nout)
                deallocate(H)
                deallocate(Noutave)
                deallocate(dx)
                deallocate(dy)
                deallocate(dz)
                deallocate(pts_arr)
            end do
        
            !$OMP END PARALLEL DO
            
        endif
        
        !CALL SYSTEM_CLOCK(c2)        

        !---------- scale sources with the saturation magnetization -----------------
        do i=1,ntot
            problem%Kxx(i,:) = problem%Kxx(i,:) * problem%Ms(:)
            problem%Kxy(i,:) = problem%Kxy(i,:) * problem%Ms(:)
            problem%Kxz(i,:) = problem%Kxz(i,:) * problem%Ms(:)
            problem%Kyy(i,:) = problem%Kyy(i,:) * problem%Ms(:)
            problem%Kyz(i,:) = problem%Kyz(i,:) * problem%Ms(:)
            problem%Kzz(i,:) = problem%Kzz(i,:) * problem%Ms(:)
        end do
        !---------------------------------------------------------------------------


        !Write the demag tensors to disk if asked to do so            
        if ( problem%demagTensorReturnState .gt. DemagTensorReturnMemory ) then
            call writeDemagTensorToDisk( problem )
        endif            
        
    endif

        
    !Make a sparse matrix out of the dense matrices by specifying a threshold
    if ( ( problem%demag_approximation .eq. DemagApproximationThreshold ) .or. ( problem%demag_approximation .eq. DemagApproximationThresholdFraction ) ) then     
        call ApplyThresholdDense( problem )
    elseif ( ( problem%demag_approximation .eq. DemagApproximationFFTThreshold ) .or. ( problem%demag_approximation .eq. DemagApproximationFFTThresholdFraction ) ) then
        !The Fourier-space threshold is stale: updateDemagfield computes the transformed field for
        !this approximation but never maps it back onto HmX/HmY/HmZ, and the tensor is not
        !corrected for a spatially varying Ms. Warn loudly and once, here where the approximation
        !is selected, rather than from the per-timestep routine.
        call displayGUIMessage( '================================ WARNING ================================' )
        call displayGUIMessage( 'MagTense: the FFT demag approximations (fft_thres and' )
        call displayGUIMessage( 'fft_threshold_fraction) are stale and untested. The demagnetisation' )
        call displayGUIMessage( 'field they produce is NOT correct - it is not written back from Fourier' )
        call displayGUIMessage( 'space and it is not corrected for a spatially varying Ms.' )
        call displayGUIMessage( 'Use none, threshold or threshold_fraction instead.' )
        call displayGUIMessage( '=========================================================================' )
        call ApplyThresholdFFT( problem )
    endif

    call trace%end( "ComputeDemagfieldTensor", itimer=itimer, verbose=1 )
    
    end subroutine ComputeDemagfieldTensor

    !>-----------------------------------------
    !> @author Frederik L. Durhuus, fladu@dtu.dk, DTU, 2025
    !> Calculates and returns the shape correction tensor,
    !> which ensures that the correct sample shape is used
    !> for computing the demagnetisation field
    !> @param[inout] problem, the struct containing the problem
    !>-----------------------------------------
    subroutine ComputeShapeCorrectionTensor( problem )
    type(MicroMagProblem),intent(inout) :: problem       !> Grid data structure

    integer :: nx,ny,nz,ntot                             !> Internal counters and index variables
    real(DP),dimension(:,:),allocatable :: pts           !> Evaluation points
    real(DP),dimension(:,:,:),allocatable :: Nshape      !> Temporary storage for the demag tensor
    real(DP),allocatable :: aMacro,bMacro,cMacro         !> Macrogeometry shape parameters
    real(DP),allocatable :: aSample,bSample,cSample      !> Sample shape parameters
    integer :: ntotMacro                                 !> Number of domain copies in macrogeometry
    real(DP) :: Vcell, Vdomain                           !> Volume of single cell and simulated domain
    real(DP) :: Vmagnetic                                !> Total volume of the magnetic cells
    real(DP),dimension(3) :: sampleCentre                !> Centre of the bounding box of the mesh
    integer :: idim                                      !> Loop counter over the three directions
    character*(100) :: prog_str

    ! Get number of elements
    nx = problem%grid%nx
    ny = problem%grid%ny
    nz = problem%grid%nz
    ntot = nx * ny * nz

    ! Get macrogeometry shape parameters (approximated by rectangular prism)
    aMacro = problem%macrogrid%macroShape(1)
    bMacro = problem%macrogrid%macroShape(2)
    cMacro = problem%macrogrid%macroShape(3)
    ! Get sample shape parameters (approximated by rectangular prism)
    aSample = problem%macrogrid%sampleShape(1)
    bSample = problem%macrogrid%sampleShape(2)
    cSample = problem%macrogrid%sampleShape(3)
    ! Get array of points to evaluate tensor at
    pts = problem%grid%pts

    ! getShapeTensor places both the sample and the macrogeometry prism at the origin, which holds
    ! for a uniform grid - setupGrid builds it on [-L/2, L/2] - but not for an externally supplied
    ! mesh, which commonly runs from 0 to L. Shift the evaluation points into a frame centred on
    ! the bounding box of the mesh so that the correction is evaluated at the right offsets in
    ! either case. For a grid that is already centred this shift is zero and nothing changes.
    ! The bounding box is spanned by the outer faces of the cells, not by their centres: the
    ! midpoint of the centres is off by a quarter of the difference in size of the two end cells,
    ! which on a mesh refined at one end puts the macrogeometry prism off the domain it stands for.
    ! The side lengths in abc give the faces of a prism mesh. The uniform grid has equal end cells,
    ! so its centres are exact, and a tetrahedral mesh has the shape correction disabled below.
    do idim = 1, 3
        if ( allocated(problem%grid%abc) ) then
            sampleCentre(idim) = 0.5_DP * ( minval( pts(:,idim) - 0.5_DP * problem%grid%abc(:,idim) ) &
                                          + maxval( pts(:,idim) + 0.5_DP * problem%grid%abc(:,idim) ) )
        else
            sampleCentre(idim) = 0.5_DP * ( minval(pts(:,idim)) + maxval(pts(:,idim)) )
        endif
        pts(:,idim) = pts(:,idim) - sampleCentre(idim)
    end do

    allocate(Nshape(ntot,3,3))
    call getShapeTensor(pts, ntot, aMacro, bMacro, cMacro, aSample, bSample, cSample, Nshape)

    ! Tensor components for shape correction tensor
    allocate( problem%Kxx_shape(ntot), problem%Kxy_shape(ntot), problem%Kxz_shape(ntot) )
    allocate( problem%Kyy_shape(ntot), problem%Kyz_shape(ntot) )
    allocate( problem%Kzz_shape(ntot) )

    ! Copy Nshape into the proper structure used by the micromag model
    problem%Kxx_shape = Nshape(:,1,1)
    problem%Kxy_shape = Nshape(:,1,2)
    problem%Kxz_shape = Nshape(:,1,3)

    ! By symmetry Kxy = Kyx
    problem%Kyy_shape = Nshape(:,2,2)
    problem%Kyz_shape = Nshape(:,2,3)

    ! By symmetry Kxz = Kzx and Kyz = Kzy
    problem%Kzz_shape = Nshape(:,3,3)

    ! Get volume fraction occupied
    ntotMacro = (1 + 2*problem%macrogrid%n_macro(1)) * (1 + 2*problem%macrogrid%n_macro(2)) * (1 + 2*problem%macrogrid%n_macro(3))
    Vdomain = aMacro * bMacro * cMacro / ntotMacro
    ! grid%dx, dy and dz are Lx/nx etc., which is only a cell size on a uniform grid. For the
    ! unstructured grid types the cell sizes are in grid%abc and vary between cells, so the total
    ! magnetic volume is summed directly rather than taken as ntot times one cell.
    if ( problem%grid%gridType .eq. gridTypeUniform ) then
        Vcell = problem%grid%dx * problem%grid%dy * problem%grid%dz
        Vmagnetic = ntot * Vcell
    else if ( allocated(problem%grid%abc) ) then
        Vmagnetic = sum( problem%grid%abc(:,1) * problem%grid%abc(:,2) * problem%grid%abc(:,3) )
    else
        ! Tetrahedral meshes carry no per-element size array, so the occupied fraction cannot be
        ! evaluated. The shape correction is meaningless without it, so disable it rather than
        ! scaling by a wrong number.
        Vmagnetic = 0.
    endif

    allocate( problem%VfracOcc )
    if ( Vdomain .gt. 0. ) then
        problem%VfracOcc = Vmagnetic / Vdomain
    else
        ! A zero macroShape would divide by zero here and poison every subsequent demag field with
        ! NaN, including the case where the shape tensor itself is identically zero.
        call displayGUIMessage( 'MagTense: macroShape has a zero side length - disabling the shape correction' )
        problem%VfracOcc = 0.
    endif
    !call displayGUIMessage( 'Volume fraction occupied by magnetic material :' )
    !write(prog_str,'(F20.10)') problem%VfracOcc
    !call displayGUIMessage( trim(prog_str) )

    ! Clean up
    deallocate(Nshape)

    end subroutine ComputeShapeCorrectionTensor

    !>-----------------------------------------
    !> @author Rasmus Bjørk, rabj@dtu.dk, DTU, 2020
    !> @brief
    !> Calculates the anisotropy term matrix on any grid  
    !> @param[inout] problem the data structure containing the problem
    !---------------------------------------------------------------------------   
    subroutine ComputeAnisotropyTerm3D( problem )
    type(MicroMagProblem),intent(inout) :: problem             !> Struct containing the problem
    
    integer :: nx,ny,nz,ntot, i, nK
    logical :: hasK0arr, hasCubic
    real(DP),dimension(:,:,:),allocatable :: axes
    integer, save :: itimer = 0
    
    ntot = size(problem%Ms)

    call trace%begin( "ComputeAnisotropyTerm3D", itimer=itimer, verbose=1 )
    !K0_arr may be left out (not allocated) by the caller when it is not used
    hasK0arr = .false.
    if ( allocated(problem%K0_arr) ) hasK0arr = any( problem%K0_arr .ne. 0 )
    hasCubic = any(problem%K1 .ne. 0) .or. any(problem%K2 .ne. 0)
    if ( allocated(problem%Kfact_arr) ) deallocate( problem%Kfact_arr )
    !--- We use the general formulation introduced in updateAnisotropy
    !--- If the user has specified a value for the uniaxial anisotropy or the cubic anisotropy, we use transform
    !--- those to the general matrix formulation
    !--- Kfact_arr, 18 values per cell, is only allocated when that formulation is used: not for the
    !--- uniaxial anisotropy, which has its own path, and not when there is no anisotropy at all.
    !--- updateAnisotropy and computeEnergies take a Kfact_arr that is not allocated as no general term.
    
    !The three ways of specifying the anisotropy are not combined by the code below: the uniaxial
    !K0 is evaluated through its own path in updateAnisotropy, while the cubic K1/K2 and
    !the general K0_arr share the Kfact_arr path. Combining K0 with either of the other two used to
    !drop the other term without saying so, so it is now rejected outright. K1/K2 and K0_arr are
    !compatible - they live in the same rotated frame - and are summed.
    if ( any(problem%K0 .ne. 0) .and. ( hasCubic .or. hasK0arr ) ) then
        call displayGUIMessage( 'MagTense: the uniaxial anisotropy K0 cannot be combined with K1, K2 or K0_arr' )
        call displayGUIMessage( 'MagTense: express the uniaxial term through K0_arr(:,1,:) instead, or set K0 to zero' )
        call abortMagTense( 'ComputeAnisotropyTerm3D: K0 cannot be combined with K1, K2 or K0_arr' )
    endif

    if (any(problem%K0 .ne. 0)) then !Uniaxial anisotropy
        call displayGUIMessage( 'Assuming uniaxial anisotropy' )

        !Note: this branch deliberately does not touch problem%CrystalAxis. It used to overwrite
        !row 3 with u_ea and leave rows 1 and 2 at whatever the caller passed, which produced a
        !frame that is not orthonormal in general. Nothing read it - updateAnisotropy evaluates the
        !uniaxial term from u_ea itself and never rotates - so the assignment
        !was dead, and a later change that did start using CrystalAxis here would have silently
        !inherited the broken frame. Building a proper frame from u_ea is only meaningful if the
        !uniaxial term ever moves onto the Kfact_arr path, which it cannot while K0 is exclusive
        !with K1/K2/K0_arr.
        !The field is 2 Kfact (u_ea . m) u_ea, evaluated from u_ea directly (uniaxialAnisotropyField);
        !the six products u_ea u_ea^T per cell that used to be stored here (Axx..Azz) are not needed

        
    else if ( hasK0arr .or. hasCubic ) then
        !General anisotropy. K0_arr is the base, and the cubic constants are added on top of it.
        !K0_arr holds one expansion per cell, or a single one that applies to every cell.
        allocate(problem%Kfact_arr(ntot,6,3))
        problem%Kfact_arr(:,:,:) = 0.0
        if ( hasK0arr ) then
            nK = size(problem%K0_arr,1)
            if ( nK .ne. 1 .and. nK .ne. ntot ) then
                call abortMagTense( 'ComputeAnisotropyTerm3D: K0_arr must have one expansion or one per cell' )
            endif
            do i = 1,ntot
                problem%Kfact_arr(i,:,:) = problem%K0_arr(min(i,nK),:,:) / ( mu0 * problem%Ms(i) )
            end do
        endif

        !The crystal axes: one frame per cell, a single frame for every cell, or none, which is
        !the frame of the grid (unit matrix). generalAnisotropyField reads one frame per cell.
        if ( .not. allocated(problem%CrystalAxis) ) then
            allocate( problem%CrystalAxis(ntot,3,3) )
            problem%CrystalAxis = 0.0_DP
            problem%CrystalAxis(:,1,1) = 1.0_DP
            problem%CrystalAxis(:,2,2) = 1.0_DP
            problem%CrystalAxis(:,3,3) = 1.0_DP
        else if ( size(problem%CrystalAxis,1) .eq. 1 .and. ntot .gt. 1 ) then
            allocate( axes(ntot,3,3) )
            do i = 1,ntot
                axes(i,:,:) = problem%CrystalAxis(1,:,:)
            end do
            call move_alloc( axes, problem%CrystalAxis )
        else if ( size(problem%CrystalAxis,1) .ne. ntot ) then
            call abortMagTense( 'ComputeAnisotropyTerm3D: CrystalAxis must have one frame or one per cell' )
        endif

        if ( hasCubic ) then !Cubic anisotropy
            call displayGUIMessage( 'Assuming cubic anisotropy' )
            !The sign is negative because updateAnisotropy negates the whole expansion on the way
            !back out of the rotated frame, which is what makes a positive K0 an easy axis. Feeding
            !a positive K1 straight in therefore produced the field of the energy -K1*(mx^2*my^2 +
            !...), i.e. <111> easy for K1 > 0. Negating here restores the standard convention
            !E = K1*(mx^2*my^2 + my^2*mz^2 + mz^2*mx^2) + K2*mx^2*my^2*mz^2, so that K1 > 0 gives
            !<100> easy as in d'Aquino and the standard texts.
            do i = 1,size(problem%Ms)
                problem%Kfact_arr(i,3,1) = problem%Kfact_arr(i,3,1) - problem%K1(i) / ( mu0 * problem%Ms(i) )
                problem%Kfact_arr(i,3,2) = problem%Kfact_arr(i,3,2) - problem%K1(i) / ( mu0 * problem%Ms(i) )
                problem%Kfact_arr(i,3,3) = problem%Kfact_arr(i,3,3) - problem%K1(i) / ( mu0 * problem%Ms(i) )
                problem%Kfact_arr(i,6,1) = problem%Kfact_arr(i,6,1) - problem%K2(i) / ( mu0 * problem%Ms(i) )
            end do
        endif
    endif

    call trace%end( "ComputeAnisotropyTerm3D", itimer=itimer, verbose=1 )
    
    end subroutine ComputeAnisotropyTerm3D

end module LandauLifshitzSolution
