module MagTenseMicroMagPyIO
use MicroMagParameters
use trace_mod
use IO_GENERAL
    
implicit none

contains


subroutine loadMicroMagProblem( ntot, grid_n, grid_L, grid_type, u_ea, ProblemMode, solver, A0, Ms, K0, &
    gamma, alpha, temperature, nt_Hext, Hext, nt, t, m0, dem_thres, useCuda, dem_appr, N_ret, N_file_out, &
    N_load, N_file_in, setTimeDis, nt_alpha, alphat, tol, thres, useCVODE, nt_conv, t_conv, &
    conv_tol, grid_pts, grid_ele, grid_nod, grid_nnod, exch_nval, exch_nrow, exch_val, exch_rows, &
    exch_cols, grid_abc, N_ave, &
	CV, useReturnHall, useAvgN, exch_weigh, exch_meth, exch_intpn, &
	n_macro, shiftVec, macroShape, sampleShape, exchPBC, &
    passExch, exch_ncols, crysaxis, k0_arr, k1, k2, n_phase, phase_id, A_int, problem , dummy_run, &
    use_cdfmm, cdfmm_order, cdfmm_depth, cdfmm_basis, cdfmm_precision, &
    useDemag, rng_seed)
    !DEC$ ATTRIBUTES ALIAS:"loadmicromagproblem_" :: loadMicroMagProblem
    integer(4), intent(in) :: ntot, nt_conv, grid_type, nt_Hext, nt_alpha, nt, grid_nnod, exch_nval, exch_nrow, exch_ncols
    integer(4), intent(in) :: n_phase                            !> No. of materials; 1 = feature off
    integer(4),dimension(ntot),intent(in) :: phase_id            !> Material index of each cell
    real(8),dimension(n_phase,n_phase),intent(in) :: A_int       !> Interface exchange [J/m],
                                                                 !> negative = use harmonic mean
    integer(4),dimension(3),intent(in) :: grid_n
    real(8),dimension(3),intent(in) :: grid_L
    !grid_pts, grid_ele and grid_abc have ntot rows (columns for grid_ele) on the grids that use
    !them and any size otherwise; K0_arr and crysaxis have ntot rows when given and one otherwise
    real(8),dimension(:,:),intent(in) :: grid_pts
    integer(4),dimension(:,:),intent(in) :: grid_ele
    real(8),dimension(grid_nnod, 3),intent(in) :: grid_nod
    real(8),dimension(:,:),intent(in) :: grid_abc
    real(8),dimension(ntot, 3),intent(in) :: u_ea
    real(8),dimension(nt_Hext, 4),intent(in) :: Hext
    real(8),dimension(nt),intent(in) :: t
    real(8),dimension(3*ntot),intent(in) :: m0
    real(8),dimension(nt_alpha,2),intent(in) :: alphat
    !exch_val holds the non-zero entries of the exchange operator and lands in
    !problem%grid%A_exch_load%values, which is real(DP). It used to be declared integer(4) here, so
    !f2py force-cast the float64 array the caller passes down to int32 - and the entries scale as
    !1/dx**2, i.e. ~1e17 on a nanometre mesh, so they overflowed outright.
    real(8),dimension(exch_nval),intent(in) :: exch_val
    integer(4),dimension(exch_nval),intent(in) :: exch_rows, exch_cols
    real(8),dimension(nt_conv),intent(in) :: t_conv
    integer(4),intent(in) :: ProblemMode, solver, useCuda, dem_appr
    integer(4),intent(in) :: N_ret, N_load, setTimeDis, useCVODE, useReturnHall, useAvgN, useDemag, exch_meth, exch_intpn, passExch
    real(8),intent(in) :: gamma, alpha, tol, thres, conv_tol, dem_thres
	real(8),dimension(ntot),intent(in) :: A0, Ms, K0
	!K1, K2 and temperature have ntot entries, or one entry that is zero when the term is not
	!used: the solver only asks whether any entry is non-zero before it reads them per cell
	real(8),dimension(:),intent(in) :: K1, K2, temperature
real(8),dimension(:,:,:),intent(in) :: K0_arr
	real(8),dimension(:,:,:),intent(in):: crysaxis
    integer(4), dimension(3) :: N_ave
    real(8) :: demag_fac
	real(8), intent(in) :: CV, exch_weigh
    integer(4),dimension(3),intent(in) :: n_macro
    real(8),dimension(3),intent(in) :: shiftVec, macroShape, sampleShape
    integer(4),dimension(3),intent(in) :: exchPBC

    character*256,intent(in) :: N_file_in, N_file_out

    type(MicroMagProblem),intent(inout) :: problem

    integer, intent(in) :: dummy_run
    logical, intent(in) :: use_cdfmm
    integer(4), intent(in) :: cdfmm_order, cdfmm_depth, cdfmm_basis
    integer(4), intent(in) :: cdfmm_precision
    integer(4), intent(in) :: rng_seed
    logical :: ex
    integer, save :: itimer = 0

    call trace%begin("loadMicroMagProblem", itimer=itimer, verbose=1)

    problem%dummy_run = dummy_run
    problem%use_cdfmm = use_cdfmm
    problem%cdfmm_order = cdfmm_order
    problem%cdfmm_depth = cdfmm_depth
    problem%cdfmm_basis = cdfmm_basis
    problem%cdfmm_precision = cdfmm_precision

    problem%grid%nx = grid_n(1)
    problem%grid%ny = grid_n(2)
    problem%grid%nz = grid_n(3)

    problem%grid%Lx = grid_L(1)
    problem%grid%Ly = grid_L(2)
    problem%grid%Lz = grid_L(3)

    problem%grid%dx = problem%grid%Lx / problem%grid%nx
    problem%grid%dy = problem%grid%Ly / problem%grid%ny
    problem%grid%dz = problem%grid%Lz / problem%grid%nz

    problem%grid%gridType = grid_type

    !Seed for the stochastic thermal field
    problem%rng_seed = rng_seed

    !Load macrogeometry information
    problem%macrogrid%n_macro = n_macro
    problem%macrogrid%shiftVec = shiftVec
    problem%macrogrid%macroShape = macroShape

    !Load sample shape information
    problem%macrogrid%sampleShape = sampleShape

    !Load periodic boundary conditions on the exchange coupling
    problem%macrogrid%exchPBC = exchPBC

    !Load additional things for a tetrahedron grid
    if ( problem%grid%gridType .eq. gridTypeTetrahedron ) then
        !The center points of all the tetrahedron elements           
        allocate( problem%grid%pts(ntot,3) )
        problem%grid%pts = grid_pts
        
        !The elements of all the tetrahedron elements
        allocate( problem%grid%elements(4,ntot) )
        problem%grid%elements = grid_ele
        
        !The number of nodes in the tetrahedron mesh
        problem%grid%nnodes = grid_nnod
        
        !The nodes of all the tetrahedron elements. grid_nnod x 3 is passed in, to match the way
        !every other array of positions crosses the python interface, while the rest of MagTense
        !holds the nodes as 3 x grid_nnod, so the transpose is needed here. Note that assigning
        !grid_nod directly would not have been caught by the compiler: nodes is allocatable, so
        !the assignment would silently reallocate it to grid_nnod x 3 instead.
        allocate( problem%grid%nodes(3,grid_nnod) )
        problem%grid%nodes = transpose( grid_nod )

        !the number of nodes in the tetrahedron mesh
        problem%grid%nnodes = grid_nnod
    endif
    
    !Load additional things for a grid of unstructured prisms
    if ( problem%grid%gridType .eq. gridTypeUnstructuredPrisms ) then
        !The center points of all the prisms elements           
        allocate( problem%grid%pts(ntot,3) )
        problem%grid%pts = grid_pts
        
        !The side lengths of all the prisms
        allocate( problem%grid%abc(ntot,3) )
        problem%grid%abc = grid_abc
        
    endif

    !Finished loading the grid------------------------------------------
    
    !Start loading the problem
    !Allocate memory for the easy axis vectors
    allocate( problem%u_ea(ntot,3) )
    problem%u_ea = u_ea

    problem%ProblemMode = ProblemMode
    problem%solver = solver
    problem%A0 = A0
    allocate( problem%Ms(ntot) )
    problem%Ms = Ms
    allocate( problem%K0(ntot) )
    problem%K0 = K0
    problem%gamma = gamma
    problem%alpha0 = alpha
    if ( .not. perCellOrZero( K1 ) .or. .not. perCellOrZero( K2 ) .or. .not. perCellOrZero( temperature ) ) then
        error stop 'loadMicroMagProblem: K1, K2 and temperature need one value per cell, or a single zero'
    endif
    allocate( problem%temperature(size(temperature)) )
    problem%temperature = temperature

    !Applied field as a function of time evaluated at the timesteps specified in nt_Hext
    !problem%Hext(:,1) is the time grid while problem%Hext(:,2:4) are the x-,y- and z-components of the applied field
    problem%Hext = Hext
    allocate( problem%t(nt) )
    problem%t = t
    
    !Initial magnetization
    allocate( problem%m0(3*ntot) )
    problem%m0 = m0
    
    !Demagnetization threshold value
    demag_fac = dem_thres
    problem%demag_threshold = sngl(demag_fac)
    
    if ( useCuda .eq. 1 ) then
        problem%useCuda = useCudaTrue
    else
        problem%useCuda = useCudaFalse
    endif
            
    problem%demag_approximation = dem_appr
    
    !flag whether the demag tensor should be returned and if so how
    problem%demagTensorReturnState = N_ret
    
    !File for returning the demag tensor to a file on disk (has to have length>2)
    if ( problem%demagTensorReturnState .gt. 2 ) then
        !Length of the file name
        problem%demagTensorFileOut = N_file_out
    endif
    
    !flag whether the demag tensor should be loaded
    problem%demagTensorLoadState = N_load
    !File for loading the demag tensor to a file on disk (has to have length>2)
    if ( problem%demagTensorLoadState .gt. 2 ) then

        inquire(file=trim(N_file_in), exist=ex)
        if (.not. ex ) then
            problem%demagTensorLoadState = 0
        else
            !Length of the file name
            problem%demagTensorFileIn = N_file_in

        end if 
    endif
    
    problem%setTimeDisplay = 100
    
    !Set how often to display the timestep in Matlab
    problem%setTimeDisplay = setTimeDis
    
    !alpha as a function of time evaluated at the timesteps
    !problem%alpha(:,1) is the time grid while problem%alpha(:,2) are the alpha values
    problem%alpha = alphat
    
    problem%tol = tol
    problem%thres_value = thres

    if ( useCVODE .eq. 1 ) then
        problem%useCVODE = useCVODETrue
    else
        problem%useCVODE = useCVODEFalse
    endif
    
    if ( useDemag .eq. 1 ) then
        problem%useDemag = useDemagTrue
    else
        problem%useDemag = useDemagFalse
        call displayGUIMessage( 'NOT using demag field in calculations' )
    endif
	
	if ( passExch .eq. 1 ) then
		problem%passExch = passExchTrue
	else
		problem%passExch = passExchFalse
	endif

    !Loading the sparse exchange tensor from python (for non-uniform grids)
    if (( problem%grid%gridType .eq. gridTypeTetrahedron ) .or. (problem%grid%gridType .eq. gridTypeUnstructuredPrisms)) then
        if (problem%passExch .eq. passExchTrue ) then
			! Pass the exchange matrix in COO sparse information
			problem%grid%A_exch_load%nvalues = exch_nval
			problem%grid%A_exch_load%nrows = exch_nrow
			problem%grid%A_exch_load%ncols = exch_ncols
			
			allocate( problem%grid%A_exch_load%values(exch_nval))
			allocate(problem%grid%A_exch_load%rows(exch_nval))
			allocate(problem%grid%A_exch_load%cols(exch_nval))

			problem%grid%A_exch_load%values = exch_val
			problem%grid%A_exch_load%rows = exch_rows
			problem%grid%A_exch_load%cols = exch_cols
        endif
    endif
        
    !Load the no. of time steps in the time convergence array        
    allocate( problem%t_conv(nt_conv) )
    problem%t_conv = t_conv
    problem%conv_tol = conv_tol

    problem%N_ave = N_ave
	
	problem%CV = sngl(CV)
        
	if ( useReturnHall .eq. 1 ) then
		problem%useReturnHall = useReturnHallTrue
	else
		problem%useReturnHall = useReturnHallFalse
	endif

    if ( useAvgN .eq. 1 ) then
		problem%useAvgN = useAvgNTrue
	else
		problem%useAvgN = useAvgNFalse
	endif
	
	problem%exch_weight = exch_weigh
	problem%exch_method = exch_meth
	problem%exch_interpn = exch_intpn
	
	! 3x3 matrix specifying the local coordinate system
	!                             [v1_x v2_x v3_x]
	!problem%CrystalAxis(i,:,:) = [v1_y v2_y v3_y]
	!                             [v1_z v2_z v3_z]
	!The expansion and the crystal axes are stored only when the general anisotropy is in use,
	!i.e. when K0_arr, K1 or K2 is not zero everywhere. ComputeAnisotropyTerm3D takes a K0_arr
	!that is not allocated as zero and crystal axes that are not allocated as the unit matrix.
    problem%K1 = k1
    problem%K2 = k2
    !The cubic term reads both constants per cell: the one that came as a single zero is zero in every cell
    if ( any( k1 .ne. 0 ) .or. any( k2 .ne. 0 ) ) then
        if ( size(k1) .ne. ntot ) then
            deallocate( problem%K1 )
            allocate( problem%K1(ntot) )
            problem%K1 = 0
        endif
        if ( size(k2) .ne. ntot ) then
            deallocate( problem%K2 )
            allocate( problem%K2(ntot) )
            problem%K2 = 0
        endif
    endif
    if ( any( k0_arr .ne. 0 ) ) problem%K0_arr = k0_arr
    if ( any( k0_arr .ne. 0 ) .or. any( k1 .ne. 0 ) .or. any( k2 .ne. 0 ) ) problem%CrystalAxis = crysaxis

    !----------------- Interface exchange between two materials -----------------------
    !Only stored when there is more than one material, so that a problem that does not use
    !the feature leaves phase_id and A_int unallocated and takes exactly the old code path.
    problem%n_phase = n_phase
    if ( n_phase .gt. 1 ) then
        if ( minval(phase_id) .lt. 1 .or. maxval(phase_id) .gt. n_phase ) then
            call displayGUIMessage( 'MagTense: phase_id must be between 1 and n_phase' )
            error stop 'loadMicroMagProblem: phase_id out of range'
        endif
        !An asymmetric table would make the exchange across a face depend on which of the two
        !cells is asked, which is not a physical operator, so it is rejected rather than
        !silently symmetrised.
        if ( maxval(abs(A_int - transpose(A_int))) .gt. 0.0_DP ) then
            call displayGUIMessage( 'MagTense: the interface exchange table must be symmetric' )
            error stop 'loadMicroMagProblem: A_int is not symmetric'
        endif
        allocate( problem%phase_id(ntot) )
        problem%phase_id = phase_id
        allocate( problem%A_int(n_phase,n_phase) )
        problem%A_int = A_int
    endif
    !----------------------------------------------------------------------------------

    call trace%end("loadMicroMagProblem", itimer=itimer, verbose=1)

    contains

    !> True for an array with one value per cell, and for the single zero that stands for a term
    !> that is not used
    logical function perCellOrZero( a )
    real(8),dimension(:),intent(in) :: a
    if ( size(a) .eq. 1 .and. ntot .ne. 1 ) then
        perCellOrZero = ( a(1) .eq. 0 )
    else
        perCellOrZero = ( size(a) .eq. ntot )
    endif
    end function perCellOrZero
end subroutine loadMicroMagProblem


!>----------------------------------------
!> Kaspar K. Nielsen, kasparkn@gmail.com, January 2020
!> Writes the demag tensors to disk given a filename in problem
!> @params[in] problem the struct containing the entire problem
!>----------------------------------------
subroutine writeDemagTensorToDisk( problem )
type(MicroMagProblem), intent(in) :: problem

integer :: n            !> No. of elements in the grid


n = problem%grid%nx * problem%grid%ny * problem%grid%nz
    
        open (11, file=problem%demagTensorFileOut,	&
                status='unknown', form='unformatted',	&
                access='direct', recl=1*n*n)

    write(11,rec=1) problem%Kxx
    write(11,rec=2) problem%Kxy
    write(11,rec=3) problem%Kxz
    write(11,rec=4) problem%Kyy
    write(11,rec=5) problem%Kyz
    write(11,rec=6) problem%Kzz

    close(11)
    

end subroutine writeDemagTensorToDisk


!>----------------------------------------
!> Kaspar K. Nielsen, kasparkn@gmail.com, January 2020
!> Loads the demag tensors from disk given a file in problem
!> @params[inout] problem the struct containing the entire problem
!>----------------------------------------
subroutine loadDemagTensorFromDisk( problem )
type( MicroMagProblem ), intent(inout) :: problem
integer :: n

        n = problem%grid%nx * problem%grid%ny * problem%grid%nz
        
        
            open (11, file=problem%demagTensorFileIn,	&
                    status='unknown', form='unformatted',	&
                    access='direct', recl=1*n*n)

        read(11,rec=1) problem%Kxx
        read(11,rec=2) problem%Kxy
        read(11,rec=3) problem%Kxz
        read(11,rec=4) problem%Kyy
        read(11,rec=5) problem%Kyz
        read(11,rec=6) problem%Kzz

        close(11)

end subroutine loadDemagTensorFromDisk

end module MagTenseMicroMagPyIO
