!>-----------------------------------------
!> Exchange operator: the single entry point of the solver for the exchange matrix.
!>
!>   prepareExchangeMesh    mesh analysis of an unstructured grid (or a passed exchange matrix)
!>   ComputeExchangeTerm3D  builds problem%A_exch with the operator selected by exch_method
!>
!> Operators, one module each:
!>   uniform grid                       ExchangeUniform          7-point Laplacian
!>   MicroMagExchMethodDirectLaplacianNeumann, MicroMagExchMethodGGNeumann
!>                                      ExchangeDirectLaplacian  Direct Laplacian / Green-Gauss
!>   MicroMagExchMethodCellHessian      ExchangeCellHessian      cell Hessian (least squares)
!>   MicroMagExchMethodSushi            ExchangeSushi            symmetric, energy based (SUSHI-g)
!> The cell Hessian and SUSHI-g operators take their neighbours and faces from
!> ExchangeMeshTopology; the Direct Laplacian uses GridInfo from the mesh analysis modules.
!>
!> A new operator for unstructured grids: a module with a routine of the signature
!>   ( grid, pbc, A0n, phase, Aint, GridInfo, Aexch_matrix )
!> (see computeExchangeSushi), a MicroMagExchMethod* constant in MicroMagParameters, a branch in
!> ComputeExchangeTerm3D below, the file in the Makefile and MagTenseMicroMag.vfproj, and the
!> name in the exch_meth table of python/src/magtense/micromag.py.
!---------------------------------------------------------------------------
module ExchangeOperator
    use MKL_SPBLAS
    use MicroMagParameters
    use IO_GENERAL
    use UTIL_MICROMAG
    use trace_mod
    use UnstructuredMeshAnalysis
    use TetrahedralMeshAnalysis
    use ExchangeDirectLaplacian
    use ExchangeCellHessian
    use ExchangeSushi
    use ExchangeUniform
    implicit none
    private

    public :: prepareExchangeMesh, ComputeExchangeTerm3D, passDifferentialOperators, ComputeSTTOperator

    contains

    !>-----------------------------------------
    !> Prepares an unstructured grid for the exchange operator before the interaction matrices
    !> are built: an exchange matrix passed from outside is converted to CSR, otherwise the mesh
    !> analysis fills GridInfo (faces, normals, areas, volumes) for the Direct Laplacian and
    !> Green-Gauss operators. Uniform grids need nothing here.
    !> @param[inout] problem the problem data structure
    !> @param[inout] solution the solution data structure, whose GridInfo is filled
    !---------------------------------------------------------------------------
    subroutine prepareExchangeMesh( problem, solution )
    type(MicroMagProblem),intent(inout) :: problem      !> Problem data structure
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure

        if (( problem%grid%gridType .eq. gridTypeUnstructuredPrisms ) .or. &
            ( problem%grid%gridType .eq. gridTypeTetrahedron )) then
            if ( problem%passExch .eq. passExchTrue) then
                call displayGUIMessage( 'Passing exchange matrix' )
                call passDifferentialOperators(problem)
            elseif ( problem%grid%gridType .eq. gridTypeUnstructuredPrisms ) then
                call CartesianUnstructuredMeshAnalysis(problem%grid%pts, problem%grid%abc, solution%gridinfo, &
                    problem%macrogrid%exchPBC)
            else
                !A tetrahedral mesh is given by its nodes and connectivity rather than by positions
                !and sizes, so it has its own analysis. It fills the same GridInfo, which means the
                !exchange operator below is built in exactly the same way as for the prisms.
                call TetrahedralUnstructuredMeshAnalysis(problem%grid%nodes, problem%grid%elements, &
                    solution%gridinfo, problem%macrogrid%exchPBC)
            endif
        endif

    end subroutine prepareExchangeMesh


    !>-----------------------------------------
    !> @author Kaspar K. Nielsen, kasparkn@gmail.com, DTU, 2019
    !> @brief
    !> Calculates the exhange term matrix
    !> which means it produces the differential operator d^2/dx^2 + d^2/dy^2 + d^2/dz^2 and returns this in the sparse matrix A
    !---------------------------------------------------------------------------   
    subroutine ComputeExchangeTerm3D( grid, A, problem, solution )
    type(MicroMagGrid),intent(in) :: grid               !> Struct containing the grid information    
    type(sparse_matrix_t),intent(inout) :: A            !> The returned matrix from the sparse matrix creator
    type(MicroMagProblem),intent(inout) :: problem      !> Problem data structure    
    type(MicroMagSolution),intent(inout) :: solution    !> Solution data structure
    real(DP),dimension(:),allocatable :: A0_normalized  !> Normalized A0 for uneven anisotropy
    real(DP),dimension(:,:),allocatable :: A_int_normalized  !> Interface exchange, same scaling
    integer,dimension(:),allocatable :: phase_local     !> Material index of each tile
    integer :: dlLinLen, dlLinStat                      !> Length and status of MAGTENSE_DL_LINEAR
    real(DP),dimension(:),allocatable :: dmiD, dmiDb    !> DMI constants per cell
    logical :: hasDMI
    integer :: nCell


    !The DMI operator is built from the cell gradient and the free-surface elimination of SUSHI-g,
    !so it exists only together with that exchange operator, or on a uniform grid, where the
    !7-point Laplacian is that operator (see ComputeDMIUniform)
    problem%useDMI = .false.
    nCell = size( problem%A0 )
    allocate( dmiD(nCell), dmiDb(nCell) )
    dmiD = 0.0_DP
    dmiDb = 0.0_DP
    call expandDMIConstant( problem%dmi_D, dmiD, 'dmi_D' )
    call expandDMIConstant( problem%dmi_D_bulk, dmiDb, 'dmi_D_bulk' )
    hasDMI = any( dmiD .ne. 0.0_DP ) .or. any( dmiDb .ne. 0.0_DP )
    if ( hasDMI ) then
        if ( problem%passExch .eq. passExchTrue .or. .not. any( problem%A0 .gt. 0.0_DP ) .or. &
             ( grid%gridType .ne. gridTypeUniform .and. problem%exch_method .ne. MicroMagExchMethodSushi ) ) then
            call displayGUIMessage( 'DMI needs a uniform grid or the sushi exchange, and A0 > 0' )
            call abortMagTense( 'ComputeExchangeTerm3D: DMI is not available for this grid or exchange operator' )
        endif
        if ( any( dmiD .ne. 0.0_DP ) .and. norm2( problem%dmi_n ) .le. 0.0_DP ) then
            call abortMagTense( 'ComputeExchangeTerm3D: the DMI interface normal dmi_n is zero' )
        endif
    endif

    if ( problem%passExch .eq. passExchTrue) return ! Skip this if the exchange has already been passed from outside

    !With A0 = 0 in every tile there is no exchange at all, and the operator is identically zero.
    !It has to be caught here: the normalisation below is then 0/0, which is NaN inside the
    !python and MATLAB extensions (where /fpe:0 does not trap), and on an unstructured mesh the
    !NaN zeroes every interpolation weight, all sparse matrices come out empty and the solver
    !segfaults. The uniform grid survived only because it never reads A0_normalized.
    if ( .not. any( problem%A0 .gt. 0.0_DP ) ) then
        call displayGUIMessage( 'No exchange terms (A0 = 0 in every tile)' )
        call ComputeZeroExchangeOperator( grid%nx * grid%ny * grid%nz, A )
        call create_COO_values_from_CSR( A, solution%gridinfo )
        problem%useExchange = .false.
        return
    endif

    allocate( A0_normalized(size(problem%A0)) )
    A0_normalized = problem%A0 / ( maxval(problem%A0) )   ! Normalized by the largest exchange factor

    !The interface values have to be scaled exactly as A0 is, since they replace a harmonic
    !mean of the scaled values. The negative entries are sentinels meaning 'use the harmonic
    !mean' and are passed through untouched so that they stay recognisable after scaling.
    if ( allocated(problem%A_int) ) then
        allocate( A_int_normalized(size(problem%A_int,1),size(problem%A_int,2)) )
        where ( problem%A_int .ge. 0.0_DP )
            A_int_normalized = problem%A_int / ( maxval(problem%A0) )
        elsewhere
            A_int_normalized = -1.0_DP
        end where
    else
        allocate( A_int_normalized(1,1) )
        A_int_normalized = -1.0_DP
    endif

    if ( allocated(problem%phase_id) ) then
        allocate( phase_local(size(problem%phase_id)) )
        phase_local = problem%phase_id
    else
        allocate( phase_local(size(problem%A0)) )
        phase_local = 1
    endif
        
    if ( grid%gridType .eq. gridTypeUniform ) then
        call ComputeExchangeTerm3D_Uniform( grid, A, problem, solution )
        if ( hasDMI ) then
            call ComputeDMIUniform( grid, problem, A0_normalized, phase_local, A_int_normalized, dmiD, dmiDb )
        endif
    elseif (( grid%gridType .eq. gridTypeTetrahedron ) .or. (grid%gridType .eq. gridTypeUnstructuredPrisms)) then
    
         if ( problem%macrogrid%exchPBC(1) .or. problem%macrogrid%exchPBC(2) .or. problem%macrogrid%exchPBC(3) ) then
            !The tiles at the two ends of each periodic direction have been linked together in the mesh
            !analysis, i.e. they share a face and enter each others interpolation stencils, so the
            !exchange operator below is computed in exactly the same way as without periodic boundaries.
            !Both mesh analyses do this, the prisms geometrically and the tetrahedra by identifying the
            !nodes on the two boundary planes. An exchange matrix passed from the outside carries its
            !own boundary conditions and has already returned above.
            call displayGUIMessage( 'Using periodic exchange boundary conditions' )
        endif
        if ( problem%exch_method .eq. MicroMagExchMethodCellHessian ) then
            !Cell-centred Hessian operator: consistent on irregular tetrahedra and on graded and
            !refined prism grids, free surfaces imposed in the fit, periodic only along exchPBC.
            call computeExchangeCellHessian( problem%grid, problem%macrogrid%exchPBC .ne. 0, A0_normalized, &
                                             phase_local, A_int_normalized, solution%gridinfo, problem%A_exch )
        elseif ( problem%exch_method .eq. MicroMagExchMethodSushi ) then
            !Symmetric, energy based operator (SUSHI-g): the field is exactly -dE/dm, so the exchange
            !energy is conserved without damping and decreases with damping; free surfaces natural,
            !periodic only along exchPBC.
            !An interface exchange A_int is the stiffness of the bond between two cells of different
            !phases, as in the other operators (see the header of ExchangeSushi).
            if ( hasDMI ) then
                call computeExchangeSushi( problem%grid, problem%macrogrid%exchPBC .ne. 0, A0_normalized, &
                                           phase_local, A_int_normalized, solution%gridinfo, problem%A_exch, &
                                           dmiD, dmiDb, problem%dmi_n, maxval(problem%A0), problem%A_dmi )
                problem%useDMI = .true.
            else
                call computeExchangeSushi( problem%grid, problem%macrogrid%exchPBC .ne. 0, A0_normalized, &
                                           phase_local, A_int_normalized, solution%gridinfo, problem%A_exch )
            endif
        else
            !Tetrahedral meshes use a quadratic face fit by default; prism grids use the linear fit of
            !Poulsen et al. 2022 with all gradient components, which is exact for linear fields on
            !uniform, graded and locally refined grids. Setting the environment variable
            !MAGTENSE_DL_LINEAR (to anything) selects that linear fit on tetrahedra too, i.e. the
            !method as published, for comparison.
            call get_environment_variable( 'MAGTENSE_DL_LINEAR', length=dlLinLen, status=dlLinStat )
            call computeDifferentialOperatorsFromMesh_DirectLap(solution%gridinfo, problem%exch_interpn, problem%exch_weight, problem%exch_method, A0_normalized, phase_local, A_int_normalized, problem%A_exch, &
                quadFit = ( problem%grid%gridType .eq. gridTypeTetrahedron ) .and. .not. ( dlLinStat .eq. 0 .and. dlLinLen .gt. 0 ))
        endif
    endif

    
    end subroutine ComputeExchangeTerm3D


    !>-----------------------------------------
    !> A DMI constant of the problem (not allocated: none; size 1: all cells; else one per cell)
    !> as one value per cell.
    !---------------------------------------------------------------------------
    subroutine expandDMIConstant( Din, Dcell, name )
    real(DP),dimension(:),allocatable,intent(in) :: Din
    real(DP),dimension(:),intent(inout) :: Dcell
    character(len=*),intent(in) :: name

        if ( .not. allocated(Din) ) return
        if ( size(Din) .eq. 1 ) then
            Dcell = Din(1)
        elseif ( size(Din) .eq. size(Dcell) ) then
            Dcell = Din
        else
            call displayGUIMessage( 'MagTense: '//name//' must have one value or one value per cell' )
            call abortMagTense( 'ComputeExchangeTerm3D: wrong size of '//name )
        endif

    end subroutine expandDMIConstant


    !>-----------------------------------------
    !> @brief DMI operator problem%A_dmi of a uniform grid.
    !> On a uniform grid SUSHI-g is the 7-point Laplacian with mirror boundaries (see ExchangeSushi),
    !> i.e. the exchange operator of ExchangeUniform, so the DMI operator that belongs to it is the
    !> one SUSHI-g builds for the same cells given as a list of prisms. The cells keep their order,
    !> and the exchange matrix of that call is discarded. The DMI takes the exchange stiffness of
    !> each cell; an interface exchange A_int between materials does not enter it.
    !> A periodic direction needs at least three cells, as for the exchange; a periodic direction
    !> with a single cell (which the uniform exchange accepts and drops) is not supported here.
    !---------------------------------------------------------------------------
    subroutine ComputeDMIUniform( grid, problem, A0n, phase, Aint, dmiD, dmiDb )
    type(MicroMagGrid),intent(in) :: grid
    type(MicroMagProblem),intent(inout) :: problem
    real(DP),dimension(:),intent(in) :: A0n, dmiD, dmiDb
    integer,dimension(:),intent(in) :: phase
    real(DP),dimension(:,:),intent(in) :: Aint
    type(MicroMagGrid) :: prisms
    type(MicroMagGridInfo) :: info
    type(sparse_matrix_t) :: Aex
    logical :: pbc(3)
    integer :: ntot, nc(3), stat, k

        ntot = grid%nx * grid%ny * grid%nz
        nc = [ grid%nx, grid%ny, grid%nz ]
        pbc = problem%macrogrid%exchPBC .ne. 0

        prisms%gridType = gridTypeUnstructuredPrisms
        prisms%nx = ntot
        prisms%ny = 1
        prisms%nz = 1
        allocate( prisms%pts(ntot,3), prisms%abc(ntot,3) )
        prisms%pts = grid%pts(1:ntot,:)
        prisms%abc(:,1) = grid%dx
        prisms%abc(:,2) = grid%dy
        prisms%abc(:,3) = grid%dz

        do k = 1, 3
            if ( pbc(k) .and. nc(k) .lt. 3 ) then
                if ( nc(k) .eq. 1 ) then
                    call displayGUIMessage( 'DMI: a periodic direction needs at least three cells on a uniform grid' )
                endif
                call abortMagTense( 'ComputeDMIUniform: too few cells along a periodic direction' )
            endif
        enddo

        call computeExchangeSushi( prisms, pbc, A0n, phase, Aint, info, Aex, dmiD, dmiDb, &
                                   problem%dmi_n, maxval(problem%A0), problem%A_dmi )
        stat = mkl_sparse_destroy( Aex )
        problem%useDMI = .true.

    end subroutine ComputeDMIUniform


    !>-----------------------------------------
    !> @brief Prepares the Zhang-Li spin-transfer torque: problem%A_stt = ( u . grad ) per cell,
    !>   u = -P mu_B J / ( e Ms ( 1 + beta^2 ) )  [m/s],
    !> the drift velocity of the electrons (e > 0, J the current density in the cell). The gradient
    !> is the cell gradient of the SUSHI-g operator on every grid type and whatever exchange operator
    !> is selected: an unstructured grid is handed to computeExchangeSushi as it is, and the exchange
    !> matrix of that call is discarded. On a uniform grid the gradient is the central difference
    !> with mirror cells at free surfaces, which uniformSTTOperator writes down directly; only a
    !> uniform grid with faces between cells of different A0 goes to computeExchangeSushi, as a list
    !> of prisms. Cells with A0 = 0 are voids, as for the exchange. Sets useSTT.
    !> The torque is not the gradient of an energy, so the energy minimizer is refused.
    !---------------------------------------------------------------------------
    subroutine ComputeSTTOperator( problem )
    type(MicroMagProblem),intent(inout) :: problem
    real(DP),parameter :: muB = 9.2740100783e-24_DP, qe = 1.602176634e-19_DP
    type(MicroMagGrid) :: prisms
    type(MicroMagGridInfo) :: info
    type(sparse_matrix_t) :: Aex
    real(DP),dimension(:),allocatable :: A0n
    real(DP),dimension(:,:),allocatable :: u, Aint
    integer,dimension(:),allocatable :: phase
    logical :: pbc(3)
    integer :: ntot, nc(3), stat, k, i
    real(DP) :: c
    character(len=100) :: prog_str
    logical :: direct, empty

        problem%useSTT = .false.
        if ( .not. allocated(problem%stt_J) ) return
        if ( problem%stt_P .eq. 0.0_DP .or. .not. any( problem%stt_J .ne. 0.0_DP ) ) return

        ntot = size( problem%Ms )
        if ( size(problem%stt_J,1) .ne. ntot .or. size(problem%stt_J,2) .ne. 3 ) then
            call abortMagTense( 'ComputeSTTOperator: stt_J must have one row of three components per cell' )
        endif
        if ( problem%solver .eq. MicroMagSolverMinimizer ) then
            call displayGUIMessage( 'The spin-transfer torque is not the gradient of an energy:' )
            call displayGUIMessage( 'use the dynamic solver or the LL relaxation (ExplicitLL)' )
            call abortMagTense( 'ComputeSTTOperator: the energy minimizer cannot be used with a spin-transfer torque' )
        endif
        if ( problem%gamma .le. 0.0_DP ) then
            call displayGUIMessage( 'The spin-transfer torque needs the precession term: gamma > 0' )
            call abortMagTense( 'ComputeSTTOperator: gamma must be positive with a spin-transfer torque' )
        endif

        allocate( A0n(ntot), phase(ntot), Aint(1,1), u(3,ntot) )
        A0n = 1.0_DP
        if ( any( problem%A0 .gt. 0.0_DP ) ) A0n = problem%A0 / maxval( problem%A0 )
        phase = 1
        Aint = -1.0_DP
        c = -problem%stt_P * muB / ( qe * ( 1.0_DP + problem%stt_beta**2 ) )
        u = 0.0_DP
        do i = 1, ntot
            if ( problem%Ms(i) .gt. 0.0_DP ) u(:,i) = c * problem%stt_J(i,:) / problem%Ms(i)
        enddo
        pbc = problem%macrogrid%exchPBC .ne. 0

        direct = .false.
        if ( problem%grid%gridType .eq. gridTypeUniform ) then
            nc = [ problem%grid%nx, problem%grid%ny, problem%grid%nz ]
            do k = 1, 3
                if ( pbc(k) .and. nc(k) .lt. 3 ) then
                    call displayGUIMessage( 'Spin-transfer torque: a periodic direction needs at least three cells on a uniform grid' )
                    call abortMagTense( 'ComputeSTTOperator: too few cells along a periodic direction' )
                endif
            enddo
            call uniformSTTOperator( problem%grid, pbc, A0n, u, problem%A_stt, direct, empty )
            if ( direct .and. empty ) then
                call displayGUIMessage( 'Spin-transfer torque is zero: no cell with a current has a neighbour along u' )
                return
            endif
            if ( .not. direct ) then
                prisms%gridType = gridTypeUnstructuredPrisms
                prisms%nx = ntot
                prisms%ny = 1
                prisms%nz = 1
                allocate( prisms%pts(ntot,3), prisms%abc(ntot,3) )
                prisms%pts = problem%grid%pts(1:ntot,:)
                prisms%abc(:,1) = problem%grid%dx
                prisms%abc(:,2) = problem%grid%dy
                prisms%abc(:,3) = problem%grid%dz
                call computeExchangeSushi( prisms, pbc, A0n, phase, Aint, info, Aex, sttU=u, Astt_matrix=problem%A_stt )
                stat = mkl_sparse_destroy( Aex )
            endif
        else
            call computeExchangeSushi( problem%grid, pbc, A0n, phase, Aint, info, Aex, sttU=u, Astt_matrix=problem%A_stt )
            stat = mkl_sparse_destroy( Aex )
        endif
        problem%useSTT = .true.

        write(prog_str,'(A,ES10.3,A,F7.3)') 'Spin-transfer torque: max |u| = ', sqrt( maxval( sum( u**2, dim=1 ) ) ), &
            ' m/s, beta = ', problem%stt_beta
        call displayGUIMessage( trim(prog_str) )

    end subroutine ComputeSTTOperator


    !>-----------------------------------------
    !> @author Rasmus Bjørk, rabj@dtu.dk, DTU, 2026
    !> @brief
    !> The operator ( u . grad ) of ComputeSTTOperator on a uniform grid, written down directly
    !> instead of being assembled by computeExchangeSushi, which on a large grid takes seconds.
    !> On equal boxes the SUSHI-g cell gradient is the central difference, and at a free surface
    !> (the grid edge along a direction that is not periodic, or a void neighbour with A0 = 0)
    !> the central difference with a mirror cell, i.e. half the one-sided difference. Across a
    !> face between live cells of different A0 the SUSHI face value couples further cells: there
    !> ok is false, nothing is built and the caller assembles the operator with
    !> computeExchangeSushi. Rows of cells with u = 0 or A0 = 0 are empty, and if every row is
    !> (a single cell, say) empty is true and no matrix is made: MKL cannot handle an empty one.
    !> @param[in] grid the uniform grid, cells numbered i + (j-1) nx + (k-1) nx ny
    !> @param[in] pbc periodic directions, each with at least three cells
    !> @param[in] A0n the normalised exchange stiffness per cell, zero in voids
    !> @param[in] u the drift velocity per cell, (3,ntot)
    !> @param[out] Astt the CSR operator, ntot x ntot, if ok
    !> @param[out] ok false if the grid has faces between cells of different A0
    !> @param[out] empty true if ok and the operator is zero, in which case Astt is not made
    !---------------------------------------------------------------------------
    subroutine uniformSTTOperator( grid, pbc, A0n, u, Astt, ok, empty )
    type(MicroMagGrid),intent(in) :: grid
    logical,intent(in) :: pbc(3)
    real(DP),intent(in) :: A0n(:), u(:,:)
    type(sparse_matrix_t),intent(out) :: Astt
    logical,intent(out) :: ok, empty
    integer,dimension(:),allocatable :: rows, cols
    real(DP),dimension(:),allocatable :: v
    integer :: nc(3), ntot, i, k, j, nnz, m, ec(7)
    real(DP) :: h(3), c, ev(7)

        nc = [ grid%nx, grid%ny, grid%nz ]
        h = [ grid%dx, grid%dy, grid%dz ]
        ntot = product( nc )
        ok = .false.
        empty = .false.

        !every face once, from the cell on its minus side
        do i = 1, ntot
            if ( A0n(i) .le. 0.0_DP ) cycle
            do k = 1, 3
                j = neighbour( i, k, 1 )
                if ( j .eq. 0 ) cycle
                if ( abs( A0n(i) - A0n(j) ) .gt. 1.e-12_DP * max( A0n(i), A0n(j) ) ) return
            enddo
        enddo
        ok = .true.

        allocate( rows(7*ntot), cols(7*ntot), v(7*ntot) )
        nnz = 0
        do i = 1, ntot
            if ( A0n(i) .le. 0.0_DP .or. all( u(:,i) .eq. 0.0_DP ) ) cycle
            !the diagonal collects the mirror cells, and is left out where they cancel
            m = 1
            ec(1) = i
            ev(1) = 0.0_DP
            do k = 1, 3
                if ( u(k,i) .eq. 0.0_DP ) cycle
                c = u(k,i) / ( 2.0_DP * h(k) )
                j = neighbour( i, k, 1 )
                if ( j .gt. 0 ) then
                    m = m + 1
                    ec(m) = j
                    ev(m) = c
                else
                    ev(1) = ev(1) + c
                endif
                j = neighbour( i, k, -1 )
                if ( j .gt. 0 ) then
                    m = m + 1
                    ec(m) = j
                    ev(m) = -c
                else
                    ev(1) = ev(1) - c
                endif
            enddo
            do j = 1, m
                if ( ev(j) .eq. 0.0_DP ) cycle
                nnz = nnz + 1
                rows(nnz) = i
                cols(nnz) = ec(j)
                v(nnz) = ev(j)
            enddo
        enddo
        if ( nnz .eq. 0 ) then
            empty = .true.
            return
        endif
        call create_CSR_matrix( rows(1:nnz), cols(1:nnz), v(1:nnz), ntot, ntot, 0.0_DP, Astt )

    contains

        !> the live neighbour of cell ii one step along direction kk (sgn = +1 or -1), wrapped
        !> along a periodic direction, or 0 at a free surface
        integer function neighbour( ii, kk, sgn ) result( jj )
        integer,intent(in) :: ii, kk, sgn
        integer :: ic(3)
            ic(1) = mod( ii - 1, nc(1) ) + 1
            ic(2) = mod( ( ii - 1 ) / nc(1), nc(2) ) + 1
            ic(3) = ( ii - 1 ) / ( nc(1) * nc(2) ) + 1
            ic(kk) = ic(kk) + sgn
            jj = 0
            if ( ic(kk) .lt. 1 .or. ic(kk) .gt. nc(kk) ) then
                if ( .not. pbc(kk) ) return
                ic(kk) = modulo( ic(kk) - 1, nc(kk) ) + 1
            endif
            jj = ic(1) + ( ic(2) - 1 ) * nc(1) + ( ic(3) - 1 ) * nc(1) * nc(2)
            if ( A0n(jj) .le. 0.0_DP ) jj = 0
        end function neighbour

    end subroutine uniformSTTOperator


    subroutine passDifferentialOperators(problem)
        implicit none
        type(MicroMagProblem),intent(inout) :: problem     !> The problem data structure
        real(dp) :: eps_criteria
    
        eps_criteria = 1.0e-12
        call displayGUIMessage( 'Creating Exchange matrix start' )
        call create_CSR_matrix(problem%grid%A_exch_load%rows, problem%grid%A_exch_load%cols, problem%grid%A_exch_load%values, problem%grid%A_exch_load%nrows, problem%grid%A_exch_load%ncols, eps_criteria, problem%A_exch)
        call displayGUIMessage( 'Creating Exchange matrix end' )
    
    end subroutine passDifferentialOperators

end module ExchangeOperator
