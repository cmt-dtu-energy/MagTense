!>-----------------------------------------
!> Symmetric operator SUSHI-g (computeExchangeSushi, exch_meth 'sushi').
!> The cell Hessian operator is consistent but not symmetric in the volume weighted inner product,
!> so its field is not the gradient of an energy: undamped dynamics do not conserve the exchange
!> energy and damped dynamics need not decrease it. SUSHI-g derives the operator from a discrete
!> energy E(u) = u^T K u, K symmetric positive semidefinite with constants in its kernel, and
!> L = -V^-1 K, so V L is symmetric, the field is exactly -dE/dm and the energy is conserved
!> (alpha = 0) or decreases (alpha > 0). The energy is the SUSHI scheme (Eymard, Gallouet, Herbin,
!> IMA J. Numer. Anal. 30 (2010) 1009) with cell and face values:
!>   g_K  = 1/|K| sum_s |s| (u_s - u_K) n_Ks,  R_Ks = u_s - u_K - g_K.(x_s - x_K),
!>   E_K  = A_K sum_s |s| d_Ks/3 | g_K + n_Ks R_Ks stab / max(d_Ks, 0.3 h_K) |^2,
!> exact (R = 0, g = grad u) for affine u. Interior face values are interpolated from cell values,
!> exact for affine fields and well conditioned (two-point when the face point lies between the
!> centroids, else the face neighbours of both cells, else their vertex neighbours; least squares
!> weights V_j^(1/2) |d_j|^-4, so that small cells carry small weights); free-surface
!> face values are eliminated by minimising E_K, which is the natural homogeneous Neumann
!> condition. stab = sqrt(3) for prisms, where the operator is then identical to the 7-point
!> Laplacian with mirror Neumann boundaries on uniform grids, and 1 for tetrahedra. Every cell's
!> energy carries its own A_K. The value at a face between cells of different A is SUSHI's hybrid
!> unknown, eliminated by minimising A_K E_K + A_L E_L (interfaceWeights): on box grids this is
!> the harmonic coupling A_h = h / (d_K/A_K + d_L/A_L) of the two cells (h = d_K + d_L, the
!> distances of the centroids from the face).
!> Interface exchange: a value A_int given for the phases of K and L is the stiffness of the bond
!> between the two cells, as in the other operators (the coupling across the face is
!> A_int |s| (u_L - u_K)^2 / h on box grids). On box grids the energy of a cell is a sum over its
!> faces with half-cell conductance A_K/d_K, so a shared face value cannot couple the two cells by
!> less than A_h. Hence:
!>   0 < A_int < A_h  the face is split: each of K and L sees its own value of it,
!>                     u' = t u_0 + (1 - t) u_free,   t = sqrt(A_int / A_h),
!>                with u_0 the face value without A_int (interpolated, or the minimiser above) and
!>                u_free the value of a free surface of that cell, eliminated together with the
!>                cell's other free and split faces (splitWeights). On box grids each half of the
!>                coupling is then t^2 times that of u_0, i.e. A_int in all.
!>   A_int = 0    (t = 0) the face is a free surface of both cells, so the two materials are
!>                exactly decoupled.
!> Where A_int is given for a pair of phases, the face interpolations do not reach across their
!> interface (reachable): the two materials then couple only through the interface faces, which
!> makes the operator continuous in A_int down to 0. Without a table they do, as before.
!>   A_int > A_h  the shared face value u_0, plus the bond (A_int - A_h) |s| (u_L - u_K)^2 / h.
!> The energy stays a sum of cell energies of linear face values (plus positive bonds), so the
!> operator stays symmetric and positive semidefinite with constants in its kernel; it is
!> continuous in A_int and gives the finite-difference coupling A_int on box grids (where
!> A_int = A_h is the operator without a table). A face towards a cell
!> with A0 = 0 is a free surface whatever the table says.

!>
!> Faces, face neighbours, vertex neighbours and cell geometry come from ExchangeMeshTopology.
!---------------------------------------------------------------------------
module ExchangeSushi
    use MKL_SPBLAS
    use MicroMagParameters
    use IO_GENERAL
    use UTIL_MICROMAG
    use ExchangeMeshTopology
    use omp_lib
    implicit none
    private

    !> SUSHI-g: stabilisation (boxes: identical to the 7-point Laplacian on uniform grids;
    !> tetrahedra: from the parameter study), its distance floor (fraction of the cell size), the
    !> largest face-neighbour stencil used whole and the conditioning bound of the interpolation
    real(dp), parameter :: stabTet = 1._dp
    real(dp), parameter :: stabBox = 1.7320508075688772_dp
    real(dp), parameter :: capStab = 0.3_dp
    real(dp), parameter :: bMax = 2.5_dp
    integer, parameter :: maxFull = 8

    !> Interpolation of a face value from cell values
    type faceStencil
        integer, allocatable :: idx(:)
        real(dp), allocatable :: w(:)
    end type faceStencil

    !> Work arrays of one thread for the per-cell routines (cellLocal and its callers, and
    !> faceInterpolation). They only ever grow, so that the parallel loops allocate nothing:
    !> allocations from many threads at once serialise on the heap, and on Windows the loops then
    !> ran slower on 32 threads than on one. Array assignments between components of a workspace
    !> (or between a component and a dummy) are written element by element, since ifx builds a
    !> heap temporary for them. stIdx/stW collect the face stencils of the thread.
    !> Pass wks(t) with t a variable: with a function reference in the subscript, wks(threadId()),
    !> ifx passes a copy of the element, i.e. allocates and frees all of its arrays on every call.
    type sushiWork
        integer :: capF = 0
        real(dp), allocatable :: G(:,:), S(:,:), rr(:,:), nn(:,:), ar(:), dd(:), Rv(:), Bm(:,:)
        real(dp), allocatable :: Sc(:,:), Sbb(:,:), Skb(:,:), T(:,:), lam(:), Vf(:), work(:)
        integer, allocatable :: keep(:), bnd(:)
        real(dp), allocatable :: P(:,:), SP(:,:), Mm(:,:), Tv(:,:), tb(:,:), zv(:)
        integer, allocatable :: id(:), cid(:)
        real(dp), allocatable :: Y(:,:), cy(:,:), beta(:), dist(:)
        integer :: nSt = 0
        integer, allocatable :: stIdx(:)
        real(dp), allocatable :: stW(:)
    end type sushiWork

    public :: computeExchangeSushi

    contains

    !>-----------------------------------------
    !> @brief Builds the exchange matrix of an unstructured grid with the symmetric, energy based
    !> operator SUSHI-g (see the module header).
    !> @param[in] grid the grid (tetrahedra: nodes, elements; prisms: pts, abc)
    !> @param[in] pbc periodic exchange along x, y, z
    !> @param[in] A0n exchange stiffness per cell, normalised as for the Direct Laplacian
    !> @param[in] phase material index per cell
    !> @param[in] Aint interface exchange per phase pair, same normalisation as A0n, negative =
    !> not given (see the module header)
    !> @param[inout] GridInfo receives the COO copy of the matrix
    !> @param[out] Aexch_matrix the CSR exchange matrix
    !> @param[in] dmiD optional, interfacial DMI constant per cell [J/m^2]; with the five optional arguments
    !> present the DMI operator is built as well (see assembleDMI)
    !> @param[in] dmiDbulk optional, bulk DMI constant per cell [J/m^2]
    !> @param[in] dmiN optional, interface normal of the interfacial DMI
    !> @param[in] A0scale optional, the exchange stiffness [J/m] that A0n is normalised by
    !> @param[out] Admi_matrix optional, the CSR DMI operator, 3N x 3N on [mx; my; mz]
    !> @param[in] sttU optional, a vector per cell, (3,N); with Astt_matrix present the directional
    !> derivative ( u . grad ) is built as well (see assembleSTT)
    !> @param[out] Astt_matrix optional, the CSR operator ( u . grad ), N x N
    !---------------------------------------------------------------------------
    subroutine computeExchangeSushi( grid, pbc, A0n, phase, Aint, GridInfo, Aexch_matrix, &
                                     dmiD, dmiDbulk, dmiN, A0scale, Admi_matrix, sttU, Astt_matrix )
    type(MicroMagGrid), intent(in) :: grid
    logical, intent(in) :: pbc(3)
    real(dp), intent(in) :: A0n(:)
    integer, intent(in) :: phase(:)
    real(dp), intent(in) :: Aint(:,:)
    type(MicroMagGridInfo), intent(inout) :: GridInfo
    type(sparse_matrix_t), intent(out) :: Aexch_matrix
    real(dp), intent(in), optional :: dmiD(:), dmiDbulk(:), dmiN(3), A0scale
    type(sparse_matrix_t), intent(out), optional :: Admi_matrix
    real(dp), intent(in), optional :: sttU(:,:)
    type(sparse_matrix_t), intent(out), optional :: Astt_matrix

    real(dp), allocatable :: cen(:,:), vol(:), nbOff(:,:), bfC(:,:), bfN(:,:), fnOff(:,:)
    real(dp), allocatable :: fA(:), fX(:,:), fN(:,:), fD(:,:), vals(:), cooV(:)
    integer, allocatable :: nbPtr(:), nbIdx(:), bfOwner(:), fK(:), fL(:), fnPtr(:), fnIdx(:)
    integer, allocatable :: cfPtr(:), cfIdx(:), uPtr(:), uIdx(:), rowPtr(:), colIdx(:)
    integer, allocatable :: cooR(:), cooC(:), fKind(:), fOk(:), nU(:), tmpU(:)
    type(faceStencil), allocatable :: fs(:), fsI(:), fsS(:)
    logical, allocatable :: live(:), fSplit(:)
    real(dp), allocatable :: fT(:), fB(:)
    integer, allocatable :: fMode(:)
    real(dp) :: per(3), lo(3), hi(3), stab, aI, h, dK, Ah
    integer :: N, i, f, nF, nbf, nBad, nNeg, k, nnz, nInt, nIfc, nSplit, nBond, nFree, nthr, t
    type(sushiWork), allocatable :: wks(:)
    integer, allocatable :: fTh(:), fPos(:), fCnt(:)
    character(len=256) :: msg

        !--- live cells, centroids, volumes, extent and periods
        call cellGeometry( grid, pbc, A0n, N, live, cen, vol, lo, hi, per )
        if ( grid%gridType .eq. gridTypeTetrahedron ) then
            stab = stabTet
        else
            stab = stabBox
        endif

        !--- vertex neighbours (node sharing / touching, with their actual offsets) and the faces
        nBad = 0
        if ( grid%gridType .eq. gridTypeTetrahedron ) then
            call tetNeighboursAndFaces( grid%nodes, grid%elements(1:4,1:N), cen, live, pbc, per, lo, &
                                        nbPtr, nbIdx, nbOff, bfOwner, bfC, bfN, nbf, nBad )
            call tetFaceList( grid%nodes, grid%elements(1:4,1:N), cen, live, pbc, per, lo, &
                              nF, fK, fL, fA, fX, fN, fD )
        else
            call prismNeighboursAndFaces( grid%pts(1:N,:), grid%abc(1:N,:), live, per, lo, hi, &
                                          nbPtr, nbIdx, nbOff, bfOwner, bfC, bfN, nbf )
            call prismFaceList( grid%pts(1:N,:), grid%abc(1:N,:), live, nbPtr, nbIdx, nbOff, &
                                nF, fK, fL, fA, fX, fN, fD )
        endif
        if ( nBad .gt. 0 ) then
            write(msg,'(A,I0,A)') 'Symmetric exchange: ', nBad, &
                ' faces are shared by more than two tetrahedra - the mesh is not conforming'
            call displayGUIMessage( trim(msg) )
        endif

        !--- faces of every cell (signed: + as K, - as L) and the face neighbours
        call cellFaces( N, nF, fK, fL, fD, cfPtr, cfIdx, fnPtr, fnIdx, fnOff )

        !--- one workspace per thread (see sushiWork): the parallel loops below allocate nothing
        nthr = omp_get_max_threads()
        allocate( wks(0:nthr-1) )

        !--- interface faces (see the module header), classified before the interpolation: A_int = 0
        !--- makes the face a free surface (fL = 0); fMode 1, the face value minimises A_K E_K + A_L E_L
        !--- (cells of different A); fSplit with the weight fT of the shared value, an interface
        !--- exchange below the harmonic coupling; fB, the extra bond of one above it
        allocate( fMode(nF), fSplit(nF), fT(nF), fB(nF) )
        fMode = 0
        fSplit = .false.
        fT = 1._dp
        fB = 0._dp
        nFree = 0
        do f = 1, nF
            if ( fL(f) .eq. 0 ) cycle
            aI = pairInterface( fK(f), fL(f), phase, Aint )
            if ( aI .eq. 0._dp ) then
                !decoupled: a free surface of both cells, eliminated with their other free faces
                fL(f) = 0
                nFree = nFree + 1
                cycle
            endif
            if ( abs( A0n(fK(f)) - A0n(fL(f)) ) .gt. 1.e-12_dp * max( A0n(fK(f)), A0n(fL(f)) ) ) fMode(f) = 1
            if ( aI .lt. 0._dp ) cycle
            !the bond: centroid distances from the face along its normal, and the harmonic coupling
            h = dot_product( fN(:,f), fD(:,f) )
            dK = dot_product( fN(:,f), fX(:,f) - cen(:,fK(f)) )
            if ( h .le. 0._dp .or. dK .le. 0._dp .or. dK .ge. h ) dK = 0.5_dp * h
            Ah = h / ( dK / A0n(fK(f)) + ( h - dK ) / A0n(fL(f)) )
            if ( aI .lt. Ah * ( 1._dp - 1.e-12_dp ) ) then
                fSplit(f) = .true.
                fT(f) = sqrt( aI / Ah )
            elseif ( aI .gt. Ah * ( 1._dp + 1.e-12_dp ) ) then
                fB(f) = ( aI - Ah ) * fA(f) / h
            endif
        enddo
        nIfc = count( fMode .eq. 1 )
        nSplit = count( fSplit )
        nBond = count( fB .gt. 0._dp )

        !--- interpolation of the interior face values, collected in the lists of the threads and
        !--- copied to fs afterwards, outside the parallel loop
        allocate( fs(2*nF), fKind(nF), fOk(nF), fTh(nF), fPos(nF), fCnt(nF) )
        fKind = 0
        fOk = 1
        !$OMP PARALLEL DO SCHEDULE(dynamic,256) DEFAULT(shared) PRIVATE(f, t)
        do f = 1, nF
            if ( fL(f) .eq. 0 ) cycle
            t = threadId()
            fTh(f) = t
            call faceInterpolation( f, cen, vol, live, phase, Aint, fK, fL, fX, fD, fnPtr, fnIdx, fnOff, &
                                    nbPtr, nbIdx, nbOff, wks(t), fPos(f), fCnt(f), fKind(f), fOk(f) )
        enddo
        !$OMP END PARALLEL DO
        do f = 1, nF
            if ( fL(f) .eq. 0 ) cycle
            t = fTh(f)
            allocate( fs(f)%idx(fCnt(f)), fs(f)%w(fCnt(f)) )
            fs(f)%idx = wks(t)%stIdx(fPos(f):fPos(f)+fCnt(f)-1)
            fs(f)%w = wks(t)%stW(fPos(f):fPos(f)+fCnt(f)-1)
        enddo
        do t = 0, nthr - 1
            if ( allocated( wks(t)%stIdx ) ) deallocate( wks(t)%stIdx, wks(t)%stW )
            wks(t)%nSt = 0
        enddo

        if ( nIfc .gt. 0 ) then
            allocate( fsI(nF) )
            !$OMP PARALLEL DO SCHEDULE(dynamic,64) DEFAULT(shared) PRIVATE(f, t)
            do f = 1, nF
                if ( fMode(f) .ne. 1 ) cycle
                t = threadId()
                call interfaceWeights( f, cen, vol, A0n, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, wks(t), &
                                       fsI(f) )
            enddo
            !$OMP END PARALLEL DO
            do f = 1, nF
                if ( fMode(f) .ne. 1 ) cycle
                call move_alloc( fsI(f)%idx, fs(f)%idx )
                call move_alloc( fsI(f)%w, fs(f)%w )
            enddo
        endif

        !--- split faces: the value each of the two cells sees (splitWeights); the L sides go to
        !--- fs(nF+f), see sideFace
        if ( nSplit .gt. 0 ) then
            allocate( fsS(2*nF) )
            !$OMP PARALLEL DO SCHEDULE(dynamic,16) DEFAULT(shared) PRIVATE(i, t, tmpU)
            do i = 1, N
                if ( .not. live(i) ) cycle
                t = threadId()
                call splitWeights( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, fSplit, fT, &
                                   wks(t), tmpU, fsS )
            enddo
            !$OMP END PARALLEL DO
            do f = 1, nF
                if ( .not. fSplit(f) ) cycle
                call move_alloc( fsS(f)%idx, fs(f)%idx )
                call move_alloc( fsS(f)%w, fs(f)%w )
                call move_alloc( fsS(nF+f)%idx, fs(nF+f)%idx )
                call move_alloc( fsS(nF+f)%w, fs(nF+f)%w )
            enddo
        endif

        !--- the cells each cell's energy couples (its own and those of its face interpolations)
        allocate( nU(N), uPtr(N+1) )
        nU = 0
        !$OMP PARALLEL DO SCHEDULE(dynamic,256) DEFAULT(shared) PRIVATE(i,tmpU)
        do i = 1, N
            if ( .not. live(i) ) cycle
            call cellUnion( i, cfPtr, cfIdx, fL, fs, tmpU, nU(i) )
        enddo
        !$OMP END PARALLEL DO
        uPtr(1) = 1
        do i = 1, N
            uPtr(i+1) = uPtr(i) + nU(i)
        enddo
        allocate( uIdx(max(1,uPtr(N+1)-1)) )
        !$OMP PARALLEL DO SCHEDULE(dynamic,256) DEFAULT(shared) PRIVATE(i,tmpU,k)
        do i = 1, N
            if ( .not. live(i) ) cycle
            call cellUnion( i, cfPtr, cfIdx, fL, fs, tmpU, k )
            uIdx(uPtr(i):uPtr(i+1)-1) = tmpU(1:k)
        enddo
        !$OMP END PARALLEL DO

        !--- sparsity pattern, then the element matrices summed into it
        call sushiPattern( N, uPtr, uIdx, rowPtr, colIdx )
        allocate( vals(rowPtr(N+1)-1) )
        vals = 0._dp
        nNeg = 0
        !$OMP PARALLEL DO SCHEDULE(dynamic,64) DEFAULT(shared) PRIVATE(i, t) REDUCTION(+:nNeg)
        do i = 1, N
            if ( .not. live(i) ) cycle
            t = threadId()
            call cellMatrix( i, cen, vol, A0n, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, fB, &
                             uIdx(uPtr(i):uPtr(i+1)-1), wks(t), rowPtr, colIdx, vals, nNeg )
        enddo
        !$OMP END PARALLEL DO

        !--- exact symmetry, constants in the kernel, and L = -V^-1 K
        call symmetriseAndScale( N, vol, rowPtr, colIdx, vals )

        nnz = rowPtr(N+1) - 1
        allocate( cooR(nnz), cooC(nnz), cooV(nnz) )
        do i = 1, N
            cooR(rowPtr(i):rowPtr(i+1)-1) = i
        enddo
        cooC = colIdx(1:nnz)
        cooV = vals(1:nnz)
        call create_CSR_matrix( cooR, cooC, cooV, N, N, 0._dp, Aexch_matrix )
        call create_COO_values_from_CSR( Aexch_matrix, GridInfo )

        nInt = count( fL(1:nF) .gt. 0 )
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,F6.1,A)') 'Symmetric exchange (SUSHI-g): ', N, &
            ' cells, ', nInt, ' interior faces (two-point ', count( fKind .eq. 1 ), ', face neighbours ', &
            count( fKind .eq. 2 ), ', vertex neighbours ', count( fKind .eq. 3 ), '), ', nF - nInt, &
            ' boundary faces, ', real(nnz,dp) / max(1, count(live)), ' entries per row'
        call displayGUIMessage( trim(msg) )
        if ( count( fOk .eq. 0 ) .gt. 0 .or. nNeg .gt. 0 ) then
            write(msg,'(A,I0,A,I0,A)') 'Symmetric exchange: ', count( fOk .eq. 0 ), &
                ' face interpolations not affine exact, ', nNeg, &
                ' cell faces with the centroid on or behind the face (inverted cells?)'
            call displayGUIMessage( trim(msg) )
        endif
        if ( nIfc .gt. 0 ) then
            write(msg,'(A,I0,A)') 'Symmetric exchange: ', nIfc, ' faces between cells of different A, ' // &
                'face values from minimising A_K E_K + A_L E_L'
            call displayGUIMessage( trim(msg) )
        endif
        if ( nSplit + nBond + nFree .gt. 0 ) then
            write(msg,'(A,I0,A,I0,A,I0,A)') 'Symmetric exchange: A_int on ', nFree, ' decoupled faces, ', &
                nSplit, ' split faces, ', nBond, ' bonds above the harmonic coupling'
            call displayGUIMessage( trim(msg) )
        endif
        if ( any(pbc) ) call displayGUIMessage( 'Symmetric exchange: periodic along the exchPBC directions only' )

        !--- DMI from the same faces, face values and cell gradient
        if ( present(Admi_matrix) .and. present(dmiD) .and. present(dmiDbulk) .and. present(dmiN) .and. &
             present(A0scale) ) then
            call assembleDMI( N, live, cen, vol, A0n, A0scale, dmiD, dmiDbulk, dmiN, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, &
                              fs, uPtr, uIdx, wks, Admi_matrix )
        endif

        !--- directional derivative from the same faces, face values and cell gradient
        if ( present(sttU) .and. present(Astt_matrix) ) then
            call assembleSTT( N, live, cen, vol, sttU, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, &
                              fs, uPtr, uIdx, wks, Astt_matrix )
        endif

    end subroutine computeExchangeSushi


    !>-----------------------------------------
    !> @brief The directional derivative ( u . grad ) of a cell field from the SUSHI-g cell gradient,
    !>   ( u . grad phi )_K = 1/|K| sum_s |s| ( u_K . n_Ks ) phi_s,
    !> with the face values phi_s of the exchange operator: the interpolations of the interior
    !> faces and, on free surfaces, the minimiser of the exchange energy of the cell (the natural
    !> boundary condition d phi / dn = 0). It is exact for affine fields away from free surfaces.
    !> On equal boxes it is the central difference, and at a free surface half the one-sided
    !> difference, i.e. the central difference with a mirror cell.
    !> uvec is one vector per cell, (3,N); rows of cells with uvec = 0 are empty.
    !---------------------------------------------------------------------------
    subroutine assembleSTT( N, live, cen, vol, uvec, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, uPtr, uIdx, &
                            wks, Astt )
    integer, intent(in) :: N, cfPtr(:), cfIdx(:), fK(:), fL(:), uPtr(:), uIdx(:)
    logical, intent(in) :: live(:)
    real(dp), intent(in) :: cen(:,:), vol(:), uvec(:,:), stab, fA(:), fX(:,:), fN(:,:), fD(:,:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wks(0:)
    type(sparse_matrix_t), intent(out) :: Astt

    integer, allocatable :: tPtr(:), rows(:), cols(:)
    real(dp), allocatable :: v(:)
    integer :: i, t

        allocate( tPtr(N+1) )
        tPtr(1) = 1
        do i = 1, N
            tPtr(i+1) = tPtr(i)
            if ( live(i) .and. any( uvec(:,i) .ne. 0._dp ) ) tPtr(i+1) = tPtr(i) + uPtr(i+1) - uPtr(i)
        enddo
        !one explicit zero keeps the matrix valid when no cell carries a current
        allocate( rows(max(1,tPtr(N+1)-1)), cols(max(1,tPtr(N+1)-1)), v(max(1,tPtr(N+1)-1)) )
        rows(1) = 1
        cols(1) = 1
        v(1) = 0._dp
        !$OMP PARALLEL DO SCHEDULE(dynamic,64) DEFAULT(shared) PRIVATE(i, t)
        do i = 1, N
            if ( tPtr(i+1) .eq. tPtr(i) ) cycle
            t = threadId()
            rows(tPtr(i):tPtr(i+1)-1) = i
            call cellSTT( i, cen, vol, uvec(:,i), stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, &
                          uIdx(uPtr(i):uPtr(i+1)-1), wks(t), cols(tPtr(i):tPtr(i+1)-1), &
                          v(tPtr(i):tPtr(i+1)-1) )
        enddo
        !$OMP END PARALLEL DO

        call create_CSR_matrix( rows, cols, v, N, N, 0._dp, Astt )

    end subroutine assembleSTT


    !>-----------------------------------------
    !> Row i of ( u . grad ) (see assembleSTT): the columns are the cells U coupled by cell i, the
    !> first of which is i itself. Since sum_s |s| n_is = 0 the cell value itself drops out.
    !---------------------------------------------------------------------------
    subroutine cellSTT( i, cen, vol, u, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, U_, wk, cols, v )
    integer, intent(in) :: i, cfPtr(:), cfIdx(:), fK(:), fL(:), U_(:)
    real(dp), intent(in) :: cen(:,:), vol(:), u(3), stab, fA(:), fX(:,:), fN(:,:), fD(:,:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wk
    integer, intent(out) :: cols(:)
    real(dp), intent(out) :: v(:)

    integer :: a, k, nk, nU, ir, ib, nbd, nNegLoc
    real(dp) :: c, q

        nU = size(U_)
        nNegLoc = 0
        call cellLocal( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, wk, nk, nbd, nNegLoc )

        !kept unknowns (the cell and its interior faces) in terms of cell values, as in cellMatrix
        call keptInterpolation( i, cfPtr, cfIdx, fs, U_, nk, wk )
        cols = U_
        v = 0._dp
        do ir = 2, nk
            a = wk%keep(ir)
            c = wk%ar(a) * dot_product( u, wk%nn(:,a) ) / vol(i)
            do k = 1, nU
                v(k) = v(k) + c * wk%P(ir,k)
            enddo
        enddo
        !free-surface faces, u_b = Qb u_kept with Qb = -T (cellLocal)
        do ib = 1, nbd
            a = wk%bnd(ib)
            c = wk%ar(a) * dot_product( u, wk%nn(:,a) ) / vol(i)
            do k = 1, nU
                q = 0._dp
                do ir = 1, nk
                    q = q - wk%T(ib,ir) * wk%P(ir,k)
                enddo
                v(k) = v(k) + c * q
            enddo
        enddo

    end subroutine cellSTT


    !>-----------------------------------------
    !> @brief DMI operator from the SUSHI-g cell gradient, interfacial and bulk.
    !> Energy density D [ (m.n) div m - (m.grad)(m.n) ] (interfacial, n the interface normal) plus
    !> Db m . curl m (bulk). With m uniform in the cell and the cell gradient g_K of the module
    !> header, the energy of cell K is a sum over its faces,
    !>   E_K = sum_s t_s . (m_K x m_s),   t_s = |s| ( D n x n_Ks - Db n_Ks ),
    !> (the bulk part from curl m = 1/|K| sum_s |s| n_Ks x m_s), with the face values m_s of the
    !> exchange operator: the interpolations of the interior faces
    !> and, on free surfaces, the minimiser of the exchange plus the DMI energy of the cell. That
    !> minimiser is the exchange one (u_b = Qb u_kept, see cellLocal) shifted by
    !> -Sbb^-1 (t_b x m_K) / (2 A_K), which is the discrete form of the boundary condition
    !> dm/dn_b = 1/(2A) [ D (n_b x n) + Db n_b ] x m. Inserted in the energy, the shift leaves
    !> the exchange matrix as it is and adds a local term per boundary cell,
    !>   -1/(4 A_K) m_K^T B m_K,  B = sum_bb' Sbb^-1_bb' [ (t_b.t_b') I - sym(t_b t_b'^T) ].
    !> The total E = sum_K E_K is a quadratic form in the cell values, and the operator returned is
    !> minus its gradient per unit volume, mu0 Ms H = Admi m with m = [mx; my; mz]: V Admi is
    !> symmetric, so the DMI field is exactly -dE/dm on any mesh, as the exchange field is.
    !> A0n * A0scale is the exchange stiffness in J/m. D and Db are in J/m^2 and given per cell: E_K
    !> is the energy of cell K with its own constants, the discrete form of the integral of D(x) times
    !> the Lifshitz invariant. Where D jumps between two cells the face value is the interpolated
    !> one, as for the exchange, and the kink of m that the jump causes follows from the energy.
    !---------------------------------------------------------------------------
    subroutine assembleDMI( N, live, cen, vol, A0n, A0scale, D, Db, nIn, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, &
                            fs, uPtr, uIdx, wks, Admi )
    integer, intent(in) :: N, cfPtr(:), cfIdx(:), fK(:), fL(:), uPtr(:), uIdx(:)
    logical, intent(in) :: live(:)
    real(dp), intent(in) :: cen(:,:), vol(:), A0n(:), A0scale, D(:), Db(:), nIn(3), stab, fA(:), fX(:,:), fN(:,:), fD(:,:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wks(0:)
    type(sparse_matrix_t), intent(out) :: Admi

    integer, allocatable :: tPtr(:), rows(:), cols(:), mr(:), mc(:)
    real(dp), allocatable :: v(:), mv(:)
    real(dp) :: nhat(3)
    integer :: i, nb, t
    character(len=256) :: msg

        !the normal is only used by the interfacial part
        nhat = 0._dp
        if ( norm2( nIn ) .gt. 0._dp ) nhat = nIn / norm2( nIn )

        !nine entries per 3x3 block: two blocks per coupled cell and the boundary block
        allocate( tPtr(N+1) )
        tPtr(1) = 1
        do i = 1, N
            tPtr(i+1) = tPtr(i)
            if ( live(i) ) tPtr(i+1) = tPtr(i) + 9 * ( 2 * ( uPtr(i+1) - uPtr(i) ) + 1 )
        enddo
        allocate( rows(tPtr(N+1)-1), cols(tPtr(N+1)-1), v(tPtr(N+1)-1) )
        nb = 0
        !$OMP PARALLEL DO SCHEDULE(dynamic,64) DEFAULT(shared) PRIVATE(i, t) REDUCTION(+:nb)
        do i = 1, N
            if ( .not. live(i) ) cycle
            t = threadId()
            call cellDMI( i, N, cen, vol, A0n(i) * A0scale, D(i), Db(i), nhat, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, &
                          uIdx(uPtr(i):uPtr(i+1)-1), wks(t), rows(tPtr(i):tPtr(i+1)-1), &
                          cols(tPtr(i):tPtr(i+1)-1), v(tPtr(i):tPtr(i+1)-1), nb )
        enddo
        !$OMP END PARALLEL DO

        call sumTriplets( 3*N, rows, cols, v, mr, mc, mv )
        call create_CSR_matrix( mr, mc, mv, 3*N, 3*N, 0._dp, Admi )

        write(msg,'(A,ES9.2,A,ES9.2,A,I0,A)') 'DMI: max |D| interfacial ', maxval(abs(D(1:N))), ', bulk ', &
            maxval(abs(Db(1:N))), ' J/m^2, ', nb, ' edge cells'
        call displayGUIMessage( trim(msg) )

    end subroutine assembleDMI


    !>-----------------------------------------
    !> DMI of cell i (see assembleDMI) as triplets of the operator, row and column (c-1)*N + j for
    !> component c of cell j. With T_j = sum_s t_s w_sj, t_s = |s| ( D n x n_is - Db n_is ) and w_sj
    !> the weight of cell j in the value of face s, E_i = sum_j T_j . (m_i x m_j), so
    !> dE/dm_i = -[T_j]x m_j and dE/dm_j = [T_j]x m_i, with [T]x the matrix of the cross product T x .
    !---------------------------------------------------------------------------
    subroutine cellDMI( i, N, cen, vol, Aphys, D, Db, nhat, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, U, &
                        wk, rows, cols, v, nb )
    integer, intent(in) :: i, N, cfPtr(:), cfIdx(:), fK(:), fL(:), U(:)
    real(dp), intent(in) :: cen(:,:), vol(:), Aphys, D, Db, nhat(3), stab, fA(:), fX(:,:), fN(:,:), fD(:,:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wk
    integer, intent(out) :: rows(:), cols(:)
    real(dp), intent(out) :: v(:)
    integer, intent(inout) :: nb

    integer :: a, k, nk, nU, ir, ib, jb, nbd, nNegLoc, pos, b, c, j
    real(dp) :: t(3), X(3,3), Bt(3,3), tt, q

        nU = size(U)
        nNegLoc = 0
        call cellLocal( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, wk, nk, nbd, nNegLoc )

        !kept unknowns in terms of cell values, as in cellMatrix
        call keptInterpolation( i, cfPtr, cfIdx, fs, U, nk, wk )
        call growR2( wk%Tv, 3, nU )
        wk%Tv(:,1:nU) = 0._dp
        do ir = 2, nk
            a = wk%keep(ir)
            t = wk%ar(a) * ( D * cross( nhat, wk%nn(:,a) ) - Db * wk%nn(:,a) )
            do k = 1, nU
                do c = 1, 3
                    wk%Tv(c,k) = wk%Tv(c,k) + t(c) * wk%P(ir,k)
                enddo
            enddo
        enddo

        !free-surface faces: the exchange minimiser in the face sum, the shift in the local term;
        !u_b = Qb u_kept with Qb = -T and Sbb^-1 in wk%Sbb (cellLocal)
        Bt = 0._dp
        if ( nbd .gt. 0 ) then
            nb = nb + 1
            call growR2( wk%tb, 3, nbd )
            do ib = 1, nbd
                a = wk%bnd(ib)
                t = wk%ar(a) * ( D * cross( nhat, wk%nn(:,a) ) - Db * wk%nn(:,a) )
                do c = 1, 3
                    wk%tb(c,ib) = t(c)
                enddo
                do k = 1, nU
                    q = 0._dp
                    do ir = 1, nk
                        q = q - wk%T(ib,ir) * wk%P(ir,k)
                    enddo
                    do c = 1, 3
                        wk%Tv(c,k) = wk%Tv(c,k) + wk%tb(c,ib) * q
                    enddo
                enddo
            enddo
            do ib = 1, nbd
                do jb = 1, nbd
                    tt = dot_product( wk%tb(:,ib), wk%tb(:,jb) )
                    do c = 1, 3
                        Bt(c,c) = Bt(c,c) + wk%Sbb(ib,jb) * tt
                        Bt(:,c) = Bt(:,c) - 0.5_dp * wk%Sbb(ib,jb) &
                                  * ( wk%tb(:,ib) * wk%tb(c,jb) + wk%tb(:,jb) * wk%tb(c,ib) )
                    enddo
                enddo
            enddo
        endif

        !operator = -V^-1 dE/dm
        pos = 0
        do k = 1, nU
            j = U(k)
            X = 0._dp
            X(1,2) = -wk%Tv(3,k)
            X(1,3) =  wk%Tv(2,k)
            X(2,1) =  wk%Tv(3,k)
            X(2,3) = -wk%Tv(1,k)
            X(3,1) = -wk%Tv(2,k)
            X(3,2) =  wk%Tv(1,k)
            do c = 1, 3
                do b = 1, 3
                    pos = pos + 1
                    rows(pos) = (b-1)*N + i
                    cols(pos) = (c-1)*N + j
                    v(pos) = X(b,c) / vol(i)
                    pos = pos + 1
                    rows(pos) = (b-1)*N + j
                    cols(pos) = (c-1)*N + i
                    v(pos) = -X(b,c) / vol(j)
                enddo
            enddo
        enddo
        do c = 1, 3
            do b = 1, 3
                pos = pos + 1
                rows(pos) = (b-1)*N + i
                cols(pos) = (c-1)*N + i
                v(pos) = Bt(b,c) / ( 2._dp * Aphys * vol(i) )
            enddo
        enddo

    contains

        pure function cross( p, q ) result( r )
        real(dp), intent(in) :: p(3), q(3)
        real(dp) :: r(3)
            r(1) = p(2)*q(3) - p(3)*q(2)
            r(2) = p(3)*q(1) - p(1)*q(3)
            r(3) = p(1)*q(2) - p(2)*q(1)
        end function cross

    end subroutine cellDMI


    !>-----------------------------------------
    !> Triplets (rows, cols, v) of an n x n matrix with repeated positions summed: grouped by row
    !> with a counting sort, then merged per row with a column marker
    !---------------------------------------------------------------------------
    subroutine sumTriplets( n, rows, cols, v, mr, mc, mv )
    integer, intent(in) :: n, rows(:), cols(:)
    real(dp), intent(in) :: v(:)
    integer, allocatable, intent(out) :: mr(:), mc(:)
    real(dp), allocatable, intent(out) :: mv(:)
    integer, allocatable :: ptr(:), cnt(:), ord(:), mark(:)
    integer :: k, r, c, nt, nm, p0
        nt = size(rows)
        allocate( ptr(n+1), cnt(n), ord(nt), mark(n), mr(nt), mc(nt), mv(nt) )
        cnt = 0
        do k = 1, nt
            cnt(rows(k)) = cnt(rows(k)) + 1
        enddo
        ptr(1) = 1
        do r = 1, n
            ptr(r+1) = ptr(r) + cnt(r)
        enddo
        cnt = 0
        do k = 1, nt
            r = rows(k)
            ord(ptr(r) + cnt(r)) = k
            cnt(r) = cnt(r) + 1
        enddo
        mark = 0
        nm = 0
        do r = 1, n
            p0 = nm
            do k = ptr(r), ptr(r+1) - 1
                c = cols(ord(k))
                if ( mark(c) .le. p0 ) then
                    nm = nm + 1
                    mark(c) = nm
                    mr(nm) = r
                    mc(nm) = c
                    mv(nm) = 0._dp
                endif
                mv(mark(c)) = mv(mark(c)) + v(ord(k))
            enddo
        enddo
        mr = mr(1:nm)
        mc = mc(1:nm)
        mv = mv(1:nm)
    end subroutine sumTriplets


    !>-----------------------------------------
    !> Interpolation weights of the value at the centroid of interior face f, exact for affine
    !> fields: two-point when the face point lies on the segment between the two centroids; else
    !> the two cells and their face neighbours (|d|^-4 weighted least squares, minimum norm), all of
    !> them when there are at most maxFull cells, otherwise the nearest-first prefixes (whole
    !> shells of equal distance, so that the result does not depend on the cell numbering) until the
    !> weights are well conditioned (sum |beta| <= bMax); else the vertex neighbours of both cells.
    !> kind = 1, 2, 3 for the three cases; ok = 0 if not even the last one is affine exact.
    !> Cells of another phase across an interface with a given A_int are left out (see reachable),
    !> so that two such materials couple only through their interface faces.
    !---------------------------------------------------------------------------
    subroutine faceInterpolation( f, cen, vol, live, phase, Aint, fK, fL, fX, fD, fnPtr, fnIdx, fnOff, &
                                  nbPtr, nbIdx, nbOff, wk, pos, cnt, kind, ok )
    integer, intent(in) :: f, phase(:), fK(:), fL(:), fnPtr(:), fnIdx(:), nbPtr(:), nbIdx(:)
    real(dp), intent(in) :: cen(:,:), vol(:), Aint(:,:), fX(:,:), fD(:,:), fnOff(:,:), nbOff(:,:)
    logical, intent(in) :: live(:)
    type(sushiWork), intent(inout) :: wk
    integer, intent(out) :: pos, cnt, kind, ok

    integer :: K1, L1, mx, nc, n, e, c, kk, j, a, nlo, tj, q3
    real(dp) :: xK(3), xL(3), base(3), ty(3), td
    logical :: good

        K1 = fK(f)
        L1 = fL(f)
        xK = cen(:,K1) - fX(:,f)
        xL = xK + fD(:,f)
        mx = 2 + ( fnPtr(K1+1) - fnPtr(K1) ) + ( fnPtr(L1+1) - fnPtr(L1) ) &
               + ( nbPtr(K1+1) - nbPtr(K1) ) + ( nbPtr(L1+1) - nbPtr(L1) )
        call growI1( wk%id, mx )
        call growI1( wk%cid, mx )
        call growR2( wk%Y, 3, mx )
        call growR2( wk%cy, 3, mx )
        call growR1( wk%beta, mx )
        call growR1( wk%dist, mx )
        wk%id(1) = K1
        wk%id(2) = L1
        do q3 = 1, 3
            wk%Y(q3,1) = xK(q3)
            wk%Y(q3,2) = xL(q3)
        enddo

        !two-point
        call wlsWeights( wk%Y, vol, wk%id, 2, wk%beta, good )
        if ( good .and. abs( wk%beta(1) ) + abs( wk%beta(2) ) .le. 1._dp + 1.e-9_dp ) then
            call store( 2, 1, 1 )
            return
        endif

        !face neighbours of both cells, nearest first
        nc = 0
        do e = 1, 2
            if ( e .eq. 1 ) then
                c = K1
                base = xK
            else
                c = L1
                base = xL
            endif
            do kk = fnPtr(c), fnPtr(c+1) - 1
                j = fnIdx(kk)
                if ( j .eq. K1 .or. j .eq. L1 ) cycle
                if ( .not. reachable( j, K1, L1, phase, Aint ) ) cycle
                if ( inList( wk%cid, nc, j ) ) cycle
                nc = nc + 1
                wk%cid(nc) = j
                do q3 = 1, 3
                    wk%cy(q3,nc) = base(q3) + fnOff(q3,kk)
                enddo
                wk%dist(nc) = norm2( wk%cy(:,nc) )
            enddo
        enddo
        do a = 2, nc
            tj = wk%cid(a)
            ty = wk%cy(:,a)
            td = wk%dist(a)
            kk = a - 1
            do while ( kk .ge. 1 )
                !nearest first, equal distances (relative 1e-9) by cell index
                if ( abs( wk%dist(kk) - td ) .le. 1.e-9_dp * max( wk%dist(kk), td ) ) then
                    if ( wk%cid(kk) .lt. tj ) exit
                elseif ( wk%dist(kk) .lt. td ) then
                    exit
                endif
                wk%cid(kk+1) = wk%cid(kk)
                wk%cy(1,kk+1) = wk%cy(1,kk)
                wk%cy(2,kk+1) = wk%cy(2,kk)
                wk%cy(3,kk+1) = wk%cy(3,kk)
                wk%dist(kk+1) = wk%dist(kk)
                kk = kk - 1
            enddo
            wk%cid(kk+1) = tj
            do q3 = 1, 3
                wk%cy(q3,kk+1) = ty(q3)
            enddo
            wk%dist(kk+1) = td
        enddo
        if ( nc + 2 .le. maxFull ) then
            nlo = nc
        else
            nlo = min( 2, nc )
        endif
        do n = nlo, nc
            if ( n .lt. 1 ) cycle
            !Cells at the same distance enter together: a prefix that ends inside such a shell
            !would pick among equivalent cells by their index, and the operator would then
            !depend on the numbering of the cells (and differ from that of a periodic copy).
            if ( n .lt. nc ) then
                if ( abs( wk%dist(n+1) - wk%dist(n) ) .le. 1.e-9_dp * max( wk%dist(n+1), wk%dist(n) ) ) cycle
            endif
            do a = 1, n
                wk%id(2+a) = wk%cid(a)
                do q3 = 1, 3
                    wk%Y(q3,2+a) = wk%cy(q3,a)
                enddo
            enddo
            call wlsWeights( wk%Y, vol, wk%id, 2+n, wk%beta, good )
            if ( good .and. sumAbs( wk%beta, 2+n ) .le. bMax ) then
                call store( 2+n, 2, 1 )
                return
            endif
        enddo

        !vertex neighbours of both cells
        n = 2
        do e = 1, 2
            if ( e .eq. 1 ) then
                c = K1
                base = xK
            else
                c = L1
                base = xL
            endif
            do kk = nbPtr(c), nbPtr(c+1) - 1
                j = nbIdx(kk)
                if ( .not. live(j) ) cycle
                if ( .not. reachable( j, K1, L1, phase, Aint ) ) cycle
                if ( inList( wk%id, n, j ) ) cycle
                n = n + 1
                wk%id(n) = j
                do q3 = 1, 3
                    wk%Y(q3,n) = base(q3) + nbOff(q3,kk)
                enddo
            enddo
        enddo
        call wlsWeights( wk%Y, vol, wk%id, n, wk%beta, good )
        call store( n, 3, merge( 1, 0, good ) )

    contains

        !appends the stencil to the list of the thread (see computeExchangeSushi)
        subroutine store( m, k_, ok_ )
        integer, intent(in) :: m, k_, ok_
        integer :: q
            call growStencils( wk, m )
            pos = wk%nSt + 1
            do q = 1, m
                wk%stIdx(pos+q-1) = wk%id(q)
                wk%stW(pos+q-1) = wk%beta(q)
            enddo
            wk%nSt = wk%nSt + m
            cnt = m
            kind = k_
            ok = ok_
        end subroutine store

    end subroutine faceInterpolation


    !>-----------------------------------------
    !> Minimum-norm weights beta (sum beta_j phi_j = phi(0) for affine phi) from the points Y
    !> (relative to the target point), weights (v_j / mean v)^(1/2) |y|^-4 after scaling by the rms
    !> distance. The volume factor keeps small cells (slivers) from entering the face values of
    !> their neighbours with O(1) weights, which would make L = -V^-1 K very stiff.
    !---------------------------------------------------------------------------
    subroutine wlsWeights( Y, vol, id, n, beta, ok )
    real(dp), intent(in) :: Y(:,:), vol(:)
    integer, intent(in) :: id(:), n
    real(dp), intent(inout) :: beta(:)
    logical, intent(out) :: ok
    real(dp) :: sc, y3(3), g(4), M4(4,4), c(4), w, s(3), vm, sb, V16(16), lam4(4), work4(264)
    integer :: j, a
        sc = 0._dp
        vm = 0._dp
        do j = 1, n
            do a = 1, 3
                sc = sc + Y(a,j)**2
            enddo
            vm = vm + vol(id(j))
        enddo
        sc = sqrt( sc / n )
        vm = vm / n
        M4 = 0._dp
        do j = 1, n
            y3 = Y(:,j) / sc
            w = sqrt( vol(id(j)) / vm ) / ( sum( y3**2 ) + 1.e-6_dp )**2
            g(1) = 1._dp
            g(2:4) = y3
            do a = 1, 4
                M4(:,a) = M4(:,a) + w * g * g(a)
            enddo
        enddo
        call symPinv( M4, 4, 1.e-10_dp, V16, lam4, work4 )
        c = M4(:,1)
        s = 0._dp
        sb = 0._dp
        do j = 1, n
            y3 = Y(:,j) / sc
            w = sqrt( vol(id(j)) / vm ) / ( sum( y3**2 ) + 1.e-6_dp )**2
            beta(j) = w * ( c(1) + dot_product( y3, c(2:4) ) )
            s = s + beta(j) * y3
            sb = sb + beta(j)
        enddo
        ok = abs( sb - 1._dp ) .lt. 1.e-9_dp .and. norm2( s ) .lt. 1.e-9_dp
    end subroutine wlsWeights


    !> Pseudo-inverse of a symmetric matrix in place (eigenvalues below rcond * max |eigenvalue| dropped)
    subroutine symPinv( A, n, rcond, Vf, lam, work )
    integer, intent(in) :: n
    real(dp), intent(inout) :: A(:,:)
    real(dp), intent(in) :: rcond
    real(dp), contiguous, intent(inout) :: Vf(:), lam(:), work(:)
    real(dp) :: lmax
    integer :: info, k, ia, ib
        do ib = 1, n
            do ia = 1, n
                Vf(ia + (ib-1)*n) = A(ia,ib)
            enddo
        enddo
        call dsyev( 'V', 'U', n, Vf, n, lam, work, size(work), info )
        lmax = 0._dp
        do k = 1, n
            lmax = max( lmax, abs(lam(k)) )
        enddo
        A(1:n,1:n) = 0._dp
        if ( info .ne. 0 .or. lmax .le. 0._dp ) return
        do k = 1, n
            if ( abs(lam(k)) .gt. rcond * lmax ) then
                do ib = 1, n
                    do ia = 1, n
                        A(ia,ib) = A(ia,ib) + Vf(ia + (k-1)*n) * Vf(ib + (k-1)*n) / lam(k)
                    enddo
                enddo
            endif
        enddo
    end subroutine symPinv


    !> The cells coupled by the energy of cell i: i and the interpolation stencils of its interior faces
    subroutine cellUnion( i, cfPtr, cfIdx, fL, fs, U, nU )
    integer, intent(in) :: i, cfPtr(:), cfIdx(:), fL(:)
    type(faceStencil), intent(in) :: fs(:)
    integer, allocatable, intent(inout) :: U(:)
    integer, intent(out) :: nU
    integer :: k, f, m, j, cap
        cap = 1
        do k = cfPtr(i), cfPtr(i+1) - 1
            f = abs( cfIdx(k) )
            if ( fL(f) .gt. 0 ) cap = cap + size( fs(sideFace( fs, cfIdx(k) ))%idx )
        enddo
        call growI1( U, cap )
        nU = 1
        U(1) = i
        do k = cfPtr(i), cfPtr(i+1) - 1
            f = abs( cfIdx(k) )
            if ( fL(f) .eq. 0 ) cycle
            f = sideFace( fs, cfIdx(k) )
            do m = 1, size( fs(f)%idx )
                j = fs(f)%idx(m)
                if ( inList( U, nU, j ) ) cycle
                nU = nU + 1
                U(nU) = j
            enddo
        enddo
    end subroutine cellUnion


    !>-----------------------------------------
    !> CSR pattern of K = sum_i P_i^T S_i P_i: row a holds the union of U_i over the cells i whose
    !> U_i contains a (symmetric by construction), columns sorted
    !---------------------------------------------------------------------------
    subroutine sushiPattern( N, uPtr, uIdx, rowPtr, colIdx )
    integer, intent(in) :: N, uPtr(:), uIdx(:)
    integer, allocatable, intent(out) :: rowPtr(:), colIdx(:)
    integer, allocatable :: rcPtr(:), rcIdx(:), cnt(:), stamp(:), tmp(:)
    integer :: i, k, a, m, c, nnz, nr, b, t
        allocate( cnt(N), rcPtr(N+1), stamp(N), tmp(N), rowPtr(N+1) )
        cnt = 0
        do i = 1, N
            do k = uPtr(i), uPtr(i+1) - 1
                cnt(uIdx(k)) = cnt(uIdx(k)) + 1
            enddo
        enddo
        rcPtr(1) = 1
        do a = 1, N
            rcPtr(a+1) = rcPtr(a) + cnt(a)
        enddo
        allocate( rcIdx(max(1,rcPtr(N+1)-1)) )
        cnt = 0
        do i = 1, N
            do k = uPtr(i), uPtr(i+1) - 1
                a = uIdx(k)
                rcIdx(rcPtr(a) + cnt(a)) = i
                cnt(a) = cnt(a) + 1
            enddo
        enddo
        !two passes over the rows: count, then fill and sort
        stamp = 0
        rowPtr(1) = 1
        do a = 1, N
            nr = 0
            do m = rcPtr(a), rcPtr(a+1) - 1
                i = rcIdx(m)
                do k = uPtr(i), uPtr(i+1) - 1
                    c = uIdx(k)
                    if ( stamp(c) .eq. a ) cycle
                    stamp(c) = a
                    nr = nr + 1
                enddo
            enddo
            rowPtr(a+1) = rowPtr(a) + nr
        enddo
        nnz = rowPtr(N+1) - 1
        allocate( colIdx(max(1,nnz)) )
        stamp = 0
        do a = 1, N
            nr = 0
            do m = rcPtr(a), rcPtr(a+1) - 1
                i = rcIdx(m)
                do k = uPtr(i), uPtr(i+1) - 1
                    c = uIdx(k)
                    if ( stamp(c) .eq. a ) cycle
                    stamp(c) = a
                    nr = nr + 1
                    tmp(nr) = c
                enddo
            enddo
            do b = 2, nr
                t = tmp(b)
                k = b - 1
                do while ( k .ge. 1 )
                    if ( tmp(k) .le. t ) exit
                    tmp(k+1) = tmp(k)
                    k = k - 1
                enddo
                tmp(k+1) = t
            enddo
            colIdx(rowPtr(a):rowPtr(a+1)-1) = tmp(1:nr)
        enddo
    end subroutine sushiPattern


    !>-----------------------------------------
    !> Energy matrix of cell i, A_i P^T S_c P, added into the CSR values.
    !>   local unknowns: u_i and the face values u_s of the faces of i
    !>   g      = 1/|K| sum_s |s| (u_s - u_i) n_s                    (exact for affine u)
    !>   R_s    = u_s - u_i - g.(x_s - x_i)
    !>   S      = sum_s |s| d_s / 3 | g + n_s R_s stab / max(d_s, cap h_i) |^2
    !>   boundary face values (free surfaces) are eliminated by minimising the energy (Schur
    !>   complement), interior face values are their interpolations u_s = sum_j beta_j u_j
    !>   The results are left in the workspace wk of the thread: keep(1:nk) (0 for the cell, then
    !>   the interior faces) and bnd(1:nbd) (the free-surface faces) as local face indices,
    !>   Sc(1:nk,1:nk), Sbb^-1 in Sbb(1:nbd,1:nbd), T = Sbb^-1 Sbk (nbd x nk), so that the
    !>   free-surface values are u_b = -T u_kept (the minimiser of the exchange energy, used by
    !>   cellDMI and cellSTT), and the outward normals nn and areas ar of all faces of the cell.
    !>   freeMask (optional, per face) eliminates those interior faces like free surfaces too.
    !---------------------------------------------------------------------------
    subroutine cellLocal( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, wk, nk, nbd, nNeg, freeMask )
    integer, intent(in) :: i, cfPtr(:), cfIdx(:), fK(:), fL(:)
    real(dp), intent(in) :: cen(:,:), vol(:), stab, fA(:), fX(:,:), fN(:,:), fD(:,:)
    type(sushiWork), intent(inout) :: wk
    integer, intent(out) :: nk, nbd
    integer, intent(inout) :: nNeg
    logical, intent(in), optional :: freeMask(:)
    logical :: isFree

    integer :: nf, a, b, c, f, sf, r
    real(dp) :: hK, deff, w, s

        nf = cfPtr(i+1) - cfPtr(i)
        call growCell( wk, nf )
        nk = 1
        wk%keep(1) = 0
        nbd = 0
        do a = 1, nf
            sf = cfIdx(cfPtr(i)+a-1)
            f = abs(sf)
            !element by element here and below: an array assignment between two components of wk,
            !or between wk and a dummy, makes ifx build a temporary on the heap (see sushiWork)
            do c = 1, 3
                if ( sf .gt. 0 ) then
                    wk%nn(c,a) = fN(c,f)
                    wk%rr(c,a) = fX(c,f) - cen(c,i)
                else
                    wk%nn(c,a) = -fN(c,f)
                    wk%rr(c,a) = fX(c,f) - cen(c,fK(f)) - fD(c,f)
                endif
            enddo
            wk%ar(a) = fA(f)
            wk%dd(a) = dot_product( wk%nn(:,a), wk%rr(:,a) )
            if ( wk%dd(a) .le. 0._dp ) nNeg = nNeg + 1
            isFree = fL(f) .eq. 0
            if ( present(freeMask) ) isFree = isFree .or. freeMask(f)
            if ( isFree ) then
                nbd = nbd + 1
                wk%bnd(nbd) = a
            else
                nk = nk + 1
                wk%keep(nk) = a
            endif
        enddo
        hK = 0._dp
        do a = 1, nf
            hK = max( hK, norm2( wk%rr(:,a) ) )
        enddo

        wk%G(:,0:nf) = 0._dp
        do a = 1, nf
            do c = 1, 3
                wk%G(c,a) = wk%ar(a) * wk%nn(c,a) / vol(i)
                wk%G(c,0) = wk%G(c,0) - wk%G(c,a)
            enddo
        enddo
        wk%S(0:nf,0:nf) = 0._dp
        do a = 1, nf
            do b = 0, nf
                wk%Rv(b) = -dot_product( wk%rr(:,a), wk%G(:,b) )
            enddo
            wk%Rv(a) = wk%Rv(a) + 1._dp
            wk%Rv(0) = wk%Rv(0) - 1._dp
            deff = max( wk%dd(a), capStab * hK )
            do b = 0, nf
                do c = 1, 3
                    wk%Bm(c,b) = wk%G(c,b) + wk%nn(c,a) * wk%Rv(b) * ( stab / deff )
                enddo
            enddo
            w = wk%ar(a) * max( wk%dd(a), 0._dp ) / 3._dp
            do c = 0, nf
                do b = 0, nf
                    wk%S(b,c) = wk%S(b,c) + w * dot_product( wk%Bm(:,b), wk%Bm(:,c) )
                enddo
            enddo
        enddo

        !static condensation of the free-surface face values
        do c = 1, nk
            do b = 1, nk
                wk%Sc(b,c) = wk%S(wk%keep(b), wk%keep(c))
            enddo
        enddo
        if ( nbd .gt. 0 ) then
            do c = 1, nbd
                do b = 1, nbd
                    wk%Sbb(b,c) = wk%S(wk%bnd(b), wk%bnd(c))
                enddo
                do b = 1, nk
                    wk%Skb(b,c) = wk%S(wk%keep(b), wk%bnd(c))
                enddo
            enddo
            call symPinv( wk%Sbb, nbd, 1.e-12_dp, wk%Vf, wk%lam, wk%work )
            !T = Sbb^-1 Skb^T, so that Sc = Skk - Skb T and the free-surface values are u_b = -T u_kept
            do c = 1, nk
                do b = 1, nbd
                    s = 0._dp
                    do r = 1, nbd
                        s = s + wk%Sbb(b,r) * wk%Skb(c,r)
                    enddo
                    wk%T(b,c) = s
                enddo
            enddo
            do c = 1, nk
                do b = 1, nk
                    s = 0._dp
                    do r = 1, nbd
                        s = s + wk%Skb(b,r) * wk%T(r,c)
                    enddo
                    wk%Sc(b,c) = wk%Sc(b,c) - s
                enddo
            enddo
        endif
    end subroutine cellLocal


    !>-----------------------------------------
    !> Energy matrix of cell i, A_i P^T Sc P, added into the CSR values; Sc from cellLocal, the kept
    !> face values replaced by their interpolations u_s = sum_j beta_j u_j
    !---------------------------------------------------------------------------
    subroutine cellMatrix( i, cen, vol, A0n, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, fB, U, wk, &
                           rowPtr, colIdx, vals, nNeg )
    integer, intent(in) :: i, cfPtr(:), cfIdx(:), fK(:), fL(:), U(:), rowPtr(:), colIdx(:)
    real(dp), intent(in) :: cen(:,:), vol(:), A0n(:), stab, fA(:), fX(:,:), fN(:,:), fD(:,:), fB(:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wk
    real(dp), intent(inout) :: vals(:)
    integer, intent(inout) :: nNeg

    integer :: a, b, nk, nbd, nU, r, q, row, col, pos, kf, f, kL
    real(dp) :: v, s

        nU = size(U)
        call cellLocal( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, wk, nk, nbd, nNeg )

        !kept unknowns in terms of cell values, then A_i P^T Sc P
        call keptInterpolation( i, cfPtr, cfIdx, fs, U, nk, wk )
        call growR2( wk%SP, nk, nU )
        call growR2( wk%Mm, nU, nU )
        do b = 1, nU
            do r = 1, nk
                s = 0._dp
                do q = 1, nk
                    s = s + wk%Sc(r,q) * wk%P(q,b)
                enddo
                wk%SP(r,b) = s
            enddo
        enddo
        do b = 1, nU
            do a = 1, nU
                s = 0._dp
                do r = 1, nk
                    s = s + wk%P(r,a) * wk%SP(r,b)
                enddo
                wk%Mm(a,b) = A0n(i) * s
            enddo
        enddo

        !the bond fB (u_L - u_K)^2 of an interface exchange above the harmonic coupling, on the
        !faces this cell owns (K side); L is in U through the stencil of the shared face value
        do kf = cfPtr(i), cfPtr(i+1) - 1
            if ( cfIdx(kf) .le. 0 ) cycle
            f = cfIdx(kf)
            if ( fB(f) .gt. 0._dp ) then
                do kL = 1, nU
                    if ( U(kL) .eq. fL(f) ) exit
                enddo
                wk%Mm(1,1) = wk%Mm(1,1) + fB(f)
                wk%Mm(kL,kL) = wk%Mm(kL,kL) + fB(f)
                wk%Mm(1,kL) = wk%Mm(1,kL) - fB(f)
                wk%Mm(kL,1) = wk%Mm(kL,1) - fB(f)
            endif
        enddo

        do a = 1, nU
            row = U(a)
            do b = 1, nU
                col = U(b)
                pos = findCol( rowPtr(row), rowPtr(row+1) - 1, col )
                v = 0.5_dp * ( wk%Mm(a,b) + wk%Mm(b,a) )
                !$OMP ATOMIC
                vals(pos) = vals(pos) + v
            enddo
        enddo

    contains

        integer function findCol( lo_, hi_, c ) result( p )
        integer, intent(in) :: lo_, hi_, c
        integer :: l, h, mid
            l = lo_
            h = hi_
            p = -1
            do while ( l .le. h )
                mid = ( l + h ) / 2
                if ( colIdx(mid) .eq. c ) then
                    p = mid
                    return
                elseif ( colIdx(mid) .lt. c ) then
                    l = mid + 1
                else
                    h = mid - 1
                endif
            enddo
        end function findCol

    end subroutine cellMatrix


    !>-----------------------------------------
    !> Value at an interface face f between cells K and L of different exchange stiffness: the
    !> minimiser of A_K E_K + A_L E_L over u_f, with the other face values of K and L at their
    !> interpolations (cellLocal, free surfaces condensed). This is SUSHI's treatment of a
    !> discontinuous coefficient (the face value is a hybrid unknown eliminated by minimising the
    !> energy), done face by face; it is exact (the harmonic coupling of the two cells on box grids)
    !> when K and L have no other interface face. The weights sum to one, since a constant field
    !> minimises both energies. Result: the stencil of f replaced by the union of K, L and the
    !> stencils of their other interior faces.
    !---------------------------------------------------------------------------
    subroutine interfaceWeights( f, cen, vol, A0n, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, wk, st )
    integer, intent(in) :: f, cfPtr(:), cfIdx(:), fK(:), fL(:)
    real(dp), intent(in) :: cen(:,:), vol(:), A0n(:), stab, fA(:), fX(:,:), fN(:,:), fD(:,:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wk
    type(faceStencil), intent(out) :: st

    integer :: e, c, nk, nbd, ir, irs, a, g, im, k, nU, nNegLoc, cap, q
    integer, allocatable :: U(:)
    real(dp), allocatable :: P(:,:), num(:)
    real(dp) :: den, Ac, s

        !the cells the result can involve: K, L and the stencils of their other interior faces
        !(interface faces are few, so the allocations here do not matter)
        cap = 2
        do e = 1, 2
            c = merge( fK(f), fL(f), e .eq. 1 )
            do k = cfPtr(c), cfPtr(c+1) - 1
                g = abs( cfIdx(k) )
                if ( g .ne. f .and. fL(g) .gt. 0 ) cap = cap + size( fs(g)%idx )
            enddo
        enddo
        allocate( U(cap), num(cap) )
        nU = 2
        U(1) = fK(f)
        U(2) = fL(f)
        num = 0._dp
        den = 0._dp
        nNegLoc = 0
        do e = 1, 2
            c = merge( fK(f), fL(f), e .eq. 1 )
            Ac = A0n(c)
            call cellLocal( c, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, wk, nk, nbd, nNegLoc )
            !P: kept local unknowns of c in terms of cells, the row of f left zero
            allocate( P(nk,cap) )
            P = 0._dp
            P(1, merge( 1, 2, e .eq. 1 )) = 1._dp
            irs = 0
            do ir = 2, nk
                a = wk%keep(ir)
                g = abs( cfIdx(cfPtr(c)+a-1) )
                if ( g .eq. f ) then
                    irs = ir
                    cycle
                endif
                do im = 1, size( fs(g)%idx )
                    do k = 1, nU
                        if ( U(k) .eq. fs(g)%idx(im) ) exit
                    enddo
                    if ( k .gt. nU ) then
                        nU = nU + 1
                        U(nU) = fs(g)%idx(im)
                    endif
                    P(ir,k) = P(ir,k) + fs(g)%w(im)
                enddo
            enddo
            do k = 1, nU
                s = 0._dp
                do q = 1, nk
                    s = s + wk%Sc(irs,q) * P(q,k)
                enddo
                num(k) = num(k) + Ac * s
            enddo
            den = den + Ac * wk%Sc(irs,irs)
            deallocate( P )
        enddo
        allocate( st%idx(nU), st%w(nU) )
        st%idx = U(1:nU)
        st%w = -num(1:nU) / den
    end subroutine interfaceWeights


    !>-----------------------------------------
    !> The values cell i sees on its split faces (an interface exchange 0 < A_int < A_h, see the
    !> module header): u' = t u_0 + (1 - t) u_free, with u_0 the shared face value (fs, the
    !> interpolation or the minimiser of interfaceWeights) and u_free the free-surface value,
    !> eliminated by cellLocal together with the other free and split faces of the cell (the
    !> other interior faces at their stencils). Both sum to one for a constant field, so u' does.
    !> The K side goes to fsS(f), the L side to fsS(nF+f); only cells with a split face do work.
    !---------------------------------------------------------------------------
    subroutine splitWeights( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, fs, fSplit, fT, wk, U, fsS )
    integer, intent(in) :: i, cfPtr(:), cfIdx(:), fK(:), fL(:)
    real(dp), intent(in) :: cen(:,:), vol(:), stab, fA(:), fX(:,:), fN(:,:), fD(:,:), fT(:)
    logical, intent(in) :: fSplit(:)
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wk
    integer, allocatable, intent(inout) :: U(:)
    type(faceStencil), intent(inout) :: fsS(:)

    integer :: k, a, f, sf, nk, nbd, nU, ib, ir, q, m, cnt, nNegLoc, side
    logical :: has
    real(dp) :: s

        has = .false.
        do k = cfPtr(i), cfPtr(i+1) - 1
            if ( fSplit( abs( cfIdx(k) ) ) ) has = .true.
        enddo
        if ( .not. has ) return

        nNegLoc = 0
        call cellLocal( i, cen, vol, stab, cfPtr, cfIdx, fK, fL, fA, fX, fN, fD, wk, nk, nbd, nNegLoc, fSplit )
        call cellUnion( i, cfPtr, cfIdx, fL, fs, U, nU )
        call keptInterpolation( i, cfPtr, cfIdx, fs, U(1:nU), nk, wk )
        call growR1( wk%zv, nU )
        do ib = 1, nbd
            a = wk%bnd(ib)
            sf = cfIdx(cfPtr(i)+a-1)
            f = abs(sf)
            if ( .not. fSplit(f) ) cycle
            !(1 - t) u_free, u_free = -T u_kept
            do k = 1, nU
                s = 0._dp
                do ir = 1, nk
                    s = s - wk%T(ib,ir) * wk%P(ir,k)
                enddo
                wk%zv(k) = ( 1._dp - fT(f) ) * s
            enddo
            !+ t u_0
            do m = 1, size( fs(f)%idx )
                do q = 1, nU
                    if ( U(q) .eq. fs(f)%idx(m) ) exit
                enddo
                wk%zv(q) = wk%zv(q) + fT(f) * fs(f)%w(m)
            enddo
            cnt = 0
            do k = 1, nU
                if ( wk%zv(k) .ne. 0._dp ) cnt = cnt + 1
            enddo
            side = f
            if ( sf .lt. 0 ) side = size(fsS)/2 + f
            allocate( fsS(side)%idx(cnt), fsS(side)%w(cnt) )
            cnt = 0
            do k = 1, nU
                if ( wk%zv(k) .eq. 0._dp ) cycle
                cnt = cnt + 1
                fsS(side)%idx(cnt) = U(k)
                fsS(side)%w(cnt) = wk%zv(k)
            enddo
        enddo
    end subroutine splitWeights


    !>-----------------------------------------
    !> K = (K + K^T)/2 entry by entry (removes the round-off of the parallel summation), the
    !> diagonal set to minus the sum of the off-diagonal entries of its row (K 1 = 0 exactly),
    !> then the exchange matrix L = -V^-1 K
    !---------------------------------------------------------------------------
    subroutine symmetriseAndScale( N, vol, rowPtr, colIdx, vals )
    integer, intent(in) :: N, rowPtr(:), colIdx(:)
    real(dp), intent(in) :: vol(:)
    real(dp), intent(inout) :: vals(:)
    integer :: a, k, b, l, h, mid, pos
    real(dp) :: avg, offs
        do a = 1, N
            do k = rowPtr(a), rowPtr(a+1) - 1
                b = colIdx(k)
                if ( b .le. a ) cycle
                l = rowPtr(b)
                h = rowPtr(b+1) - 1
                pos = -1
                do while ( l .le. h )
                    mid = ( l + h ) / 2
                    if ( colIdx(mid) .eq. a ) then
                        pos = mid
                        exit
                    elseif ( colIdx(mid) .lt. a ) then
                        l = mid + 1
                    else
                        h = mid - 1
                    endif
                enddo
                avg = 0.5_dp * ( vals(k) + vals(pos) )
                vals(k) = avg
                vals(pos) = avg
            enddo
        enddo
        do a = 1, N
            offs = 0._dp
            pos = -1
            do k = rowPtr(a), rowPtr(a+1) - 1
                if ( colIdx(k) .eq. a ) then
                    pos = k
                else
                    offs = offs + vals(k)
                endif
            enddo
            if ( pos .gt. 0 ) vals(pos) = -offs
            do k = rowPtr(a), rowPtr(a+1) - 1
                vals(k) = -vals(k) / vol(a)
            enddo
        enddo
    end subroutine symmetriseAndScale


    !>-----------------------------------------
    !> Rows 1..nk of P, the kept unknowns of cell i (the cell and its interior faces, wk%keep from
    !> cellLocal) in terms of the cell values U: the interior face values are their interpolations
    !---------------------------------------------------------------------------
    subroutine keptInterpolation( i, cfPtr, cfIdx, fs, U, nk, wk )
    integer, intent(in) :: i, cfPtr(:), cfIdx(:), U(:), nk
    type(faceStencil), intent(in) :: fs(:)
    type(sushiWork), intent(inout) :: wk
    integer :: nU, ir, a, f, im, k
        nU = size(U)
        call growR2( wk%P, nk, nU )
        wk%P(1:nk,1:nU) = 0._dp
        wk%P(1,1) = 1._dp
        do ir = 2, nk
            a = wk%keep(ir)
            f = sideFace( fs, cfIdx(cfPtr(i)+a-1) )
            do im = 1, size( fs(f)%idx )
                do k = 1, nU
                    if ( U(k) .eq. fs(f)%idx(im) ) exit
                enddo
                wk%P(ir,k) = wk%P(ir,k) + fs(f)%w(im)
            enddo
        enddo
    end subroutine keptInterpolation


    !> The stencil of the face value that a cell sees through its face sf (signed, + as K, - as L):
    !> the face's own, or for the L side of a split face the second one, fs(nF + f) (fs has 2 nF)
    integer function sideFace( fs, sf ) result( fi )
    type(faceStencil), intent(in) :: fs(:)
    integer, intent(in) :: sf
        fi = abs(sf)
        if ( sf .lt. 0 ) then
            if ( allocated( fs(size(fs)/2 + fi)%idx ) ) fi = size(fs)/2 + fi
        endif
    end function sideFace


    !> The interface exchange between the phases of cells i and j: Aint(phase_i, phase_j) when the
    !> phases differ and a value is given, else -1
    real(dp) function pairInterface( i, j, phase, Aint ) result( aI )
    integer, intent(in) :: i, j, phase(:)
    real(dp), intent(in) :: Aint(:,:)
        aI = -1._dp
        if ( size(Aint,1) .gt. 1 ) then
            if ( phase(i) .ne. phase(j) ) aI = Aint( phase(i), phase(j) )
        endif
    end function pairInterface


    !> true if cell j may enter the interpolation of the face between K1 and L1: it belongs to the
    !> phase of one of them, or no interface exchange is given between its phase and theirs
    logical function reachable( j, K1, L1, phase, Aint )
    integer, intent(in) :: j, K1, L1, phase(:)
    real(dp), intent(in) :: Aint(:,:)
        reachable = phase(j) .eq. phase(K1) .or. phase(j) .eq. phase(L1)
        if ( .not. reachable ) reachable = pairInterface( j, K1, phase, Aint ) .lt. 0._dp .and. &
                                           pairInterface( j, L1, phase, Aint ) .lt. 0._dp
    end function reachable


    !> The index of the calling thread, which selects its workspace
    integer function threadId()
        threadId = omp_get_thread_num()
    end function threadId


    !> true if j is one of v(1:n)
    logical function inList( v, n, j )
    integer, intent(in) :: v(:), n, j
    integer :: k
        inList = .false.
        do k = 1, n
            if ( v(k) .eq. j ) then
                inList = .true.
                return
            endif
        enddo
    end function inList


    !> sum of |v(1:n)|
    real(dp) function sumAbs( v, n )
    real(dp), intent(in) :: v(:)
    integer, intent(in) :: n
    integer :: k
        sumAbs = 0._dp
        do k = 1, n
            sumAbs = sumAbs + abs( v(k) )
        enddo
    end function sumAbs


    !> The arrays of cellLocal for a cell with nf faces. Workspace arrays only ever grow, and
    !> their contents are not kept when they do.
    subroutine growCell( wk, nf )
    type(sushiWork), intent(inout) :: wk
    integer, intent(in) :: nf
    integer :: m
        if ( nf .le. wk%capF ) return
        m = max( nf, 8 )
        if ( allocated( wk%G ) ) deallocate( wk%G, wk%S, wk%rr, wk%nn, wk%ar, wk%dd, wk%Rv, wk%Bm, wk%keep, &
                                             wk%bnd, wk%Sc, wk%Sbb, wk%Skb, wk%T, wk%lam, wk%Vf, wk%work )
        allocate( wk%G(3,0:m), wk%S(0:m,0:m), wk%rr(3,m), wk%nn(3,m), wk%ar(m), wk%dd(m), wk%Rv(0:m), &
                  wk%Bm(3,0:m), wk%keep(m+1), wk%bnd(m), wk%Sc(m+1,m+1), wk%Sbb(m,m), wk%Skb(m+1,m), &
                  wk%T(m,m+1), wk%lam(m), wk%Vf(m*m), wk%work(66*m) )
        wk%capF = m
    end subroutine growCell


    subroutine growR1( a, n )
    real(dp), allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
        if ( allocated(a) ) then
            if ( size(a) .ge. n ) return
            deallocate( a )
        endif
        allocate( a(max(n,16)) )
    end subroutine growR1


    subroutine growI1( a, n )
    integer, allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
        if ( allocated(a) ) then
            if ( size(a) .ge. n ) return
            deallocate( a )
        endif
        allocate( a(max(n,16)) )
    end subroutine growI1


    subroutine growR2( a, n1, n2 )
    real(dp), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: n1, n2
    integer :: m1, m2
        m1 = max( n1, 1 )
        m2 = max( n2, 16 )
        if ( allocated(a) ) then
            if ( size(a,1) .ge. n1 .and. size(a,2) .ge. n2 ) return
            m1 = max( m1, size(a,1) )
            m2 = max( m2, size(a,2) )
            deallocate( a )
        endif
        allocate( a(m1,m2) )
    end subroutine growR2


    !> room for m more entries in the stencil list of the thread; the list is kept
    subroutine growStencils( wk, m )
    type(sushiWork), intent(inout) :: wk
    integer, intent(in) :: m
    integer, allocatable :: ti(:)
    real(dp), allocatable :: tw(:)
    integer :: cap
        if ( allocated( wk%stIdx ) ) then
            if ( wk%nSt + m .le. size( wk%stIdx ) ) return
            cap = max( 2 * size( wk%stIdx ), wk%nSt + m )
            allocate( ti(cap), tw(cap) )
            ti(1:wk%nSt) = wk%stIdx(1:wk%nSt)
            tw(1:wk%nSt) = wk%stW(1:wk%nSt)
            call move_alloc( ti, wk%stIdx )
            call move_alloc( tw, wk%stW )
        else
            cap = max( 4096, m )
            allocate( wk%stIdx(cap), wk%stW(cap) )
            wk%nSt = 0
        endif
    end subroutine growStencils

end module ExchangeSushi
