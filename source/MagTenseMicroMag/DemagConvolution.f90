module DemagConvolution
    ! Demagnetization field on a uniform grid as a discrete convolution, evaluated with FFTs.
    !
    ! On a uniform grid of nx x ny x nz equal cells the averaged field in cell i is
    !     H_i = sum_j N(r_i - r_j) M_j,
    ! where N is the cell-averaged (Newell) tensor, which depends only on the offset r_i - r_j.
    ! This sum is a convolution, so H = IFFT( FFT(N) * FFT(M) ) on a grid padded to at least 2n-1
    ! cells along each axis (the padding stops the periodic FFT from wrapping the field around).
    !
    ! Usage:
    !     call initDemagConvolution( plan, (/nx,ny,nz/), (/dx,dy,dz/) )   ! once
    ! or, when the transformed kernel is to go somewhere else (the GPU) one component at a time,
    !     call initDemagConvolution( plan, n, dims, buildKernel=.false. )
    !     call demagConvolutionKernelComponent( plan, c, K )                ! c = 1..6
    !     call applyDemagConvolution( plan, Mx, My, Mz, Hx, Hy, Hz )      ! every time step
    !     call freeDemagConvolution( plan )                               ! at the end
    !
    ! Far offsets. The Newell formula is a sixth-order difference of terms that grow as r^3 while
    ! the tensor falls as r^-3, so in double precision it loses accuracy as about 4*eps*(r/h)^6
    ! (h the cube root of the cell volume): 1e-4 at 50-90 cells, and all of it beyond a few hundred.
    ! Beyond a switch distance the kernel is therefore taken from the asymptotic expansion of the
    ! cell-averaged tensor in powers of (cell size / distance) instead (see asymptoticComponent),
    ! as OOMMF does (Oxs_Demag, asymptotic order 11) and as proposed by Chernyshenko and Fangohr,
    ! J. Magn. Magn. Mater. 381, 440 (2015) [arXiv:1403.1978]. The choice depends on the offset
    ! only, so the kernel is still a convolution kernel and the FFT is unaffected.
    !
    ! Mx, My, Mz are the magnetization in A/m (i.e. Ms*m) and Hx, Hy, Hz the field in A/m, both
    ! stored as vectors of length nx*ny*nz in the MagTense order ind = i + (j-1)*nx + (k-1)*nx*ny.
    ! The tensor has the MagTense sign, H = N M, so a uniformly magnetized cube gives H = -M/3.
    !
    ! Voxelised solids. The cells need not fill the box: equal, axis-aligned boxes whose centres lie
    ! on one regular lattice (a grid of unstructured prisms cut from a uniform grid, see
    ! findVoxelLattice) are the cells of their bounding box with the empty ones left out. Their
    ! field is the convolution over the box with M = 0 in the empty cells, so the plan takes the
    ! box index of every cell (cellBox in initDemagConvolution): M is scattered into the box, and
    ! H gathered back from it. Mx, ..., Hz then hold one entry per cell, in the order of the cells.
    ! Without cellBox the cells are the whole box, as on a uniform grid.

    use iso_fortran_env, only: real64
    use MKL_DFTI
    use TileUniformGridTensor, only: Nxx_newell, Nxy_newell

    implicit none

    private

    public :: DemagConvolutionPlan
    public :: initDemagConvolution
    public :: buildDemagConvolutionKernel
    public :: demagConvolutionKernelComponent
    public :: applyDemagConvolution
    public :: freeDemagConvolution
    public :: findVoxelLattice

    ! Everything that stays fixed during a simulation: sizes, the transformed kernel and the FFT handle
    type DemagConvolutionPlan
        integer :: n(3) ! Number of cells along x, y and z
        integer :: L(3) ! Padded number of cells along x, y and z
        real(real64) :: dims(3) ! Cell size along x, y and z
        real(real64) :: Rasym   ! Distance from which the kernel is the asymptotic expansion (m); huge() for Newell everywhere
        integer,allocatable,dimension(:) :: cellBox ! Box index (MagTense order, from 1) of every cell; not allocated when the cells are the whole box
        complex(real64),allocatable,dimension(:) :: Kxx, Kxy, Kxz, Kyy, Kyz, Kzz ! FFT of the six tensor components on the padded grid
        type(DFTI_DESCRIPTOR),pointer :: fft => null() ! MKL handle for the 3D FFT of size L
    end type DemagConvolutionPlan

    !> Order of the asymptotic expansion: the terms up to (cell size / distance)^(2*asymK) relative to
    !> the dipole term are kept, i.e. 1/R^3 ... 1/R^9. asymK = 3 is OOMMF's order 11; the relative
    !> error of the expansion is then about 0.8*(hmax/R)^8
    integer,parameter :: asymK = 3

    contains

    !-----------------------------------------
    ! Sets up the padded grid and the FFT, and computes and transforms the Newell tensor for every
    ! cell offset on the padded grid (buildDemagConvolutionKernel)
    ! @param[out] plan, the convolution plan
    ! @param[in] n, number of cells along x, y and z
    ! @param[in] dims, cell size along x, y and z
    ! @param[in] buildKernel, optional, default true: false leaves the kernel to be built later,
    !            with buildDemagConvolutionKernel or one component at a time with
    !            demagConvolutionKernelComponent
    ! @param[in] cellBox, optional: the box index (i + (j-1)*nx + (k-1)*nx*ny) of every cell, when
    !            the cells are only some of the box (a voxelised solid, see findVoxelLattice)
    !-----------------------------------------
    subroutine initDemagConvolution( plan, n, dims, buildKernel, cellBox )
    type(DemagConvolutionPlan),intent(out) :: plan
    integer,intent(in),dimension(3) :: n
    real(real64),intent(in),dimension(3) :: dims
    logical,intent(in),optional :: buildKernel
    integer,intent(in),dimension(:),optional :: cellBox
    integer :: i, status

        plan%n = n ! Store grid dimensions
        plan%dims = dims
        plan%Rasym = asymptoticRadius( dims )
        if ( present(cellBox) ) plan%cellBox = cellBox

        !::Pad to at least 2n-1 along each axis, so offsets from -(n-1) to n-1 fit without wrapping
        !::around, and from there up to the next size that the FFT is fast for. This is 2n when n
        !::is a product of small primes, and avoids the slow transforms of e.g. 2n = 2*127.
        !::An axis with a single cell only has offset 0 and needs no padding (2n-1 = 1)
        do i = 1, 3
            plan%L(i) = fastFFTSize( 2*n(i) - 1 ) ! Determine padded FFT grid
        enddo

        !::One in-place, double precision, complex 3D FFT of size L is used for everything.
        !::The backward transform is scaled by 1/(L1*L2*L3) so that IFFT(FFT(x)) = x
        status = DftiCreateDescriptor( plan%fft, DFTI_DOUBLE, DFTI_COMPLEX, 3, plan%L )
        call checkDfti( status )
        status = DftiSetValue( plan%fft, DFTI_BACKWARD_SCALE, 1.0_real64 / product(plan%L) )
        call checkDfti( status )
        status = DftiCommitDescriptor( plan%fft )
        call checkDfti( status )

        if ( present(buildKernel) ) then
            if ( .not. buildKernel ) return
        endif
        call buildDemagConvolutionKernel( plan )

    end subroutine initDemagConvolution


    !-----------------------------------------
    ! Computes and transforms the six components of the kernel, which are reused for every field
    ! evaluation (applyDemagConvolution)
    ! @param[inout] plan, a plan set up by initDemagConvolution
    !-----------------------------------------
    subroutine buildDemagConvolutionKernel( plan )
    type(DemagConvolutionPlan),intent(inout) :: plan
    integer :: nL

        nL = product(plan%L)
        if ( allocated(plan%Kxx) ) deallocate( plan%Kxx, plan%Kxy, plan%Kxz, plan%Kyy, plan%Kyz, plan%Kzz )
        allocate( plan%Kxx(nL), plan%Kxy(nL), plan%Kxz(nL), plan%Kyy(nL), plan%Kyz(nL), plan%Kzz(nL) )
        call demagConvolutionKernelComponent( plan, 1, plan%Kxx )
        call demagConvolutionKernelComponent( plan, 2, plan%Kxy )
        call demagConvolutionKernelComponent( plan, 3, plan%Kxz )
        call demagConvolutionKernelComponent( plan, 4, plan%Kyy )
        call demagConvolutionKernelComponent( plan, 5, plan%Kyz )
        call demagConvolutionKernelComponent( plan, 6, plan%Kzz )

    end subroutine buildDemagConvolutionKernel


    !-----------------------------------------
    ! One component of the transformed kernel on the padded grid.
    ! The tensor of two equal cells is even along every axis for the diagonal components, and odd
    ! along the two axes it couples for the off-diagonal ones (Nxy along x and y, and so on). So it
    ! is evaluated for the non-negative offsets only, n1*n2*n3 of them instead of the L1*L2*L3 of
    ! the padded grid (about 8 times fewer), and mirrored with the sign. This also makes the kernel
    ! exactly symmetric, and its transform real up to the round-off of the FFT.
    ! @param[inout] plan, a plan set up by initDemagConvolution (inout as MKL takes the FFT handle as a pointer)
    ! @param[in] comp, the component: 1 = xx, 2 = xy, 3 = xz, 4 = yy, 5 = yz, 6 = zz
    ! @param[out] K, the transformed component, of size L1*L2*L3
    !-----------------------------------------
    subroutine demagConvolutionKernelComponent( plan, comp, K )
    type(DemagConvolutionPlan),intent(inout) :: plan
    integer,intent(in) :: comp
    complex(real64),intent(out),dimension(:) :: K
    real(real64),allocatable,dimension(:,:,:) :: T
    integer :: ix, iy, iz, ind, o(3), n(3), L(3)
    logical :: odd(3)
    real(real64) :: s

        n = plan%n
        L = plan%L
        select case ( comp )
        case ( 2 )
            odd = (/ .true., .true., .false. /)
        case ( 3 )
            odd = (/ .true., .false., .true. /)
        case ( 5 )
            odd = (/ .false., .true., .true. /)
        case default
            odd = .false.
        end select

        !::The component for every offset o >= 0
        allocate( T(0:n(1)-1, 0:n(2)-1, 0:n(3)-1) )
        !$OMP PARALLEL DO PRIVATE(ix,iy,iz) COLLAPSE(3)
        do iz = 0, n(3)-1
            do iy = 0, n(2)-1
                do ix = 0, n(1)-1
                    T(ix,iy,iz) = kernelElement( comp, (/ ix, iy, iz /) * plan%dims, plan%dims, plan%Rasym )
                enddo
            enddo
        enddo
        !$OMP END PARALLEL DO

        !::Fill the padded grid. Padded index p = 0..L-1 holds offset p for p < n and offset p - L
        !::(negative) for p > L - n, the usual wrap-around order of the FFT. The indices in between
        !::(p = n for L = 2n) never couple two cells of the grid and are set to zero
        !$OMP PARALLEL DO PRIVATE(ix,iy,iz,ind,o,s) COLLAPSE(3)
        do iz = 0, L(3)-1
            do iy = 0, L(2)-1
                do ix = 0, L(1)-1
                    ind = 1 + ix + L(1) * ( iy + L(2) * iz ) ! Convert the three-dimensional index to a linear index
                    o = (/ ix, iy, iz /) ! Map FFT-grid indices to physical offsets
                    where ( o > L - n ) o = o - L
                    if ( any( abs(o) >= n ) ) then
                        K(ind) = 0
                    else
                        s = 1.0_real64
                        if ( odd(1) .and. o(1) < 0 ) s = -s
                        if ( odd(2) .and. o(2) < 0 ) s = -s
                        if ( odd(3) .and. o(3) < 0 ) s = -s
                        K(ind) = s * T( abs(o(1)), abs(o(2)), abs(o(3)) )
                    endif
                enddo
            enddo
        enddo
        !$OMP END PARALLEL DO
        deallocate( T )

        call checkDfti( DftiComputeForward( plan%fft, K ) )

    end subroutine demagConvolutionKernelComponent


    ! One component of the kernel at the offset pos: the Newell formula closer than Rasym and the
    ! asymptotic expansion from Rasym on
    function kernelElement( comp, pos, d, Rasym ) result( v )
    integer,intent(in) :: comp
    real(real64),intent(in),dimension(3) :: pos, d
    real(real64),intent(in) :: Rasym
    real(real64) :: v

        if ( norm2( pos ) .ge. Rasym ) then
            v = asymptoticComponent( comp, pos, d )
        else
            v = newellComponent( comp, pos, d )
        endif

    end function kernelElement


    !-----------------------------------------
    ! Distance from which the asymptotic expansion is more accurate than the Newell formula in
    ! double precision. The two relative errors, measured against a quadrature reference for cubic,
    ! flat (4:4:1), tall (1:1:2) and needle (1:1:4) cells, follow
    !     Newell:      about 4 * eps * (R/h)^6,     h = (dx*dy*dz)^(1/3)
    !     asymptotic:  about 0.8 * (hmax/R)^8,      hmax the largest cell edge  (asymK = 3)
    ! and are equal at R^14 = 0.8 hmax^8 h^6 / (4 eps), i.e. about 12 hmax for cubic cells,
    ! 10 for flat ones and 8 for needles; the larger of the two errors is then 2e-9 to 3e-8.
    ! Never below 6 hmax, where the expansion is still 1e-6 accurate. The environment variable
    ! MAGTENSE_DEMAGCONV_ASYM sets the distance in units of hmax instead; 0 or a negative value
    ! uses the Newell formula at every offset.
    !-----------------------------------------
    function asymptoticRadius( d ) result( Rasym )
    real(real64),intent(in),dimension(3) :: d
    real(real64) :: Rasym, hmax, h, val
    character(len=32) :: env
    integer :: envLen, envStat, ios

        hmax = maxval( d )
        h = ( d(1) * d(2) * d(3) )**( 1.0_real64 / 3.0_real64 )
        Rasym = hmax * max( 6.0_real64, &
            ( 0.8_real64 * ( h / hmax )**6 / ( 4.0_real64 * epsilon( 1.0_real64 ) ) )**( 1.0_real64 / 14.0_real64 ) )

        call get_environment_variable( 'MAGTENSE_DEMAGCONV_ASYM', env, length=envLen, status=envStat )
        if ( envStat .eq. 0 .and. envLen .gt. 0 ) then
            read( env, *, iostat=ios ) val
            if ( ios .eq. 0 ) then
                if ( val .gt. 0.0_real64 ) then
                    Rasym = val * hmax
                else
                    Rasym = huge( 1.0_real64 )
                endif
            endif
        endif

    end function asymptoticRadius


    !-----------------------------------------
    ! One component (comp as in demagConvolutionKernelComponent) of the cell-averaged tensor of two
    ! equal boxes of size d at the offset pos, from its asymptotic expansion, with the MagTense
    ! sign (H = N M). The tensor is the average of the point-dipole tensor over the two cells,
    !     N_ij(R) = V/(4 pi) E[ d_i d_j 1/|R + s| ],
    ! where s, the difference of a point in each cell, has independent components with the
    ! triangular distribution on [-d_k, d_k]. Its even moments are m_2k = 2 d^2k / ((2k+1)(2k+2)),
    ! so expanding 1/|R + s| in s gives
    !     N_ij(R) = V/(4 pi) sum over (p,q,r), p+q+r <= asymK, of
    !               c_p(dx) c_q(dy) c_r(dz) d_x^(2p) d_y^(2q) d_z^(2r) d_i d_j (1/R),
    !     c_k(d) = m_2k(d) / (2k)!,
    ! truncated after the terms of relative order (d/R)^(2 asymK). The derivatives of 1/R are
    ! computed by the recurrence
    !     n R^2 D_a = -(2n-1) sum_k a_k x_k D_(a-e_k) - (n-1) sum_k a_k (a_k-1) D_(a-2e_k),  n = |a|.
    ! Everything is done in units of the largest cell edge; the tensor is scale invariant.
    !-----------------------------------------
    function asymptoticComponent( comp, pos, d ) result( v )
    integer,intent(in) :: comp
    real(real64),intent(in),dimension(3) :: pos, d
    real(real64) :: v
    integer,parameter :: nmax = 2 + 2*asymK
    real(real64),parameter :: pi = acos( -1.0_real64 )
    real(real64) :: Dr(0:nmax,0:nmax,0:nmax), c(3,0:asymK), x(3), dd(3), R2, s, acc, hmax
    integer :: n, a, b, cc, p, q, r, k, e(3)

        hmax = maxval( d )
        x = pos / hmax
        dd = d / hmax

        !::Derivatives of 1/R up to order nmax
        R2 = x(1)**2 + x(2)**2 + x(3)**2
        Dr(0,0,0) = 1.0_real64 / sqrt( R2 )
        do n = 1, nmax
            do a = n, 0, -1
                do b = n - a, 0, -1
                    cc = n - a - b
                    s = 0.0_real64
                    if ( a .gt. 0 ) s = s - (2*n-1) * a * x(1) * Dr(a-1,b,cc)
                    if ( b .gt. 0 ) s = s - (2*n-1) * b * x(2) * Dr(a,b-1,cc)
                    if ( cc .gt. 0 ) s = s - (2*n-1) * cc * x(3) * Dr(a,b,cc-1)
                    if ( a .gt. 1 ) s = s - (n-1) * a * (a-1) * Dr(a-2,b,cc)
                    if ( b .gt. 1 ) s = s - (n-1) * b * (b-1) * Dr(a,b-2,cc)
                    if ( cc .gt. 1 ) s = s - (n-1) * cc * (cc-1) * Dr(a,b,cc-2)
                    Dr(a,b,cc) = s / ( n * R2 )
                enddo
            enddo
        enddo

        !::c_k(d) = m_2k(d) / (2k)! for each axis
        do k = 1, 3
            c(k,0) = 1.0_real64
            do p = 1, asymK
                c(k,p) = 2.0_real64 * dd(k)**(2*p) / ( (2*p+1) * (2*p+2) * gamma( real(2*p+1, real64) ) )
            enddo
        enddo

        select case ( comp )
        case ( 1 )
            e = (/ 2, 0, 0 /)
        case ( 2 )
            e = (/ 1, 1, 0 /)
        case ( 3 )
            e = (/ 1, 0, 1 /)
        case ( 4 )
            e = (/ 0, 2, 0 /)
        case ( 5 )
            e = (/ 0, 1, 1 /)
        case default
            e = (/ 0, 0, 2 /)
        end select

        acc = 0.0_real64
        do p = 0, asymK
            do q = 0, asymK - p
                do r = 0, asymK - p - q
                    acc = acc + c(1,p) * c(2,q) * c(3,r) * Dr( e(1) + 2*p, e(2) + 2*q, e(3) + 2*r )
                enddo
            enddo
        enddo
        v = dd(1) * dd(2) * dd(3) / ( 4.0_real64 * pi ) * acc

    end function asymptoticComponent


    ! One component of the Newell tensor (comp as in demagConvolutionKernelComponent) with the
    ! MagTense sign, the same as getN_newell_3D: pos is the offset of the receiving cell, d the cell size
    function newellComponent( comp, pos, d ) result( v )
    integer,intent(in) :: comp
    real(real64),intent(in),dimension(3) :: pos, d
    real(real64) :: v

        select case ( comp )
        case ( 1 )
            v = Nxx_newell( pos(1), pos(2), pos(3), d(1), d(2), d(3) )
        case ( 2 )
            v = Nxy_newell( pos(1), pos(2), pos(3), d(1), d(2), d(3) )
        case ( 3 )
            v = Nxy_newell( pos(1), pos(3), pos(2), d(1), d(3), d(2) )
        case ( 4 )
            v = Nxx_newell( pos(2), pos(3), pos(1), d(2), d(3), d(1) )
        case ( 5 )
            v = Nxy_newell( pos(2), pos(3), pos(1), d(2), d(3), d(1) )
        case default
            v = Nxx_newell( pos(3), pos(1), pos(2), d(3), d(1), d(2) )
        end select
        v = -v

    end function newellComponent


    !-----------------------------------------
    ! Computes the demagnetization field H = N * M by FFT convolution
    ! @param[inout] plan, the convolution plan from initDemagConvolution (not changed)
    ! @param[in] Mx, My, Mz, the magnetization (Ms*m) of every cell
    ! @param[out] Hx, Hy, Hz, the averaged demagnetization field of every cell
    !-----------------------------------------
    subroutine applyDemagConvolution( plan, Mx, My, Mz, Hx, Hy, Hz )
    type(DemagConvolutionPlan),intent(inout) :: plan ! inout as MKL takes the FFT handle as a pointer without intent
    real(real64),intent(in),dimension(:) :: Mx, My, Mz
    real(real64),intent(out),dimension(:) :: Hx, Hy, Hz
    complex(real64),allocatable,dimension(:) :: mxp, myp, mzp, hxp, hyp, hzp

        !::Place M in the corner of the zero-padded grid and transform it
        call pad( plan, Mx, mxp )
        call pad( plan, My, myp )
        call pad( plan, Mz, mzp )
        call checkDfti( DftiComputeForward( plan%fft, mxp ) )
        call checkDfti( DftiComputeForward( plan%fft, myp ) )
        call checkDfti( DftiComputeForward( plan%fft, mzp ) )

        !::The convolution is an element-wise product in Fourier space. The tensor is symmetric,
        !::so Kyx = Kxy, Kzx = Kxz and Kzy = Kyz
        hxp = plan%Kxx * mxp + plan%Kxy * myp + plan%Kxz * mzp
        hyp = plan%Kxy * mxp + plan%Kyy * myp + plan%Kyz * mzp
        hzp = plan%Kxz * mxp + plan%Kyz * myp + plan%Kzz * mzp

        !::Transform back and take the part of the padded grid that holds the cells
        call checkDfti( DftiComputeBackward( plan%fft, hxp ) )
        call checkDfti( DftiComputeBackward( plan%fft, hyp ) )
        call checkDfti( DftiComputeBackward( plan%fft, hzp ) )
        call unpad( plan, hxp, Hx )
        call unpad( plan, hyp, Hy )
        call unpad( plan, hzp, Hz )

    end subroutine applyDemagConvolution


    !-----------------------------------------
    ! Releases the memory and the FFT handle of a plan
    !-----------------------------------------
    subroutine freeDemagConvolution( plan )
    type(DemagConvolutionPlan),intent(inout) :: plan
    integer :: status

        if ( associated(plan%fft) ) status = DftiFreeDescriptor( plan%fft )
        if ( allocated(plan%Kxx) ) deallocate( plan%Kxx, plan%Kxy, plan%Kxz, plan%Kyy, plan%Kyz, plan%Kzz )
        if ( allocated(plan%cellBox) ) deallocate( plan%cellBox )

    end subroutine freeDemagConvolution


    !-----------------------------------------
    ! Finds the regular lattice of a grid of prisms that is a voxelised solid: all cells the same
    ! axis-aligned box of size dims (to a relative 1e-9), with centres at whole multiples of dims
    ! from the lowest centre along each axis (to 1e-6 of a cell). The cells are then the occupied
    ! sites of a box of n(1) x n(2) x n(3) sites; a lattice of a larger spacing (cells that do not
    ! touch) is a box with more empty sites.
    ! @param[in] pts, the centre of every cell (ncell x 3)
    ! @param[in] abc, the side lengths of every cell (ncell x 3)
    ! @param[out] n, the number of lattice sites of the bounding box along x, y and z
    ! @param[out] dims, the cell size along x, y and z
    ! @param[out] cellBox, the box index i + (j-1)*n(1) + (k-1)*n(1)*n(2) of every cell
    ! @param[out] status, 0 when the grid is a voxelised solid, otherwise 1 and msg says why
    ! @param[out] msg, the reason, under 80 characters
    !-----------------------------------------
    subroutine findVoxelLattice( pts, abc, n, dims, cellBox, status, msg )
    real(real64),intent(in),dimension(:,:) :: pts, abc
    integer,intent(out),dimension(3) :: n
    real(real64),intent(out),dimension(3) :: dims
    integer,allocatable,intent(out),dimension(:) :: cellBox
    integer,intent(out) :: status
    character(len=*),intent(out) :: msg
    real(real64),parameter :: sizeTol = 1.0e-9_real64    ! Relative difference of the cell sizes accepted
    real(real64),parameter :: siteTol = 1.0e-6_real64    ! Distance from a lattice site accepted, in cells
    integer :: ncell, c, k
    integer,allocatable,dimension(:,:) :: site
    logical,allocatable,dimension(:) :: taken
    real(real64) :: lo(3), q, nbox

        status = 1
        msg = ''
        n = 0
        ncell = size( pts, 1 )
        if ( ncell .lt. 1 .or. size( abc, 1 ) .ne. ncell ) then
            msg = 'the grid has no cells, or grid_pts and grid_abc differ in length'
            return
        endif
        dims = abc(1,:)
        if ( any( dims .le. 0.0_real64 ) ) then
            msg = 'a cell has a side length that is not positive'
            return
        endif
        do k = 1, 3
            if ( any( abs( abc(:,k) - dims(k) ) .gt. sizeTol * dims(k) ) ) then
                msg = 'the cells are not all the same size'
                return
            endif
        enddo

        !::Lattice coordinates of every cell, from the lowest centre along each axis
        allocate( site(ncell,3) )
        lo = minval( pts, dim=1 )
        do k = 1, 3
            do c = 1, ncell
                q = ( pts(c,k) - lo(k) ) / dims(k)
                site(c,k) = nint( q )
                if ( abs( q - site(c,k) ) .gt. siteTol ) then
                    msg = 'the cell centres are not on one lattice of the cell size'
                    return
                endif
            enddo
            n(k) = maxval( site(:,k) ) + 1
        enddo
        nbox = real( n(1), real64 ) * n(2) * n(3)
        if ( nbox .ge. real( huge( 1 ), real64 ) ) then
            msg = 'the bounding box of the cells has too many lattice sites'
            n = 0
            return
        endif

        !::Box index of every cell; two cells on one site would overlap
        allocate( cellBox(ncell), taken(n(1)*n(2)*n(3)) )
        taken = .false.
        do c = 1, ncell
            cellBox(c) = 1 + site(c,1) + n(1) * ( site(c,2) + n(2) * site(c,3) )
            if ( taken(cellBox(c)) ) then
                msg = 'two cells have the same centre'
                deallocate( cellBox )
                n = 0
                return
            endif
            taken(cellBox(c)) = .true.
        enddo
        status = 0

    end subroutine findVoxelLattice


    ! Copies a grid vector of length n1*n2*n3 (or one entry per cell of cellBox) into a zero-padded
    ! complex vector of length L1*L2*L3
    subroutine pad( plan, x, xp )
    type(DemagConvolutionPlan),intent(in) :: plan
    real(real64),intent(in),dimension(:) :: x
    complex(real64),allocatable,intent(out),dimension(:) :: xp
    integer :: j, k, c

        allocate( xp(product(plan%L)) )
        xp = 0
        if ( allocated(plan%cellBox) ) then
            !Scatter the cells into the box; the empty sites stay zero
            do c = 1, size(plan%cellBox)
                xp( paddedIndex( plan, plan%cellBox(c) ) ) = x(c)
            enddo
            return
        endif
        do k = 0, plan%n(3)-1
            do j = 0, plan%n(2)-1
                xp( 1 + plan%L(1)*(j + plan%L(2)*k) : plan%n(1) + plan%L(1)*(j + plan%L(2)*k) ) = &
                    x( 1 + plan%n(1)*(j + plan%n(2)*k) : plan%n(1)*(1 + j + plan%n(2)*k) )
            enddo
        enddo

    end subroutine pad


    ! Copies the real part of the cell region of a padded vector back into a grid vector
    subroutine unpad( plan, xp, x )
    type(DemagConvolutionPlan),intent(in) :: plan
    complex(real64),intent(in),dimension(:) :: xp
    real(real64),intent(out),dimension(:) :: x
    integer :: j, k, c

        if ( allocated(plan%cellBox) ) then
            !Gather the cells from the box
            do c = 1, size(plan%cellBox)
                x(c) = real( xp( paddedIndex( plan, plan%cellBox(c) ) ) )
            enddo
            return
        endif
        do k = 0, plan%n(3)-1
            do j = 0, plan%n(2)-1
                x( 1 + plan%n(1)*(j + plan%n(2)*k) : plan%n(1)*(1 + j + plan%n(2)*k) ) = &
                    real( xp( 1 + plan%L(1)*(j + plan%L(2)*k) : plan%n(1) + plan%L(1)*(j + plan%L(2)*k) ) )
            enddo
        enddo

    end subroutine unpad


    ! Index in the padded grid of the box cell b (both counted from 1, x fastest)
    pure function paddedIndex( plan, b ) result( p )
    type(DemagConvolutionPlan),intent(in) :: plan
    integer,intent(in) :: b
    integer :: p, i, j, k

        i = mod( b - 1, plan%n(1) )
        j = mod( ( b - 1 ) / plan%n(1), plan%n(2) )
        k = ( b - 1 ) / ( plan%n(1) * plan%n(2) )
        p = 1 + i + plan%L(1) * ( j + plan%L(2) * k )

    end function paddedIndex


    ! Smallest integer >= m whose only prime factors are 2, 3, 5 and 7. FFTs of these sizes are
    ! fast, in MKL and in cuFFT; a size with a large prime factor is several times slower
    pure function fastFFTSize( m ) result( L )
    integer,intent(in) :: m
    integer :: L, r, p
    integer,dimension(4),parameter :: primes = (/ 2, 3, 5, 7 /)

        L = max( m, 1 )
        do
            r = L
            do p = 1, 4
                do while ( mod( r, primes(p) ) == 0 )
                    r = r / primes(p)
                enddo
            enddo
            if ( r == 1 ) exit
            L = L + 1
        enddo

    end function fastFFTSize


    ! Stops with MKL's message if a DFTI call failed
    subroutine checkDfti( status )
    integer,intent(in) :: status
        if ( status /= 0 ) then
            if ( .not. DftiErrorClass( status, DFTI_NO_ERROR ) ) error stop 'DemagConvolution: ' // DftiErrorMessage( status )
        endif
    end subroutine checkDfti

end module DemagConvolution