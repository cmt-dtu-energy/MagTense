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
    ! Mx, My, Mz are the magnetization in A/m (i.e. Ms*m) and Hx, Hy, Hz the field in A/m, both
    ! stored as vectors of length nx*ny*nz in the MagTense order ind = i + (j-1)*nx + (k-1)*nx*ny.
    ! The tensor has the MagTense sign, H = N M, so a uniformly magnetized cube gives H = -M/3.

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

    ! Everything that stays fixed during a simulation: sizes, the transformed kernel and the FFT handle
    type DemagConvolutionPlan
        integer :: n(3) ! Number of cells along x, y and z
        integer :: L(3) ! Padded number of cells along x, y and z
        real(real64) :: dims(3) ! Cell size along x, y and z
        complex(real64),allocatable,dimension(:) :: Kxx, Kxy, Kxz, Kyy, Kyz, Kzz ! FFT of the six tensor components on the padded grid
        type(DFTI_DESCRIPTOR),pointer :: fft => null() ! MKL handle for the 3D FFT of size L
    end type DemagConvolutionPlan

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
    !-----------------------------------------
    subroutine initDemagConvolution( plan, n, dims, buildKernel )
    type(DemagConvolutionPlan),intent(out) :: plan
    integer,intent(in),dimension(3) :: n
    real(real64),intent(in),dimension(3) :: dims
    logical,intent(in),optional :: buildKernel
    integer :: i, status

        plan%n = n ! Store grid dimensions
        plan%dims = dims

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
                    T(ix,iy,iz) = newellComponent( comp, (/ ix, iy, iz /) * plan%dims, plan%dims )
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

    end subroutine freeDemagConvolution


    ! Copies a grid vector of length n1*n2*n3 into a zero-padded complex vector of length L1*L2*L3
    subroutine pad( plan, x, xp )
    type(DemagConvolutionPlan),intent(in) :: plan
    real(real64),intent(in),dimension(:) :: x
    complex(real64),allocatable,intent(out),dimension(:) :: xp
    integer :: j, k

        allocate( xp(product(plan%L)) )
        xp = 0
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
    integer :: j, k

        do k = 0, plan%n(3)-1
            do j = 0, plan%n(2)-1
                x( 1 + plan%n(1)*(j + plan%n(2)*k) : plan%n(1)*(1 + j + plan%n(2)*k) ) = &
                    real( xp( 1 + plan%L(1)*(j + plan%L(2)*k) : plan%n(1) + plan%L(1)*(j + plan%L(2)*k) ) )
            enddo
        enddo

    end subroutine unpad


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