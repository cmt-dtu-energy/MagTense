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
    !     call applyDemagConvolution( plan, Mx, My, Mz, Hx, Hy, Hz )      ! every time step
    !     call freeDemagConvolution( plan )                               ! at the end
    !
    ! Mx, My, Mz are the magnetization in A/m (i.e. Ms*m) and Hx, Hy, Hz the field in A/m, both
    ! stored as vectors of length nx*ny*nz in the MagTense order ind = i + (j-1)*nx + (k-1)*nx*ny.
    ! The tensor has the MagTense sign, H = N M, so a uniformly magnetized cube gives H = -M/3.

    use iso_fortran_env, only: real64
    use MKL_DFTI
    use TileUniformGridTensor, only: getN_newell_3D

    implicit none

    private

    public :: DemagConvolutionPlan
    public :: initDemagConvolution
    public :: applyDemagConvolution
    public :: freeDemagConvolution

    ! Everything that stays fixed during a simulation: sizes, the transformed kernel and the FFT handle
    type DemagConvolutionPlan
        integer :: n(3) ! Number of cells along x, y and z
        integer :: L(3) ! Padded number of cells along x, y and z
        complex(real64),allocatable,dimension(:) :: Kxx, Kxy, Kxz, Kyy, Kyz, Kzz ! FFT of the six tensor components on the padded grid
        type(DFTI_DESCRIPTOR),pointer :: fft => null() ! MKL handle for the 3D FFT of size L
    end type DemagConvolutionPlan

    contains

    !-----------------------------------------
    ! Computes the Newell tensor for every cell offset on the padded grid and transforms it
    ! @param[out] plan, the convolution plan
    ! @param[in] n, number of cells along x, y and z
    ! @param[in] dims, cell size along x, y and z
    !-----------------------------------------
    subroutine initDemagConvolution( plan, n, dims )
    type(DemagConvolutionPlan),intent(out) :: plan
    integer,intent(in),dimension(3) :: n
    real(real64),intent(in),dimension(3) :: dims
    integer :: i, j, k, ind, o(3), status
    real(real64) :: N_out(3,3)

        plan%n = n ! Store grid dimensions

        !::Pad to at least 2n-1 along each axis, so offsets from -(n-1) to n-1 fit without wrapping
        !::around, and from there up to the next size that the FFT is fast for. This is 2n when n
        !::is a product of small primes, and avoids the slow transforms of e.g. 2n = 2*127.
        !::An axis with a single cell only has offset 0 and needs no padding (2n-1 = 1)
        do i = 1, 3
            plan%L(i) = fastFFTSize( 2*n(i) - 1 ) ! Determine padded FFT grid
        enddo

        ! Allocate the six tensor arrays
        allocate( plan%Kxx(product(plan%L)), plan%Kxy(product(plan%L)), plan%Kxz(product(plan%L)) )
        allocate( plan%Kyy(product(plan%L)), plan%Kyz(product(plan%L)), plan%Kzz(product(plan%L)) )

        !::Fill the kernel. Padded index p = 0..L-1 holds offset p for p < n and offset p - L
        !::(negative) for p > L - n, the usual wrap-around order of the FFT. The indices in between
        !::(p = n for L = 2n) never couple two cells of the grid and are set to zero
        !$OMP PARALLEL DO PRIVATE(i,j,k,ind,o,N_out) COLLAPSE(3)
        do k = 0, plan%L(3)-1
            do j = 0, plan%L(2)-1
                do i = 0, plan%L(1)-1
                    ind = 1 + i + plan%L(1) * ( j + plan%L(2) * k ) ! Convert the three-dimensional index to a linear index
                    o = (/ i, j, k /) ! Map FFT-grid indices to physical offsets
                    where ( o > plan%L - n ) o = o - plan%L
                    if ( any( abs(o) >= n ) ) then
                        N_out = 0
                    else
                        call getN_newell_3D( o * dims, dims, N_out )
                    endif
                    plan%Kxx(ind) = N_out(1,1)
                    plan%Kxy(ind) = N_out(1,2)
                    plan%Kxz(ind) = N_out(1,3)
                    plan%Kyy(ind) = N_out(2,2)
                    plan%Kyz(ind) = N_out(2,3)
                    plan%Kzz(ind) = N_out(3,3)
                enddo
            enddo
        enddo
        !$OMP END PARALLEL DO

        !::One in-place, double precision, complex 3D FFT of size L is used for everything.
        !::The backward transform is scaled by 1/(L1*L2*L3) so that IFFT(FFT(x)) = x
        status = DftiCreateDescriptor( plan%fft, DFTI_DOUBLE, DFTI_COMPLEX, 3, plan%L )
        call checkDfti( status )
        status = DftiSetValue( plan%fft, DFTI_BACKWARD_SCALE, 1.0_real64 / product(plan%L) )
        call checkDfti( status )
        status = DftiCommitDescriptor( plan%fft )
        call checkDfti( status )

        !::Transform the kernel once, it is reused for every field evaluation
        call checkDfti( DftiComputeForward( plan%fft, plan%Kxx ) )
        call checkDfti( DftiComputeForward( plan%fft, plan%Kxy ) )
        call checkDfti( DftiComputeForward( plan%fft, plan%Kxz ) )
        call checkDfti( DftiComputeForward( plan%fft, plan%Kyy ) )
        call checkDfti( DftiComputeForward( plan%fft, plan%Kyz ) )
        call checkDfti( DftiComputeForward( plan%fft, plan%Kzz ) )

    end subroutine initDemagConvolution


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