module TileUniformGridTensor
    ! Cell-averaged demagnetization tensor between two equal rectangular cells of a uniform grid
    ! Newell, Williams and Dunlop, J. Geophys. Res. 98 (B6), 9551 (1993) [DOI: 10.1029/93JB00694]
    !
    ! (X,Y,Z) is the centre of the receiving cell minus the centre of the source cell,
    ! (dx,dy,dz) are the cell sides and tau = dx*dy*dz.
    !
    ! Nxx_newell and Nxy_newell follow the paper, i.e. H = -N M with N_xx + N_yy + N_zz = 1
    ! for the self term. getN_newell_3D returns the full tensor with the sign convention used
    ! by all other tensors in MagTense (H = N M), i.e. the same as getAvgN_prism_3D.
    !
    ! In double precision the nested differences lose about (r/d)^4 to (r/d)^6 of the 16 digits
    ! at r/d cells apart, so far-field cells must be handled separately (asymptotic expansion).

    use iso_fortran_env, only: real64

    implicit none

    private

    public :: newell_f
    public :: newell_g
    public :: newell_F2
    public :: newell_F1
    public :: newell_F0
    public :: newell_G2
    public :: newell_G1
    public :: newell_G0
    public :: Nxx_newell
    public :: Nxy_newell
    public :: getN_newell_3D

    real(real64), parameter :: pi = acos(-1.0_real64)

    contains

    ! F-functions -------------------------------------------------------

    ! f(x,y,z) of Newell et al. Each term with a vanishing denominator has a
    ! vanishing prefactor and a limit of zero, so it is skipped instead of giving 0*Inf = NaN
    function newell_f(x,y,z) result(f)
    real(real64),intent(in) :: x,y,z
    real(real64) :: f
    real(real64) :: R

        R = sqrt(x**2 + y**2 + z**2)
        f = (1.0_real64/6.0_real64)*(2.0_real64*x**2-y**2-z**2)*R
        if ( x**2+z**2 > 0 ) f = f + (y/2.0_real64)*(z**2-x**2)*asinh(y/sqrt(x**2+z**2))
        if ( x**2+y**2 > 0 ) f = f + (z/2.0_real64)*(y**2-x**2)*asinh(z/sqrt(x**2+y**2))
        if ( x /= 0 )        f = f - x*y*z*atan(y*z/(x*R))

    end function newell_f

    function newell_F2(X,Y,Z) result(F2)
    real(real64),intent(in) :: X,Y,Z
    real(real64) :: F2
        F2 = newell_f(X,Y,Z) - newell_f(X,0.0_real64,Z) - newell_f(X,Y,0.0_real64) + newell_f(X,0.0_real64,0.0_real64)
    end function newell_F2

    function newell_F1(X,Y,Z,dy,dz) result(F1)
    real(real64),intent(in) :: X,Y,Z,dy,dz
    real(real64) :: F1
        F1 = newell_F2(X,Y,Z) - newell_F2(X,Y-dy,Z) &
           - newell_F2(X,Y,Z-dz) + newell_F2(X,Y-dy,Z-dz)
    end function newell_F1

    ! F in Newell et al. Named F0 (and G0 below) because Fortran is case-insensitive,
    ! so newell_F would be the same name as newell_f
    function newell_F0(X,Y,Z,dy,dz) result(F)
    real(real64),intent(in) :: X,Y,Z,dy,dz
    real(real64) :: F
        F = newell_F1(X,Y+dy,Z+dz,dy,dz) - newell_F1(X,Y,Z+dz,dy,dz) &
          - newell_F1(X,Y+dy,Z,dy,dz) + newell_F1(X,Y,Z,dy,dz)
    end function newell_F0

    ! G-functions -------------------------------------------------------

    ! g(x,y,z) of Newell et al., with the same handling of vanishing terms as newell_f
    function newell_g(x,y,z) result(g)
    real(real64),intent(in) :: x,y,z
    real(real64) :: g
    real(real64) :: R

        R = sqrt(x**2 + y**2 + z**2)
        g = - x*y*R/3.0_real64
        if ( x**2+y**2 > 0 ) g = g + x*y*z*asinh(z/sqrt(x**2+y**2))
        if ( y**2+z**2 > 0 ) g = g + (y/6.0_real64)*(3.0_real64*z**2-y**2)*asinh(x/sqrt(y**2+z**2))
        if ( x**2+z**2 > 0 ) g = g + (x/6.0_real64)*(3.0_real64*z**2-x**2)*asinh(y/sqrt(x**2+z**2))
        if ( z /= 0 )        g = g - (z**3/6.0_real64)*atan(x*y/(z*R))
        if ( y /= 0 )        g = g - (z*y**2/2.0_real64)*atan(x*z/(y*R))
        if ( x /= 0 )        g = g - (z*x**2/2.0_real64)*atan(y*z/(x*R))

    end function newell_g

    function newell_G2(X,Y,Z) result(G2)
    real(real64),intent(in) :: X,Y,Z
    real(real64) :: G2
        G2 = newell_g(X,Y,Z) - newell_g(X,Y,0.0_real64)
    end function newell_G2

    function newell_G1(X,Y,Z,dx,dz) result(G1)
    real(real64),intent(in) :: X,Y,Z,dx,dz
    real(real64) :: G1
        G1 = newell_G2(X+dx,Y,Z+dz) - newell_G2(X+dx,Y,Z) &
           - newell_G2(X,Y,Z+dz) + newell_G2(X,Y,Z)
    end function newell_G1

    function newell_G0(X,Y,Z,dx,dy,dz) result(G)
    real(real64),intent(in) :: X,Y,Z,dx,dy,dz
    real(real64) :: G
        G = newell_G1(X,Y,Z,dx,dz) - newell_G1(X,Y-dy,Z,dx,dz) &
          - newell_G1(X,Y,Z-dz,dx,dz) + newell_G1(X,Y-dy,Z-dz,dx,dz)
    end function newell_G0

    ! Demag tensor-elements -------------------------------------------------------

    ! Nxx of Newell et al. Nyy and Nzz follow by cyclic permutation, see getN_newell_3D
    function Nxx_newell(X,Y,Z,dx,dy,dz) result(Nxx)
    real(real64),intent(in) :: X,Y,Z,dx,dy,dz
    real(real64) :: Nxx
        Nxx = (1.0_real64/(4.0_real64*pi*dx*dy*dz))*(2.0_real64*newell_F0(X,Y,Z,dy,dz) &
            - newell_F0(X+dx,Y,Z,dy,dz) - newell_F0(X-dx,Y,Z,dy,dz))
    end function Nxx_newell

    ! Nxy of Newell et al. Nxz and Nyz follow by permutation, see getN_newell_3D
    function Nxy_newell(X,Y,Z,dx,dy,dz) result(Nxy)
    real(real64),intent(in) :: X,Y,Z,dx,dy,dz
    real(real64) :: Nxy
        Nxy = (1.0_real64/(4.0_real64*pi*dx*dy*dz))*(newell_G0(X,Y,Z,dx,dy,dz) - newell_G0(X-dx,Y,Z,dx,dy,dz) &
            - newell_G0(X,Y+dy,Z,dx,dy,dz) + newell_G0(X-dx,Y+dy,Z,dx,dy,dz))
    end function Nxy_newell

    ! Full tensor -------------------------------------------------------

    ! Returns the (3,3) tensor N_out such that <H>_receiver = N_out M_source, the MagTense convention.
    ! pos = (X,Y,Z) is the receiving cell centre relative to the source cell centre, dims = (dx,dy,dz)
    subroutine getN_newell_3D( pos, dims, N_out )
    real(real64),intent(in),dimension(3) :: pos, dims
    real(real64),intent(out),dimension(3,3) :: N_out
    real(real64) :: X,Y,Z,dx,dy,dz

        X = pos(1)
        Y = pos(2)
        Z = pos(3)
        dx = dims(1)
        dy = dims(2)
        dz = dims(3)

        !::Diagonal elements, f is symmetric in its last two arguments
        N_out(1,1) = Nxx_newell(X,Y,Z,dx,dy,dz)
        N_out(2,2) = Nxx_newell(Y,Z,X,dy,dz,dx)
        N_out(3,3) = Nxx_newell(Z,X,Y,dz,dx,dy)

        !::Off-diagonal elements, g is symmetric in its first two arguments
        N_out(1,2) = Nxy_newell(X,Y,Z,dx,dy,dz)
        N_out(1,3) = Nxy_newell(X,Z,Y,dx,dz,dy)
        N_out(2,3) = Nxy_newell(Y,Z,X,dy,dz,dx)

        !::the tensor is symmetric
        N_out(2,1) = N_out(1,2)
        N_out(3,1) = N_out(1,3)
        N_out(3,2) = N_out(2,3)

        !!Change the sign so that the output tensor follows the same definition as all the other tensors
        N_out = -N_out

    end subroutine getN_newell_3D

end module TileUniformGridTensor