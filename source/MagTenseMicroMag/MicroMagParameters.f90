include 'mkl_spblas.f90'
include "mkl_dfti.f90"

    module MicroMagParameters
    use MKL_SPBLAS
    Use MKL_DFTI

    INTEGER, PARAMETER :: SP = SELECTED_REAL_KIND(6, 37)
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(15, 307)
    
    !>------------------
    !> Custom types
    !>------------------
       
   !> Stores a table in one variable
    type MicroMagTable1D
        real(DP),dimension(:),allocatable :: x,y        
    end type MicroMagTable1D
    
    !>---------------
    !> Wrapper type for sparse matrices. It appears that Intel's MKL
    !> SPBLAS does not copy the input arrays with the values etc when making a
    !> sparse matrix and we therefore need to store these values close to the sparse
    !> matrix handle    
    type MagTenseSparse
        type(sparse_matrix_t) :: A                                      !> Sparse matrix handle to MKL
        real(SP),dimension(:),allocatable :: values                     !> the non-zero values
        integer,dimension(:),allocatable :: rows_start                  !> array of length no. of rows containing the index into values of the first non-zero value in that row
        integer,dimension(:),allocatable :: rows_end                    !> array of length no of rows containing the index into values of the last non-zero value in that row plus one, i.e. the starting value of the next row
        integer,dimension(:),allocatable :: rows                        !> array of same length as values containing the row no. of the i'th value
        integer,dimension(:),allocatable :: cols                        !> array of same length as values containing the column no. of the i'th value
        integer :: nvalues                                              !> the number of elements in values
        integer :: nrows                                                !> the number of elements in the row arrays
        integer :: ncols                                                !> the number of columns
    end type MagTenseSparse
    
    !Double version
    type MagTenseSparse_d
        type(sparse_matrix_t) :: A                                      !> Sparse matrix handle to MKL
        real(DP),dimension(:),allocatable :: values                     !> the non-zero values
        integer,dimension(:),allocatable :: rows_start                  !> array of length no. of rows containing the index into values of the first non-zero value in that row
        integer,dimension(:),allocatable :: rows_end                    !> array of length no of rows containing the index into values of the last non-zero value in that row plus one, i.e. the starting value of the next row
        integer,dimension(:),allocatable :: rows                        !> array of same length as values containing the row no. of the i'th value
        integer,dimension(:),allocatable :: cols                        !> Array of same length as values containing the column no. of the i'th value
        integer :: nvalues                                              !> the number of elements in values
        integer :: nrows                                                !> the number of elements in the row arrays
        integer :: ncols                                                !> the number of columns
    end type MagTenseSparse_d
    
    !Complex version
    type MagTenseSparse_c
        type(sparse_matrix_t) :: A                                      !> Sparse matrix handle to MKL
        complex(kind=4),dimension(:),allocatable :: values              !> the non-zero values
        integer,dimension(:),allocatable :: rows_start                  !> array of length no. of rows containing the index into values of the first non-zero value in that row
        integer,dimension(:),allocatable :: rows_end                    !> array of length no of rows containing the index into values of the last non-zero value in that row plus one, i.e. the starting value of the next row
        integer,dimension(:),allocatable :: rows                        !> array of same length as values containing the row no. of the i'th value
        integer,dimension(:),allocatable :: cols                        !> Array of same length as values containing the column no. of the i'th value
        integer :: nvalues                                              !> the number of elements in values
        integer :: nrows                                                !> the number of elements in the row arrays
        integer :: ncols                                                !> the number of columns
    end type MagTenseSparse_c
    
    !The grid information
    type MicroMagGrid
        integer :: nx, ny, nz
        real(DP) :: Lx,Ly,Lz
        real(DP) :: dx,dy,dz
        real(DP),dimension(:,:,:),allocatable :: x,y,z
        real(DP),dimension(:), allocatable :: dV
        real(DP),dimension(:,:), allocatable :: nodes       !> Arrys with the nodes for a tetrahedron grid
        integer,dimension(:,:), allocatable :: elements     !> Arrys with the elements for a tetrahedron grid, i.e. which nodes belong to which element
        real(DP),dimension(:,:),allocatable :: pts          !> Array with the x,y,z points on list form, i.e. pts(i,:) is the x,y,z components of the i'th point
        real(DP),dimension(:,:),allocatable :: abc          !> Array with the side lengths a,b,c in list form
        integer :: gridType
        integer :: nnodes                                   !> The number of nodes in a tetrahedral grid
        type(MagTenseSparse_d) :: A_exch_load                 !> The exchange matrix as read from Matlab
    end type MicroMagGrid
    
    !Additional information about the grid
    type MicroMagGridInfo
        real(dp), allocatable :: fNormX(:)
        real(dp), allocatable :: fNormY(:)
        real(dp), allocatable :: fNormZ(:)
        real(dp), allocatable :: AreaFaces(:)
        real(dp), allocatable :: Volumes(:)
        integer, allocatable  :: TheTs(:,:)                                      !> Indices that can be supplied to create sparse matrix handle to MKL
        integer, allocatable  :: TheDs(:,:)                                      !> Indices that can be supplied to create sparse matrix handle to MKL
        integer, allocatable  :: TheSigns(:,:)                                   !> Indices that can be supplied to create sparse matrix handle to MKL
        real(dp), allocatable :: Xel(:)
        real(dp), allocatable :: Yel(:)
        real(dp), allocatable :: Zel(:)
        real(dp), allocatable :: Xf(:)
        real(dp), allocatable :: Yf(:)
        real(dp), allocatable :: Zf(:)
        real(dp), allocatable :: DimsF(:,:)
        integer, allocatable  :: AllFaces(:,:)                                   !> K x 3 node indices of each face. Only filled for a tetrahedral mesh
        logical  :: exchPBC(3) = .false.         !> Periodic boundary conditions along x, y and z for the exchange coupling
        real(dp) :: Lper(3) = 0.                 !> Period, i.e. the extent of the mesh, along x, y and z. Only used when exchPBC is set
        integer :: Exch_mat_nr = 0                   !> Number of rows in the exchange coupling matrix
        integer :: Exch_mat_nc = 0                   !> Number of columns in the exchange coupling matrix
        integer :: Exch_mat_ntot = 0                 !> Number of elements in the exchange coupling matrix
        integer, allocatable  :: Exch_mat_r(:)   !> Row indices for the exchange coupling matrix
        integer, allocatable  :: Exch_mat_c(:)   !> Column indices for the exchange coupling matrix
        real(dp), allocatable :: Exch_mat_v(:)   !> Values for the exchange coupling matrix
     end type MicroMagGridInfo

    !Additional information about the macrogeometry and sample shape used to implement periodic boundary conditions (PBCs)
    !Note that current version approximates the overall shape of sample and macrogeometry by rectangular prisms
    type MicroMagMacrogeometry
        ! Settings for periodic demagnetisation field
        integer :: n_macro(3)      !> Number of copies on both sides of the intial domain along x,y and z, which together form the macrogeometry
        real(dp) :: shiftVec(3)    !> How far to shift neighbouring domain copies along x, y, z
        real(dp) :: macroShape(3)  !> Sidelengths of macrogeometry prism
        real(dp) :: sampleShape(3) !> Sidelengths of sample prism
        ! Settings for exchange coupling between copies of the simulated domain
        integer :: exchPBC(3)      !> Periodic boundary conditions along x, y and z for the exchange coupling
    end type MicroMagMacrogeometry

    !>-----------------
    !> Overall data structure for a micro magnetism problem.
    !> The design intention is such that a problem may be restarted given the information stored in this struct
    !>-----------------
    type MicroMagProblem
        !Below is stuff that needs to be provided by the "user":
        type(MicroMagGrid) :: grid                        !> Grid of the problem
        type(MicroMagMacrogeometry) :: macrogrid          !> Info on macrogeometry grid and sample shape
        
        real(DP),dimension(:,:),allocatable :: u_ea      !> Easy axis vectors that should have the dimensions (n,3) where n is the no. of grid points and thus u_ea(i,3) is the i'th point's z-component
        
        integer :: ProblemMode                            !> Defines the problem mode (new or continued from previous solution)
        
        integer :: solver                                 !> Determines what type of solver to use
        
        real(DP) :: exch_weight                           !> Sets the weight for the exchange operator calculation
        integer  :: exch_method                           !> Determines what type of exchange operator method to use
        integer  :: exch_interpn                          !> Determines what type of exchange interpolation method to use
    
        real(DP) :: gamma,alpha0                          !> User defined coefficients determining part of the problem.
        real(DP) :: tol,thres_value                       !> User defined coefficients for the ODE solver
        real(DP),dimension(:),allocatable :: Jfact,Kfact
        real(SP),dimension(:),allocatable :: Mfact
        real(DP),dimension(:),allocatable :: temperature  !> User defined system temperature
        real(DP),dimension(:),allocatable :: Tfact        !> Prefactor of the termal magnetic field
        logical :: includeThermal                         !> Whether thermal noise is included in the simulations
        integer :: rng_seed = 0                           !> Seed for the stochastic thermal field. 0 keeps the compiler default sequence, which is
                                                          !> identical on every run. A positive value seeds the generator deterministically with that
                                                          !> value, so runs are reproducible but differ from each other. A negative value seeds from
                                                          !> the system entropy, which is what independent Monte-Carlo samples require.
        
        real(DP),dimension(:,:),allocatable :: Hext       !> Applied field as a function of time. Size (nt,3) with the latter dimension specifying the spatial dimensions.
        logical :: adaptiveHext = .false.                 !> Enable adaptive external-field stepping for explicit hysteresis.
        integer :: maxHextSteps = 0                       !> Maximum number of accepted adaptive external-field steps.
        integer :: nHextAccepted = 0                      !> Number of accepted adaptive external-field steps.
        real(DP),dimension(3) :: H_start = 0.0_DP         !> Adaptive hysteresis start field [A/m].
        real(DP),dimension(3) :: H_end = 0.0_DP           !> Adaptive hysteresis end field [A/m].
        real(DP) :: dH_initial = 0.0_DP                   !> Initial adaptive field-step length [A/m].
        real(DP) :: dH_min = 0.0_DP                       !> Minimum adaptive field-step length [A/m].
        real(DP) :: dH_max = 0.0_DP                       !> Maximum adaptive field-step length [A/m].
        real(DP) :: dH_grow = 2.0_DP                      !> Largest factor the adaptive field step may grow by per step.
        real(DP) :: dH_shrink = 0.25_DP                   !> Smallest factor the adaptive field step may shrink by per step.
        real(DP) :: dM_min = 1.0e-3_DP                    !> Unused by the step controller; kept for interface compatibility.
        real(DP) :: dM_target = 1.0e-2_DP                 !> Change of the mean magnetisation per step the adaptive field step aims for.
        real(DP) :: dM_reject = 5.0e-2_DP                 !> Magnetisation-change threshold for rejecting adaptive field steps.
        real(DP) :: dM_abort = 1.5_DP                     !> Minimizer short-circuit of an adaptive trial above dH_min: abandon it once its mean has moved by dM_abort * dM_reject (0: off).
        real(DP) :: switch_refine_dH = 0.0_DP             !> Maximum accepted step across magnetisation sign changes [A/m].
        logical :: use_switch_refine = .false.            !> Enable adaptive sign-change refinement.

        !> Settings for the energy minimizer (solver = MicroMagSolverMinimizer). The minimizer replaces
        !> the Landau-Lifshitz time integration when relaxing to equilibrium at a constant applied field.
        real(DP) :: min_tol = 1.0e-5_DP                   !> Convergence criterion: max_i |m_i x H_eff,i| / max(Ms) must fall below this
        integer  :: min_maxiter = 10000                   !> Maximum number of minimizer iterations per applied field
        real(DP) :: min_maxrot = 0.3_DP                   !> Largest rotation of any cell in one iteration [rad]
        integer  :: min_fallback = 1                      !> 1: fall back to LL time integration if the minimizer stalls, 0: give up
        integer  :: min_saddle_check = 2                  !> 0: accept a converged state as it is, 1: nudge it and relax again, 2: lowest Hessian eigenvalue by Lanczos (rigorous, and reported in min_eig)
        integer  :: min_predictor = 1                     !> 1: start each applied field from the secant extrapolation of the two previous equilibria, 0: from the previous equilibrium
        integer  :: min_precond = 0                       !> 1: diagonal preconditioner of the minimizer's steps, each cell scaled by the inverse square root of its own curvature (exchange diagonal, anisotropy, field, Ms); 0: plain steps
        integer  :: min_stall_window = 0                 !> Stall exit: a descent within min_stall_mult * min_tol whose best torque has not fallen by 10 % in this many iterations is stuck (0: off)
        real(DP) :: min_stall_mult = 2.0_DP               !> Stall exit: the band, as a multiple of min_tol, in which a stuck descent's best state is accepted (status 4)
        real(DP) :: min_stall_dH_factor = 0.5_DP          !> Adaptive loop: the field step after a field accepted while stuck (status 4) is at most this factor times the last one
        real(DP),dimension(:,:),allocatable :: alpha      !> A time dependent damping parameter, i.e. as a function of time. Size (nt,1).
        
        real(DP),dimension(:),allocatable :: t              !> Time array for the desired output times
        real(DP),dimension(:),allocatable :: m0             !> Initial value of the magnetization
        real(DP),dimension(:),allocatable :: Ms,K0,K1,K2,A0 !> User defined coefficients determining part of the problem.
        real(DP),dimension(:,:,:),allocatable :: Kfact_arr  !> n,6,3 array specifying the local anisotropy constants. See updateAnisotropy for details
        
        real(DP),dimension(:),allocatable :: t_conv        !> Time array with the time values where the solution will be checked for convergence compared to the last timestep
        real(DP) :: conv_tol                               !> Converge criteria on difference between magnetization at different timesteps
        
        real(SP) :: demag_threshold                        !> Used for specifying whether the demag tensors should be converted to sparse matrices by defining values below this value to be zero
        real(SP) :: CV                                   !> The coefficient of variation (CV), i.e. the ratio of the standard deviation to the mean, which can be used to add an error to the demag field
        
        integer :: setTimeDisplay                               !> Determines how often the timestep is shown in Matlab
        integer :: useCuda                                      !> Defines whether to attempt using CUDA or not
        integer :: useCVODE                                     !> Defines whether to attempt using CVODE or not
        integer :: useDemag                                     !> Defines whether to include the demagnetization field in the calculations or not
        logical :: returnExchMat = .true.                       !> Keep the exchange operator in COO form for the caller (solution%gridinfo%Exch_mat_*); false drops that copy once the operator is set up
        integer :: useReturnHall                                !> Defines whether to return all the specific H-fields (exchange, demag) �(true) or not (false)
        integer :: useAvgN                                      !> Defines wether to use volume avergared demag tensor for the prism (True) or not (False)
        integer :: saveM = 0                                    !> Which states solution%M_out keeps: saveMAll every output time of every applied field, saveMFinal the last output time of every applied field, saveMLast only the last output time of the last applied field
        integer :: passExch                                     !> Defines whether the exchange matrix is passed from Matlab/Python (true) or calculated localled (false).
        logical :: useExchange = .true.                         !> Not an input: set to false when the exchange operator is identically zero (A0 = 0 in every tile, or a uniform grid of one cell in total, i.e. a macrospin), so that the exchange field is not evaluated
        integer :: demag_approximation                          !> Flag for how to approximate the demagnetization tensor as specified in the parameters below
        integer :: demagTensorReturnState                       !> Flag describing how or if the demag tensor should be returned
        integer :: demagTensorLoadState                         !> Flag describing how or if to load the demag tensor (from disk e.g.)
        integer,dimension(3) :: N_ave                           !> Number of points to average the demag tensor in in the recieving tile, N_ave(1) = N_x etc
        character*256 :: demagTensorFileOut, demagTensorFileIn  !> Filename (including path) for output (input) of demag tensor if it is to be returned as a file (demagTensorReturnState >2 and the value is equal to the length of the file including path)
        
        
        !Below is stuff that is computed when the solver initializes
        
        type(sparse_matrix_t) :: A_exch         !> Exchange term matrix
        
        type(MagTenseSparse),dimension(6) :: K_s           !> Sparse matrices (used if the threshold is >0 )
        type(MagTenseSparse_c),dimension(6) :: K_s_c       !> Sparse matrices (used if the threshold is >0 ), complex version
        
        real(SP),dimension(:,:),allocatable :: Kxx,Kxy,Kxz  !> Demag field tensor split out into the nine symmetric components
        real(SP),dimension(:,:),allocatable :: Kyy,Kyz      !> Demag field tensor split out into the nine symmetric components
        real(SP),dimension(:,:),allocatable :: Kzz          !> Demag field tensor split out into the nine symmetric components

        real(SP),dimension(:),allocatable :: Kxx_shape,Kxy_shape,Kxz_shape  !> Shape correction tensor components
        real(SP),dimension(:),allocatable :: Kyy_shape,Kyz_shape            !> Shape correction tensor components
        real(SP),dimension(:),allocatable :: Kzz_shape                      !> Shape correction tensor components

        real(DP),allocatable :: VfracOcc    !> Fraction of simulation volume occupied by micromagnetic cells

        integer,dimension(:,:),allocatable :: tensorMap     !> A map of the unique entries in the demagnetization tensor
        logical,dimension(:,:),allocatable :: tensorMapX, tensorMapY, tensorMapZ   !> The sign of the different components in the demagnetization tensor map
        
        real(DP),dimension(:),allocatable :: Axx,Axy,Axz,Ayy,Ayz,Azz    !> Anisotropy vectors assuming local anisotropy only, i.e. no interaction between grains
        real(DP),dimension(:,:,:),allocatable :: CrystalAxis, K0_arr !> The local crystal coordinates and the local anisotropy constants. See updateAnisotropy for details        
        real(DP),dimension(:,:,:),allocatable :: A0_map     !> The specified exchange constant, mapped out on a grid, for computing the finite difference exchange operator for uniform grids        
        
        !> Optional user-specified exchange coupling at the interface between two materials.
        !> phase_id holds the material index (1..n_phase) of every cell and A_int is a symmetric
        !> n_phase x n_phase table of interface exchange values in J/m. A negative entry means
        !> 'use the harmonic mean of the two cells', which is the behaviour everywhere when the
        !> feature is not used. The value is keyed on the pair of phases rather than on a single
        !> global number, which keeps it well defined for any number of materials: every internal
        !> face joins exactly two cells, so even a triple junction is unambiguous face by face.
        !> Faces between two cells of the same phase always use the harmonic mean.
        integer :: n_phase = 1                              !> No. of distinct materials; 1 disables the feature
        integer,dimension(:),allocatable :: phase_id        !> Material index of each cell, 1..n_phase
        integer,dimension(:,:,:),allocatable :: phase_map   !> phase_id mapped onto a uniform grid
        real(DP),dimension(:,:),allocatable :: A_int        !> Interface exchange per pair of phases [J/m]

        !> Dzyaloshinskii-Moriya interaction (DMI). Interfacial: energy density
        !> dmi_D [ (m.n) div m - (m.grad)(m.n) ] with n the interface normal dmi_n (the convention of
        !> mumax3 for n = z). Bulk: energy density dmi_D_bulk m . curl m. Both can be set, and both
        !> are given for all cells (size 1) or per cell (size ntot); every cell then carries the DMI
        !> energy of its own constant, as it carries the exchange energy of its own A0. Built from the cell gradient of the SUSHI-g exchange operator
        !> (ExchangeSushi), so it needs exch_method = MicroMagExchMethodSushi on an unstructured grid;
        !> on a uniform grid the 7-point Laplacian is that operator and the DMI is always available.
        !> The field is added to the exchange field HjX/HjY/HjZ; the energy is returned on its own,
        !> as the fifth term of E_out.
        real(DP),dimension(:),allocatable :: dmi_D          !> Interfacial DMI constant [J/m^2], size 1 or ntot; not allocated or all 0 disables the term
        real(DP),dimension(:),allocatable :: dmi_D_bulk     !> Bulk DMI constant [J/m^2], size 1 or ntot; not allocated or all 0 disables the term
        real(DP),dimension(3) :: dmi_n = [0.0_DP, 0.0_DP, 1.0_DP]   !> Interface normal of the interfacial DMI (normalised when used)
        logical :: useDMI = .false.                         !> Not an input: set when the DMI operator A_dmi has been built
        type(sparse_matrix_t) :: A_dmi                      !> DMI operator, 3 ntot x 3 ntot, acting on [mx; my; mz]; mu0 Ms H = A_dmi m
        real(DP),dimension(:),allocatable :: Dfact          !> 1 / (mu0 Ms) per cell, the prefactor of the DMI field

        !> Spin-orbit torque (SOT) from a charge current in an adjacent heavy metal, as an
        !> effective field added to the total field (see addSOTField in the solver):
        !>   H_SOT = H_D ( m x sigma ) + xi H_D sigma,   H_D = hbar theta_SH |J| / ( 2 e mu0 Ms t_F ),
        !> sigma = n x J / |J| with n pointing from the heavy metal into the ferromagnet. The first
        !> term is the damping-like torque, which turns m towards sigma for theta_SH > 0, the
        !> second the field-like one. J is the current density in the heavy metal next to each
        !> cell, not a current in the cell; cells with J = 0 feel no torque. The field is not the
        !> gradient of an energy: it is not part of the energies returned and the energy
        !> minimizer cannot be used with it.
        real(DP),dimension(:,:),allocatable :: sot_J        !> Current density per cell [A/m^2], (ntot,3); not allocated or all 0 disables the term
        real(DP) :: sot_theta = 0.0_DP                      !> Spin Hall angle theta_SH; 0 disables the term
        real(DP) :: sot_xi = 0.0_DP                         !> Field-like torque as a fraction of the damping-like one
        real(DP) :: sot_tF = 0.0_DP                         !> Thickness of the ferromagnetic layer the torque is spread over [m]
        real(DP),dimension(3) :: sot_n = [0.0_DP, 0.0_DP, 1.0_DP]   !> Normal from the heavy metal into the ferromagnet (normalised when used)
        real(DP),dimension(:,:),allocatable :: sot_profile  !> (nt,2): time [s] and factor on J, interpolated by the dynamic solver; one row or not allocated: factor 1
        real(DP),dimension(:,:),allocatable :: sot_sigma    !> Optional polarisation per cell, (ntot,3): if any entry is nonzero, sigma = sot_sigma/|sot_sigma| and |J| replace sot_n x J
        logical :: useSOT = .false.                         !> Not an input: set when the SOT field is active
        real(DP),dimension(:,:),allocatable :: sot_S        !> Not an input: H_D sigma per cell [A/m], (ntot,3)

        !> Spin-transfer torque of a current flowing in the ferromagnet itself (Zhang and Li):
        !> in the Gilbert form of the equation of motion the two terms
        !>   -( u . grad ) m + beta m x ( u . grad ) m,   u = -P mu_B J / ( e Ms ( 1 + beta^2 ) ),
        !> with e > 0, so that u is along the electron flow. They enter as the effective field
        !>   H_STT = -1/gamma0 [ m x ( u . grad ) m + beta ( u . grad ) m ]
        !> (see addSTTField in the solver), with the cell gradient of the SUSHI-g operator. Like
        !> the spin-orbit torque it is not the gradient of an energy.
        real(DP),dimension(:,:),allocatable :: stt_J        !> Current density in each cell [A/m^2], (ntot,3); not allocated or all 0 disables the term
        real(DP) :: stt_P = 0.0_DP                          !> Spin polarization of the current; 0 disables the term
        real(DP) :: stt_beta = 0.0_DP                       !> Non-adiabaticity beta
        real(DP),dimension(:,:),allocatable :: stt_profile  !> (nt,2): time [s] and factor on J, interpolated by the dynamic solver; one row or not allocated: factor 1
        logical :: useSTT = .false.                         !> Not an input: set when the operator A_stt has been built
        type(sparse_matrix_t) :: A_stt                      !> Not an input: ( u . grad ) per cell [1/s], ntot x ntot, acting on each component of m

        !> Slonczewski spin-transfer torque of a current flowing through the layers of a spin
        !> valve or tunnel junction, from a fixed layer magnetized along p into the free layer,
        !> as the effective field (see addSloncField in the solver)
        !>   H_SL = b_J [ eps ( m x p ) + eps' p ],   b_J = hbar J / ( e mu0 Ms d ),
        !>   eps = P Lambda^2 / ( ( Lambda^2 + 1 ) + ( Lambda^2 - 1 ) m . p ).
        !> J > 0 (electrons flowing from the fixed layer into the free layer) turns m towards p.
        !> The same torque as mumax3's (J_z > 0 with the fixed layer on top). Not the gradient of
        !> an energy.
        real(DP),dimension(:),allocatable :: slonc_J        !> Current density through each cell [A/m^2], (ntot); not allocated or all 0 disables the term
        real(DP),dimension(:,:),allocatable :: slonc_fixed  !> Fixed-layer magnetization direction per cell, (ntot,3) (normalised when used)
        real(DP) :: slonc_P = 0.0_DP                        !> Spin polarization P; 0 disables the term
        real(DP) :: slonc_lambda = 1.0_DP                   !> Slonczewski asymmetry parameter Lambda (> 0)
        real(DP) :: slonc_epsp = 0.0_DP                !> Secondary (field-like) spin-torque parameter eps'
        real(DP) :: slonc_d = 0.0_DP                        !> Free layer thickness d [m]
        real(DP),dimension(:,:),allocatable :: slonc_prof  !> (nt,2): time [s] and factor on J, interpolated by the dynamic solver; one row or not allocated: factor 1
        logical :: useSlonc = .false.                       !> Not an input: set when the Slonczewski field is active
        real(DP),dimension(:),allocatable :: slonc_b        !> Not an input: b_J per cell [A/m]
        real(DP),dimension(:,:),allocatable :: slonc_pu     !> Not an input: unit fixed-layer direction per cell, (ntot,3)
        
        type(DFTI_DESCRIPTOR), POINTER :: desc_hndl_FFT_M_H => null()      !> Handle for the FFT MKL stuff

        ! dip-fmm uses an independent persistent cuboid FMM plan. These integer
        ! values match the public constants in cdfmm_fortran.
        logical :: use_cdfmm = .false.
        integer :: cdfmm_order = 6
        integer :: cdfmm_depth = 4
        integer :: cdfmm_basis = 0       !> 0 spherical, 1 Cartesian
        integer :: cdfmm_precision = 0   !> 0 FP32; MagTense demag arrays are FP32
        ! Octree support. On a uniform grid every cell has the same size; on an
        ! unstructuredPrisms grid each tile passes its own grid%abc (full side
        ! lengths). cdfmm_tree selects the fixed-depth uniform tree of cdfmm_depth (0)
        ! or the capacity-driven adaptive tree (1), which splits a box while it holds
        ! more than cdfmm_capacity tiles and is shallower than cdfmm_max_depth.
        ! cdfmm_root = (centre x, y, z, half-width) fixes the root cube of either tree; a
        ! half-width <= 0 lets dip-fmm enclose the tiles itself (for the uniform tree on a
        ! uniform grid: the original uniform-cuboid plan on the bounding box). With a root,
        ! the uniform tree is built as every occupied box split to cdfmm_depth. Keep the
        ! tiles on the grid of the root's leaves, or a tile can protrude from its leaf
        ! (dip-fmm then prints a containment warning); the Python layer chooses such an
        ! aligned root by default (MicromagProblem.cdfmm_align).
        integer :: cdfmm_tree = 0          !> 0 uniform tree, 1 adaptive tree, 2 adaptive tree with the target split rule
        integer :: cdfmm_capacity = 32     !> adaptive: maximum tiles per leaf before a split
        integer :: cdfmm_max_depth = 5     !> adaptive: deepest level (0..8)
        real(DP), dimension(4) :: cdfmm_root = [0.0_DP, 0.0_DP, 0.0_DP, -1.0_DP]

        integer :: dummy_run = 0    !> 1 sets the problem up (demag tensor or dip-fmm plan) and returns without solving
        
        integer :: window_ena
        real(DP) :: window_int
        integer :: trace_ena
        integer :: timer_ena = 0                                !> 1 writes the timing log file, 0 (default) does not
        integer :: flush_each
        integer :: trace_verb
        character*256 :: log_dir
        character*256 :: timer_log
        character*256 :: trace_log
        
    end type MicroMagProblem
    
    !>-----------------
    !> Data structure for a micro magnetism solution.
    !> The design intention is such that a problem may be restarted given the information stored in this struct
    !>-----------------
    type MicroMagSolution
        type(MicroMagGridInfo) :: gridinfo                                 !> GridInfo of the problem
        
        real(DP),dimension(:),allocatable :: HjX,HjY,HjZ                   !> Effective fields for the exchange term (X,Y and Z-directions, respectively)
        real(DP),dimension(:),allocatable :: HhX,HhY,HhZ                   !> Effective fields for the external field (X,Y and Z-directions, respectively)
        real(DP),dimension(:),allocatable :: HkX,HkY,HkZ                   !> Effective fields for the anisotropy energy term (X,Y and Z-directions, respectively)        
        real(SP),dimension(:),allocatable :: HmX,HmY,HmZ                   !> Effective fields for the demag energy term (X,Y and Z-directions, respectively)
        real(DP),dimension(:),allocatable :: HtX,HtY,HtZ                   !> Effective fields for the thermal noise (X,Y and Z-directions, respectively)
        real(DP),dimension(:),allocatable :: Mx,My,Mz                      !> The magnetization components used internally as the solution progresses
        real(SP),dimension(:),allocatable :: Mx_s,My_s,Mz_s                !> The magnetization components used internally as the solution progresses in single precision
        complex(kind=4),dimension(:),allocatable :: Mx_FT, My_FT, Mz_FT    !> Fourier transform of Mx, My and Mz (complex)
        complex(kind=4),dimension(:),allocatable :: HmX_c,HmY_c,HmZ_c      !> Complex version of the demag field, used for the Fourier cut-off approach
        
        real(DP),dimension(:),allocatable :: t_out          !> Output times at which the solution was computed
        real(DP),dimension(:,:,:,:),allocatable :: M_out    !> The magnetization at each of these times (nt,ntot,nt_Hext,3); (1,ntot,nt_Hext,3) with saveMFinal and (1,ntot,1,3) with saveMLast
        real(DP),dimension(:,:),allocatable :: M_avg        !> Volume average of Ms*m at the last output time of each applied field (nt_Hext,3) [A/m]
        real(DP),dimension(:,:,:,:),allocatable :: H_exc    !> The exchange field at each of these times (nt,ntot,nt_Hext,3)
        real(DP),dimension(:,:,:,:),allocatable :: H_ext    !> The external field at each of these times (nt,ntot,nt_Hext,3)
        real(DP),dimension(:,:,:,:),allocatable :: H_dem    !> The demagnetization field at each of these times (nt,ntot,nt_Hext,3)
        real(DP),dimension(:,:,:,:),allocatable :: H_ani    !> The anisotropy field at each of these times (nt,ntot,nt_Hext,3)
        
        real(DP),dimension(:,:),allocatable :: pts          !> n,3 array with the points (x,y,z) of the centers of the tiles

        !> Energies and relaxation diagnostics. The last index of E_out is the term:
        !> 1 exchange, 2 external (Zeeman), 3 demagnetization, 4 anisotropy, 5 DMI, all in J.
        !> E_out is filled at every output time when useReturnHall is set and otherwise
        !> only at the last output time (the remaining entries stay zero).
        real(DP),dimension(:,:,:),allocatable :: E_out      !> Energies (nt,nt_Hext,5) [J]
        integer,dimension(:),allocatable :: n_feval         !> Effective-field evaluations spent relaxing at each applied field (nt_Hext)
        integer,dimension(:),allocatable :: min_iter        !> Minimizer iterations at each applied field (nt_Hext), 0 for the LL solver
        real(DP),dimension(:),allocatable :: min_torque     !> Final max_i |m_i x H_i| / max(Ms) at each applied field (nt_Hext)
        integer,dimension(:),allocatable :: min_status      !> -1 LL time integration, 0 minimizer converged, 1 converged after LL fallback, 2 not converged
        real(DP),dimension(:),allocatable :: min_eig        !> Lowest Hessian eigenvalue of the returned state / max(Ms) at each applied field (min_saddle_check = 2), NaN otherwise
        
        real(SP),dimension(:),allocatable :: u1,u2,u3,u4,u5,u6  !> Random vectors to add noise to the demagnetization field
        
        integer :: HextInd                              !> Index specifying which external field in the input array we have reached in the explicit method
    end type MicroMagSolution
    
    
    !>------------
    !> Parameters
    !>------------
    
    integer,parameter :: gridTypeUniform=1,gridTypeTetrahedron=2,gridTypeUnstructuredPrisms=3
    integer,parameter :: ProblemModeNew=1,ProblemModeContinued=2
    integer,parameter :: MicroMagSolverExplicit=1,MicroMagSolverDynamic=2,MicroMagSolverMinimizer=3
    integer,parameter :: MicroMagExchMethodDirectLaplacianNeumann=1,MicroMagExchMethodGGNeumann=2,MicroMagExchMethodCellHessian=3,MicroMagExchMethodSushi=4
    integer,parameter :: MicroMagExchInterpnExtended=1,MicroMagExchInterpnCompact=2
    integer,parameter :: useCudaTrue=1,useCudaFalse=0
    integer,parameter :: DemagApproximationNothing=1,DemagApproximationThreshold=2,DemagApproximationFFTThreshold=3,DemagApproximationThresholdFraction=4,DemagApproximationFFTThresholdFraction=5
    integer,parameter :: DemagApproximationConvolution=6 !> Uniform grid, or prisms of equal cells on one lattice: FFT convolution with the Newell tensor (DemagConvolution), no dense tensor is stored
    integer,parameter :: DemagTensorReturnNot=1,DemagTensorReturnMemory=2
    !!@todo Do NOT have useCVODETrue/-False variables both here and in IntegrationDataTypes.
    integer,parameter :: useCVODETrue=1,useCVODEFalse=0
    integer,parameter :: passExchTrue=1,passExchFalse=0
    integer,parameter :: useReturnHallTrue=1,useReturnHallFalse=0
    integer,parameter :: saveMAll=0,saveMFinal=1,saveMLast=2
    integer,parameter :: useDemagTrue=1,useDemagFalse=0
    integer, parameter :: useAvgNTrue=1, useAvgNFalse=0

end module MicroMagParameters
