classdef DefaultMicroMagProblem
    
    %% Defines a class with the default settings for running a MicroMag
    %% problem using the Fortran implementation in MagTense.
    %% Note that the naming convention is dictated in the subroutine 
    %% getProblemFieldNames in the module MagTenseMicroMagIO defined in
    %% the file MagTenseMicroMagIO.f90 in the sub-project MagTenseMicroMag
    %% to the main project MagTense.

properties
    %grid resolution
    grid_n
    %grid_n = [int32(3), int32(3), int32(1)];
    ntot
    %size of the (rectangular) domain in each direction
    grid_L

    %the pts for a tetrahedron grid, i.e. the center of the elements
    grid_pts
    %the elements for a tetrahedron grid
    grid_ele
    %the nodes for a tetrahedron grid
    grid_nod
    %the number of nodes in the tetrahedron grid
    grid_nnod
    
    %the dimensions (abc) on the unstructured prisms
    grid_abc
    
    %the exchange operator matrix
    exch_mat
    
    exch_nval
    exch_nrow
    exch_ncol
    exch_val
    exch_rows
    exch_cols

    exch_weigh
    exch_meth
    exch_intpn   
    
    %defines the grid type which currently only supports "uniform"
    grid_type

    %easy axes of each cell
    u_ea
    %new or old problem
    ProblemMod
    %solver type ('Dynamic', 'Explicit' or 'ExplicitLL'), see setMicroMagSolver
    solver

    %Exchange term constant
    A0
    %demag magnetization constant
    Ms
    %Anisotropy constant
    K0
    K1
    K2

    %The local crystal anisotropy directions, specified as a 3x3 vector of
    %an orthonormal basis
    CrysAxis

    %The local anisotropy constants, specified as a 6x3 matrix
    %                             [alpha1_x   alpha1_y   alpha1_z  ]
    %solution%K0_arr(i,:,:) =     [alpha11_x  alpha11_y  alpha11_z ]
    %                             [alpha12_x  alpha12_y  alpha12_z ]   
    %                             [alpha111_x alpha111_y alpha111_z]   
    %                             [alpha112_x alpha112_y alpha112_z]   
    %                             [alpha123   0          0         ]
    %
    % Uniaxial in z = [0 0 Kfact]
    %                 [0 0 0 ]
    %                 [0 0 0 ]
    %                 [0 0 0 ]
    %                 [0 0 0 ]
    %                 [0 0 0 ]
    %
    % Cubic in cartesian = [0 0 0]
    %                      [0 0 0]
    %                      [Kfact1 Kfact1 Kfact1]  
    %                      [0 0 0]
    %                      [0 0 0]
    %                      [Kfact2 0 0]
    K0_arr

    %precession constant of the Landau-Lifshitz equation
    %dm/dt = -gamma m x H - alpha m x (m x H) [m/(A s)]. For a gyromagnetic ratio gamma0 and a
    %Gilbert damping alpha_G (LLG): gamma = gamma0/(1+alpha_G^2)
    gamma

    %damping constant of the same equation [m/(A s)]; alpha = alpha_G gamma0/(1+alpha_G^2)
    %for LLG, so alpha/gamma = alpha_G. Zero switches to the alphat table
    alpha

    %Sets how often timestep is displayed from Fortran
    setTimeDis
    
    %initial magnetization (mx = m0(1:n), my = m(n+1:2n), mz = m(2n+1:3n) with
    %n = no. of elements )
    m0
    %x-direction
    theta
    phi    
    
    %threshold for whether to attempt making the demag tensors sparse
    % if dem_thres>0 then all values in the demag tensors that are
    % absolutely below dem_thres are set to exactly 0 and subsequently the
    % tensors are made into sparse matrices, i.e. if abs(K) < dem_thres
    % then K = 0
    dem_thres

    %add a random noise to the demag field. CV is the coefficient of
    %variation, with a mean of the correct value from the demag field, from
    %which numbers will be drawn from a random distribution
    CV

    %A parameter to determine if the specific H_fields, like exchange, demag etc. 
    % are returned from Fortran
    ReturnHall
    
    %A parameter that determines if the average of the prism is used or not
    useAvgN

    %defines which approximation (if any) to use for the demag tensor 
    dem_appr
    
    %Matlab_parameter only, specifying the use of FFT
    FFTdims
    
    %defines if and how to return the N tensor (1 do not return, 2 return
    %in memory and >2 return as a file with file length = N_ret
    N_ret {mustBeGreaterThan(N_ret,0),mustBeInteger(N_ret)}=int32(1);
    
    %defines whether the N tensor should be loaded rather than calculated
    %2 = load from memory, >2 load from file with filename length N_load
    N_load {mustBeGreaterThan(N_load,0),mustBeInteger(N_load)}=int32(1);
    
    %filename to which N is written to
    N_file_out char = '';
    
    %filename from which N is loaded from
    N_file_in char = '';
    
    %the number of points to average the demag tensor in for x-, y-, z-
    N_ave = int32([1 1 1]);

    %filename for the Matlab save file
    DirectoryFilename = '';
    
    %simulation for the Matlab save file
    SimulationName = '';
    
    %filename for the Matlab save file
    FileName = '';
    
    %relative tolerance for the Fortran ODE solver
    tol = 1e-4;
    
    %Fortran ODE solver, when a solution component Y(L) is less in
    %magnitude than thres_value its set to zero
    thres = 1e-6;
    
    %the convergence tolerence, which is the maximum change in 
    %magnetization between two timesteps
    conv_tol = 1e-4;
    
    %defines whether to use an External Mesh or not
    ExternalMesh = 0 ; 
    
    %type of external mesh (Voronoi/Tetra)
    MeshType = '' ;
    
    % filename of external mesh
    ExternalMeshFileName = '' ;
    
    % filename of Interaction matrices (demag tensor)
    DemagTensorFileName = 0;
   
    % function handle for external field
    HextFct = [] ;

    temperature
    n_macro
    shiftVec
    macroShape
    sampleShape
    exchPBC
    dummy_run

    log_dir char = '';
    timer_log char = '';
    trace_log char = '';
    window_ena
    window_int
    trace_ena
    %Write the timing log file (1) or not (0, default). Same idea as trace_ena.
    timer_ena
    flush_each
    trace_verb
    N_log_dir
    N_timer_log
    N_trace_log

    %Adaptive hysteresis parameters
    adaptiveHext
    maxHextSteps
    H_start
    H_end
    dH_initial
    dH_min
    dH_max
    dH_grow
    dH_shrink
    dM_min
    dM_target
    dM_reject
    switch_refdH
    use_sw_ref

    %Seed for the stochastic thermal field. 0 keeps the compiler default sequence,
    %which is identical on every run. A positive value seeds deterministically with
    %that value, so runs are reproducible but differ from each other. A negative
    %value seeds from the clock, which is what independent Monte-Carlo runs need.
    rng_seed

    %Energy minimizer settings, used when the solver is 'Explicit' (setMicroMagSolver).
    %min_tol: convergence criterion, the largest torque max_i |m_i x H_i| over the cells
    %divided by max(Ms) must fall below it. min_maxiter: iteration cap of one descent,
    %extended up to four times while the energy is still falling.
    %min_maxrot: largest rotation of any cell in one iteration [rad]. min_fallback: 1 to
    %fall back to the Landau-Lifshitz time integration when the minimizer stalls, 0 to
    %give up. min_saddle: 1 to nudge a converged state and relax again, so that a saddle
    %point (which a symmetric starting state sits on) is not mistaken for a minimum, 2 to
    %compute the lowest eigenvalue of the energy Hessian instead (returned as min_eig,
    %negative means saddle, in which case the state is pushed along the eigenvector and
    %relaxed again), 0 to accept the state as it is. min_pred: 1 to start the minimizer at each applied field
    %from the secant extrapolation of the two previous equilibria and with the step length
    %the previous field ended with (free, skipped across a switching event), 0 to start
    %from the previous equilibrium. The solution struct
    %returns E (energies: exchange, external, demagnetization, anisotropy, DMI), n_feval, min_iter, min_torque, min_status and min_eig, see the
    %TechManual.
    min_tol
    min_maxiter
    min_maxrot
    min_fallback
    min_saddle
    min_pred

    %Demagnetization field through the dip-fmm fast multipole library instead of the dense
    %tensor, see 'Demag field - FMM' in the TechManual. It needs MEX files built with
    %dip-fmm (buildMagTenseMEX with USE_FMM); otherwise the dense tensor is used and a message says so.
    %use_fmm: 1 to use it (setUseDipFmm). fmm_order: expansion order. fmm_depth: depth
    %of the uniform tree. fmm_basis: 0 spherical, 1 Cartesian. fmm_tree: 0 uniform tree
    %of depth fmm_depth, 1 adaptive tree (a box is split while it holds more than
    %fmm_cap tiles, at most fmm_maxdep levels), 2 adaptive tree with fmm_cap as the
    %occupancy to aim for. fmm_root: root cube [centre x, y, z, half-width] in m; a
    %half-width <= 0 leaves the choice to MagTense. fmm_align: with no root given, 1
    %chooses a root on which every leaf holds whole cells (struct() then fills in
    %fmm_root, see getDipFmmRoot); it is not itself passed to Fortran.
    use_fmm
    fmm_order
    fmm_depth
    fmm_basis
    fmm_tree
    fmm_cap
    fmm_maxdep
    fmm_root
    fmm_align

    %ret_exch: 1 to get the exchange operator that MagTense built back in GridInfo
    %(ExchMat_r, ExchMat_c, ExchMat_v, see setReturnExchangeMatrix). Off by default: the
    %copy is 112 bytes per cell on a uniform grid, and with it wanted the operator cannot be
    %built directly on the GPU.
    ret_exch

    %Optional exchange stiffness at the interface between two materials. phase_id gives
    %the material index (1..n_phase) of every tile and A_int is a symmetric
    %n_phase-by-n_phase table of interface exchange values in J/m. A negative entry means
    %'use the harmonic mean of the two tiles', which is the default everywhere, so a table
    %can override only the pairs of interest. Entries on the diagonal are never used, as
    %two tiles of the same material always use the harmonic mean.
    %A tile with A0 = 0 is not magnetic, so a face touching one stays uncoupled whatever
    %the table says, which is what the harmonic mean does by itself.
    %n_phase = 1 disables the feature.
    n_phase
    phase_id
    A_int

    %Optional interfacial Dzyaloshinskii-Moriya interaction, energy density
    %D [(m.n) div m - (m.grad)(m.n)] with n = dmi_n. dmi_D is in J/m^2, for every
    %tile; 0 disables it. Needs a uniform grid, or an unstructured grid with the sushi exchange operator. The
    %field is part of the returned exchange field and energy.
    %dmi_D_bulk is the bulk DMI constant [J/m^2], energy density D m . curl m; same
    %requirements, and the two can be combined. Both are one value or one value per tile
    %(materials with different D).
    dmi_D
    dmi_n
    dmi_D_bulk

    %Optional spin-orbit torque from a charge current in an adjacent heavy metal, as the
    %field H_D (m x sigma) + sot_xi H_D sigma, H_D = hbar sot_theta |J| / (2 e mu0 Ms sot_tF),
    %sigma = sot_n x J / |J|; the damping-like term turns m towards sigma for sot_theta > 0.
    %sot_J is the current density [A/m^2] in the heavy metal next to each tile, one vector or
    %ntot x 3; sot_theta the spin Hall angle (0 disables the torque); sot_xi the field-like
    %fraction; sot_tF the thickness [m] of the ferromagnetic layer; sot_n the normal from the
    %heavy metal into the ferromagnet; sot_profile nt x 2, time [s] and a factor on sot_J for
    %the dynamic solver. Not the gradient of an energy: not in the returned fields or
    %energies, and the 'Explicit' solver (energy minimizer) refuses it; use 'Dynamic' or
    %'ExplicitLL'. setSOTSurfaceCurrent puts the current on the tiles of one surface only.
    sot_J
    sot_theta
    sot_xi
    sot_tF
    sot_n
    sot_profile
    %sot_sigma (optional) the spin polarisation, one vector or ntot x 3: when nonzero,
    %sigma = sot_sigma/|sot_sigma| and H_D uses |sot_J| only (sot_n and the direction of sot_J
    %are not used), so a sign convention from the literature can be followed directly;
    %[0 0 0] (default) keeps sigma = sot_n x J / |J|
    sot_sigma

    %Optional Zhang-Li spin-transfer torque of a current flowing in the ferromagnet itself. In the
    %Gilbert form of the equation of motion the torque is -(u . grad) m + stt_beta m x (u . grad) m
    %with u = -stt_P mu_B J / (e Ms (1 + stt_beta^2)), e > 0: u is along the electron flow,
    %opposite to J, and a domain wall moves along u. stt_J is the current density [A/m^2] in each
    %tile, one vector or ntot x 3; stt_P the spin polarization (0 disables the torque); stt_beta
    %the non-adiabaticity; stt_profile nt x 2, time [s] and a factor on stt_J for the dynamic
    %solver. Works on all grid types and with any exchange operator. Not the gradient of an
    %energy: not in the returned fields or energies, and the 'Explicit' solver (energy minimizer)
    %refuses it; use 'Dynamic' or 'ExplicitLL'. Needs gamma > 0.
    stt_J
    stt_P
    stt_beta
    stt_profile

    %Optional Slonczewski spin-transfer torque of a current flowing through the layers of a spin
    %valve or tunnel junction. In the Gilbert form of the equation of motion the torque is
    %gamma0 b_J [eps m x (p x m) + slonc_epsp p x m], b_J = hbar J / (e mu0 Ms slonc_d),
    %eps = slonc_P L^2 / ((L^2 + 1) + (L^2 - 1) m . p), L = slonc_lambda, the torque of mumax3.
    %slonc_J is the current density [A/m^2] through each tile, one value or ntot x 1, positive when
    %electrons flow from the fixed layer into the free layer, which turns m towards p; slonc_fixed
    %the fixed-layer direction p, one vector or ntot x 3; slonc_P the polarization (0 disables the
    %torque); slonc_lambda the asymmetry parameter (> 0, default 1); slonc_epsp the secondary,
    %field-like parameter eps'; slonc_d the free layer thickness [m]; slonc_prof nt x 2, time [s]
    %and a factor on slonc_J for the dynamic solver. Not the gradient of an energy: not in the
    %returned fields or energies, and the 'Explicit' solver (energy minimizer) refuses it.
    slonc_J
    slonc_fixed
    slonc_P
    slonc_lambda
    slonc_epsp
    slonc_d
    slonc_prof
end

properties (SetAccess=private,GetAccess=public)
    %applied field, should be (nt_Hext,3)
    Hext
    %no. of time steps in the applied field    
    nt_Hext
    
    %derivative of the applied field (nt_Hext,3)
    ddHext
    %no. of time steps in the derivative of the applied field    
    nt_ddHext
    
    %solution times
    nt
    %should have size (nt,1)
    t
    
    %check for convergence times
    nt_conv
    %should have size (nt_conv,1)
    t_conv
    
    %alpha as function of time, should be (nt_alpha,2)
    alphat
    %size of the alpha array
    nt_alpha
    
    %solution times for the explicit solver
    t_explicit;
    %should have size (nt,1)
    nt_explicit 
    
    %defines whether to attempt using CUDA (will crash if no appropriate
    %NVIDIA driver is present or if insufficient memory is available. 0 for
    %do not use cuda, 1 for do use (int32)
    useCuda
    MagTenseLandauLifshitzSolver_mex
    
    %defines whether to attempt using CVODE (it is currently uncertain if
    %the code even compiles in this version without having CVODE installed,
    %regardless of whether or not CVODE is used). 0 for do not use CVODE, 
    %1 for do use (int32). Currently implemented alternative is RK_SUITE,
    %active if CVODE is not used.
    useCVODE

    %defines if the demagnetization field is calculated or not
    useDemag

    %defines whether to save the result or not
    SaveTheResult
    
    %defines whether to show the result or not
    ShowTheResult
    
    %defines which solver to use in Matlab
    SolverType

    %defines if the exchange matrix is passed to Fortran or computed there
    passExch
    
    
end

%defines certain constant parameters for easy use and guarantee of being
%consistent with the Fortran counter parts
properties (Constant)
    %defines the constant for not returning N in any way (default)
    returnNModeNot = int32(1);            
    %defines the constant for attempting to return the N tensor directly in
    %memory
    returnNModeMemory = int32(2);            
    %return as a file and the length of the filename is equal to mode (converted to an int32)
    returnNModeNFile = int32(3);            
    
end

methods
    function obj = DefaultMicroMagProblem(nx,ny,nz,HextFct)
        nx = int32(nx);
        ny = int32(ny);
        nz = int32(nz);
        %grid resolution
        obj.grid_n = [nx,ny,nz];
        %grid_n = [int32(3), int32(3), int32(1)];
        obj.ntot = prod(obj.grid_n);
        %size of the (rectangular) domain in each direction
        obj.grid_L = [500e-9,125e-9,3e-9];%m

        %these are set to zero for a non-tetrahedron grid
        obj.grid_pts = 0;
        obj.grid_ele = int32(0);
        obj.grid_nod = 0;
        obj.grid_nnod = int32(0);
        obj.grid_abc = 0;
        
        
        %defines the grid type which currently only supports "uniform"
        obj = obj.setMicroMagGridType('uniform');


        %easy axes of each cell
        obj.u_ea = zeros( obj.ntot, 3 );
        %new or old problem
        obj = obj.setMicroMagProblemMode( 'new' );
        %solver type ('Dynamic', 'Explicit' or 'ExplicitLL')
        obj = obj.setMicroMagSolver( 'Dynamic' );

        obj.exch_weigh = 8.0;
        %exchange operator of an unstructured grid; a uniform grid always uses its own
        %finite-difference stencil. 'Sushi' is the symmetric, energy based operator.
        obj = obj.setMicroMagExchMethod( 'Sushi' );
        obj = obj.setMicroMagExchInterpn( 'Extended' ); 
        obj.passExch = int32(0);
        obj.exch_nval = 0;
        obj.exch_nrow = 0;
        obj.exch_ncol = 0;
        obj.exch_val = 0;
        obj.exch_rows = 0;
        obj.exch_cols = 0;

        % Exchange term constant
        obj.A0 = 1.3e-11;
        % demag magnetization constant
        obj.Ms = 8e5*ones(obj.ntot,1); %A/m
        %Anisotropy constant for uniaxial (K0) and cubic (K1,K2)
        obj.K0 = zeros(obj.ntot,1);
        obj.K1 = zeros(obj.ntot,1);
        obj.K2 = zeros(obj.ntot,1);

        %Landau-Lifshitz constants [m/(A s)]: alpha/gamma = 0.02. Taking gamma as the
        %gyromagnetic ratio is the original LL equation, faster than LLG by 1+0.02^2
        obj.gamma = 2.21e5;
        obj.alpha = 4.42e3;

        %solution times
        obj.nt = int32(1000);
        obj.t = linspace(0,1,obj.nt);
        
        obj.nt_explicit = int32(1);
        obj.t_explicit  = 0;
                
        obj.nt_conv = int32(1);
        obj.t_conv = 0;
        
        obj.setTimeDis = int32(10);

        if ~exist('HextFct')
            HextFct = @(t) (t>=0)' * [0,0,0];
        end
        obj.nt_Hext = 10;
        obj = obj.setHext(HextFct, obj.nt_Hext);
        
        %initial magnetization (mx = m0(1:n), my = m(n+1:2n), mz = m(2n+1:3n) with
        %n = no. of elements )
        obj.m0 = zeros(obj.ntot, 3 );
        %x-direction
        obj.theta = pi * rand(obj.ntot,1);
        obj.phi = 2*pi*rand(obj.ntot,1);
        obj.m0(1:obj.ntot) = sin(obj.theta) .* cos(obj.phi);
        obj.m0(obj.ntot+1:2*obj.ntot) = sin(obj.theta) .* sin(obj.phi);
        obj.m0(2*obj.ntot+1:3*obj.ntot) = cos(obj.theta);
        %initial value of the demag threshold is zero, i.e. it is not used
        obj.dem_thres = 0;
        %initial value of the CV is zero, i.e. it is not used
        obj.CV = 0;
        %initial value of the ReturnHall is zero, i.e. the specific fields are not returned
        obj.ReturnHall = int32(0);
        %initial value of the useAvgN is true
        obj.useAvgN = int32(1);
        %set use cuda to default not
        %--- setUseCuda also picks the MEX file that matches, so it has to go through
        %--- the setter: a bare obj.useCuda would leave the solver handle empty
        obj = obj.setUseCuda(false);
		%set use CVODE to default
        obj.useCVODE = int32(0);
		%set use Demag to default
        obj.useDemag = int32(1);
        %set the demag approximation to the default, i.e. use no
        %approximation
        obj = obj.setMicroMagDemagApproximation('none');

        %--- Set the local crystal coordinates to the three Cartesian axis
        obj.CrysAxis = zeros(obj.ntot,3,3);
        obj.CrysAxis(:,1,1) = 1; 
        obj.CrysAxis(:,2,2) = 1;
        obj.CrysAxis(:,3,3) = 1;

         %--- Set the local anisotropy constants to zero
         obj.K0_arr = zeros(obj.ntot,6,3);
 
        %--- Set alpha as function of time
        if ~exist('AlphaFct')
            AlphaFct = @(t) (t>=0)' * 0;
        end
        obj = obj.setAlpha(AlphaFct, 0);
        
        
        %set the default return N behavior
        obj = obj.setReturnNFilename('t');
        obj = obj.setLoadNFilename('t');
        
        
        obj.SaveTheResult = int32(0);
        obj.ShowTheResult = int32(1);

        obj.DirectoryFilename = '';
        obj.ExternalMesh = int32(0) ;
        obj.MeshType = '' ;
        obj.ExternalMeshFileName = '' ;
        obj.DemagTensorFileName = 0 ;

        obj.temperature	 = zeros(obj.ntot,1);
        obj.n_macro	= int32([0 0 0]);
        obj.shiftVec = ([0 0 0]);
        obj.macroShape = [1 1 1];
        obj.sampleShape = [1 1 1];
        obj.exchPBC	= int32([0 0 0]);
        obj.dummy_run = 0;

        obj = obj.setLogDirFilename( 'logs' );
        obj = obj.setTimerLogFilename( 'timing.log' );
        obj = obj.setTraceLogFilename( 'trace.log' );
        obj.window_ena = int32(1);
        obj.window_int = 30.0;
        obj.trace_ena = int32(0);
        obj.timer_ena = int32(0);
        obj.flush_each = int32(1);
        obj.trace_verb = int32(1);

        %Adaptive hysteresis defaults (disabled by default)
        obj.adaptiveHext = int32(0);
        obj.maxHextSteps = int32(1000);
        obj.H_start = [0, 0, 0];
        obj.H_end = [0, 0, 0];
        obj.dH_initial = 1e3;
        obj.dH_min = 1e1;
        obj.dH_max = 1e5;
        %dH_grow and dH_shrink are the per-step limits of the step change: after an accepted
        %field the step is scaled by 0.9*dM_target/dM and clamped to [dH_shrink, dH_grow].
        %dM_min is unused by the step controller and kept for compatibility.
        obj.dH_grow = 2.0;
        obj.dH_shrink = 0.25;
        obj.dM_min = 1e-3;
        obj.dM_target = 1e-2;
        obj.dM_reject = 5e-2;
        obj.switch_refdH = 0.0;
        obj.use_sw_ref = int32(0);

        %Thermal-field RNG seed. Default 0 preserves the previous behaviour.
        obj.rng_seed = int32(0);

        %Energy minimizer defaults
        obj.min_tol = 1e-5;
        obj.min_maxiter = int32(10000);
        obj.min_maxrot = 0.3;
        obj.min_fallback = int32(1);
        obj.min_saddle = int32(2);
        obj.min_pred = int32(1);

        %dip-fmm demagnetization: off, with the defaults of the Fortran type
        obj.use_fmm = int32(0);
        obj.fmm_order = int32(6);
        obj.fmm_depth = int32(4);
        obj.fmm_basis = int32(0);
        obj.fmm_tree = int32(0);
        obj.fmm_cap = int32(32);
        obj.fmm_maxdep = int32(5);
        obj.fmm_root = [0, 0, 0, -1];
        obj.fmm_align = int32(1);

        %the exchange operator is not returned in GridInfo unless asked for
        obj.ret_exch = int32(0);

        %One material, i.e. the harmonic mean everywhere, which is the previous behaviour.
        obj.n_phase = int32(1);
        obj.phase_id = ones(obj.ntot,1);
        obj.A_int = -1;
        obj.dmi_D = 0;
        obj.dmi_n = [0 0 1];
        obj.dmi_D_bulk = 0;
        obj.sot_J = [0 0 0];
        obj.sot_theta = 0;
        obj.sot_xi = 0;
        obj.sot_tF = 0;
        obj.sot_n = [0 0 1];
        obj.sot_profile = [0 1];
        obj.sot_sigma = [0 0 0];
        obj.stt_J = [0 0 0];
        obj.stt_P = 0;
        obj.stt_beta = 0;
        obj.stt_profile = [0 1];
        obj.slonc_J = 0;
        obj.slonc_fixed = [0 0 1];
        obj.slonc_P = 0;
        obj.slonc_lambda = 1;
        obj.slonc_epsp = 0;
        obj.slonc_d = 0;
        obj.slonc_prof = [0 1];

    end
    
    %%Calculates the applied field as a function of time on the time grid
    %%already specified in this instance (obj) of the class given the
    %%function handle fct
    function obj = setHext( obj, fct, t_Hext )
        obj.nt_Hext = int32(length(t_Hext));
        
        obj.Hext = zeros( obj.nt_Hext, 4 );
        obj.Hext(:,1) = t_Hext;
        obj.Hext(:,2:4) = fct( t_Hext );
    end
    
    function obj = setddHext( obj, fct, t_ddHext )
        obj.nt_ddHext = int32(length(t_ddHext));
        
        obj.ddHext = zeros( obj.nt_ddHext, 4 );
        obj.ddHext(:,1) = t_ddHext;
        obj.ddHext(:,2:4) = fct( t_ddHext );
    end
        
    function obj = setTime( obj, t )
        obj.t  = t;
        obj.nt = int32(length(t));
    end
    
    function obj = setConvergenceCheckTime( obj, t_conv )
        obj.t_conv  = t_conv;
        obj.nt_conv = int32(length(t_conv));
    end
    
    function obj = setTimeExplicit( obj, t_explicit )
        obj.t_explicit  = t_explicit;
        obj.nt_explicit = int32( length(t_explicit) );
    end
    
    function obj = setAlpha( obj, fct, t_alpha )
        obj.nt_alpha = int32(length(t_alpha));
       
        obj.alphat = zeros( obj.nt_alpha, 2 );
        obj.alphat(:,1) = t_alpha;
        obj.alphat(:,2) = fct( t_alpha );
    end
    
    function obj = setUseCuda( obj, enabled )
       if enabled
           obj.useCuda = int32(1);
           obj.MagTenseLandauLifshitzSolver_mex = @MagTenseLandauLifshitzSolver_mex;
       else
           obj.useCuda = int32(0);
           obj.MagTenseLandauLifshitzSolver_mex = @MagTenseLandauLifshitzSolverNoCUDA_mex;
       end
    end
    
    function obj = setReturnExchangeMatrix( obj, enabled )
    % Return the exchange operator that MagTense built in GridInfo (ExchMat_r, ExchMat_c,
    % ExchMat_v, ExchMat_nr, ExchMat_nc), e.g. to pass it to a later run with
    % setExchangeMatrixCOO. Off by default.
        if enabled
           obj.ret_exch = int32(1);
        else
           obj.ret_exch = int32(0);
        end
    end

    function obj = setUseDipFmm( obj, enabled )
    % Evaluate the demagnetization field with dip-fmm instead of the dense tensor. The
    % settings are the fmm_* properties; on the GPU when useCuda is set.
        if enabled
           obj.use_fmm = int32(1);
        else
           obj.use_fmm = int32(0);
        end
    end

    function root = getDipFmmRoot( obj )
    % The root cube [centre x, y, z, half-width] in m that struct() hands to dip-fmm; a
    % half-width <= 0 means none, and dip-fmm then encloses the tiles itself.
    %
    % A fmm_root with a positive half-width is used as given. Otherwise, with
    % fmm_align, the aligned root of alignedDipFmmRoot; without it, the bounding cube of
    % the tiles for an adaptive tree and none for the uniform tree. A tetrahedron mesh has
    % no lattice to align with and never gets one.
        root = double(obj.fmm_root(:)');
        if numel(root) ~= 4
            error('DefaultMicroMagProblem:dipFmmRoot', ...
                  'fmm_root has to be [centre x, y, z, half-width]');
        end
        if root(4) > 0 || obj.grid_type == 2
            return
        end
        if obj.fmm_align
            root = obj.alignedDipFmmRoot();
        elseif obj.fmm_tree ~= 0
            [low, high] = obj.dipFmmCellExtent();
            root = [0.5*(low + high), 0.5*max(high - low)];
        end
    end

    function root = alignedDipFmmRoot( obj )
    % A root cube whose leaves hold whole cells: its lower corner is that of the tiles and
    % its side is a multiple of the smallest length every cell side divides. For the uniform
    % tree the leaf at fmm_depth is ceil(extent / 2^depth) such units, for an adaptive
    % tree the side is the next power of two of them.
        [low, high, h] = obj.dipFmmCellExtent();
        [unit, found] = DefaultMicroMagProblem.commonUnit(h);
        if ~found
            warning('DefaultMicroMagProblem:dipFmmAlign', ...
                    ['the cell sides have no common multiple: the dip-fmm root cannot ' ...
                     'align the leaves with the cells along every axis']);
        end
        n_units = max(high - low)/unit;
        if obj.fmm_tree == 0
            n_leaves = 2^double(obj.fmm_depth);
            side = unit*ceil(n_units/n_leaves - 1e-9)*n_leaves;
        else
            side = unit*2^ceil(log2(max(n_units, 1)) - 1e-9);
        end
        root = [low + 0.5*side, 0.5*side];
    end

    function [obj, info] = setSOTSurfaceCurrent( obj, J, n, t_F, tol )
    % Spin-orbit torque from a heavy metal on one flat surface of the magnet: sets sot_J, sot_n
    % and sot_tF so that only the tiles at that surface feel the torque, and so that the torque
    % per unit area of the interface is hbar sot_theta |J| / (2 e) whatever the mesh.
    %
    % The interface is the plane surface of the grid facing -n (n points from the heavy metal
    % into the magnet): the first layer of a uniform grid, the prisms with a face in that plane,
    % the tetrahedra with a face in it. Tile i with interface area A_i and volume V_i gets
    % J_i = J t_F A_i / V_i. On a layer of equal prisms of thickness h and with the default
    % t_F = h that is J itself; a tetrahedron standing on the interface gets three times the J of
    % a prism of its height, because it has a third of the volume per area.
    %
    % A torque spread evenly through a film needs no helper: sot_J = J and sot_tF the thickness
    % of the film.
    %
    % J    current density in the heavy metal [A/m^2], one vector, in the plane of the interface
    % n    normal from the heavy metal into the magnet, default [0 0 1]; a uniform grid and a
    %      prism grid need it along a coordinate axis
    % t_F  thickness [m] the torque is referred to (sot_tF); default (or []): the mean thickness
    %      of the layer of interface tiles, their volume divided by the interface area
    % tol  a face is in the interface plane when it is within tol times the tile size (prisms)
    %      or the extent of the mesh (tetrahedra) of it; default 1e-6
    %
    % info has the fields cells (number of interface tiles), area (interface area [m^2]), t_F
    % and effective_thickness = sum_i |J_i| V_i / (|J| area), which equals t_F.
        if nargin < 3 || isempty(n), n = [0 0 1]; end
        if nargin < 4, t_F = []; end
        if nargin < 5, tol = 1e-6; end
        J = double(J(:)');
        n = double(n(:)');
        if ~(norm(n) > 0)
            error('DefaultMicroMagProblem:sotSurface', 'n is zero');
        end
        n = n / norm(n);
        if ~(norm(cross(n, J)) > 0)
            error('DefaultMicroMagProblem:sotSurface', 'J has no component in the plane of the interface');
        end

        if obj.grid_type == 2
            nod = double(obj.grid_nod);                 % 3 x M
            ele = double(obj.grid_ele(1:4,:));          % 4 x N, 1-based
            P = reshape(nod(:, ele), 3, 4, []);
            v1 = squeeze(P(:,2,:) - P(:,1,:));
            v2 = squeeze(P(:,3,:) - P(:,1,:));
            v3 = squeeze(P(:,4,:) - P(:,1,:));
            vol = abs(dot(v1, cross(v2, v3, 1), 1))' / 6;
            d = n * nod;
            on = d - min(d) < tol * norm(max(nod, [], 2) - min(nod, [], 2));
            on = on(ele);                               % 4 x N
            area = zeros(size(vol));
            for i = find(sum(on, 1) == 3)
                q = P(:, on(:,i), i);
                area(i) = 0.5 * norm(cross(q(:,2) - q(:,1), q(:,3) - q(:,1)));
            end
        else
            [~, axis] = max(abs(n));
            if abs(abs(n(axis)) - 1) > 1e-9
                error('DefaultMicroMagProblem:sotSurface', ...
                      'n has to be along a coordinate axis on a uniform or a prism grid');
            end
            if obj.grid_type == 3
                cen = double(obj.grid_pts);
                abc = double(obj.grid_abc);
                vol = prod(abc, 2);
                low = sign(n(axis)) * cen(:,axis) - 0.5 * abc(:,axis);
                at = low - min(low) < tol * min(abc(:,axis));
                area = at .* vol ./ abc(:,axis);
            else
                res = double(obj.grid_n(:)');
                h = double(obj.grid_L(:)') ./ res;
                % tile index along each axis, in the order of the solver (x runs fastest)
                [ix, iy, iz] = ind2sub(res, (1:prod(res))');
                idx = [ix, iy, iz];
                if n(axis) > 0, first = 1; else, first = res(axis); end
                at = idx(:,axis) == first;
                vol = prod(h) * ones(prod(res), 1);
                area = at * prod(h) / h(axis);
            end
        end

        at = area > 0;
        if ~any(at)
            error('DefaultMicroMagProblem:sotSurface', 'no tile has a face in the interface plane');
        end
        if isempty(t_F)
            t_F = sum(vol(at)) / sum(area);
        end
        scale = zeros(size(vol));
        scale(at) = t_F * area(at) ./ vol(at);
        obj.sot_J = scale * J;
        obj.sot_n = n;
        obj.sot_tF = t_F;
        info = struct('cells', nnz(at), 'area', sum(area), 't_F', t_F, ...
                      'effective_thickness', sum(scale .* vol) / sum(area));
    end

    function [low, high, h] = dipFmmCellExtent( obj )
    % Lower corner, upper corner and cell (finest tile) side lengths of the grid in m
        if obj.grid_type == 3
            pts = double(obj.grid_pts);
            abc = double(obj.grid_abc);
            low = min(pts - 0.5*abc, [], 1);
            high = max(pts + 0.5*abc, [], 1);
            h = min(abc, [], 1);
        else
            L = double(obj.grid_L(:)');
            low = -0.5*L;
            high = 0.5*L;
            h = L./double(obj.grid_n(:)');
        end
    end

    function obj = setUseCVODE( obj, enabled )
       if enabled
           obj.useCVODE = int32(1);
       else
           obj.useCVODE = int32(0);
       end
    end

    function obj = setUseDemag( obj, enabled )
       if enabled
           obj.useDemag = int32(1);
       else
           obj.useDemag = int32(0);
       end
    end
    
    function obj = setLoadNFilename( obj, filename )
        obj.N_load = int32(length(filename));
        obj.N_file_in = filename;
    end
    
    function obj = setReturnNFilename( obj, filename )
        obj.N_ret = int32(length(filename));
        obj.N_file_out = filename;
    end

    function obj = setLogDirFilename( obj, filename )
        obj.N_log_dir = int32(length(filename));
        obj.log_dir = filename;
    end

    function obj = setTimerLogFilename( obj, filename )
        obj.N_timer_log = int32(length(filename));
        obj.timer_log = filename;
    end

    function obj = setTraceLogFilename( obj, filename )
        obj.N_trace_log = int32(length(filename));
        obj.trace_log = filename;
    end
    
    function obj = setSaveTheResult( obj, enabled )
       if enabled
           obj.SaveTheResult = int32(1);
       else
           obj.SaveTheResult = int32(0);
       end
    end
    
    function obj = setShowTheResult( obj, enabled )
       if enabled
           obj.ShowTheResult = int32(1);
       else
           obj.ShowTheResult = int32(0);
       end
    end
    
    function obj = setSolverType( obj, type_var )
        switch type_var
            case 'UseImplicitSolver'
                obj.SolverType = 1;
            case 'UseImplicitStepsSolver'
                obj.SolverType = 2;
            case 'UseExplicitSolver'
                obj.SolverType = 3;
            case 'UseDynamicSolver'
                obj.SolverType = 4;
        end
    end

    function obj = setExchangeMatrixCOO( obj, nrows, ncols, rows, cols, values )
    % Pass the Exchange matrix to Fortran in COO format
        obj = obj.setMicroMagpassExch( true );
        obj.exch_nrow = int32(nrows);
        obj.exch_ncol = int32(ncols);
        obj.exch_nval = int32(numel(rows));
        obj.exch_val  = double(values);
        obj.exch_rows = int32(rows);
        obj.exch_cols  = int32(cols);
    end

    function obj = setMicroMagDemagApproximation( obj, type_var )

        switch type_var
            case 'none'
                %no approximation applied to the demag tensor
                obj.dem_appr = int32(1);
            case 'threshold'
                %cut-off all values below threshold and make the matrix sparse
                obj.dem_appr = int32(2);
            case 'fft_thres'
                %apply the threshold in fourier-space through:
                % NP = FT * N * IFT
                % NP(NP<threshold) = 0
                % NP = sparse(NP)
                %H = IFT ( NP * FT * M )
                %with FT = fft( eye(n,n) ) and IFT = ifft( eye(n,n) )
                obj.dem_appr = int32(3);
            case 'threshold_fraction'
                %cut-off all values below a certain fraction specified by threshold and make the matrix sparse
                obj.dem_appr = int32(4);
            case 'fft_threshold_fraction'
                %cut-off all values below a certain fraction specified by threshold and make the matrix sparse
                obj.dem_appr = int32(5);
            case 'convolution'
                %use FFT convolution with the cell-averaged (Newell) demag tensor,
                %from its asymptotic expansion beyond about 10 cells
                %uniform grid, or an unstructured prism grid that is a voxelised solid (all cells
                %the same axis-aligned box, centres on one lattice of that cell size); no dense
                %tensor, no n_macro copies. Reduces memory usage and time.
                %With CUDA the convolution runs on the GPU (cuFFT, single precision).
                obj.dem_appr = int32(6);
            otherwise
                error('Chosen demag approximation does not exist');
        end
    end

    function obj = setMicroMagProblemMode( obj, type_var )
    % Set the problem mode
        switch type_var
            case 'new'
                obj.ProblemMod = int32(1);
            case 'old'
                obj.ProblemMod = int32(2);
        end
    end

    function obj = setMicroMagGridType( obj, type_var )
    % maps the grid type from name to internal int value

        switch type_var
            case 'uniform'
                obj.grid_type = int32(1);
            case 'tetrahedron'
                obj.grid_type = int32(2);
            case 'unstructuredPrisms'
                obj.grid_type = int32(3);
        end
    end

    function obj = setMicroMagGridTetrahedron( obj, nodes, elements )
    % Set up a tetrahedral grid from a mesh, i.e. its nodes and its connectivity
    %
    % This is the tetrahedral counterpart of setting grid_pts and grid_abc for a grid of
    % unstructured prisms: the mesh is all that has to be given, and MagTense analyses it and
    % builds the exchange operator itself. Do not call setExchangeMatrixSparse or
    % setExchangeMatrixCOO afterwards - those switch on passExch, which tells MagTense that the
    % exchange operator is supplied from the outside and makes it skip the mesh analysis.
    %
    % nodes is 3 x M, or M x 3, holding the coordinates of the mesh nodes.
    % elements is 4 x N, or N x 4, holding the four corner nodes of each tetrahedron, 1-based.
    % A mesh from the PDE Toolbox is passed straight through as
    %   problem = problem.setMicroMagGridTetrahedron(model.Mesh.Nodes, model.Mesh.Elements);
    % including a quadratic one, of which only the corner nodes are used.
    %
    % The element centres are computed here, so that grid_pts cannot fall out of step with the
    % mesh it is supposed to describe.

        % Both arrays are accepted either way round, since getting them transposed is a silent
        % error rather than a loud one: only the orientation that cannot be told apart is
        % rejected
        if size(nodes,1) ~= 3 && size(nodes,2) == 3
            nodes = nodes';
        end
        if size(nodes,1) ~= 3
            error('DefaultMicroMagProblem:nodeShape', ...
                  'nodes has to be 3 x M or M x 3, but it is %d x %d', size(nodes,1), size(nodes,2));
        end
        if size(elements,1) ~= 4 && size(elements,2) == 4
            elements = elements';
        end
        if size(elements,1) < 4
            error('DefaultMicroMagProblem:elementShape', ...
                  'elements has to be 4 x N or N x 4, but it is %d x %d', ...
                  size(elements,1), size(elements,2));
        end
        elements = elements(1:4,:);   % A quadratic mesh is used as its linear counterpart

        if min(elements(:)) < 1 || max(elements(:)) > size(nodes,2)
            error('DefaultMicroMagProblem:connectivityRange', ...
                  'the connectivity refers to nodes outside the node array, and has to be 1-based');
        end
        if size(elements,2) ~= obj.ntot
            error('DefaultMicroMagProblem:elementCount', ...
                  'the mesh has %d elements but the problem was created for %d tiles', ...
                  size(elements,2), obj.ntot);
        end

        obj = obj.setMicroMagGridType('tetrahedron');
        obj.grid_nod  = double(nodes);
        obj.grid_ele  = int32(elements);
        obj.grid_nnod = int32(size(nodes,2));

        % The centre of each tetrahedron, which is the point MagTense places the tile at
        obj.grid_pts = squeeze(mean(reshape(nodes(:, elements(:))', [4, size(elements,2), 3]), 1));
        if size(elements,2) == 1
            obj.grid_pts = obj.grid_pts(:)';
        end
    end

    function obj = setMicroMagSolver( obj, type_var  )
    %the following maps from naming to internal (fortran) representation of the solver type
        
    %'Dynamic': one time-varying applied field, the LL equation integrated in time.
    %'Explicit': the equilibrium at each of a list of constant fields, found by the energy
    %   minimizer. The minimizer cannot include the thermal field, so a finite temperature
    %   in any cell is an error (checked in struct(), just before the Fortran call).
    %'ExplicitLL': the equilibrium at each constant field found by integrating the LL
    %   equation over the time window, which is what 'Explicit' did before the minimizer
    %   became its default. Use it for thermal runs.
        switch type_var
            case 'Explicit'
                obj.solver = int32(3);
            case 'ExplicitLL'
                obj.solver = int32(1);
            case 'Dynamic'
                obj.solver = int32(2);
            otherwise
                error('Unknown solver type ''%s''. Use ''Explicit'', ''ExplicitLL'' or ''Dynamic''.', type_var);
        end
            
    end

    function obj = setMicroMagExchMethod( obj, type_var  )
    %the following maps from naming to internal (fortran) representation of the exchange calculation type
        
        switch type_var
            case 'DirectLaplacianNeumann'
                obj.exch_meth = int32(1);
            case 'GGNeumann'
                obj.exch_meth = int32(2);
            case 'CellHessian'
                obj.exch_meth = int32(3);
            case 'Sushi'
                %symmetric, energy based operator (SUSHI-g), the default; the one the DMI
                %needs on an unstructured grid. The interface exchange A_int is the stiffness of
                %the bond between tiles of the two materials, as with the other operators.
                obj.exch_meth = int32(4);
            otherwise
                error('Unknown exchange method ''%s''. Use ''DirectLaplacianNeumann'', ''GGNeumann'', ''CellHessian'' or ''Sushi''.', type_var);
        end
            
    end

    function obj = setMicroMagExchInterpn( obj, type_var  )
    %the following maps from naming to internal (fortran) representation of the exchange interpolation type
        
        switch type_var
            case 'Extended'
                obj.exch_intpn = int32(1);
            case 'Compact'
                obj.exch_intpn = int32(2);
        end
            
    end

    function obj = setMicroMagpassExch( obj, enabled )
    % maps the grid type from name to internal int value
        
        if enabled
           obj.passExch = int32(1);
        else
           obj.passExch = int32(0);
        end
    end
    
    %Override struct function for a final check before handing to Fortran
    function obj2 = struct(obj)
        if length(obj.Ms)==1 % Check if Ms is vectorized
            obj.Ms=obj.Ms*ones(obj.ntot,1);
        end
        if length(obj.K0)==1 % Check if K0 is vectorized
            obj.K0=obj.K0*ones(obj.ntot,1);
        end
        if length(obj.A0)==1 % Check if A0 is vectorized
            obj.A0=obj.A0*ones(obj.ntot,1);
        end
        if length(obj.K1)==1 % Check if K1 is vectorized
            obj.K1=obj.K1*ones(obj.ntot,1);
        end
        if length(obj.K2)==1 % Check if K2 is vectorized
            obj.K2=obj.K2*ones(obj.ntot,1);
        end
        mnorm=vecnorm(obj.m0,2,2); % Check if input array is normalized
        normcondfail=abs(mnorm-ones(obj.ntot,1)) >= obj.tol;
        if any(normcondfail)
            % Rows of zero length have no direction to normalise to. Dividing them
            % would produce NaN, so they are reported and then left alone -- the
            % previous version only reported them when *every* failing row was zero,
            % and otherwise divided the whole array, NaN-ing the zero rows.
            zerorow = (mnorm == 0);
            if any(zerorow)
                warning('Zero magnetization in initial array')
            end
            if any(normcondfail & ~zerorow)
                warning('Initial array not normalized -- Normalizing')
                obj.m0(~zerorow,:) = obj.m0(~zerorow,:)./mnorm(~zerorow);
            end
        end
        if obj.solver == 3 && any(obj.temperature(:) > 0)
            error(['The ''Explicit'' solver uses the energy minimizer, which cannot include ' ...
                   'the thermal field, but the temperature is above zero. Use ' ...
                   'setMicroMagSolver(''ExplicitLL'') to relax by integrating the ' ...
                   'Landau-Lifshitz equation instead.']);
        end
        if obj.use_fmm
            %The root is resolved here, once the grid is final, and handed over as doubles
            obj.fmm_root = obj.getDipFmmRoot();
        end
        if (obj.useDemag) && ~obj.use_fmm
           disp(['The demag tensor will require around ' num2str(((3*numel(obj.m0)*(3*numel(obj.m0) + 1)/2))*4/(2^30)) ' Gb'])
        end
        warning('off','MATLAB:structOnObject')
        obj2=builtin('struct',obj); % Actual struct conversion
        warning('on','MATLAB:structOnObject')
    end
    
end

methods (Static)
    function [v,c,rs,re] = convertToCSR(B)
        [c,r,v] = find(B');
        dr = diff(r);
        rtmp = repelem(find(dr > 0)+1,dr(dr>0));
        rs = [1; rtmp];
        re = [rtmp; length(r)+1];
    end

    function [unit, found] = commonUnit(h)
    % Smallest length that is a whole multiple of every side length in h (up to 64 times
    % the largest), and whether one was found; otherwise the largest side.
        hmax = max(h);
        for k = 1:64
            unit = k*hmax;
            q = unit./h;
            if all(abs(q - round(q)) < 1e-6*q)
                found = true;
                return
            end
        end
        unit = hmax;
        found = false;
    end
end
end
