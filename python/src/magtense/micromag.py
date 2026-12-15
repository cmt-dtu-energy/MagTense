import shutil
import warnings
from collections.abc import Callable

import numpy as np

# magtense.lib registers the folders of the DLLs the extension needs (Windows)
from magtense.lib import magtensesource


class MicromagProblem:
    """
    Micromagnetic problem using the Fortran implementation of MagTense.

    Notes:
        All inputs are given in SI units. Magnetisation and field strengths are in A/m rather than T.

    Args:
        grid_type: Currently supports 'uniform', 'tetrahedron' and 'unstructuredPrisms'.
            If 'uniform', grid is inferred from res and grid_L.
            If 'tetrahedron', grid is specified by grid_pts, grid_nnod, grid_nod and grid_ele.
            If 'unstructuredPrisms', grid is specified by grid_pts and grid_abc.
        res: Resolution of grid, i.e. number of micromagnetic tiles along x, y and z.
        grid_L: Spatial extension of simulated domain along x, y and z.
        grid_nnod: Number of nodes in the tetrahedron mesh
        grid_pts: xyz coordinates of micromagnetic tiles. For a tetrahedral grid it defaults to
            the element centres derived from grid_nod and grid_ele
        grid_abc: sidelengths of prism tiles
        grid_nod: xyz coordinates of the nodes of a tetrahedral mesh, one node per row
        grid_ele: the four corner nodes of each tetrahedron, 1-based, shape (4, ntot)
        prob_mode:
        solver: Options are 'dynamic', 'explicit' and 'explicit_ll'.
            If solver = 'dynamic', a single time-varying magnetic field is constructed and the
            Landau-Lifshitz equation is integrated in time.
            If solver = 'explicit', the equilibrium configuration is computed at several constant
            fields, each found by the energy minimizer (steepest descent on the sphere with
            Barzilai-Borwein steps). The minimizer has no notion of a stochastic field, so a
            finite temperature T in any cell is an error; use 'explicit_ll' for thermal runs.
            If solver = 'explicit_ll', the equilibrium at each constant field is found by
            integrating the Landau-Lifshitz equation in time, which was the behaviour of
            'explicit' before the minimizer became the default.
            See documentation under run_simulation for details.
        hysteresis_solver: External-field stepping mode. Options are 'static'
            and 'adaptive'. The default 'static' mode preserves the predefined
            field sequence used by existing simulations.
        A0: Exchange stiffness constant [J/m].
        Ms: Saturation magnetization [A/m].
        K0: Uniaxial anisotropy constant [J/m^3], used together with u_ea.
            Mutually exclusive with K1, K2 and K0_arr.
        K1, K2: Cubic anisotropy constants [J/m^3], used together with CrysAxis.
        K0_arr: General anisotropy expansion [J/m^3], an (ntot, 6, 3) array.
        CrysAxis: Local crystal coordinate system, an (ntot, 3, 3) array.
        alpha: Damping constant of the Landau-Lifshitz equation
               dm/dt = -gamma m x H - alpha m x (m x H) [m/(A*s)]. For a Gilbert damping
               alpha_G and gyromagnetic ratio gamma0: alpha_G * gamma0 / (1 + alpha_G**2).
        T: Temperature [K] ('temp' in fortran part)
        gamma: Precession constant of the same equation [m/(A*s)]. For LLG parameters:
               gamma0 / (1 + alpha_G**2), so alpha / gamma = alpha_G.
        nt_conv:
        conv_tol: The convergence tolerance, which is the maximum change in
                  magnetization between two timesteps.
        tol: Relative tolerance for the Fortran ODE solver.
        thres: Fortran ODE solver, when a solution component Y(L) is less in
               magnitude than thres_value its set to zero.
        setTimeDis:
        dem_thres: Initial value of the demag threshold is zero, i.e. it is not used.
        demag_approx: How the demagnetization field is computed. None uses the dense tensor.
               'convolution' uses an FFT convolution with the cell-averaged (Newell) demag tensor,
               from its asymptotic expansion beyond about 10 cells (no loss of digits on large grids).
               Takes a uniform grid, or an 'unstructuredPrisms' grid that is a voxelised solid: all
               cells the same axis-aligned box (grid_abc equal to 1e-9) with centres on one lattice of
               that cell size (to 1e-6 of a cell); the field is then the convolution over the bounding
               box with the empty sites left out. No tetrahedra, graded prisms or n_macro copies.
               Reduces memory usage and time.
               With cuda=True the convolution runs on the GPU (cuFFT, single precision).
        exch_presize: Room reserved for returning the exchange matrix that MagTense built, as
            entries per cell: the matrix is returned in COO form (rows, columns, values) when
            this is given, and has at most exch_presize * ntot entries (a uniform grid needs 7,
            see exch_meth for unstructured grids). The default None returns an empty matrix,
            which saves about 300 bytes per cell (the copy kept in the solver and the three
            output arrays).
        save_m: Which magnetization states are returned (and held in memory, twice, while the
            solver runs): 'all' (default) every output time of every applied field, shape
            (nt, ntot, nt_h_ext, 3); 'final' the last output time of every applied field,
            (1, ntot, nt_h_ext, 3); 'last' only the last output time of the last applied field,
            (1, ntot, 1, 3). Each state costs 24 bytes per cell in the solver and again in the
            returned array, and an adaptive hysteresis run reserves max_steps + 1 fields, so
            'last' is the choice for large grids; the hysteresis loop is then in ``M_avg``.
            usereturnhall needs 'all' and overrides this.
        exch_nval: Number of values in the exchange operator matrix.
        exch_nrow: Number of rows in the exchange operator matrix.
        exch_meth: Exchange operator of an unstructured grid ('tetrahedron', 'unstructuredPrisms').
            The default there is 'sushi', described below.
            'cellhessian' fits a quadratic around every cell centroid over
            its neighbours (cells sharing a node, or touching prisms) and takes the trace of the
            fitted Hessian; free surfaces are imposed in the fit, periodic coupling only along
            exchPBC. It is consistent on irregular, graded and refined meshes. The previous
            face-based 'directlaplacianneumann' and 'ggneumann' remain selectable; they are only
            consistent on regular axis-aligned grids. A uniform grid always uses its own
            finite-difference stencil. exch_weigh applies to 'directlaplacianneumann' only.
            The cell Hessian stencils hold ~15-150 cells, so exch_presize must be raised (e.g.
            to 256) when the exchange matrix is to be returned.
            'sushi' is the symmetric, energy-based operator (SUSHI-g): the matrix is -V^-1 K with
            K symmetric positive semidefinite, so the exchange field is exactly -dE/dm, the
            exchange energy is conserved without damping and decreases with damping, and on a
            uniform prism grid it is the standard 7-point Laplacian. Its solution error is
            second order and below that of 'cellhessian' on all meshes tested; its pointwise
            residual does not converge on irregular meshes (as for finite volumes in general).
            Free surfaces are natural (homogeneous Neumann), periodic only along exchPBC; every
            cell uses its own A, and an interface exchange A_int (set_interface_exchange) is the
            stiffness of the bond between cells of the two materials, as with the other
            operators (0 decouples them exactly). ~30-60 entries per row on tetrahedra, ~10-60
            on prisms. It is the operator the DMI needs.
        filename:
        cuda: Optional GPU support via CUDA.
        cvode:
        N_ave:
        t_alpha:
        alpha_fct:
        n_macro: How many copies of the simulated domain to have along x, y and z to represent the macrogeometry
        shiftVec: How far to shift domain copies along x, y and z when constructing the macrogeometry,
            i.e. the period. Equal to grid_L for a gapless periodic medium (the full length n*dx, not
            the (n-1)*dx between the centres of the end cells); larger for separated particles.
            A value smaller than grid_L along a direction with copies is rejected.
        macroShape: Sidelengths of a prism representing the shape of the macrogeometry.
        sampleShape: Sidelengths of a prism representing the sample shape.
        use_cdfmm: Use dip-fmm instead of the regular dense demagnetisation
            calculation. Supported for uniform grids and for grids of axis-aligned
            prisms ('unstructuredPrisms', e.g. octree-refined meshes), where every
            tile passes its own grid_abc side lengths.
            Backend selection follows MagTense: CUDA requires both a
            CUDA-enabled build and ``cuda=True``; otherwise dip-fmm prefers
            oneMKL and falls back to portable CPU execution.
        cdfmm_order: Expansion order used by dip-fmm.
        cdfmm_depth: Fixed octree depth used by dip-fmm's uniform tree.
        cdfmm_basis: Expansion basis, either ``"spherical"`` or ``"cartesian"``.
        cdfmm_tree: ``"uniform"`` (fixed depth ``cdfmm_depth``) or ``"adaptive"`` (a box is
            split while it holds more than ``cdfmm_capacity`` tiles, at most
            ``cdfmm_max_depth`` levels). On a graded mesh the uniform tree must be shallow
            enough that its leaves contain the largest tile; dip-fmm warns otherwise.
            With a root (given or aligned) ``"uniform"`` is built by the adaptive builder with
            capacity 1, so a box holding a single tile is not split further: on a graded mesh
            its large tiles get leaves of their own size. ``"uniform_strict"`` splits every
            occupied box down to ``cdfmm_depth`` (adaptive builder, capacity 0), so large tiles
            sit in depth-``cdfmm_depth`` leaves by their centre; it needs a dip-fmm that
            accepts capacity 0. ``"adaptive_target"`` is the adaptive tree with dip-fmm's target
            split rule: ``cdfmm_capacity`` is the occupancy to aim for, and a box above it is split
            only if its octants are, weighted by their tile counts, closer to it (|ln(n/target)|);
            it needs a dip-fmm with the ``_split`` adaptive entry points.
        cdfmm_capacity: Adaptive tree: maximum number of tiles per leaf before a split
            (``"adaptive_target"``: the target number of tiles per leaf).
        cdfmm_max_depth: Adaptive tree: deepest level, 0 to 8.
        cdfmm_root: Root cube as (centre x, y, z, half-width) [m]. ``None`` lets MagTense choose
            it (see ``cdfmm_align``). A given root is used as it is, for either tree.
        cdfmm_align: With ``cdfmm_root=None``, choose a root on which every leaf holds whole
            cells, so that no cell sticks out of its leaf box (a cell that does breaks the
            far-field assumption and costs accuracy; dip-fmm warns about it). The root is
            anchored at the lower corner of the cells; its unit is the smallest common
            multiple of the cell (or finest tile) side lengths, so cells that are not cubes
            are aligned along every axis (a warning is given if the sides have no common
            multiple). Uniform tree: the leaf at ``cdfmm_depth`` is ceil(extent / 2**depth)
            units, e.g. 3 cells of an 80-cell grid at depth 5. Adaptive tree: the root is a
            power of two times the unit. ``False`` keeps the previous behaviour: the bounding
            box of a uniform grid (dip-fmm's original uniform-cuboid plan) and the bounding
            cube of the tiles for the adaptive tree.
        dmi_D: Interfacial Dzyaloshinskii-Moriya constant [J/m^2], one value for all cells or
            an array with one value per cell (materials with different D, D = 0 included); 0
            (default) disables the term. Energy density D [(m.n) div m - (m.grad)(m.n)] with
            n = dmi_n, the convention of mumax3. Needs a uniform grid, or an unstructured grid
            ('tetrahedron', 'unstructuredPrisms') with exch_meth='sushi'. The DMI field is part of the returned
            exchange field; the DMI energy is returned on its own as E_out[..., 4].
        dmi_n: Interface normal of the interfacial DMI, default [0, 0, 1].
        dmi_D_bulk: Bulk Dzyaloshinskii-Moriya constant [J/m^2], one value or one per cell; 0
            (default) disables the term. Energy density D m . curl m. Same requirements and
            outputs as dmi_D; the two can be combined.
        sot_J: Spin-orbit torque: current density [A/m^2] in the heavy metal next to each cell,
            one vector for all cells or an array (ntot, 3); cells with J = 0 feel no torque.
            The torque enters as the field H_D (m x sigma) + sot_xi H_D sigma with
            H_D = hbar sot_theta |J| / (2 e mu0 Ms sot_tF) and sigma = sot_n x J / |J|: the
            damping-like term turns m towards sigma for sot_theta > 0. Not the gradient of an
            energy, so it is not in the returned fields or energies, and solver='explicit'
            (the energy minimizer) refuses it; use 'dynamic' or 'explicit_ll'.
            set_sot_surface_current puts the current on the cells of one surface only.
        sot_theta: Spin Hall angle; 0 (default) disables the torque.
        sot_xi: Field-like torque as a fraction of the damping-like one, default 0.
        sot_tF: Thickness [m] of the ferromagnetic layer the torque is spread over.
        sot_n: Unit normal from the heavy metal into the ferromagnet, default [0, 0, 1].
        sot_profile: Array (nt, 2) of time [s] and a factor on sot_J, interpolated linearly by
            the dynamic solver; None (default) is a constant factor 1.
        sot_sigma: Optional spin polarisation, one vector for all cells or an array (ntot, 3).
            When given, sigma = sot_sigma / |sot_sigma| and H_D uses |sot_J| only: sot_n and the
            direction of sot_J are not used. This follows any sign convention of the literature
            directly. None (default) keeps sigma = sot_n x J / |J|. A cell with a current and a
            zero sot_sigma stops the solver.
        stt_J: Zhang-Li spin-transfer torque: current density [A/m^2] flowing in each cell of the
            ferromagnet, one vector for all cells or an array (ntot, 3). In the Gilbert form of
            the equation of motion the torque is -(u . grad) m + stt_beta m x (u . grad) m with
            u = -stt_P mu_B J / (e Ms (1 + stt_beta^2)), e > 0: u is along the electron flow,
            opposite to J, and a domain wall moves along u. Works on all grid types and with any
            exchange operator. Not the gradient of an energy, so it is not in the returned
            fields or energies, and solver='explicit' (the energy minimizer) refuses it; use
            'dynamic' or 'explicit_ll'. Needs gamma > 0.
        stt_P: Spin polarization of the current; 0 (default) disables the torque.
        stt_beta: Non-adiabaticity beta, default 0.
        stt_profile: Array (nt, 2) of time [s] and a factor on stt_J, interpolated linearly by
            the dynamic solver; None (default) is a constant factor 1.
        slonc_J: Slonczewski spin-transfer torque: current density [A/m^2] flowing through the
            layers of a spin valve or tunnel junction, one value for all cells or one per cell.
            Positive when electrons flow from the fixed layer into the free layer, which turns
            m towards slonc_fixed. In the Gilbert form of the equation of motion the torque is
            gamma0 b_J [eps m x (p x m) + slonc_epsp p x m], b_J = hbar J / (e mu0 Ms slonc_d),
            eps = slonc_P L^2 / ((L^2 + 1) + (L^2 - 1) m . p), L = slonc_lambda, the torque of
            mumax3 (J_z > 0 with the fixed layer on top). Not the gradient of an energy, so it
            is not in the returned fields or energies, and solver='explicit' (the energy
            minimizer) refuses it; use 'dynamic' or 'explicit_ll'.
        slonc_fixed: Magnetization direction p of the fixed layer, one vector or an array
            (ntot, 3); normalised by the solver.
        slonc_P: Spin polarization P; 0 (default) disables the torque.
        slonc_lambda: Slonczewski asymmetry parameter Lambda > 0, default 1 (no dependence on
            the angle between m and p).
        slonc_epsp: Secondary spin-torque parameter eps' (field-like torque), default 0.
        slonc_d: Thickness [m] of the free layer; required with the torque.
        slonc_prof: Array (nt, 2) of time [s] and a factor on slonc_J, interpolated linearly by
            the dynamic solver; None (default) is a constant factor 1.
        min_tol: Minimizer convergence criterion: the largest torque max_i |m_i x H_i| over the
            cells, divided by max(Ms), must fall below this.
        min_maxiter: Iteration cap of one minimizer descent, extended up to four times while
            the energy is still falling.
        min_maxrot: Largest rotation of any cell in one minimizer iteration [rad].
        min_fallback: If True, a minimizer that stalls, or hits min_maxiter without progress,
            falls back to the Landau-Lifshitz time integration over the requested time window
            and restarts.
        min_saddle_check: 1 or True: a converged state is nudged by a small random
            rotation and relaxed again, so that a saddle point - which a symmetric starting
            state such as the canonical vortex sits on - is not mistaken for a minimum.
            2 (default): the lowest eigenvalue of the energy Hessian is computed instead (Lanczos with
            matrix-free products, one field evaluation each); a negative value marks a saddle
            and the state is pushed along the eigenvector and relaxed again. The eigenvalue is
            returned in min_eig. 0 or False: the converged state is accepted as it is.
        min_predictor: If True (default), the minimizer at each applied field starts from the secant
            extrapolation of the two previous equilibria instead of from the previous one, and
            takes its first step with the step length the previous field ended with. Costs
            nothing; the extrapolation is skipped automatically across a switching event.
        min_stall_window: Stall exit of the minimizer (0, default: off). A descent whose best
            torque is within min_stall_mult * min_tol but has not fallen by 10 % in this many
            iterations is stuck there: its best state is accepted (min_status 4) instead of
            running on to min_maxiter and the fallback. Above the band nothing changes.
        min_stall_mult: Band of the stall exit, as a multiple of min_tol (default 2).
        min_stall_dH_factor: Adaptive hysteresis: after a field accepted while stuck (min_status
            4), the next field step is at most this factor times the one just taken (default 0.5).
        min_precond: If True, the minimizer's steps are preconditioned per cell: each cell steps
            in proportion to the inverse square root of its own curvature (exchange diagonal,
            anisotropy, applied field, Ms), so that a few stiff small cells no longer set the
            step of all others (the full inverse stalls with the demagnetisation field). Default
            False (plain Barzilai-Borwein steps).

    After a run the following diagnostics are available as attributes:
        E_out: (nt, nt_h_ext, 5) energies [J] in the order exchange, external, demagnetization,
            anisotropy, DMI. Filled at every output time when usereturnhall is set, otherwise only at
            the last output time (the other entries are zero).
        n_feval: (nt_h_ext,) number of effective-field evaluations spent relaxing at each field.
        min_iter: (nt_h_ext,) minimizer iterations at each field (0 for the LL solver).
        min_torque: (nt_h_ext,) final max_i |m_i x H_i| / max(Ms) at each field.
        min_eig: (nt_h_ext,) lowest Hessian eigenvalue of the returned state divided by max(Ms),
            when min_saddle_check = 2 (positive: minimum), NaN otherwise.
        min_status: (nt_h_ext,) -1 LL time integration that passed its convergence check (or had
            none configured), -2 LL time integration that ran to the end of its time window without
            passing the check, 0 minimizer converged, 1 converged after an LL fallback, 2 not
            converged.
    """

    def __init__(
            self,
            res: list[int],
            grid_L: list[float] = (500e-9, 125e-9, 3e-9),
            grid_nnod: int = 0,
            grid_type: str | None = "uniform",
            prob_mode: str | None = "new",
            solver: str | None = "dynamic",
            m0: int | float | list | np.ndarray | None = None,
            A0: int | float | list | np.ndarray | None = None,
            Ms: int | float | list | np.ndarray | None = None,
            K0: int | float | list | np.ndarray | None = None,
            K1: int | float | list | np.ndarray | None = None,
            K2: int | float | list | np.ndarray | None = None,
            T: int | float | list | np.ndarray | None = None,
            K0_arr: np.ndarray | None = None,
            CrysAxis: np.ndarray | None = None,
            alpha: float = 4.42e3,
            gamma: float = 2.21e5,
            nt_conv: int = 1,
            conv_tol: float = 1e-4,
            tol: float = 1e-4,
            thres: float = 1e-6,
            setTimeDis: int = 10,
            dem_thres: float = 0.0,
            demag_approx: str | None = None,
            cv: float = 0.0,
            grid_pts: list | np.ndarray | None = None,
            grid_abc: list | np.ndarray | None = None,
            grid_nod: list | np.ndarray | None = None,
            grid_ele: list | np.ndarray | None = None,
            exch_val: list | np.ndarray | None = None,
            exch_rows: list | np.ndarray | None = None,
            exch_cols: list | np.ndarray | None = None,
            exch_nval: int = 1,
            exch_nrow: int = 1,
            exch_ncols: int = 1,
            exch_intpn: str | None = "extended",
            exch_meth: str | None = None,
            exch_weigh: float = 8,
            exch_presize: int | None = None,
            passexch: int = 0,
            filename: str = "t",
            cuda: bool = False,
            cvode: bool = False,
            usedemag: bool = True,
            # True to match the MATLAB DefaultMicroMagProblem, which sets useAvgN = 1
            useavgn: bool = True,
            # False to match the MATLAB DefaultMicroMagProblem, which sets ReturnHall = 0.
            # Set it to True to have run_simulation return H_exc/H_ext/H_dem/H_ani; leaving it
            # off also avoids allocating four more (nt, ntot, nt_h_ext, 3) arrays.
            usereturnhall: bool = False,
            save_m: str = "all",
            N_ave: tuple[int] = (1, 1, 1),
            t_alpha: np.ndarray = np.zeros(1),  # noqa: B008
            alpha_fct=lambda t: np.atleast_2d(t).T * 0,
            sampleShape: list | np.ndarray | None = None,
            exchPBC: list | np.ndarray | None = None,
            macroShape: list | np.ndarray | None = None,
            shiftVec: list | np.ndarray | None = np.zeros(3, dtype=np.float64),
            n_macro: list | np.ndarray | None = np.zeros(3),
            hysteresis_solver: str = "static",
            rng_seed: int = 0,
            use_cdfmm: bool = False,
            cdfmm_order: int = 6,
            cdfmm_depth: int = 4,
            cdfmm_basis: str | int = "spherical",
            cdfmm_tree: str = "uniform",
            cdfmm_capacity: int = 32,
            cdfmm_max_depth: int = 5,
            cdfmm_root: list | np.ndarray | None = None,
            cdfmm_align: bool = True,
            phase_id: np.ndarray | None = None,
            A_int: np.ndarray | None = None,
            dmi_D: float | np.ndarray = 0.0,
            dmi_n: list | np.ndarray | None = None,
            dmi_D_bulk: float | np.ndarray = 0.0,
            sot_J: list | np.ndarray | None = None,
            sot_theta: float = 0.0,
            sot_xi: float = 0.0,
            sot_tF: float = 0.0,
            sot_n: list | np.ndarray | None = None,
            sot_profile: np.ndarray | None = None,
            sot_sigma: list | np.ndarray | None = None,
            stt_J: list | np.ndarray | None = None,
            stt_P: float = 0.0,
            stt_beta: float = 0.0,
            stt_profile: np.ndarray | None = None,
            slonc_J: float | list | np.ndarray | None = None,
            slonc_fixed: list | np.ndarray | None = None,
            slonc_P: float = 0.0,
            slonc_lambda: float = 1.0,
            slonc_epsp: float = 0.0,
            slonc_d: float = 0.0,
            slonc_prof: np.ndarray | None = None,
            min_tol: float = 1e-5,
            min_maxiter: int = 10000,
            min_maxrot: float = 0.3,
            min_fallback: bool = True,
            min_saddle_check: bool | int = 2,
            min_predictor: bool = True,
            min_stall_window: int = 0,
            min_stall_mult: float = 2.0,
            min_stall_dH_factor: float = 0.5,
            min_precond: bool = False,
    ) -> None:
        ntot = np.prod(res)
        self.ntot = ntot
        self.grid_nnod = grid_nnod
        self.nt_conv = nt_conv
        self.exch_nval = exch_nval
        self.exch_nrow = exch_nrow
        self.exch_ncols = exch_ncols
        self.exch_intpn = exch_intpn
        # The symmetric operator is the default on unstructured grids (tetrahedra and prisms): its
        # field is exactly minus the gradient of a discrete energy and it is the one the DMI needs.
        # A uniform grid uses its own finite-difference stencil whatever exch_meth says.
        if exch_meth is None:
            exch_meth = "sushi" if grid_type in ("tetrahedron", "unstructuredPrisms") \
                else "directlaplacianneumann"
        self.exch_meth = exch_meth
        self.exch_weigh = exch_weigh
        self.passexch = passexch
        self.usereturnhall = usereturnhall
        self.useavgn = useavgn
        # None: the exchange matrix is not returned, and no room is reserved for it
        self.exch_presize = 0 if exch_presize is None else int(exch_presize)

        self.nt_conv = nt_conv

        self.usereturnhall = usereturnhall
        self.usereturnhall = usereturnhall

        # Set grid, solver and problem type
        self.grid_type = grid_type
        self.prob_mode = prob_mode
        self.solver = solver
        self.hysteresis_solver = hysteresis_solver

        ### Define grid ###
        # Uniform grid
        self.grid_n = np.array(res, dtype=np.int32, order="F")
        self.grid_L = np.array(grid_L, dtype=np.float64, order="F")
        # Tetrahedron and prism grids
        self.grid_pts = grid_pts
        # Prism grid
        self.grid_abc = grid_abc
        # Tetrahedron grid. grid_ele is the 1-based connectivity, four corner nodes per element,
        # and grid_nod holds the node coordinates one node per row, the same way grid_pts does.
        # Both stay as the zero arrays below when the grid is not a tetrahedral one, since the
        # generated interface passes them whatever the grid type is.
        #
        # Giving the mesh is all that is needed, exactly as giving grid_pts and grid_abc is for a
        # grid of unstructured prisms: MagTense analyses the mesh and builds the exchange operator
        # itself. Do not also pass an exchange matrix through exch_val and passexch, which tells
        # MagTense the operator comes from outside and makes it skip the mesh analysis.
        self.grid_nnod = grid_nnod
        if grid_ele is None:
            # One column instead of one per cell: the mesh is only read on a tetrahedral grid
            self.grid_ele = np.zeros(shape=(4, 1), dtype=np.float64, order="F")
        else:
            self.grid_ele = np.asfortranarray(grid_ele, dtype=np.float64)
        if grid_nod is None:
            self.grid_nod = np.zeros(shape=(grid_nnod, 3), dtype=np.float64, order="F")
        else:
            self.grid_nod = np.asfortranarray(grid_nod, dtype=np.float64)
            if grid_nnod == 0:
                self.grid_nnod = len(self.grid_nod)
            # The centre of each tetrahedron, so that grid_pts cannot fall out of step with the
            # mesh it is supposed to describe. An explicit grid_pts still wins.
            if grid_pts is None and grid_ele is not None:
                conn = np.asarray(grid_ele, dtype=np.int64)
                if conn.shape[0] != 4 and conn.shape[1] == 4:
                    conn = conn.T
                self.grid_pts = self.grid_nod[conn[:4, :].T - 1, :].mean(axis=1)

        # Set macrogeometry
        self.n_macro = n_macro
        self.shiftVec = shiftVec
        self.macroShape = macroShape
        self.sampleShape = sampleShape
        self.exchPBC = exchPBC

        # Set material parameters
        self.A0 = A0
        self.set_interface_exchange(phase_id, A_int)
        # Interfacial DMI, energy density D [(m.n) div m - (m.grad)(m.n)] with n = dmi_n (default
        # z). D in J/m^2, one value or one per cell; 0 disables it. Needs a uniform grid, or an
        # unstructured grid with exch_meth="sushi". The field is part of the returned exchange field and energy.
        # dmi_D_bulk: bulk DMI, energy density D m . curl m, same units and requirements.
        # Both take one value or one value per cell (see _dmi_per_cell).
        self.dmi_D = dmi_D
        self.dmi_D_bulk = dmi_D_bulk
        self.dmi_n = np.asfortranarray(
            [0.0, 0.0, 1.0] if dmi_n is None else dmi_n, dtype=np.float64
        ).reshape(3)
        # Spin-orbit torque, see the docstring; sot_J is one vector or one per cell.
        self.sot_J = sot_J
        self.sot_theta = float(sot_theta)
        self.sot_xi = float(sot_xi)
        self.sot_tF = float(sot_tF)
        self.sot_n = np.asfortranarray(
            [0.0, 0.0, 1.0] if sot_n is None else sot_n, dtype=np.float64
        ).reshape(3)
        self.sot_profile = sot_profile
        self.sot_sigma = sot_sigma
        # Zhang-Li spin-transfer torque, see the docstring; stt_J is one vector or one per cell.
        self.stt_J = stt_J
        self.stt_P = float(stt_P)
        self.stt_beta = float(stt_beta)
        self.stt_profile = stt_profile
        # Slonczewski spin-transfer torque, see the docstring; slonc_J is one value or one per
        # cell, slonc_fixed one vector or one per cell.
        self.slonc_J = slonc_J
        self.slonc_fixed = slonc_fixed
        self.slonc_P = float(slonc_P)
        self.slonc_lambda = float(slonc_lambda)
        self.slonc_epsp = float(slonc_epsp)
        self.slonc_d = float(slonc_d)
        self.slonc_prof = slonc_prof
        self.Ms = Ms
        self.K0 = K0
        self.K1 = K1
        self.K2 = K2
        self.K0_arr = K0_arr
        self.T = T

        # Set initial state
        self.m0 = m0

        # --- Set the local crystal coordinates to the three Cartesian axis
        self.CrysAxis = CrysAxis
        self.u_ea = np.zeros(shape=(ntot, 3), dtype=np.float64, order="F")  # Anisotropy axes

        self.alpha_mm = alpha
        self.gamma = gamma

        self.t_conv = np.zeros(shape=(nt_conv), dtype=np.float64, order="F")
        self.conv_tol = np.array(
            np.repeat(conv_tol, nt_conv), dtype=np.float64, order="F"
        )
        self.tol = tol
        self.thres = thres
        self.setTimeDis = setTimeDis

        self.dem_thres = dem_thres
        self.dem_appr = demag_approx
        self.cv = cv

        # Seed for the stochastic thermal field, drawn inside Fortran. 0 keeps the compiler
        # default sequence, which is identical on every run; a positive value seeds
        # deterministically with that value; a negative value seeds from the clock, which is
        # what independent Monte-Carlo runs need. NumPy's own seed has no effect on it.
        self.rng_seed = int(rng_seed)

        self.nt_alpha = len(t_alpha)
        self.alphat = np.zeros(shape=(self.nt_alpha, 2), dtype=np.float64, order="F")
        self.alphat[:, 0] = t_alpha
        self.alphat[:, 1] = alpha_fct(t_alpha)

        self.exch_nval = exch_nval
        self.exch_nrow = exch_nrow
        self.exch_ncols = exch_ncols
        self.exch_val = exch_val
        self.exch_rows = exch_rows
        self.exch_cols = exch_cols

        self.N_load = len(filename)
        self.N_file_in = filename
        self.N_ret = len(filename)
        self.N_file_out = filename

        if cuda and not shutil.which("nvidia-smi"):
            print("[WARNING] No GPU available! Falling back to `cuda=false`!")
            self.cuda = 0
        else:
            self.cuda = int(cuda)

        self.cvode = int(cvode)

        # Energy minimizer settings, used when solver = 'explicit'
        self.min_tol = float(min_tol)
        self.min_maxiter = int(min_maxiter)
        self.min_maxrot = float(min_maxrot)
        self.min_fallback = int(bool(min_fallback))
        self.min_saddle_check = int(min_saddle_check)
        if self.min_saddle_check not in (0, 1, 2):
            raise ValueError("min_saddle_check must be 0 (off), 1 (nudge) or 2 (Hessian eigenvalue)")
        self.min_predictor = int(bool(min_predictor))
        self.min_stall_window = int(min_stall_window)
        if self.min_stall_window < 0:
            raise ValueError("min_stall_window must be >= 0 (0: stall exit off)")
        self.min_stall_mult = float(min_stall_mult)
        if self.min_stall_mult < 1.0:
            raise ValueError("min_stall_mult must be >= 1 (a multiple of min_tol)")
        self.min_stall_dH_factor = float(min_stall_dH_factor)
        if not 0.0 < self.min_stall_dH_factor <= 1.0:
            raise ValueError("min_stall_dH_factor must be in (0, 1]")
        self.min_precond = int(bool(min_precond))

        # Energies and relaxation diagnostics of the last run, see the class docstring
        self.E_out = None
        self.n_feval = None
        self.min_iter = None
        self.min_torque = None
        self.min_status = None
        self.min_eig = None

        self.usedemag = int(usedemag)
        self.useavgn = int(useavgn)
        self.usereturnhall = int(usereturnhall)
        if save_m not in ("all", "final", "last"):
            raise ValueError("save_m must be 'all', 'final' or 'last'")
        self.save_m = save_m
        #: Volume average of Ms*m [A/m] at the final state of every applied field of the last run,
        #: shape (nt_h_ext, 3). Available with every save_m.
        self.M_avg = None
        self.N_ave = np.array(N_ave, dtype=np.int32, order="F")


        # 1 sets the problem up (demag tensor or dip-fmm plan) and returns without solving
        self.dummy_run = 0

        # dip-fmm demag backend. Its MagTense adapter supports uniform cuboids,
        # axis-aligned prisms of any size and tetrahedra, with FP32 field arrays.
        basis_values = {"spherical": 0, "cartesian": 1}
        if isinstance(cdfmm_basis, str):
            if cdfmm_basis not in basis_values:
                raise ValueError(f"Unknown dip-fmm basis: {cdfmm_basis}")
            cdfmm_basis = basis_values[cdfmm_basis]
        if use_cdfmm and self.grid_type not in (1, 2, 3):
            raise ValueError("dip-fmm requires grid_type='uniform', 'unstructuredPrisms' or 'tetrahedron'")
        tree_values = {"uniform": 0, "adaptive": 1, "uniform_strict": 1, "adaptive_target": 2}
        if cdfmm_tree not in tree_values:
            raise ValueError("cdfmm_tree must be 'uniform', 'adaptive', 'adaptive_target' or 'uniform_strict'")
        self.cdfmm_strict = cdfmm_tree == "uniform_strict"
        if self.cdfmm_strict:
            # the adaptive builder with capacity 0 splits every occupied box to max_depth
            if not (1 <= int(cdfmm_depth) <= 8):
                raise ValueError("uniform_strict: cdfmm_depth must be in 1..8")
            cdfmm_capacity, cdfmm_max_depth = 0, int(cdfmm_depth)
        elif int(cdfmm_capacity) < 1 or not (0 <= int(cdfmm_max_depth) <= 8):
            raise ValueError("cdfmm_capacity must be positive and cdfmm_max_depth in 0..8")
        if cdfmm_root is None:
            cdfmm_root = [0.0, 0.0, 0.0, -1.0]
        cdfmm_root = np.asarray(cdfmm_root, dtype=np.float64).ravel()
        if cdfmm_root.size != 4:
            raise ValueError("cdfmm_root must be (centre x, y, z, half-width)")
        if cdfmm_order < 1 or cdfmm_depth < 1:
            raise ValueError("cdfmm_order and cdfmm_depth must be positive")
        if int(cdfmm_basis) not in basis_values.values():
            raise ValueError("cdfmm_basis must be 0 (spherical) or 1 (cartesian)")

        self.use_cdfmm = int(use_cdfmm)
        self.cdfmm_order = int(cdfmm_order)
        self.cdfmm_depth = int(cdfmm_depth)
        self.cdfmm_basis = int(cdfmm_basis)
        self.cdfmm_precision = 0  # MagTense stores the demag field in FP32.
        self.cdfmm_tree = tree_values[cdfmm_tree]
        self.cdfmm_capacity = int(cdfmm_capacity)
        self.cdfmm_max_depth = int(cdfmm_max_depth)
        self.cdfmm_root = np.asfortranarray(cdfmm_root)
        self.cdfmm_align = bool(cdfmm_align)
        #: Applied field (x, y, z) [A/m] of every field step of the last run: the accepted
        #: steps of an adaptive run. Filled whether or not usereturnhall is set.
        self.H_ext_applied = None

        #---------- timer and trace parameters ----------
        self.log_dir = "logs"
        self.timer_log_file = "timing.log"
        self.trace_log_file = "trace.log"
        self.window_enabled = 1
        self.window_interval = 30.0
        self.trace_enabled = 0
        self.timer_enabled = 0   # 1 writes the timing log file; off by default like the trace
        self.flush_each = 1
        self.trace_verbose = 1
        #-----------------------------------------------

    @property
    def passexch(self) -> int | None:
        return self._passexch

    @passexch.setter
    def passexch(self, val: int) -> None:
        self._passexch = val

    @property
    def exch_nval(self) -> int | None:
        return self._exch_nval

    @exch_nval.setter
    def exch_nval(self, val: int) -> None:
        self._exch_nval = val

    @property
    def exch_ncols(self) -> int | None:
        return self._exch_ncols

    @exch_ncols.setter
    def exch_ncols(self, val: int) -> None:
        self._exch_ncols = val

    @property
    def exch_nrow(self) -> int | None:
        return self._exch_nrow

    @exch_nrow.setter
    def exch_nrow(self, val: int) -> None:
        self._exch_nrow = val

    @property
    def exch_val(self) -> list | np.ndarray | None:
        return self._exch_val

    @exch_val.setter
    def exch_val(self, val: int | None) -> None:
        if val is None:
            self._exch_val = np.zeros(
                shape=(self.exch_nval,), dtype=np.float64, order="F"
            )
        else:
            assert np.asarray(val).shape == (self.exch_nval,)
            self._exch_val = np.asarray(val, dtype=np.float64, order="F")

    @property
    def exch_rows(self) -> list | np.ndarray | None:
        return self._exch_rows

    @exch_rows.setter
    def exch_rows(self, val: list | np.ndarray | None) -> None:
        if val is None:
            self._exch_rows = np.zeros(
                shape=(self.exch_nval,), dtype=np.int32, order="F"
            )
        else:
            assert np.asarray(val).shape == (self.exch_nval,)
            self._exch_rows = np.asarray(val, dtype=np.int32, order="F")

    @property
    def exch_cols(self) -> list | np.ndarray | None:
        return self._exch_cols

    @exch_cols.setter
    def exch_cols(self, val: list | np.ndarray | None) -> None:
        if val is None:
            self._exch_cols = np.zeros(
                shape=(self.exch_nval,), dtype=np.int32, order="F"
            )
        else:
            assert np.asarray(val).shape == (self.exch_nval,)
            self._exch_cols = np.asarray(val, dtype=np.int32, order="F")

    # The per-cell arrays that only some grids or some terms of the problem use (grid_pts, grid_abc,
    # K0_arr, CrysAxis), and K1, K2 and T while they are zero, are stored as None until they are given.The properties return the
    # documented default array, created on first access, and the solver is handed a one-row
    # placeholder instead (see _optional_array), so that a feature that is not used costs no
    # memory per cell: on a uniform grid these four are 264 bytes per cell.
    def _optional_array(self, name: str, placeholder: np.ndarray) -> np.ndarray:
        """The array stored under name, or the placeholder if it was never given or accessed."""
        val = getattr(self, name)
        return placeholder if val is None else val

    def _per_cell_or_zero(self, name: str) -> np.ndarray:
        """K1, K2 or T for the solver: one value per cell, or a single zero while it is not used."""
        val = getattr(self, name)
        return np.zeros(1) if val is None else val.reshape(-1, order="F")

    def _m0_flat(self) -> np.ndarray:
        """m0 as the solver takes it, all x, then all y, then all z. That is the memory of the
        (ntot, 3) array in column order, so no copy is made of an array stored that way."""
        m0 = self.m0
        if m0.flags.f_contiguous:
            return m0.reshape(-1, order="F")
        return np.concatenate((m0[:, 0], m0[:, 1], m0[:, 2]), axis=None)

    @property
    def grid_pts(self) -> list | np.ndarray | None:
        if self._grid_pts is None:
            self._grid_pts = np.zeros(shape=(self.ntot, 3), dtype=np.float64, order="F")
        return self._grid_pts

    @grid_pts.setter
    def grid_pts(self, val: list | np.ndarray | None) -> None:
        if val is None:
            self._grid_pts = None
        else:
            assert np.asarray(val).shape == (self.ntot, 3)
            self._grid_pts = np.asarray(val, dtype=np.float64, order="F")

    @property
    def grid_abc(self) -> list | np.ndarray | None:
        if self._grid_abc is None:
            self._grid_abc = np.zeros(shape=(self.ntot, 3), dtype=np.float64, order="F")
        return self._grid_abc

    @grid_abc.setter
    def grid_abc(self, val: list | np.ndarray | None) -> None:
        if val is None:
            self._grid_abc = None

        else:
            assert np.asarray(val).shape == (self.ntot, 3)
            self._grid_abc = np.asarray(val, dtype=np.float64, order="F")

    def set_interface_exchange(self, phase_id=None, A_int=None) -> None:
        """Exchange stiffness to use at the interface between two materials.

        By default the exchange across a face between cells of different materials is the
        harmonic mean of their two A0 values. This specifies it explicitly instead.

        Params:
            phase_id: (ntot,) integer material index of every cell, 1..n_phase.
            A_int: (n_phase, n_phase) symmetric table of interface exchange values in J/m.
                A negative entry means "use the harmonic mean" for that pair, so a table may
                override only the pairs of interest. Diagonal entries are never used - two
                cells of the same material always use the harmonic mean.

        The value is keyed on the pair of materials rather than being one global number, which
        keeps it well defined for any number of materials: every internal face lies between
        exactly two cells, so even a triple junction is unambiguous face by face.

        A cell with A0 = 0 is not magnetic, so a face touching one is left uncoupled whatever
        the table says. That matches the default harmonic mean, which already vanishes as
        soon as either side is zero, and it behaves the same on both grid types.
        """
        if phase_id is None or A_int is None:
            # One material: no interfaces, so the harmonic mean is used everywhere.
            self._n_phase = 1
            self._phase_id = np.ones(self.ntot, dtype=np.int32, order="F")
            self._A_int = np.full((1, 1), -1.0, dtype=np.float64, order="F")
            return

        pid = np.asarray(phase_id, dtype=np.int32).ravel()
        if pid.size != self.ntot:
            raise ValueError(f"phase_id must have {self.ntot} entries, got {pid.size}")

        tab = np.asarray(A_int, dtype=np.float64)
        if tab.ndim != 2 or tab.shape[0] != tab.shape[1]:
            raise ValueError("A_int must be a square (n_phase, n_phase) array")
        if not np.array_equal(tab, tab.T):
            raise ValueError(
                "A_int must be symmetric: the exchange across a face cannot depend on which "
                "of the two cells it is asked from"
            )
        n_phase = tab.shape[0]
        if n_phase < 2:
            raise ValueError("A_int needs at least two materials to describe an interface")
        if pid.min() < 1 or pid.max() > n_phase:
            raise ValueError(
                f"phase_id entries must lie in 1..{n_phase}, got {pid.min()}..{pid.max()}"
            )

        self._n_phase = n_phase
        self._phase_id = np.asfortranarray(pid, dtype=np.int32)
        self._A_int = np.asfortranarray(tab, dtype=np.float64)

    @property
    def n_phase(self) -> int:
        return self._n_phase

    @property
    def phase_id(self) -> np.ndarray:
        return self._phase_id

    @property
    def A_int(self) -> np.ndarray:
        return self._A_int

    @property
    def A0(self) -> int | float | list | np.ndarray | None:
        return self._A0

    @A0.setter
    def A0(self, val: int | float | list | np.ndarray | None) -> None:
        if val is None:
            self._A0 = 1.3e-11 + np.zeros(
                shape=(self.ntot, 1), dtype=np.float64, order="F"
            )

        elif isinstance(val, (int, float)):
            self._A0 = val + np.zeros(shape=(self.ntot, 1), dtype=np.float64, order="F")

        else:
            assert np.asarray(val).shape == (self.ntot, 1)
            self._A0 = np.asarray(val, dtype=np.float64, order="F")

    @property
    def T(self) -> int | float | list | np.ndarray | None:
        if self._T is None:
            self._T = np.zeros((self.ntot,), dtype=np.float64, order="F")
        return self._T

    @T.setter
    def T(self, val: int | float | list | np.ndarray | None) -> None:
        if val is None or (isinstance(val, (int, float)) and val == 0):
            # not used: no array per cell until the property is read (see _optional_array)
            self._T = None

        elif isinstance(val, (int, float)):
            self._T = val + np.zeros((self.ntot,), dtype=np.float64, order="F")

        else:
            assert np.asarray(val).shape == (self.ntot,)
            self._T = np.asarray(val, dtype=np.float64, order="F")

    @property
    def Ms(self) -> int | float | list | np.ndarray | None:
        return self._Ms

    @Ms.setter
    def Ms(self, val: int | float | list | np.ndarray | None) -> None:
        if val is None:
            self._Ms = 8e5 + np.zeros(shape=(self.ntot, 1), dtype=np.float64, order="F")

        elif isinstance(val, (int, float)):
            self._Ms = val + np.zeros(shape=(self.ntot, 1), dtype=np.float64, order="F")

        else:
            assert np.asarray(val).shape == (self.ntot, 1)
            self._Ms = np.asarray(val, dtype=np.float64, order="F")

    @property
    def K0(self) -> int | float | list | np.ndarray | None:
        return self._K0

    @K0.setter
    def K0(self, val: int | float | list | np.ndarray | None) -> None:
        if val is None:
            self._K0 = 0.0 + np.zeros(shape=(self.ntot, 1), dtype=np.float64, order="F")

        elif isinstance(val, (int, float)):
            self._K0 = val + np.zeros(shape=(self.ntot, 1), dtype=np.float64, order="F")

        else:
            assert np.asarray(val).shape == (self.ntot, 1)
            self._K0 = np.asarray(val, dtype=np.float64, order="F")

    @property
    def K1(self) -> int | float | list | np.ndarray | None:
        if self._K1 is None:
            self._K1 = np.zeros((self.ntot, 1), dtype=np.float64, order="F")
        return self._K1

    @K1.setter
    def K1(self, val: int | float | list | np.ndarray | None) -> None:
        if val is None or (isinstance(val, (int, float)) and val == 0):
            # not used: no array per cell until the property is read (see _optional_array)
            self._K1 = None

        elif isinstance(val, (int, float)):
            self._K1 = val + np.zeros((self.ntot, 1), dtype=np.float64, order="F")

        else:
            assert np.asarray(val).shape == (self.ntot, 1)
            self._K1 = np.asarray(val, dtype=np.float64, order="F")

    @property
    def K2(self) -> int | float | list | np.ndarray | None:
        if self._K2 is None:
            self._K2 = np.zeros((self.ntot, 1), dtype=np.float64, order="F")
        return self._K2

    @K2.setter
    def K2(self, val: int | float | list | np.ndarray | None) -> None:
        if val is None or (isinstance(val, (int, float)) and val == 0):
            # not used: no array per cell until the property is read (see _optional_array)
            self._K2 = None

        elif isinstance(val, (int, float)):
            self._K2 = val + np.zeros((self.ntot, 1), dtype=np.float64, order="F")

        else:
            assert np.asarray(val).shape == (self.ntot, 1)
            self._K2 = np.asarray(val, dtype=np.float64, order="F")

    @property
    def K0_arr(self) -> int | float | list | np.ndarray | None:
        if self._K0_arr is None:
            self._K0_arr = np.zeros(shape=(self.ntot, 6, 3), dtype=np.float64, order="F")
        return self._K0_arr

    @K0_arr.setter
    def K0_arr(self, val: np.ndarray | None) -> None:
        if val is None:
            self._K0_arr = None

        else:
            assert np.asarray(val).shape == (self.ntot, 6, 3)
            self._K0_arr = np.asarray(val, dtype=np.float64, order="F")

    @property
    def CrysAxis(self) -> np.ndarray | None:
        if self._CrysAxis is None:
            self._CrysAxis = np.zeros(shape=(self.ntot, 3, 3), dtype=np.float64, order="F")
            self._CrysAxis[:, 0, 0] = 1
            self._CrysAxis[:, 1, 1] = 1
            self._CrysAxis[:, 2, 2] = 1
        return self._CrysAxis

    @CrysAxis.setter
    def CrysAxis(self, val: np.ndarray | None) -> None:
        if val is None:
            self._CrysAxis = None
        else:
            assert np.asarray(val).shape == (self.ntot, 3, 3)
            self._CrysAxis = np.asarray(val, dtype=np.float64, order="F")

    @property
    def m0(self) -> int | float | list | np.ndarray | None:
        return self._m0

    @m0.setter
    def m0(self, val: int | float | list | np.ndarray | None, seed: int = 0) -> None:
        self._m0 = np.zeros(shape=(self.ntot, 3), dtype=np.float64, order="F")

        if val is None:
            rng = np.random.default_rng(seed)
            theta = np.pi * rng.random(self.ntot)
            phi = 2 * np.pi * rng.random(self.ntot)
            self._m0[:, 0] = np.sin(theta) * np.cos(phi)
            self._m0[:, 1] = np.sin(theta) * np.sin(phi)
            self._m0[:, 2] = np.cos(theta)

        elif isinstance(val, (int, float)):
            self._m0[:] = val

        else:
            assert np.asarray(val).shape == (self.ntot, 3)
            self._m0 = np.asarray(val, dtype=np.float64, order="F")

        # The LLG equation is written for a unit vector, so an un-normalised m0 silently
        # rescales the effective field. MATLAB's DefaultMicroMagProblem.struct() has always
        # checked and corrected this; do the same here rather than passing it through.
        # Rows of zero length are left alone - there is no direction to normalise them to,
        # and dividing them would turn them into NaN.
        norm = np.linalg.norm(self._m0, axis=1)
        nonzero = norm > 0
        if np.any(~nonzero):
            warnings.warn(
                "Zero magnetization in initial array", RuntimeWarning, stacklevel=2
            )
        if np.any(np.abs(norm[nonzero] - 1.0) >= 1e-4):
            warnings.warn(
                "Initial magnetization array not normalized -- normalizing",
                RuntimeWarning,
                stacklevel=2,
            )
        self._m0[nonzero] /= norm[nonzero, np.newaxis]

    def _dmi_per_cell(self, val, name: str) -> np.ndarray:
        """A DMI constant, given as one value or one value per cell, as an array of that size.

        The solver takes either size, so a uniform constant is not expanded to one value per cell.
        """
        arr = np.asarray(val, dtype=np.float64).ravel()
        if arr.size not in (1, self.ntot):
            raise ValueError(f"{name} must be one value or one value per cell ({self.ntot}), got {arr.size}")
        return np.asfortranarray(arr.copy())

    def set_sot_surface_current(self, J, n=(0.0, 0.0, 1.0), t_F=None, tol=1e-6) -> dict:
        """Spin-orbit torque from a heavy metal on one flat surface of the magnet: sets sot_J,
        sot_n and sot_tF so that only the cells at that surface feel the torque, and so that the
        torque per unit area of the interface is hbar sot_theta |J| / (2 e) whatever the mesh.

        The interface is the plane surface of the grid facing -n (n points from the heavy metal
        into the magnet): the first layer of a uniform grid, the prisms with a face in that
        plane, the tetrahedra with a face in it. Cell i with interface area A_i and volume V_i
        gets J_i = J t_F A_i / V_i. On a layer of equal prisms of thickness h and with the
        default t_F = h that is J itself; a tetrahedron standing on the interface gets three
        times the J of a prism of its height, because it has a third of the volume per area.

        A torque spread evenly through a film needs no helper: sot_J = J in every cell and
        sot_tF the thickness of the film.

        Args:
            J: Current density in the heavy metal [A/m^2], one vector, in the plane of the interface.
            n: Normal from the heavy metal into the magnet. A uniform grid and a prism grid
                need it along a coordinate axis.
            t_F: Thickness [m] the torque is referred to (sot_tF). Default: the mean thickness
                of the layer of interface cells, their volume divided by the interface area.
            tol: A face is in the interface plane when it is within tol times the cell size
                (prisms) or the extent of the mesh (tetrahedra) of it.

        Returns:
            dict with 'cells' (number of interface cells), 'area' (interface area [m^2]), 't_F'
            and 'effective_thickness' = sum_i |J_i| V_i / (|J| area), which equals t_F.
        """
        J = np.asarray(J, dtype=np.float64).reshape(3)
        n = np.asarray(n, dtype=np.float64).reshape(3)
        if not np.linalg.norm(n) > 0:
            raise ValueError("n is zero")
        n = n / np.linalg.norm(n)
        if not np.linalg.norm(np.cross(n, J)) > 0:
            raise ValueError("J has no component in the plane of the interface")
        vol, area = self._sot_interface_cells(n, tol)
        at = area > 0
        if not at.any():
            raise ValueError("no cell has a face in the interface plane")
        if t_F is None:
            t_F = float(vol[at].sum() / area.sum())
        scale = np.where(at, t_F * area / vol, 0.0)
        self.sot_J = np.asfortranarray(np.outer(scale, J))
        self.sot_n = np.asfortranarray(n)
        self.sot_tF = float(t_F)
        return {
            "cells": int(at.sum()),
            "area": float(area.sum()),
            "t_F": float(t_F),
            "effective_thickness": float(np.sum(scale * vol) / area.sum()),
        }

    def _sot_interface_cells(self, n: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
        """Volume of every cell and the area of its face in the plane surface facing -n (0 for
        the cells without one)."""
        if self.grid_type == 2:
            nod = np.asarray(self.grid_nod, dtype=np.float64)
            ele = np.asarray(self.grid_ele)[:4, :].T.astype(np.int64) - 1
            p = nod[ele]
            vol = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0],
                                   np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
            d = nod @ n
            on = (d - d.min() < tol * np.linalg.norm(nod.max(axis=0) - nod.min(axis=0)))[ele]
            area = np.zeros(len(ele))
            for i in np.where(on.sum(axis=1) == 3)[0]:
                a, b, c = p[i][on[i]]
                area[i] = 0.5 * np.linalg.norm(np.cross(b - a, c - a))
            return vol, area

        axis = int(np.argmax(np.abs(n)))
        if abs(abs(n[axis]) - 1) > 1e-9:
            raise ValueError("n has to be along a coordinate axis on a uniform or a prism grid")
        if self.grid_type == 3:
            cen = np.asarray(self.grid_pts, dtype=np.float64)
            abc = np.asarray(self.grid_abc, dtype=np.float64)
            vol = abc.prod(axis=1)
            low = np.sign(n[axis]) * cen[:, axis] - 0.5 * abc[:, axis]
            at = low - low.min() < tol * abc[:, axis].min()
            return vol, np.where(at, vol / abc[:, axis], 0.0)

        res = np.asarray(self.grid_n, dtype=np.int64)
        h = np.asarray(self.grid_L, dtype=np.float64) / res
        # cell index along each axis, in the order of the solver (x runs fastest)
        idx = np.unravel_index(np.arange(self.ntot), tuple(res), order="F")[axis]
        at = idx == (0 if n[axis] > 0 else res[axis] - 1)
        vol = np.full(self.ntot, h.prod())
        return vol, np.where(at, h.prod() / h[axis], 0.0)

    def _sot_j_per_cell(self) -> np.ndarray:
        """sot_J, given as one vector or one per cell, as an array (ntot, 3); one row of zeros,
        which switches the term off, when it is None."""
        if self.sot_J is None:
            return np.zeros((1, 3), dtype=np.float64, order="F")
        arr = np.asarray(self.sot_J, dtype=np.float64)
        if arr.size == 3:
            arr = np.tile(arr.reshape(1, 3), (self.ntot, 1))
        if arr.shape != (self.ntot, 3):
            raise ValueError(f"sot_J must be one vector or an array ({self.ntot}, 3), got {arr.shape}")
        return np.asfortranarray(arr)

    def _sot_sigma_per_cell(self) -> np.ndarray:
        """sot_sigma as an array (ntot, 3); one row of zeros (sigma from sot_n x J) when it is None."""
        if self.sot_sigma is None:
            return np.zeros((1, 3), dtype=np.float64, order="F")
        arr = np.asarray(self.sot_sigma, dtype=np.float64)
        if arr.size == 3:
            arr = np.tile(arr.reshape(1, 3), (self.ntot, 1))
        if arr.shape != (self.ntot, 3):
            raise ValueError(f"sot_sigma must be one vector or an array ({self.ntot}, 3), got {arr.shape}")
        return np.asfortranarray(arr)

    def _sot_profile_table(self) -> np.ndarray:
        """sot_profile as an array (nt, 2); a constant factor 1 when it is None."""
        if self.sot_profile is None:
            return np.asfortranarray([[0.0, 1.0]])
        arr = np.asarray(self.sot_profile, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[1] != 2:
            raise ValueError(f"sot_profile must be an array (nt, 2) of time and factor, got {arr.shape}")
        return np.asfortranarray(arr)

    def _stt_j_per_cell(self) -> np.ndarray:
        """stt_J, given as one vector or one per cell, as an array (ntot, 3); one row of zeros,
        which switches the term off, when it is None."""
        if self.stt_J is None:
            return np.zeros((1, 3), dtype=np.float64, order="F")
        arr = np.asarray(self.stt_J, dtype=np.float64)
        if arr.size == 3:
            arr = np.tile(arr.reshape(1, 3), (self.ntot, 1))
        if arr.shape != (self.ntot, 3):
            raise ValueError(f"stt_J must be one vector or an array ({self.ntot}, 3), got {arr.shape}")
        return np.asfortranarray(arr)

    def _stt_profile_table(self) -> np.ndarray:
        """stt_profile as an array (nt, 2); a constant factor 1 when it is None."""
        if self.stt_profile is None:
            return np.asfortranarray([[0.0, 1.0]])
        arr = np.asarray(self.stt_profile, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[1] != 2:
            raise ValueError(f"stt_profile must be an array (nt, 2) of time and factor, got {arr.shape}")
        return np.asfortranarray(arr)

    def _slonc_args(self) -> dict:
        """The Slonczewski inputs as the keyword arguments of the Fortran interface: slonc_J as
        an array (ntot,), slonc_fixed as (ntot, 3) and slonc_prof as (nt, 2). Without a current
        (slonc_J is None) the term is off and one zero entry is passed for each of the first two."""
        if self.slonc_J is None:
            j = np.zeros(1, dtype=np.float64)
        else:
            j = np.asarray(self.slonc_J, dtype=np.float64).ravel()
            if j.size == 1:
                j = np.full(self.ntot, float(j[0]))
            if j.shape != (self.ntot,):
                raise ValueError(f"slonc_J must be one value or {self.ntot} values, got {j.size}")
        if self.slonc_fixed is None:
            p = np.zeros((1, 3), dtype=np.float64)
        else:
            p = np.asarray(self.slonc_fixed, dtype=np.float64)
            if p.size == 3:
                p = np.tile(p.reshape(1, 3), (self.ntot, 1))
            if p.shape != (self.ntot, 3):
                raise ValueError(f"slonc_fixed must be one vector or an array ({self.ntot}, 3), got {p.shape}")
        if self.slonc_prof is None:
            prof = np.asfortranarray([[0.0, 1.0]])
        else:
            prof = np.asarray(self.slonc_prof, dtype=np.float64)
            if prof.ndim != 2 or prof.shape[1] != 2:
                raise ValueError(f"slonc_prof must be an array (nt, 2) of time and factor, got {prof.shape}")
        return dict(slonc_j=np.asfortranarray(j), slonc_fixed=np.asfortranarray(p), slonc_p=self.slonc_P,
                    slonc_lambda=self.slonc_lambda, slonc_epsp=self.slonc_epsp, slonc_d=self.slonc_d,
                    slonc_prof=np.asfortranarray(prof))

    @property
    def dem_appr(self) -> int:
        return self._dem_appr

    @dem_appr.setter
    def dem_appr(self, val: str | None = None) -> None:
        self._dem_appr = {
            None: 1,
            "threshold": 2,
            "fft_thres": 3,
            "threshold_fraction": 4,
            "fft_threshold_fraction": 5,
            "convolution": 6,
        }[val]

    @property
    def grid_type(self) -> int:
        return self._grid_type

    @grid_type.setter
    def grid_type(self, val: str | None = None) -> None:
        self._grid_type = {
            None: -1,
            "uniform": 1,
            "tetrahedron": 2,
            "unstructuredPrisms": 3,
        }[val]

    @property
    def exch_intpn(self) -> int:
        return self._exch_intpn

    @exch_intpn.setter
    def exch_intpn(self, val: str | None = None) -> None:
        self._exch_intpn = {
            None: -1,
            "extended": 1,
            "compact": 2,
        }[val]

    @property
    def exch_meth(self) -> int:
        return self._exch_meth

    @exch_meth.setter
    def exch_meth(self, val: str | None = None) -> None:
        self._exch_meth = {
            None: -1,
            "directlaplacianneumann": 1,
            "ggneumann": 2,
            "cellhessian": 3,
            "sushi": 4,
        }[val]

    @property
    def prob_mode(self) -> int:
        return self._prob_mode

    @prob_mode.setter
    def prob_mode(self, val: str | None = None) -> None:
        self._prob_mode = {None: -1, "new": 1, "old": 2}[val]

    @property
    def solver(self) -> int:
        return self._solver

    @solver.setter
    def solver(self, val: str | None = None) -> None:
        # 'explicit' is the constant-field problem and relaxes with the minimizer (slot 3);
        # 'explicit_ll' keeps the Landau-Lifshitz time integration (slot 1).
        solvers = {None: -1, "explicit": 3, "explicit_ll": 1, "dynamic": 2}
        if val not in solvers:
            msg = (
                f"Unknown solver type {val!r}. Use 'explicit', 'explicit_ll' or 'dynamic'."
            )
            raise ValueError(msg)
        self._solver = solvers[val]

    def _run_solver(self) -> int:
        """The solver slot handed to Fortran, after checking it suits the temperature.

        Checked at run time because T may be set after the solver.
        """
        if self._solver == 3 and self._T is not None and np.any(self._T > 0):
            raise ValueError(
                "solver='explicit' uses the energy minimizer, which cannot include the thermal "
                "field, but the temperature T is above zero. Use solver='explicit_ll' to relax "
                "by integrating the Landau-Lifshitz equation instead."
            )
        return self._solver

    def _cell_extent(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Lower corner, upper corner and cell (finest tile) side lengths of the grid [m]."""
        if self.grid_type == 3:
            pts = np.asarray(self.grid_pts, dtype=np.float64)
            abc = np.asarray(self.grid_abc, dtype=np.float64)
            return (pts - 0.5 * abc).min(axis=0), (pts + 0.5 * abc).max(axis=0), abc.min(axis=0)
        L = np.asarray(self.grid_L, dtype=np.float64)
        n = np.asarray(self.grid_n, dtype=np.float64)
        return -0.5 * L, 0.5 * L, L / n

    @staticmethod
    def _common_unit(h: np.ndarray) -> tuple[float, bool]:
        """Smallest length that is a whole multiple of every side length in h (up to 64 of the
        largest), and whether one was found; otherwise the largest side."""
        hmax = float(np.max(h))
        for k in range(1, 65):
            u = k * hmax
            q = u / h
            if np.all(np.abs(q - np.rint(q)) < 1e-6 * q):
                return u, True
        return hmax, False

    def aligned_cdfmm_root(self, tree: str | None = None, depth: int | None = None) -> np.ndarray:
        """The aligned root (centre x, y, z, half-width) [m] described under ``cdfmm_align``."""
        tree = tree or ("uniform" if getattr(self, "cdfmm_strict", False)
                        else {0: "uniform", 1: "adaptive", 2: "adaptive"}[self.cdfmm_tree])
        depth = self.cdfmm_depth if depth is None else int(depth)
        low, high, h = self._cell_extent()
        unit, ok = self._common_unit(h)
        if not ok:
            import warnings
            warnings.warn(f"cell sides {h} have no common multiple: the dip-fmm root cannot align "
                          "the leaves with the cells along every axis", stacklevel=2)
        extent = float(np.max(high - low))
        n_units = extent / unit
        if tree == "uniform":
            side = unit * np.ceil(n_units / 2**depth - 1e-9) * 2**depth
        else:
            side = unit * 2 ** int(np.ceil(np.log2(max(n_units, 1.0)) - 1e-9))
        centre = low + 0.5 * side
        return np.asfortranarray(np.concatenate([centre, [0.5 * side]]))

    def _resolved_cdfmm_root(self) -> np.ndarray:
        """Root cube (centre x, y, z, half-width) handed to dip-fmm; half-width <= 0 means none.

        An explicit ``cdfmm_root`` is used as given. Otherwise, with ``cdfmm_align``, the aligned
        root of ``aligned_cdfmm_root``; without it, the bounding cube of the cells for the
        adaptive tree and none for the uniform tree (dip-fmm then encloses the cells itself).
        """
        root = np.asarray(self.cdfmm_root, dtype=np.float64)
        if root[3] > 0:
            return np.asfortranarray(root)
        if self.grid_type == 2:
            # Tetrahedra have no lattice to align with: dip-fmm encloses every vertex itself.
            return np.asfortranarray(root)
        if self.cdfmm_align:
            return self.aligned_cdfmm_root()
        if self.cdfmm_tree not in (1, 2) or getattr(self, "cdfmm_strict", False):
            return np.asfortranarray(root)
        low, high, _ = self._cell_extent()
        centre = 0.5 * (low + high)
        return np.asfortranarray(np.concatenate([centre, [0.5 * float(np.max(high - low))]]))

    def _field_output_extents(self, nt: int, nt_h_ext_out: int) -> dict:
        """Extents of the four returned field arrays (H_exc, H_ext, H_dem, H_ani).

        Full size only with usereturnhall; otherwise (1, 1, 1), so that a large mesh does not
        allocate 4 x nt x ntot x nt_h_ext_out x 3 doubles of zeros. The applied fields of
        every step are always available as ``H_ext_applied``.
        """
        if self.usereturnhall:
            return {"nt_h": int(nt), "ntot_h": int(self.ntot), "nt_hext_h": int(nt_h_ext_out)}
        return {"nt_h": 1, "ntot_h": 1, "nt_hext_h": 1}

    def _m_output_extents(self, nt: int, nt_h_ext_out: int) -> dict:
        """The save_m code and the matching extents of the returned magnetization array."""
        mode = "all" if self.usereturnhall else self.save_m
        if mode == "final":
            return {"save_m": 1, "nt_m": 1, "nt_hext_m": int(nt_h_ext_out)}
        if mode == "last":
            return {"save_m": 2, "nt_m": 1, "nt_hext_m": 1}
        return {"save_m": 0, "nt_m": int(nt), "nt_hext_m": int(nt_h_ext_out)}

    def _store_diagnostics(self, result: list, n_accepted: int | None = None) -> None:
        """Pop the eight trailing outputs off a Fortran result list onto the problem.

        The Fortran entry point returns E_out, n_feval, min_iter, min_torque, min_status, min_eig and
        the applied fields and the average magnetization of every step after the historical outputs. They are kept off the returned list so that its layout, which
        callers index by position, does not change. For an adaptive run only the accepted field
        steps are kept.
        """
        M_avg = np.asarray(result.pop())
        self.M_avg = M_avg[:n_accepted] if n_accepted is not None else M_avg
        H_ext_applied = np.asarray(result.pop())
        self.H_ext_applied = H_ext_applied[:n_accepted] if n_accepted is not None else H_ext_applied
        min_eig = np.asarray(result.pop())
        min_status = np.asarray(result.pop())
        min_torque = np.asarray(result.pop())
        min_iter = np.asarray(result.pop())
        n_feval = np.asarray(result.pop())
        E_out = np.asarray(result.pop())
        if n_accepted is not None:
            E_out = E_out[:, :n_accepted, :]
            n_feval = n_feval[:n_accepted]
            min_iter = min_iter[:n_accepted]
            min_torque = min_torque[:n_accepted]
            min_status = min_status[:n_accepted]
            min_eig = min_eig[:n_accepted]
        self.E_out = E_out
        self.n_feval = n_feval
        self.min_iter = min_iter
        self.min_torque = min_torque
        self.min_status = min_status
        self.min_eig = min_eig

    @property
    def hysteresis_solver(self) -> int:
        return self._hysteresis_solver

    @hysteresis_solver.setter
    def hysteresis_solver(self, val: str = "static") -> None:
        try:
            self._hysteresis_solver = {"static": 1, "adaptive": 2}[val]
        except KeyError as error:
            raise ValueError(
                "hysteresis_solver must be 'static' or 'adaptive'"
            ) from error

    @property
    def n_macro(self) -> list | np.ndarray | None:
        return self._n_macro

    @n_macro.setter
    def n_macro(self, val: list | np.ndarray | None) -> None:
        self._n_macro = np.zeros(shape=3, dtype=np.int32, order="F")

        if val is None:
            pass

        elif isinstance(val, (list, np.ndarray)):
            self._n_macro[:] = val

    @property
    def shiftVec(self) -> list | np.ndarray | None:
        return self._shiftVec

    @shiftVec.setter
    def shiftVec(self, val: list | np.ndarray | None) -> None:
        self._shiftVec = np.zeros(shape=3, dtype=np.float64, order="F")

        if val is None:
            pass

        elif isinstance(val, (list, np.ndarray)):
            self._shiftVec[:] = val

    @property
    def macroShape(self) -> list | np.ndarray | None:
        return self._macroShape

    @macroShape.setter
    def macroShape(self, val: list | np.ndarray | None) -> None:
        self._macroShape = np.ones(shape=3, dtype=np.float64, order="F")

        if val is None:
            pass

        elif isinstance(val, (list, np.ndarray)):
            self._macroShape[:] = val

    @property
    def sampleShape(self) -> list | np.ndarray | None:
        return self._sampleShape

    @sampleShape.setter
    def sampleShape(self, val: list | np.ndarray | None) -> None:
        self._sampleShape = np.ones(shape=3, dtype=np.float64, order="F")

        if val is None:
            pass

        elif isinstance(val, (list, np.ndarray)):
            self._sampleShape[:] = val

    @property
    def exchPBC(self) -> np.ndarray:
        return self._exchPBC

    @exchPBC.setter
    def exchPBC(self, val: list | tuple | np.ndarray | None) -> None:
        self._exchPBC = np.zeros(shape=3, dtype=np.int32)

        if val is None:
            pass

        elif isinstance(val, (list, tuple, np.ndarray)):
            val_arr = np.asarray(val, dtype=np.int32)
            assert val_arr.shape == (3,), "exchPBC must be an array of length 3"
            assert np.all((val_arr == 0) | (val_arr == 1)), "exchPBC elements must be 0 or 1"
            self._exchPBC[:] = val_arr

    @property
    def usereturnhall(self) -> int | None:
        return self._usereturnhall

    @usereturnhall.setter
    def usereturnhall(self, val: bool | None = None) -> None:
        self._usereturnhall = 1 if val else 0

    def run_simulation(
            self, t_end: float, nt: int, fct_h_ext: Callable, nt_h_ext: int
    ) -> list[np.ndarray | int]:
        """
        Run the micromagnetic simulation.

        Params:
            t_end: End time of the simulation.
            nt: Number of timesteps.
            fct_h_ext: Function to calculate the external field at each timestep.
            nt_h_ext: Number of time coordinates at which to evaluate fct_h_ext.
                      Evaluation times are uniformly distributed from t=0 to t=t_end
                      If solver = "dynamic", a single time-varying magnetic field is constructed
                       by linear interpolation of the evaluation points.
                      If solver = "explicit" or "explicit_ll", then each of the nt_h_ext field
                       evaluations are treated as a distinct, constant field and the equilibrium
                       solution is computed for each field, by the energy minimizer ("explicit")
                       or by integrating the Landau-Lifshitz equation ("explicit_ll")

        Outputs:
            A list containing the simulation results.
            [0] t_out (np.ndarray): Time output array.
            [1] M_out (np.ndarray): Magnetization output array.
            [2] pts (np.ndarray): Points output array.
            [3] H_exc (np.ndarray): Exchange field output array.
            [4] H_ext (np.ndarray): External field output array.
            [5] H_dem (np.ndarray): Demagnetizing field output array.
            [6] H_ani (np.ndarray): Anisotropy field output array.
            [7] Exch_mat_ntot (int): Total number of exchange matrix elements.
            [8] Exch_mat_r (np.ndarray): Exchange matrix row indices.
            [9] Exch_mat_c (np.ndarray): Exchange matrix column indices.
            [10] Exch_mat_v (np.ndarray): Exchange matrix values.
            [11] Exch_mat_nr (int): Number of rows in the exchange matrix.
            [12] Exch_mat_nc (int): Number of columns in the exchange matrix.

        """
        h_ext = np.zeros(shape=(nt_h_ext, 4), dtype=np.float64, order="F")
        h_ext[:, 0] = np.linspace(0, t_end, nt_h_ext)
        h_ext[:, 1:4] = fct_h_ext(np.linspace(0, t_end, nt_h_ext))

        if self.solver == 2: # dynamic solver
            nt_h_ext_out = 1
        else:
            nt_h_ext_out = nt_h_ext 

        if self.solver not in (1, 2, 3):
            raise ValueError("solver must be 'explicit', 'explicit_ll' or 'dynamic'")

        result = magtensesource.fortrantopythonio.runmicromagsimulation(
            ntot=self.ntot,
            grid_type=self.grid_type,
            grid_n=self.grid_n,
            grid_l=self.grid_L,
            u_ea=self.u_ea,
            problemmode=self.prob_mode,
            solver=self._run_solver(),
            a0=self.A0,
            ms=self.Ms,
            k0=self.K0,
            k1=self._per_cell_or_zero("_K1"),
            k2=self._per_cell_or_zero("_K2"),
k0_arr=self._optional_array("_K0_arr", np.zeros((1, 6, 3), order="F")),
            crysaxis=self._optional_array("_CrysAxis", np.asfortranarray(np.eye(3)[np.newaxis])),
            gamma=self.gamma,
            alpha_mm=self.alpha_mm,
            temperature=self._per_cell_or_zero("_T"),
nt_hext=nt_h_ext,
            nt_hext_out = nt_h_ext_out,
            **self._field_output_extents(nt, nt_h_ext_out),
            **self._m_output_extents(nt, nt_h_ext_out),
            hext=h_ext,
            nt=nt,
            t=np.linspace(0, t_end, nt),
            m0=self._m0_flat(),
dem_thres=self.dem_thres,
            usecuda=self.cuda,
            dem_appr=self.dem_appr,
            n_ret=self.N_ret,
            n_file_out=self.N_file_out,
            n_load=self.N_load,
            n_file_in=self.N_file_in,
            settimedis=self.setTimeDis,
            nt_alpha=self.nt_alpha,
            alphat=self.alphat,
            tol=self.tol,
            thres=self.thres,
            usecvode=self.cvode,
            usedemag=self.usedemag,
            nt_conv=self.nt_conv,
            t_conv=self.t_conv,
            conv_tol=self.conv_tol,
            grid_pts=self._optional_array("_grid_pts", np.zeros((1, 3), order="F")),
            grid_ele=self.grid_ele,
            grid_nod=self.grid_nod,
            grid_nnod=self.grid_nnod,
            exch_nval=self.exch_nval,
            exch_nrow=self.exch_nrow,
            exch_val=self.exch_val,
            exch_rows=self.exch_rows,
            exch_cols=self.exch_cols,
            grid_abc=self._optional_array("_grid_abc", np.zeros((1, 3), order="F")),
            n_ave=self.N_ave,
            cv=self.cv,
            usereturnhall=self.usereturnhall,
            useavgn=self.useavgn,
            exch_weigh=self.exch_weigh,
            exch_meth=self.exch_meth,
            exch_intpn=self.exch_intpn,
            passexch=self.passexch,
            exch_ncols=self.exch_ncols,
            exch_presize=self.exch_presize,
            n_macro=self.n_macro,
            shiftvec=self.shiftVec,
            macroshape=self.macroShape,
            sampleshape=self.sampleShape,
            exchpbc=self.exchPBC,
            hysteresis_solver=1,
            h_start=np.zeros(3, dtype=np.float64),
            h_end=np.zeros(3, dtype=np.float64),
            dh_initial=0.0,
            dh_min=0.0,
            dh_max=0.0,
            maxhextsteps=0,
            dm_min=0.0,
            dm_target=0.0,
            dm_reject=0.0,
            dm_abort=0.0,
            dh_grow=0.0,
            dh_shrink=0.0,
            switch_refine_dh=0.0,
            use_switch_refine=0,
            min_tol=self.min_tol,
            min_maxiter=self.min_maxiter,
            min_maxrot=self.min_maxrot,
            min_fallback=self.min_fallback,
            min_saddle_check=self.min_saddle_check,
            min_predictor=self.min_predictor,
            min_stall_window=self.min_stall_window,
            min_stall_mult=self.min_stall_mult,
            min_stall_dh_factor=self.min_stall_dH_factor,
            min_precond=self.min_precond,
            dummy_run=self.dummy_run,
            usecdfmm=self.use_cdfmm,
            cdfmm_order=self.cdfmm_order,
            cdfmm_depth=self.cdfmm_depth,
            cdfmm_basis=self.cdfmm_basis,
            cdfmm_precision=self.cdfmm_precision,
            cdfmm_tree=self.cdfmm_tree,
            cdfmm_capacity=self.cdfmm_capacity,
            cdfmm_max_depth=self.cdfmm_max_depth,
            cdfmm_root=self._resolved_cdfmm_root(),
            log_dir=self.log_dir,
            timer_log_file=self.timer_log_file,
            trace_log_file=self.trace_log_file,
            window_enabled=self.window_enabled,
            window_interval=self.window_interval,
            trace_enabled=self.trace_enabled,
            timer_enabled=self.timer_enabled,
            flush_each=self.flush_each,
            trace_verbose=self.trace_verbose,
            rng_seed=self.rng_seed,
            n_phase=self.n_phase,
            phase_id=self.phase_id,
            a_int=self.A_int,
            dmi_d=self._dmi_per_cell(self.dmi_D, "dmi_D"),
            dmi_n=self.dmi_n,
            dmi_d_bulk=self._dmi_per_cell(self.dmi_D_bulk, "dmi_D_bulk"),
            sot_j=self._sot_j_per_cell(),
            sot_theta=self.sot_theta,
            sot_xi=self.sot_xi,
            sot_tf=self.sot_tF,
            sot_n=self.sot_n,
            sot_profile=self._sot_profile_table(),
            sot_sigma=self._sot_sigma_per_cell(),
            stt_j=self._stt_j_per_cell(),
            stt_p=self.stt_P,
            stt_beta=self.stt_beta,
            stt_profile=self._stt_profile_table(),
            **self._slonc_args(),
        )

        result = list(result)
        self._store_diagnostics(result)
        result.pop(7)  # n_Hext_accepted is only public for adaptive hysteresis.
        n_tot_Exch = result[7]
        result[8] = result[8][:n_tot_Exch]  # ExchMat_r
        result[9] = result[9][:n_tot_Exch]  # ExchMat_c
        result[10] = result[10][:n_tot_Exch]  # ExchMat_v

        return result

    def run_hysteresis(
            self, H_ext: np.ndarray
    ) -> list[np.ndarray | int]:
        """
        Run the micromagnetic hysteresis simulation.

        Params:
            t_end: End time of the simulation.
            nt: Number of timesteps.
            fct_h_ext: Function to calculate the external field at each timestep.
            nt_h_ext: Number of timesteps for the external field.

        Outputs:
            A list containing the simulation results.
            [0] t_out (np.ndarray): Time output array.
            [1] M_out (np.ndarray): Magnetization output array.
            [2] pts (np.ndarray): Points output array.
            [3] H_exc (np.ndarray): Exchange field output array.
            [4] H_ext (np.ndarray): External field output array.
            [5] H_dem (np.ndarray): Demagnetizing field output array.
            [6] H_ani (np.ndarray): Anisotropy field output array.
            [7] Exch_mat_ntot (int): Total number of exchange matrix elements.
            [8] Exch_mat_r (np.ndarray): Exchange matrix row indices.
            [9] Exch_mat_c (np.ndarray): Exchange matrix column indices.
            [10] Exch_mat_v (np.ndarray): Exchange matrix values.
            [11] Exch_mat_nr (int): Number of rows in the exchange matrix.
            [12] Exch_mat_nc (int): Number of columns in the exchange matrix.

        """

        if self.hysteresis_solver != 1:
            raise ValueError(
                "run_hysteresis requires hysteresis_solver='static'"
            )

        #----------- we always run hysteresis with explicit solver so no need to check here
        nt_h_ext = H_ext.shape[0]
        nt_h_ext_out = nt_h_ext

        if self.solver not in (1, 2, 3):
            raise ValueError("solver must be 'explicit', 'explicit_ll' or 'dynamic'")


        result = magtensesource.fortrantopythonio.runmicromagsimulation(
            ntot=self.ntot,
            grid_type=self.grid_type,
            grid_n=self.grid_n,
            grid_l=self.grid_L,
            u_ea=self.u_ea,
            problemmode=self.prob_mode,
            solver=self._run_solver(),
            a0=self.A0,
            ms=self.Ms,
            k0=self.K0,
            k1=self._per_cell_or_zero("_K1"),
            k2=self._per_cell_or_zero("_K2"),
k0_arr=self._optional_array("_K0_arr", np.zeros((1, 6, 3), order="F")),
            crysaxis=self._optional_array("_CrysAxis", np.asfortranarray(np.eye(3)[np.newaxis])),
            gamma=self.gamma,
            alpha_mm=self.alpha_mm,
            temperature=self._per_cell_or_zero("_T"),
nt_hext=nt_h_ext,
            nt_hext_out = nt_h_ext_out,
            **self._field_output_extents(self.nt, nt_h_ext_out),
            **self._m_output_extents(self.nt, nt_h_ext_out),
            hext=H_ext,
            nt=self.nt,
            t=self.t,
            m0=self._m0_flat(),
dem_thres=self.dem_thres,
            usecuda=self.cuda,
            dem_appr=self.dem_appr,
            n_ret=self.N_ret,
            n_file_out=self.N_file_out,
            n_load=self.N_load,
            n_file_in=self.N_file_in,
            settimedis=self.setTimeDis,
            nt_alpha=self.nt_alpha,
            alphat=self.alphat,
            tol=self.tol,
            thres=self.thres,
            usecvode=self.cvode,
            usedemag=self.usedemag,
            nt_conv=self.nt_conv,
            t_conv=self.t_conv,
            conv_tol=self.conv_tol,
            grid_pts=self._optional_array("_grid_pts", np.zeros((1, 3), order="F")),
            grid_ele=self.grid_ele,
            grid_nod=self.grid_nod,
            grid_nnod=self.grid_nnod,
            exch_nval=self.exch_nval,
            exch_nrow=self.exch_nrow,
            exch_val=self.exch_val,
            exch_rows=self.exch_rows,
            exch_cols=self.exch_cols,
            grid_abc=self._optional_array("_grid_abc", np.zeros((1, 3), order="F")),
            n_ave=self.N_ave,
            cv=self.cv,
            usereturnhall=self.usereturnhall,
            useavgn=self.useavgn,
            exch_weigh=self.exch_weigh,
            exch_meth=self.exch_meth,
            exch_intpn=self.exch_intpn,
            passexch=self.passexch,
            exch_ncols=self.exch_ncols,
            exch_presize=self.exch_presize,
            n_macro=self.n_macro,
            shiftvec=self.shiftVec,
            macroshape=self.macroShape,
            sampleshape=self.sampleShape,
            exchpbc=self.exchPBC,
            hysteresis_solver=self.hysteresis_solver,
            h_start=np.zeros(3, dtype=np.float64),
            h_end=np.zeros(3, dtype=np.float64),
            dh_initial=0.0,
            dh_min=0.0,
            dh_max=0.0,
            maxhextsteps=0,
            dm_min=0.0,
            dm_target=0.0,
            dm_reject=0.0,
            dm_abort=0.0,
            dh_grow=0.0,
            dh_shrink=0.0,
            switch_refine_dh=0.0,
            use_switch_refine=0,
            min_tol=self.min_tol,
            min_maxiter=self.min_maxiter,
            min_maxrot=self.min_maxrot,
            min_fallback=self.min_fallback,
            min_saddle_check=self.min_saddle_check,
            min_predictor=self.min_predictor,
            min_stall_window=self.min_stall_window,
            min_stall_mult=self.min_stall_mult,
            min_stall_dh_factor=self.min_stall_dH_factor,
            min_precond=self.min_precond,
            dummy_run=self.dummy_run,
            usecdfmm=self.use_cdfmm,
            cdfmm_order=self.cdfmm_order,
            cdfmm_depth=self.cdfmm_depth,
            cdfmm_basis=self.cdfmm_basis,
            cdfmm_precision=self.cdfmm_precision,
            cdfmm_tree=self.cdfmm_tree,
            cdfmm_capacity=self.cdfmm_capacity,
            cdfmm_max_depth=self.cdfmm_max_depth,
            cdfmm_root=self._resolved_cdfmm_root(),
            log_dir=self.log_dir,
            timer_log_file=self.timer_log_file,
            trace_log_file=self.trace_log_file,
            window_enabled=self.window_enabled,
            window_interval=self.window_interval,
            trace_enabled=self.trace_enabled,
            timer_enabled=self.timer_enabled,
            flush_each=self.flush_each,
            trace_verbose=self.trace_verbose,
            rng_seed=self.rng_seed,
            n_phase=self.n_phase,
            phase_id=self.phase_id,
            a_int=self.A_int,
            dmi_d=self._dmi_per_cell(self.dmi_D, "dmi_D"),
            dmi_n=self.dmi_n,
            dmi_d_bulk=self._dmi_per_cell(self.dmi_D_bulk, "dmi_D_bulk"),
            sot_j=self._sot_j_per_cell(),
            sot_theta=self.sot_theta,
            sot_xi=self.sot_xi,
            sot_tf=self.sot_tF,
            sot_n=self.sot_n,
            sot_profile=self._sot_profile_table(),
            sot_sigma=self._sot_sigma_per_cell(),
            stt_j=self._stt_j_per_cell(),
            stt_p=self.stt_P,
            stt_beta=self.stt_beta,
            stt_profile=self._stt_profile_table(),
            **self._slonc_args(),
        )

        result = list(result)
        self._store_diagnostics(result)
        result.pop(7)  # n_Hext_accepted is only public for adaptive hysteresis.
        n_tot_Exch = result[7]
        result[8] = result[8][:n_tot_Exch]  # ExchMat_r
        result[9] = result[9][:n_tot_Exch]  # ExchMat_c
        result[10] = result[10][:n_tot_Exch]  # ExchMat_v

        return result

    def run_hysteresis_adaptive(
            self,
            H_start: np.ndarray,
            H_end: np.ndarray,
            dH_initial: float,
            dH_min: float,
            dH_max: float,
            max_steps: int,
            dM_min: float = 1e-3,
            dM_target: float = 1e-2,
            dM_reject: float = 5e-2,
            dH_grow: float = 2.0,
            dH_shrink: float = 0.25,
            switch_refine_dH: float | None = None,
            dM_abort: float = 1.5,
    ) -> list[np.ndarray | int]:
        """
        Run a micromagnetic hysteresis simulation with adaptive external-field steps.

        Step control: every trial field is a full relaxation from the last accepted state and
        ``dM``, the change of the mean magnetisation vector, decides. The mean is weighted by the
        moment of every cell, ``<m> = sum_i Ms_i V_i m_i / sum_i Ms_i V_i``, so that on a refined
        mesh the many small tiles and a soft phase of low ``Ms`` count by their moment, not by
        their number; on a uniform grid of one material it is the plain average. A trial is redone
        with half the step when ``dM > dM_reject``, when the mean magnetisation along the sweep
        changes sign and the step is above ``switch_refine_dH``, or when the minimizer did not
        converge; nothing is redone once the step is at ``dH_min``, so a switching event is
        resolved to ``dH_min``. The rejected trial of a switch is kept as a bracket (the step never
        passes the field known to have switched, and the pre-switch step is restored right after
        the switch). After an accepted step the step is scaled by ``0.9 dM_target / dM``, clamped
        per step to ``[dH_shrink, dH_grow]`` (so these are per-step limits, not fixed factors),
        floored at ``dH_min`` and capped at ``dH_max``. An approaching instability shortens the
        step early: for the minimizer from the lowest Hessian eigenvalue (``min_saddle_check = 2``),
        for the time integration when the relaxation cost jumps by more than 3x. ``dM_min`` is
        accepted for compatibility and unused. A time integration that ran out of its window is
        accepted and reported with ``min_status = -2``.

        Short-circuit (minimizer only): a trial above ``dH_min`` is abandoned as soon as its mean
        has moved by ``dM_abort * dM_reject`` - checked every 10 minimizer iterations and around
        the LL fallback - and rejected like a ``dM`` rejection, instead of being relaxed to the end
        (or through the fallback) first. ``dM_abort`` must be 0 (off) or at least 1; above 1 the
        margin covers a descent whose mean overshoots and comes back. At ``dH_min`` nothing is
        rejected, so a switching event is still relaxed in full there.

        The adaptive accept/reject loop is executed by the Fortran backend in a
        single call. Output arrays are preallocated to ``max_steps`` in Fortran
        and sliced here to include only accepted field steps.

        The first field state is ``m0`` relaxed at ``H_start``, so it is an
        equilibrium like every later one and the first step is measured
        against it; ``m0`` does not need to be relaxed beforehand.
        """

        if self.hysteresis_solver != 2:
            raise ValueError(
                "run_hysteresis_adaptive requires hysteresis_solver='adaptive'"
            )
        if self.solver not in (1, 3):
            raise ValueError("Adaptive hysteresis requires solver='explicit' or 'explicit_ll'")

        H_start = np.asarray(H_start, dtype=np.float64)
        H_end = np.asarray(H_end, dtype=np.float64)
        if H_start.shape != (3,) or H_end.shape != (3,):
            raise ValueError("H_start and H_end must be 3-vectors")
        if max_steps <= 0:
            raise ValueError("max_steps must be positive")
        if dH_initial <= 0 or dH_min <= 0 or dH_max <= 0:
            raise ValueError("dH_initial, dH_min and dH_max must be positive")
        if dH_min > dH_max:
            raise ValueError("dH_min must be smaller than or equal to dH_max")
        if np.allclose(H_start, H_end, rtol=0.0, atol=0.0):
            raise ValueError("H_start and H_end must differ")
        if dH_grow <= 1.0:
            raise ValueError("dH_grow must be larger than 1")
        if not (0.0 < dH_shrink < 1.0):
            raise ValueError("dH_shrink must be between 0 and 1")
        if dM_abort != 0.0 and not dM_abort >= 1.0:
            raise ValueError("dM_abort must be 0 (off) or at least 1")

        # The Fortran loop records the starting field in slot 1 and then one slot per accepted
        # step, so it needs max_steps + 1 slots. Sizing these to max_steps overran problem%Hext
        # by one row on the last step and left the returned M/H arrays one field short of
        # solution%M_out, which made the copy-out a non-conforming array assignment.
        nt_h_ext = int(max_steps) + 1
        nt_h_ext_out = int(max_steps) + 1
        use_switch_refine = switch_refine_dH is not None
        switch_refine_value = float(switch_refine_dH) if use_switch_refine else 0.0
        if use_switch_refine and switch_refine_value <= 0:
            raise ValueError("switch_refine_dH must be positive when provided")

        h_ext = np.zeros(shape=(nt_h_ext, 4), dtype=np.float64, order="F")
        h_ext[:, 1:4] = H_start

        result = magtensesource.fortrantopythonio.runmicromagsimulation(
            ntot=self.ntot,
            grid_type=self.grid_type,
            grid_n=self.grid_n,
            grid_l=self.grid_L,
            u_ea=self.u_ea,
            problemmode=self.prob_mode,
            solver=self._run_solver(),
            a0=self.A0,
            ms=self.Ms,
            k0=self.K0,
            k1=self._per_cell_or_zero("_K1"),
            k2=self._per_cell_or_zero("_K2"),
k0_arr=self._optional_array("_K0_arr", np.zeros((1, 6, 3), order="F")),
            crysaxis=self._optional_array("_CrysAxis", np.asfortranarray(np.eye(3)[np.newaxis])),
            gamma=self.gamma,
            alpha_mm=self.alpha_mm,
            temperature=self._per_cell_or_zero("_T"),
nt_hext=nt_h_ext,
            nt_hext_out=nt_h_ext_out,
            **self._field_output_extents(self.nt, nt_h_ext_out),
            **self._m_output_extents(self.nt, nt_h_ext_out),
            hext=h_ext,
            nt=self.nt,
            t=self.t,
            m0=self._m0_flat(),
dem_thres=self.dem_thres,
            usecuda=self.cuda,
            dem_appr=self.dem_appr,
            n_ret=self.N_ret,
            n_file_out=self.N_file_out,
            n_load=self.N_load,
            n_file_in=self.N_file_in,
            settimedis=self.setTimeDis,
            nt_alpha=self.nt_alpha,
            alphat=self.alphat,
            tol=self.tol,
            thres=self.thres,
            usecvode=self.cvode,
            usedemag=self.usedemag,
            nt_conv=self.nt_conv,
            t_conv=self.t_conv,
            conv_tol=self.conv_tol,
            grid_pts=self._optional_array("_grid_pts", np.zeros((1, 3), order="F")),
            grid_ele=self.grid_ele,
            grid_nod=self.grid_nod,
            grid_nnod=self.grid_nnod,
            exch_nval=self.exch_nval,
            exch_nrow=self.exch_nrow,
            exch_val=self.exch_val,
            exch_rows=self.exch_rows,
            exch_cols=self.exch_cols,
            grid_abc=self._optional_array("_grid_abc", np.zeros((1, 3), order="F")),
            n_ave=self.N_ave,
            cv=self.cv,
            usereturnhall=self.usereturnhall,
            useavgn=self.useavgn,
            exch_weigh=self.exch_weigh,
            exch_meth=self.exch_meth,
            exch_intpn=self.exch_intpn,
            passexch=self.passexch,
            exch_ncols=self.exch_ncols,
            exch_presize=self.exch_presize,
            n_macro=self.n_macro,
            shiftvec=self.shiftVec,
            macroshape=self.macroShape,
            sampleshape=self.sampleShape,
            exchpbc=self.exchPBC,
            hysteresis_solver=self.hysteresis_solver,
            h_start=H_start,
            h_end=H_end,
            dh_initial=float(dH_initial),
            dh_min=float(dH_min),
            dh_max=float(dH_max),
            maxhextsteps=int(max_steps),
            dm_min=float(dM_min),
            dm_target=float(dM_target),
            dm_reject=float(dM_reject),
            dm_abort=float(dM_abort),
            dh_grow=float(dH_grow),
            dh_shrink=float(dH_shrink),
            switch_refine_dh=switch_refine_value,
            use_switch_refine=int(use_switch_refine),
            min_tol=self.min_tol,
            min_maxiter=self.min_maxiter,
            min_maxrot=self.min_maxrot,
            min_fallback=self.min_fallback,
            min_saddle_check=self.min_saddle_check,
            min_predictor=self.min_predictor,
            min_stall_window=self.min_stall_window,
            min_stall_mult=self.min_stall_mult,
            min_stall_dh_factor=self.min_stall_dH_factor,
            min_precond=self.min_precond,
            dummy_run=self.dummy_run,
            usecdfmm=self.use_cdfmm,
            cdfmm_order=self.cdfmm_order,
            cdfmm_depth=self.cdfmm_depth,
            cdfmm_basis=self.cdfmm_basis,
            cdfmm_precision=self.cdfmm_precision,
            cdfmm_tree=self.cdfmm_tree,
            cdfmm_capacity=self.cdfmm_capacity,
            cdfmm_max_depth=self.cdfmm_max_depth,
            cdfmm_root=self._resolved_cdfmm_root(),
            log_dir=self.log_dir,
            timer_log_file=self.timer_log_file,
            trace_log_file=self.trace_log_file,
            window_enabled=self.window_enabled,
            window_interval=self.window_interval,
            trace_enabled=self.trace_enabled,
            timer_enabled=self.timer_enabled,
            flush_each=self.flush_each,
            trace_verbose=self.trace_verbose,
            rng_seed=self.rng_seed,
            n_phase=self.n_phase,
            phase_id=self.phase_id,
            a_int=self.A_int,
            dmi_d=self._dmi_per_cell(self.dmi_D, "dmi_D"),
            dmi_n=self.dmi_n,
            dmi_d_bulk=self._dmi_per_cell(self.dmi_D_bulk, "dmi_D_bulk"),
            sot_j=self._sot_j_per_cell(),
            sot_theta=self.sot_theta,
            sot_xi=self.sot_xi,
            sot_tf=self.sot_tF,
            sot_n=self.sot_n,
            sot_profile=self._sot_profile_table(),
            sot_sigma=self._sot_sigma_per_cell(),
            stt_j=self._stt_j_per_cell(),
            stt_p=self.stt_P,
            stt_beta=self.stt_beta,
            stt_profile=self._stt_profile_table(),
            **self._slonc_args(),
        )

        result = list(result)
        n_accepted = int(result[7])
        self._store_diagnostics(result, n_accepted)
        n_tot_Exch = result[8]

        fixed_order_result = result[0:7] + result[8:14] + [n_accepted]
        for idx in (1, 3, 4, 5, 6):
            fixed_order_result[idx] = fixed_order_result[idx][:, :, :n_accepted, :]
        fixed_order_result[8] = fixed_order_result[8][:n_tot_Exch]  # ExchMat_r
        fixed_order_result[9] = fixed_order_result[9][:n_tot_Exch]  # ExchMat_c
        fixed_order_result[10] = fixed_order_result[10][:n_tot_Exch]  # ExchMat_v

        return fixed_order_result
