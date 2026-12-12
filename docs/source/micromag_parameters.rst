Micromagnetic parameter reference
========================================

This page lists every micromagnetic input parameter, its Matlab name, its
Python name and its default value. The Matlab names are the field names of the
struct that is handed to Fortran, as defined by ``getProblemFieldnames`` in
`MagTenseMicroMagIO.f90 <https://github.com/cmt-dtu-energy/MagTense/blob/master/source/MagTenseMicroMag/MagTenseMicroMagIO.f90>`_.

In Matlab, parameters that map onto an internal integer flag are set through a
``set...`` method rather than by assigning the number; those methods are named
in the tables. Integer-valued fields must be assigned as ``int32``.

In Python, most parameters are constructor arguments of ``MicromagProblem``;
those that are not are marked "attribute" and are assigned after construction.

----------------------------------------
Grid and geometry
----------------------------------------

.. list-table::
   :widths: 18 18 16 48
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``grid_n``
     - ``res``
     - required
     - Number of cells along x, y and z. For unstructured meshes use
       ``[ntot,1,1]``.
   * - ``grid_L``
     - ``grid_L``
     - ``[500e-9,125e-9,3e-9]``
     - Size of the rectangular domain in m. Only used for a uniform grid.
   * - ``grid_type``
     - ``grid_type``
     - ``uniform``
     - ``uniform`` (1), ``tetrahedron`` (2) or ``unstructuredPrisms`` (3).
       Matlab: ``setMicroMagGridType``.
   * - ``grid_pts``
     - ``grid_pts``
     - ``0``
     - ``(ntot,3)`` cell centres for the two unstructured grid types.
   * - ``grid_abc``
     - ``grid_abc``
     - ``0``
     - ``(ntot,3)`` full side lengths of the prisms, ``unstructuredPrisms``
       only.
   * - ``grid_nod``
     - ``grid_nod``
     - ``0``
     - Node coordinates of a tetrahedral mesh.
   * - ``grid_ele``
     - ``grid_ele``
     - ``0``
     - Node indices of each tetrahedral element.
   * - ``grid_nnod``
     - ``grid_nnod``
     - ``0``
     - Number of nodes in the tetrahedral mesh.

See :ref:`Grids and meshes`.

----------------------------------------
Material and anisotropy
----------------------------------------

.. list-table::
   :widths: 18 18 16 48
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``Ms``
     - ``Ms``
     - ``8e5``
     - Saturation magnetization [A/m], per cell.
   * - ``A0``
     - ``A0``
     - ``1.3e-11``
     - Exchange stiffness [J/m], per cell.
   * - ``K0``
     - ``K0``
     - ``0``
     - Uniaxial anisotropy constant [J/m^3], per cell.
   * - ``K1``, ``K2``
     - ``K1``, ``K2``
     - ``0``
     - Cubic anisotropy constants [J/m^3], per cell.
   * - ``K0_arr``
     - ``K0_arr``
     - ``0``
     - ``(ntot,6,3)`` general anisotropy expansion [J/m^3].
   * - ``CrysAxis``
     - ``CrysAxis``
     - identity
     - ``(ntot,3,3)`` local crystal coordinate system.
   * - ``u_ea``
     - ``u_ea``
     - ``0``
     - ``(ntot,3)`` uniaxial easy axis. Python: attribute.
   * - ``alpha``
     - ``alpha``
     - ``4.42e3``
     - Damping constant :math:`\alpha` of the Landau-Lifshitz equation
       [m/(A s)]; :math:`\alpha_\mathrm{G}\gamma_0/(1 + \alpha_\mathrm{G}^2)`
       for a Gilbert damping :math:`\alpha_\mathrm{G}`, see
       :ref:`Gilbert damping and the Landau-Lifshitz parameters`. Zero switches
       to the ``alphat`` table.
   * - ``gamma``
     - ``gamma``
     - ``2.21e5``
     - Precession constant :math:`\gamma` of the Landau-Lifshitz equation
       [m/(A s)]; :math:`\gamma_0/(1 + \alpha_\mathrm{G}^2)` for the
       gyromagnetic ratio :math:`\gamma_0`. Zero removes precession.
   * - ``alphat``, ``nt_alpha``
     - ``t_alpha``, ``alpha_fct``
     - ``0``
     - Tabulated time-dependent damping. Matlab: ``setAlpha``.
   * - ``m0``
     - ``m0``
     - random
     - ``(ntot,3)`` initial reduced magnetization. Normalised on input.

See :ref:`Material parameters` and :ref:`Magnetocrystalline anisotropy`.

----------------------------------------
Solver, time and applied field
----------------------------------------

.. list-table::
   :widths: 18 18 16 48
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``solver``
     - ``solver``
     - ``Dynamic``
     - ``ExplicitLL`` (1), ``Dynamic`` (2) or ``Explicit`` (3), see
       :ref:`Solver type`. Matlab: ``setMicroMagSolver``.
   * - ``ProblemMod``
     - ``prob_mode``
     - ``new``
     - ``new`` (1) or ``old`` (2). Matlab:
       ``setMicroMagProblemMode``.
   * - ``t``, ``nt``
     - ``t_end``, ``nt``
     - ``linspace(0,1,1000)``
     - Output times. Matlab: ``setTime``. In Python these are arguments of
       ``run_simulation``.
   * - ``Hext``, ``nt_Hext``
     - ``fct_h_ext``, ``nt_h_ext``
     - zero field
     - Applied field table of ``[t,Hx,Hy,Hz]`` rows [A/m]. Matlab:
       ``setHext``.
   * - ``tol``
     - ``tol``
     - ``1e-4``
     - Relative tolerance of the ODE solver.
   * - ``thres``
     - ``thres``
     - ``1e-6``
     - Threshold below which a solution component is treated as zero.
   * - ``t_conv``, ``nt_conv``
     - ``nt_conv``
     - ``0``, ``1``
     - Convergence-check times. Matlab:
       ``setConvergenceCheckTime``.
   * - ``min_tol``
     - ``min_tol``
     - ``1e-5``
     - Minimizer convergence criterion on the largest relative torque, see
       :ref:`Energy minimizer`.
   * - ``min_maxiter``
     - ``min_maxiter``
     - ``10000``
     - Minimizer iteration cap per applied field.
   * - ``min_maxrot``
     - ``min_maxrot``
     - ``0.3``
     - Largest rotation of a cell per minimizer iteration [rad].
   * - ``min_fallback``
     - ``min_fallback``
     - ``1``
     - Fall back to the time integration when the minimizer stalls.
   * - ``min_saddle``
     - ``min_saddle_check``
     - ``2``
     - 1: nudge a converged state and relax again, so that a saddle point is not
       mistaken for a minimum. 2: compute the lowest eigenvalue of the energy
       Hessian instead (returned as ``min_eig``). 0: accept the state.
   * - ``min_pred``
     - ``min_predictor``
     - ``1``
     - Start each applied field from the secant extrapolation of the two
       previous equilibria instead of from the previous one.
   * - ``conv_tol``
     - ``conv_tol``
     - ``1e-4``
     - Convergence criterion.
   * - ``setTimeDis``
     - ``setTimeDis``
     - ``10``
     - Progress is reported every n'th step.
   * - ``useCVODE``
     - ``cvode``
     - ``0``
     - Use CVODE instead of RKSuite. Matlab: ``setUseCVODE``.
   * - ``useCuda``
     - ``cuda``
     - ``0``
     - Evaluate the demagnetization field on a GPU. Matlab: ``setUseCuda``.

See :ref:`Solvers and time integration`.

----------------------------------------
Adaptive hysteresis parameters
----------------------------------------

.. list-table::
   :widths: 18 22 16 44
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``adaptiveHext``
     - ``hysteresis_solver``
     - ``0`` / ``static``
     - ``1`` / ``adaptive`` enables adaptive field stepping.
   * - ``maxHextSteps``
     - ``max_steps``
     - ``1000``
     - Maximum number of accepted field steps.
   * - ``H_start``, ``H_end``
     - ``H_start``, ``H_end``
     - ``[0 0 0]``
     - Start and end applied field [A/m].
   * - ``dH_initial``
     - ``dH_initial``
     - ``1e3``
     - First field step [A/m].
   * - ``dH_min``, ``dH_max``
     - ``dH_min``, ``dH_max``
     - ``1e1``, ``1e5``
     - Smallest and largest allowed field step [A/m].
   * - ``dH_grow``
     - ``dH_grow``
     - ``2.0``
     - Largest per-step growth of the adaptive field step.
   * - ``dH_shrink``
     - ``dH_shrink``
     - ``0.25``
     - Smallest per-step shrink of the adaptive field step.
   * - ``dM_min``
     - ``dM_min``
     - ``1e-3``
     - Unused by the step controller, kept for compatibility.
   * - ``dM_target``
     - ``dM_target``
     - ``1e-2``
     - Magnetization change per step the adaptive field step aims for.
   * - ``dM_reject``
     - ``dM_reject``
     - ``5e-2``
     - Reject and retry the step above this magnetization change.
   * - ``switch_refdH``, ``use_sw_ref``
     - ``switch_refine_dH``
     - ``0``, ``0``
     - Largest step accepted across a magnetization sign change [A/m].

See :ref:`Adaptive hysteresis`.

----------------------------------------
Exchange
----------------------------------------

.. list-table::
   :widths: 18 20 16 46
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``exch_meth``
     - ``exch_meth``
     - ``Sushi``
     - ``DirectLaplacianNeumann`` (1), ``GGNeumann`` (2), ``CellHessian`` (3)
       or ``Sushi`` (4). Matlab: ``setMicroMagExchMethod``. Python: the names
       in lower case. The default is ``Sushi``; a uniform grid does not use it.
   * - ``exch_intpn``
     - ``exch_intpn``
     - ``Extended``
     - ``Extended`` (1) or ``Compact`` (2). Matlab:
       ``setMicroMagExchInterpn``.
   * - ``exch_weigh``
     - ``exch_weigh``
     - ``8``
     - Exponent of the inverse-distance face weighting.
   * - ``passExch``
     - ``passexch``
     - ``0``
     - Use an externally supplied exchange matrix. Matlab:
       ``setMicroMagpassExch`` or ``setExchangeMatrixCOO``.
   * - ``exch_nval``, ``exch_nrow``, ``exch_ncol``
     - ``exch_nval``, ``exch_nrow``, ``exch_ncols``
     - ``0`` / ``1``
     - Size of the supplied exchange matrix.
   * - ``exch_val``, ``exch_rows``, ``exch_cols``
     - ``exch_val``, ``exch_rows``, ``exch_cols``
     - ``0``
     - The supplied exchange matrix in COO form, 1-based indices.
   * - \-
     - ``exch_presize``
     - ``None``
     - Python only. Length of the returned exchange-matrix arrays as
       ``exch_presize * ntot``. ``None``: the matrix is not returned.
   * - ``exchPBC``
     - ``exchPBC``
     - ``[0 0 0]``
     - Periodic exchange boundaries along x, y and z.

See :ref:`Exchange interaction` and :ref:`Periodic exchange boundaries`.

----------------------------------------
DMI and spin torque parameters
----------------------------------------

.. list-table::
   :widths: 18 20 16 46
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``dmi_D``
     - ``dmi_D``
     - ``0``
     - Interfacial DMI constant in :math:`\mathrm{J/m^2}`, one value or one per
       cell. 0 disables the term.
   * - ``dmi_n``
     - ``dmi_n``
     - ``[0 0 1]``
     - Interface normal of the interfacial DMI.
   * - ``dmi_D_bulk``
     - ``dmi_D_bulk``
     - ``0``
     - Bulk DMI constant in :math:`\mathrm{J/m^2}`, one value or one per cell.
       0 disables the term.
   * - ``sot_J``
     - ``sot_J``
     - ``[0 0 0]``
     - Current density in the heavy metal next to each cell in
       :math:`\mathrm{A/m^2}`, one vector or ``(ntot, 3)``. Matlab:
       ``setSOTSurfaceCurrent`` sets it on one surface layer; Python:
       ``set_sot_surface_current``.
   * - ``sot_theta``
     - ``sot_theta``
     - ``0``
     - Spin Hall angle. 0 disables the torque.
   * - ``sot_xi``
     - ``sot_xi``
     - ``0``
     - Field-like torque as a fraction of the damping-like one.
   * - ``sot_tF``
     - ``sot_tF``
     - ``0``
     - Thickness in m of the ferromagnetic layer the torque is spread over.
       Has to be positive when the torque is on.
   * - ``sot_n``
     - ``sot_n``
     - ``[0 0 1]``
     - Normal from the heavy metal into the ferromagnet.
   * - ``sot_profile``
     - ``sot_profile``
     - ``[0 1]``
     - ``nt x 2`` array of time in s and a factor on ``sot_J``, for the dynamic
       solver. Python default ``None``, a constant factor 1.
   * - ``sot_sigma``
     - ``sot_sigma``
     - ``[0 0 0]``
     - Optional spin polarization, one vector or ``ntot x 3``; replaces
       ``sot_n x J/|J|`` when nonzero (only ``|sot_J|`` is used then). Python
       default ``None``.
   * - ``stt_J``
     - ``stt_J``
     - ``[0 0 0]``
     - Current density in each cell of the ferromagnet in
       :math:`\mathrm{A/m^2}`, one vector or ``(ntot, 3)``, for the Zhang-Li
       spin-transfer torque.
   * - ``stt_P``
     - ``stt_P``
     - ``0``
     - Spin polarization of the current. 0 disables the torque.
   * - ``stt_beta``
     - ``stt_beta``
     - ``0``
     - Non-adiabaticity :math:`\beta`.
   * - ``stt_profile``
     - ``stt_profile``
     - ``[0 1]``
     - ``nt x 2`` array of time in s and a factor on ``stt_J``, for the dynamic
       solver. Python default ``None``, a constant factor 1.
   * - ``slonc_J``
     - ``slonc_J``
     - ``0``
     - Current density through each cell in :math:`\mathrm{A/m^2}`, one value
       or ``ntot``, for the Slonczewski torque; positive when electrons flow
       from the fixed layer into the free layer. Python default ``None``.
   * - ``slonc_fixed``
     - ``slonc_fixed``
     - ``[0 0 1]``
     - Magnetization direction of the fixed layer, one vector or
       ``(ntot, 3)``. Python default ``None``.
   * - ``slonc_P``
     - ``slonc_P``
     - ``0``
     - Spin polarization. 0 disables the torque.
   * - ``slonc_lambda``
     - ``slonc_lambda``
     - ``1``
     - Asymmetry parameter :math:`\Lambda > 0`.
   * - ``slonc_epsp``
     - ``slonc_epsp``
     - ``0``
     - Secondary spin-torque parameter :math:`\varepsilon'`.
   * - ``slonc_d``
     - ``slonc_d``
     - ``0``
     - Free layer thickness in m; must be set with the torque.
   * - ``slonc_prof``
     - ``slonc_prof``
     - ``[0 1]``
     - ``nt x 2`` array of time in s and a factor on ``slonc_J``, for the
       dynamic solver. Python default ``None``, a constant factor 1.

See :ref:`Dzyaloshinskii-Moriya interaction`, :ref:`Spin-orbit torque` and
:ref:`Spin-transfer torque`.

----------------------------------------
Demagnetization
----------------------------------------

.. list-table::
   :widths: 18 20 16 46
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``useDemag``
     - ``usedemag``
     - ``1``
     - Include the demagnetization field. Matlab: ``setUseDemag``.
   * - ``useAvgN``
     - ``useavgn``
     - ``1``
     - Use the cell-averaged prism tensor rather than the tensor at the cell
       centre.
   * - ``N_ave``
     - ``N_ave``
     - ``[1 1 1]``
     - Numerical sub-grid averaging of the tensor over the receiving cell,
       ``unstructuredPrisms`` only.
   * - ``dem_appr``
     - ``demag_approx``
     - ``none``
     - ``none`` (1), ``threshold`` (2) or ``threshold_fraction`` (4); 3 and 5
       are earlier Fourier-space variants. Matlab:
       ``setMicroMagDemagApproximation``.
   * - ``dem_thres``
     - ``dem_thres``
     - ``0``
     - Cut-off used by the threshold approximations.
   * - ``CV``
     - ``cv``
     - ``0``
     - Coefficient of variation of a random error added to the demagnetization
       field.
   * - ``N_ret``, ``N_file_out``
     - ``filename``
     - ``1``, ``'t'``
     - Return or write the demagnetization tensor. Matlab:
       ``setReturnNFilename``.
   * - ``N_load``, ``N_file_in``
     - ``filename``
     - ``1``, ``'t'``
     - Load a stored demagnetization tensor. Matlab: ``setLoadNFilename``.

See :ref:`Demagnetization field`.

----------------------------------------
Macrogeometry and shape correction
----------------------------------------

.. list-table::
   :widths: 18 18 16 48
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``n_macro``
     - ``n_macro``
     - ``[0 0 0]``
     - Number of domain copies on each side along x, y and z.
   * - ``shiftVec``
     - ``shiftVec``
     - ``[0 0 0]``
     - Spacing between neighbouring copies [m].
   * - ``macroShape``
     - ``macroShape``
     - ``[1 1 1]``
     - Side lengths of the prism approximating the macrogeometry [m].
   * - ``sampleShape``
     - ``sampleShape``
     - ``[1 1 1]``
     - Side lengths of the prism approximating the sample [m].

See :ref:`Periodic boundaries and macrogeometry`.

----------------------------------------
Thermal parameters
----------------------------------------

.. list-table::
   :widths: 18 18 16 48
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``temperature``
     - ``T``
     - ``0``
     - Per-cell temperature [K].
   * - ``rng_seed``
     - ``rng_seed``
     - ``0``
     - Random seed: ``0`` compiler default, ``>0`` deterministic, ``<0`` from
       the clock.

See :ref:`Thermal fluctuations`.

----------------------------------------
FMM demagnetization
----------------------------------------

.. list-table::
   :widths: 18 24 14 44
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - -
     - ``use_cdfmm``
     - ``False``
     - Use dip-fmm instead of the dense demagnetization tensor. Requires
       ``USE_CDFMM=1`` and a uniform or ``unstructuredPrisms`` grid; not
       available from Matlab.
   * - -
     - ``cdfmm_order``
     - ``6``
     - Expansion order.
   * - -
     - ``cdfmm_depth``
     - ``4``
     - Depth of the uniform tree. Further tree settings (``cdfmm_tree``,
       ``cdfmm_capacity``, ``cdfmm_max_depth``, ``cdfmm_root``,
       ``cdfmm_align``) are described in :ref:`Demag field - FMM`.
   * - -
     - ``cdfmm_basis``
     - ``"spherical"``
     - Expansion basis, ``"spherical"`` or ``"cartesian"``.

See :ref:`Demag field - FMM`.

----------------------------------------
Output, tracing and timing
----------------------------------------

.. list-table::
   :widths: 18 22 16 44
   :header-rows: 1

   * - Matlab
     - Python
     - Default
     - Description
   * - ``ReturnHall``
     - ``usereturnhall``
     - ``0``
     - Return the individual effective-field terms.
   * - ``dummy_run``
     - ``dummy_run``
     - ``0``
     - Build everything but skip the time integration.
   * - ``log_dir``, ``N_log_dir``
     - ``log_dir``
     - ``'logs'``
     - Directory for the trace and timing logs. Matlab:
       ``setLogDirFilename``.
   * - ``timer_log``, ``N_timer_log``
     - ``timer_log_file``
     - ``'timing.log'``
     - Timing log file. Matlab: ``setTimerLogFilename``.
   * - ``trace_log``, ``N_trace_log``
     - ``trace_log_file``
     - ``'trace.log'``
     - Trace log file. Matlab: ``setTraceLogFilename``.
   * - ``window_ena``
     - ``window_enabled``
     - ``1``
     - Flush timing statistics at intervals rather than only at the end.
   * - ``window_int``
     - ``window_interval``
     - ``30.0``
     - Timing window length [s].
   * - ``trace_ena``
     - ``trace_enabled``
     - ``0``
     - Enable the execution trace. Significant performance cost.
   * - ``timer_ena``
     - ``timer_enabled``
     - ``0``
     - Write the timing log file. Off by default.
   * - ``flush_each``
     - ``flush_each``
     - ``1``
     - Flush the trace file after every entry.
   * - ``trace_verb``
     - ``trace_verbose``
     - ``1``
     - Only log trace events with at least this verbosity.

See :ref:`Micromagnetic output` and
:ref:`Performance, Timing & Trace Logging`.

----------------------------------------
Matlab-only convenience fields
----------------------------------------

The following fields on the Matlab problem object are used by the example
scripts to steer plotting and saving, and stay on the Matlab side:

``SaveTheResult``, ``ShowTheResult``, ``SolverType``, ``DirectoryFilename``,
``SimulationName``, ``FileName``, ``HextFct``, ``FFTdims``, ``ExternalMesh``,
``MeshType``, ``ExternalMeshFileName``, ``DemagTensorFileName`` and
``exch_mat``.
