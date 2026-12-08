Spin-orbit torque
========================================

A charge current in a heavy metal next to the ferromagnet injects a spin
current into it, which exerts a torque on the magnetization. MagTense includes
this spin-orbit torque (SOT) as a field that is added to the effective field,

.. math::

    \mathbf{H}_\mathrm{SOT} = H_D \left( \mathbf{m} \times \boldsymbol{\sigma} \right)
    + \xi\, H_D\, \boldsymbol{\sigma},
    \qquad
    H_D = \frac{\hbar\, \theta_\mathrm{SH}\, |\mathbf{J}|}{2 e\, \mu_0 M_s\, t_F},

where :math:`\mathbf{J}` is the current density in the heavy metal,
:math:`\theta_\mathrm{SH}` the spin Hall angle, :math:`t_F` the thickness of
the ferromagnetic layer the torque is spread over and :math:`\xi` the ratio of
the field-like to the damping-like torque. The direction of the spin
polarization is

.. math::

    \boldsymbol{\sigma} = \mathbf{n} \times \frac{\mathbf{J}}{|\mathbf{J}|},

with :math:`\mathbf{n}` the normal pointing from the heavy metal into the
ferromagnet. The first term of the field is the damping-like torque: for
:math:`\theta_\mathrm{SH} > 0` it turns :math:`\mathbf{m}` towards
:math:`\boldsymbol{\sigma}`. Reversing the sign of ``sot_theta`` reverses it.

The form :math:`\mathbf{m}\times(\mathbf{m}\times(\mathbf{n}\times\mathbf{J}))`
is the common one, but papers differ in the overall sign of
:math:`\boldsymbol{\sigma}` (through the sign of the spin Hall angle, the
direction of the normal and that of the electron flow). To follow a paper
directly, give the polarization with ``sot_sigma``: then
:math:`\boldsymbol{\sigma}` = ``sot_sigma`` / ``|sot_sigma|``,
:math:`H_D` uses :math:`|\mathbf{J}|` only, and ``sot_n`` and the direction of
``sot_J`` are not used. mumax3 has no spin-orbit torque of its own; it is
usually set up there as a Slonczewski torque with ``Lambda = 1``,
``Pol`` :math:`= \theta_\mathrm{SH}`, ``FixedLayer`` :math:`= \boldsymbol{\sigma}`
and the current along the film normal, and with the same
:math:`\boldsymbol{\sigma}` the two codes agree in sign and magnitude.

.. list-table::
   :widths: 20 18 62
   :header-rows: 1

   * - Matlab
     - Python
     - Description
   * - ``sot_J``
     - ``sot_J``
     - Current density in the heavy metal next to each cell in
       :math:`\mathrm{A/m^2}`: one vector for all cells or an array
       ``(ntot, 3)``. It is not a current in the cell. Cells with
       :math:`\mathbf{J} = 0` feel no torque, so no region mask is needed.
   * - ``sot_theta``
     - ``sot_theta``
     - Spin Hall angle :math:`\theta_\mathrm{SH}`. The default 0 disables the
       torque.
   * - ``sot_xi``
     - ``sot_xi``
     - Field-like torque as a fraction :math:`\xi` of the damping-like one.
       The default is 0.
   * - ``sot_tF``
     - ``sot_tF``
     - Thickness :math:`t_F` in m.
   * - ``sot_n``
     - ``sot_n``
     - Normal from the heavy metal into the ferromagnet. The default is
       ``[0 0 1]``; it is normalised when used.
   * - ``sot_profile``
     - ``sot_profile``
     - Time profile of the current: an ``nt x 2`` array of time in s and a
       factor on ``sot_J``, interpolated linearly by the dynamic solver. The
       default is a constant factor 1.
   * - ``sot_sigma``
     - ``sot_sigma``
     - Optional spin polarization :math:`\boldsymbol{\sigma}`: one vector or an
       array ``(ntot, 3)``, normalised when used. When it is given, ``sot_n``
       and the direction of ``sot_J`` are not used, only :math:`|\mathbf{J}|`.
       A cell with a current and a zero ``sot_sigma`` stops the solver. The
       default (``[0 0 0]``, Python ``None``) is
       :math:`\mathbf{n}\times\mathbf{J}/|\mathbf{J}|`.

-------------------------------------------
Spin-orbit torque in the equation of motion
-------------------------------------------

The field is inserted in the Landau-Lifshitz equation of
:ref:`The equation that is solved`. Its first term then gives the damping-like
torque :math:`\gamma H_D\, \mathbf{m}\times(\boldsymbol{\sigma}\times\mathbf{m})`
and the second the field-like torque, each with its correction of relative
size :math:`\alpha/\gamma`, exactly as the Landau-Lifshitz-Gilbert equation
with these two torques gives.

.. note::
   The solver integrates the Landau-Lifshitz form. To reproduce a calculation
   stated with a Gilbert damping :math:`\alpha_\mathrm{G}` and a gyromagnetic
   ratio :math:`\gamma_0`, set
   :math:`\gamma = \gamma_0/(1 + \alpha_\mathrm{G}^2)` and
   :math:`\alpha = \alpha_\mathrm{G}\gamma_0/(1 + \alpha_\mathrm{G}^2)`. At
   :math:`\alpha_\mathrm{G} = 0.3` the difference is 9 %, which shows directly
   in the velocity of a current-driven domain wall.

The torque is not the gradient of an energy. Three things follow:

* The energy minimizer (solver ``Explicit`` in Matlab, ``'explicit'`` in
  Python) stops with a message when a spin-orbit torque is set. Use the dynamic
  solver, or the relaxation by time integration (``ExplicitLL``,
  ``'explicit_ll'``), see :ref:`Solvers and time integration`.
* The field is not among the returned field terms, and there is no energy term
  for it.
* The relaxation by time integration uses a constant current; the time profile
  is used by the dynamic solver only.

----------------------------------------
Spin-orbit torque from a surface layer
----------------------------------------

The torque acts at the interface, and how it is distributed over the cells is a
choice of the model. Two are common.

**Spread through the film.** Set ``sot_J`` to the same vector in every cell and
``sot_tF`` to the thickness of the film. This is right for a film much thinner
than the exchange length, which responds as a whole.

**On the cells at the interface only.** The helper
``set_sot_surface_current`` (Python) or ``setSOTSurfaceCurrent`` (Matlab)
finds the cells with a face in the flat surface of the mesh that faces the
heavy metal, i.e. the surface on the side opposite to :math:`\mathbf{n}`, and
sets ``sot_J``, ``sot_n`` and ``sot_tF``:

.. code-block:: python

    info = problem.set_sot_surface_current([1e12, 0, 0], n=[0, 0, 1])

.. code-block:: matlab

    [problem, info] = problem.setSOTSurfaceCurrent([1e12 0 0], [0 0 1]);

Cell :math:`i` with interface area :math:`A_i` and volume :math:`V_i` gets

.. math::

    \mathbf{J}_i = \mathbf{J}\; t_F\, \frac{A_i}{V_i},

so that the torque per unit area of the interface is
:math:`\hbar\theta_\mathrm{SH}|\mathbf{J}|/(2e)` on any mesh. On a layer of
equal prisms of thickness :math:`h`, and with the default :math:`t_F = h`,
that is :math:`\mathbf{J}` itself. A tetrahedron standing on the interface gets
three times the current density of a prism of its height, because it has a
third of the volume per unit area; without that factor a tetrahedral mesh would
receive a third of the torque.

The default :math:`t_F` is the mean thickness of the layer of interface cells,
their volume divided by the interface area; a third argument sets it
explicitly. ``info`` holds the number of interface cells (``cells``), the
interface area (``area``), ``t_F`` and the ``effective_thickness``
:math:`\sum_i |\mathbf{J}_i| V_i / (|\mathbf{J}|\, \mathrm{area})`, which equals
:math:`t_F`. The interface has to be a flat plane; on a uniform grid and on a
prism grid :math:`\mathbf{n}` has to be along a coordinate axis, on tetrahedra
it can have any direction.

----------------------------------------
Spin-orbit torque example
----------------------------------------

A domain wall in a perpendicular film with interfacial DMI, driven by a current
along :math:`x`, in Python. The wall is relaxed with the energy minimizer
without the current, and then driven with the dynamic solver:

.. code-block:: python

    alpha_G, gamma_0 = 0.3, 2.211e5
    common = dict(res=[600, 4, 1], grid_L=[1200e-9, 8e-9, 1e-9], Ms=5.8e5, A0=1.5e-11,
                  K0=6e5, dmi_D=1.91e-3, exchPBC=[0, 1, 0], usedemag=False,
                  gamma=gamma_0 / (1 + alpha_G**2),
                  alpha=alpha_G * gamma_0 / (1 + alpha_G**2))

    relax = MicromagProblem(m0=m_wall, solver="explicit", **common)
    ...
    drive = MicromagProblem(m0=m_relaxed, solver="dynamic", **common,
                            sot_J=[7e11, 0, 0], sot_theta=0.1, sot_tF=1e-9)

The same in Matlab:

.. code-block:: matlab

    problem = problem.setMicroMagSolver('Dynamic');
    problem.sot_J     = [7e11 0 0];
    problem.sot_theta = 0.1;
    problem.sot_tF    = 1e-9;
    problem.sot_profile = [0 0; 0.1e-9 1; 1e-9 1];   % ramp the current up over 0.1 ns

----------------------------------------
Spin-orbit torque validation
----------------------------------------

``sot_test`` uses cells without exchange and demagnetization, for which the
equation of motion has closed solutions. With the applied field :math:`H`
along :math:`x` and :math:`\boldsymbol{\sigma}` along :math:`y`, the
equilibrium is tilted out of the plane by

.. math::

    m_z = \frac{H_D}{H}.

With :math:`H` and :math:`\boldsymbol{\sigma}` along :math:`z`, the torque
adds to the damping,

.. math::

    \tan\frac{\theta}{2} = \tan\frac{\theta_0}{2}\; e^{-(\gamma H_D + \alpha H)\, t},
    \qquad
    \frac{d\phi}{dt} = \gamma H - \alpha H_D,

and with the current reversed and :math:`\gamma H_D = \alpha H` it cancels the
damping, so that the polar angle stays constant. MagTense reproduces these to
:math:`10^{-9}` or better with the tolerance of the time integration set to
:math:`10^{-8}`. The test also covers the field-like term, a current per cell,
the polarization given with ``sot_sigma`` (which reproduces the default run
exactly and is refused where it is zero in a cell with a current), the time
profile, the refusal by the energy minimizer and the surface helper,
including that a film two cells thick tilts by half the :math:`H_D` of its
surface layer on a uniform grid, on prisms and on tetrahedra.

The example ``Skyrmion_current`` drives a Néel skyrmion with the damping-like torque
and checks its velocity against mumax3 and its skyrmion Hall angle against the
Thiele equation, see :ref:`Skyrmion under current`.

The example ``Domain_wall_current`` drives a Néel wall, held by the interfacial DMI, with
the damping-like torque, as in the code above, and compares the velocity
with mumax3 and with the one-dimensional model of

`Thiaville, A. et al.: Dynamics of Dzyaloshinskii domain walls in ultrathin
magnetic films, EPL, 100, 57002, 2012 <https://doi.org/10.1209/0295-5075/100/57002>`_

which without demagnetization gives

.. math::

    v = \frac{\pi}{2}\, \frac{\gamma_0\, \Delta\, H_\mathrm{SH}}
        {\sqrt{\alpha_\mathrm{G}^2 + (H_\mathrm{SH}/H_\mathrm{DMI})^2}},
    \qquad
    H_\mathrm{DMI} = \frac{D}{\mu_0 M_s \Delta},

with :math:`H_\mathrm{SH}` the :math:`H_D` above and
:math:`\Delta = \sqrt{A/K}`.

.. list-table::
   :widths: 28 24 24 24
   :header-rows: 1

   * - :math:`H_\mathrm{SH} / (\alpha_\mathrm{G} H_\mathrm{DMI})`
     - MagTense [m/s]
     - mumax3 [m/s]
     - 1D model [m/s]
   * - 0.2
     - 177.13
     - 177.13
     - 178.48
   * - 0.5
     - 403.30
     - 403.31
     - 406.99
   * - 1
     - 637.73
     - 637.75
     - 643.51
   * - 2
     - 810.18
     - 810.20
     - 813.99

The values are for a uniform grid with 2 nm cells; unstructured prisms give
the same velocity. Reversing the current reverses the motion.

Both tests are in the Matlab and the Python test suite, see
:ref:`Running the test suites`.
