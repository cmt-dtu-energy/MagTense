Spin-transfer torque
========================================

MagTense has two models of the torque a spin-polarized current exerts on the
magnetization: the Zhang-Li torque of a current flowing in the plane of the
ferromagnet, described first, and the :ref:`Slonczewski torque` of a current
flowing through the layers of a spin valve or a magnetic tunnel junction,
described at the end of the page. Both can be used together.

A spin-polarized current flowing *in* the ferromagnet exerts a torque wherever
the magnetization varies in space, and moves domain walls, vortices and
skyrmions along the electron flow. MagTense includes the model of Zhang and
Li,

`Zhang, S. and Li, Z.: Roles of nonequilibrium conduction electrons on the
magnetization dynamics of ferromagnets, Physical Review Letters, 93, 127204,
2004 <https://doi.org/10.1103/PhysRevLett.93.127204>`_

in the form used by mumax3, OOMMF and Fidimag. In the Landau-Lifshitz-Gilbert
equation it adds the two terms

.. math::

    \frac{\partial \mathbf{m}}{\partial t} = \dots
    - (\mathbf{u}\cdot\nabla)\,\mathbf{m}
    + \beta\, \mathbf{m}\times(\mathbf{u}\cdot\nabla)\,\mathbf{m},
    \qquad
    \mathbf{u} = -\frac{P\, \mu_B}{e\, M_s\, (1 + \beta^2)}\, \mathbf{J},

the adiabatic and the non-adiabatic torque, where :math:`\mathbf{J}` is the
current density in the ferromagnet, :math:`P` its spin polarization,
:math:`\beta` the non-adiabaticity and :math:`e > 0` the elementary charge.
The drift velocity :math:`\mathbf{u}` points along the electron flow, opposite
to :math:`\mathbf{J}`, and a domain wall moves along :math:`\mathbf{u}`. The
factor :math:`1/(1+\beta^2)` is the one of mumax3; some papers leave it out,
which changes :math:`u` by less than 1 % for the usual :math:`\beta`.

.. list-table::
   :widths: 20 18 62
   :header-rows: 1

   * - Matlab
     - Python
     - Description
   * - ``stt_J``
     - ``stt_J``
     - Current density in each cell in :math:`\mathrm{A/m^2}`: one vector for
       all cells or an array ``(ntot, 3)``. Cells with :math:`\mathbf{J} = 0`
       feel no torque.
   * - ``stt_P``
     - ``stt_P``
     - Spin polarization :math:`P`. The default 0 disables the torque.
   * - ``stt_beta``
     - ``stt_beta``
     - Non-adiabaticity :math:`\beta`. The default is 0.
   * - ``stt_profile``
     - ``stt_profile``
     - Time profile of the current: an ``nt x 2`` array of time in s and a
       factor on ``stt_J``, interpolated linearly by the dynamic solver. The
       default is a constant factor 1.

The current density is an input, not computed: a current that flows around a
hole or a notch has to be given cell by cell.

----------------------------------------
Spin-transfer torque in the solver
----------------------------------------

The two torques enter as the effective field

.. math::

    \mathbf{H}_\mathrm{STT} = -\frac{1}{\gamma_0}
    \left[ \mathbf{m}\times(\mathbf{u}\cdot\nabla)\,\mathbf{m}
    + \beta\, (\mathbf{u}\cdot\nabla)\,\mathbf{m} \right],

which in the Landau-Lifshitz form of :ref:`The equation that is solved` gives
exactly the torques above, :math:`\gamma_0 = \gamma + \alpha^2/\gamma` being
recovered from the two coefficients of the solver. With a Gilbert damping
:math:`\alpha_\mathrm{G}` set :math:`\gamma` and :math:`\alpha` as in the
note on :ref:`Spin-orbit torque in the equation of motion`.

The directional derivative :math:`(\mathbf{u}\cdot\nabla)` is a sparse matrix
built once from the cell gradient of the symmetric exchange operator, on
every grid type and whichever exchange operator is selected for the exchange
itself:

* on a uniform grid it is the central difference, as in mumax3, and at a free
  surface half the one-sided difference;
* on unstructured prisms and tetrahedra it is
  :math:`\frac{1}{|K|}\sum_s |s|\,(\mathbf{u}\cdot\mathbf{n}_{Ks})\,\mathbf{m}_s`
  with the face values of the exchange operator, exact for linear fields.

Periodic boundaries follow ``exchPBC``; a periodic direction needs at least
three cells on a uniform grid. Cells with :math:`A_0 = 0` are voids, as for
the exchange.

The torque is not the gradient of an energy, so, as for the
:ref:`Spin-orbit torque`, the energy minimizer stops with a message, the
field is not among the returned field terms and has no energy term, and the
relaxation by time integration uses a constant current. The solver also
needs :math:`\gamma > 0`.

.. note::
   Without exchange nothing damps magnetization patterns at the scale of the
   cells. On an irregular mesh the discrete gradient lets such patterns grow
   under a current, so a calculation with :math:`A_0 = 0` on tetrahedra is only
   meaningful over short times. With exchange the motion is stable, also at a
   damping of 0.02.

----------------------------------------
Spin-transfer torque example
----------------------------------------

A domain wall in a perpendicular strip, in Python. The wall is relaxed with
the energy minimizer without the current, and then driven with the dynamic
solver by a current along :math:`+x`, so that it moves towards :math:`-x`:

.. code-block:: python

    alpha_G, gamma_0 = 0.3, 2.211e5
    common = dict(res=[600, 4, 1], grid_L=[1200e-9, 8e-9, 1e-9], Ms=5.8e5, A0=1.5e-11,
                  K0=6e5, exchPBC=[0, 1, 0], usedemag=False,
                  gamma=gamma_0 / (1 + alpha_G**2),
                  alpha=alpha_G * gamma_0 / (1 + alpha_G**2))

    relax = MicromagProblem(m0=m_wall, solver="explicit", **common)
    ...
    drive = MicromagProblem(m0=m_relaxed, solver="dynamic", **common,
                            stt_J=[1.6e12, 0, 0], stt_P=0.5, stt_beta=0.6)

The same in Matlab:

.. code-block:: matlab

    problem = problem.setMicroMagSolver('Dynamic');
    problem.stt_J    = [1.6e12 0 0];
    problem.stt_P    = 0.5;
    problem.stt_beta = 0.6;

----------------------------------------
Spin-transfer torque validation
----------------------------------------

``stt_test`` uses a spin helix of wave number :math:`k` along the current,
without exchange, anisotropy and demagnetization and periodic along its axis,
for which the equation of motion has the closed solution

.. math::

    \phi = \frac{1 + \alpha_\mathrm{G}\beta}{1 + \alpha_\mathrm{G}^2}\, u k t,
    \qquad
    \tan\frac{\theta}{2} = \tan\frac{\theta_0}{2}\,
    \exp\left( -\frac{\beta - \alpha_\mathrm{G}}{1 + \alpha_\mathrm{G}^2}\, u k t \right),

for the phase :math:`\phi` and the cone angle :math:`\theta`: the helix moves
along :math:`\mathbf{u}` and its cone opens or closes unless
:math:`\beta = \alpha_\mathrm{G}`. On a uniform grid, with :math:`k` replaced
by :math:`\sin(kh)/h` for the central difference, MagTense reproduces it to
:math:`10^{-10}`; unstructured prisms give the same result and tetrahedra the
continuum one to 0.2 %. The test also covers the direction of the current, a
current per cell, the time profile and the refusals.

The example ``Domain_wall_current`` drives a domain wall in a perpendicular strip,
:math:`\Delta = 5` nm, :math:`\alpha_\mathrm{G} = 0.3`,
:math:`u = 100` m/s, and compares the velocity with mumax3 and with the
one-dimensional model of

`Thiaville, A. et al.: Micromagnetic understanding of current-driven domain
wall motion in patterned nanowires, Europhysics Letters, 69, 990, 2005
<https://doi.org/10.1209/epl/i2004-10452-6>`_

which without demagnetization gives
:math:`v = u\,(1 + \alpha_\mathrm{G}\beta)/(1 + \alpha_\mathrm{G}^2)` for a
free wall, which turns at the same time, and :math:`v = (\beta/\alpha_\mathrm{G})\,u`
for a Néel wall held by the interfacial DMI, which does not move at all for
:math:`\beta = 0`.

.. list-table::
   :widths: 28 24 24 24
   :header-rows: 1

   * - Case
     - MagTense [m/s]
     - mumax3 [m/s]
     - 1D model [m/s]
   * - no DMI, :math:`\beta = 0`
     - 89.225
     - 89.225
     - 91.743
   * - no DMI, :math:`\beta = 0.3`
     - 97.253
     - 97.253
     - 100.000
   * - no DMI, :math:`\beta = 0.6`
     - 105.283
     - 105.282
     - 108.257
   * - DMI, :math:`\beta = 0`
     - 0.000
     - \-
     - 0
   * - DMI, :math:`\beta = 0.3`
     - 97.320
     - 97.320
     - 100.000
   * - DMI, :math:`\beta = 0.6`
     - 194.640
     - 194.640
     - 200.000

The values are for a uniform grid with 2 nm cells; unstructured prisms give
the same velocity. The 2.7 % below the model, common to both codes, is the
error of the central difference across the wall; with 1 nm cells it is 0.7 %.
Kuhn tetrahedra give the model to 0.7 %, also at
:math:`\alpha_\mathrm{G} = 0.02`.

Both tests are in the Matlab and the Python test suite, see
:ref:`Running the test suites`.

----------------------------------------
Slonczewski torque
----------------------------------------

A current flowing *through* the layers of a spin valve or a magnetic tunnel
junction is spin polarized by the fixed layer, magnetized along
:math:`\mathbf{p}`, and exerts a torque on the free layer, the model of

`Slonczewski, J. C.: Current-driven excitation of magnetic multilayers,
Journal of Magnetism and Magnetic Materials, 159, L1, 1996
<https://doi.org/10.1016/0304-8853(96)00062-5>`_

with the angular dependence of

`Xiao, J., Zangwill, A. and Stiles, M. D.: Boltzmann test of Slonczewski's
theory of spin-transfer torque, Physical Review B, 70, 172405, 2004
<https://doi.org/10.1103/PhysRevB.70.172405>`_

in the form used by mumax3. In the Landau-Lifshitz-Gilbert equation it adds

.. math::

    \frac{\partial \mathbf{m}}{\partial t} = \dots
    + \gamma_0 b_J \left[ \varepsilon\, \mathbf{m}\times(\mathbf{p}\times\mathbf{m})
    + \varepsilon'\, \mathbf{p}\times\mathbf{m} \right],
    \qquad
    b_J = \frac{\hbar J}{e \mu_0 M_s d},
    \qquad
    \varepsilon = \frac{P \Lambda^2}{(\Lambda^2 + 1) + (\Lambda^2 - 1)\,\mathbf{m}\cdot\mathbf{p}},

the damping-like torque, which turns :math:`\mathbf{m}` towards
:math:`\mathbf{p}` for :math:`J > 0`, and the field-like torque of a field
:math:`b_J \varepsilon' \mathbf{p}`. :math:`J` is the current density through
the free layer, positive when the electrons flow from the fixed layer into the
free layer, :math:`d` the thickness of the free layer, :math:`P` the spin
polarization, :math:`\Lambda` the asymmetry parameter (:math:`\Lambda = 1`
removes the dependence on the angle between :math:`\mathbf{m}` and
:math:`\mathbf{p}`) and :math:`\varepsilon'` the secondary spin-torque
parameter.

.. list-table::
   :widths: 20 18 62
   :header-rows: 1

   * - Matlab
     - Python
     - Description
   * - ``slonc_J``
     - ``slonc_J``
     - Current density through each cell in :math:`\mathrm{A/m^2}`: one value
       for all cells or one per cell. Cells with :math:`J = 0` feel no
       torque.
   * - ``slonc_fixed``
     - ``slonc_fixed``
     - Direction :math:`\mathbf{p}` of the fixed layer: one vector for all
       cells or an array ``(ntot, 3)``; normalised by the solver.
   * - ``slonc_P``
     - ``slonc_P``
     - Spin polarization :math:`P`. The default 0 disables the torque.
   * - ``slonc_lambda``
     - ``slonc_lambda``
     - Asymmetry parameter :math:`\Lambda > 0`. The default is 1.
   * - ``slonc_epsp``
     - ``slonc_epsp``
     - Secondary spin-torque parameter :math:`\varepsilon'`. The default is 0.
   * - ``slonc_d``
     - ``slonc_d``
     - Thickness :math:`d` of the free layer in m; the solver stops when it
       is not set.
   * - ``slonc_prof``
     - ``slonc_prof``
     - Time profile of the current: an ``nt x 2`` array of time in s and a
       factor on ``slonc_J``, interpolated linearly by the dynamic solver. The
       default is a constant factor 1.

The names are at most 12 characters long, as the Matlab interface requires.
The torque enters as the effective field

.. math::

    \mathbf{H}_\mathrm{SL} = b_J \left[ \varepsilon\, (\mathbf{m}\times\mathbf{p})
    + \varepsilon'\, \mathbf{p} \right],

which needs no gradient and works on every grid type. With a Gilbert damping
:math:`\alpha_\mathrm{G}` set :math:`\gamma` and :math:`\alpha` as in the note on
:ref:`Spin-orbit torque in the equation of motion`; the Landau-Lifshitz form
then carries the :math:`\alpha_\mathrm{G}` corrections of both torques. These
agree with the code of mumax3; the formula printed in the mumax3 paper has the
opposite sign of the term :math:`\alpha_\mathrm{G}\varepsilon'` in the
damping-like torque, which mumax3 itself does not use. As for the
:ref:`Spin-orbit torque`, the energy minimizer stops with a message, and the
field is not among the returned field terms and has no energy term.

The spin-orbit torque of MagTense is the same torque with :math:`\Lambda = 1`,
:math:`\mathbf{p} = \boldsymbol{\sigma}`, :math:`P = \theta_\mathrm{SH}`,
:math:`d = t_F` and :math:`\varepsilon' = \xi P / 2`; the two differ in how the
current and its direction are given.

----------------------------------------
Slonczewski torque example
----------------------------------------

A nanopillar of :math:`100 \times 50 \times 3` nm with the fixed layer in-plane
at 20 degrees to :math:`x`, in Python, with a current that turns the free layer
away from the fixed layer and reverses it:

.. code-block:: python

    alpha_G, gamma_0 = 0.01, 2.211e5
    ang = np.deg2rad(20.0)
    problem = MicromagProblem(res=[40, 20, 1], grid_L=[100e-9, 50e-9, 3e-9], m0=m0,
                              Ms=8e5, A0=1.3e-11, K0=0.0, solver="dynamic",
                              gamma=gamma_0 / (1 + alpha_G**2),
                              alpha=alpha_G * gamma_0 / (1 + alpha_G**2),
                              slonc_J=-3e11, slonc_fixed=[np.cos(ang), np.sin(ang), 0.0],
                              slonc_P=0.5669, slonc_lambda=1.0, slonc_d=3e-9)

The same in Matlab:

.. code-block:: matlab

    problem.slonc_J      = -3e11;
    problem.slonc_fixed  = [cosd(20) sind(20) 0];
    problem.slonc_P      = 0.5669;
    problem.slonc_lambda = 1;
    problem.slonc_d      = 3e-9;

----------------------------------------
Slonczewski torque validation
----------------------------------------

``slonczewski_test`` uses single cells without exchange and demagnetization,
with :math:`\mathbf{p}` along :math:`z` and no field, for which the polar angle
follows

.. math::

    \frac{d\theta}{dt} = -\frac{\gamma_0 b_J}{1 + \alpha_\mathrm{G}^2}
    \left[ \varepsilon(\cos\theta) + \alpha_\mathrm{G}\varepsilon' \right] \sin\theta,
    \qquad
    \frac{d\phi}{dt} = \frac{\gamma_0 b_J}{1 + \alpha_\mathrm{G}^2}
    \left[ \varepsilon' - \alpha_\mathrm{G}\varepsilon(\cos\theta) \right].

For :math:`\varepsilon' = 0` it has the closed solution
:math:`(\Lambda^2 + 1) \ln \frac{\tan(\theta/2)}{\tan(\theta_0/2)} + (\Lambda^2 - 1)
\ln \frac{\sin\theta}{\sin\theta_0} = -\gamma_0 b_J P \Lambda^2 t / (1 + \alpha_\mathrm{G}^2)`
and :math:`\phi - \phi_0 = \alpha_\mathrm{G} \ln \frac{\tan(\theta/2)}{\tan(\theta_0/2)}`.
MagTense reproduces the closed solutions, and the numerical one for
:math:`\Lambda = 2`, :math:`\varepsilon' = 0.1`, to :math:`10^{-9}` rad, and mumax3
to :math:`7 \cdot 10^{-6}`, the precision of its single-precision arithmetic.
With a uniaxial anisotropy along :math:`\mathbf{p}` the torque makes
:math:`\mathbf{m} = -\mathbf{p}` unstable above
:math:`J_c = 2 \alpha_\mathrm{G} H_K e \mu_0 M_s d / (\hbar P \Lambda^2)`: the
test finds :math:`\mathbf{m}` at rest at :math:`0.95 J_c` and switched at
:math:`1.05 J_c`. The test also covers the static tilt in a transverse field,
a current and fixed layer per cell, the time profile and the refusals.

The example ``Slonczewski_nanopillar`` compares a nanopillar, with exchange and
demagnetization,
with mumax3 for a precession of growing amplitude
(:math:`J = -10^{11}\ \mathrm{A/m^2}`, :math:`\Lambda = 2`,
:math:`\varepsilon' = 0.05`) and a reversal
(:math:`J = -3 \cdot 10^{11}\ \mathrm{A/m^2}`, :math:`\Lambda = 1`): the mean
magnetization agrees to :math:`5 \cdot 10^{-3}` over 2 ns, and the time at
which :math:`\langle m_x \rangle` crosses zero, 1.097 ns, to 0.06 %.

----------------------------------------
Skyrmion under current
----------------------------------------

The example ``Skyrmion_current`` drives a Néel skyrmion with the Zhang-Li torque and
with the spin-orbit torque and compares its motion with mumax3 and with the
Thiele equation. The film is periodic in :math:`x` and :math:`y`,
:math:`64 \times 64` nm of 1 nm cells, with :math:`M_s = 580` kA/m,
:math:`A = 15` pJ/m, :math:`D = 3\ \mathrm{mJ/m^2}` and
:math:`K_\mathrm{eff} = K_u - \mu_0 M_s^2/2` with :math:`K_u = 0.8\ \mathrm{MJ/m^3}`
instead of the demagnetization field; the skyrmion (radius 7.2 nm) is relaxed
with the energy minimizer and driven along :math:`x` for 0.4 ns with
:math:`\alpha_\mathrm{G} = 0.1`. Its centre is the centroid of
:math:`(1 - m_z)/2`.

For a rigid texture, projecting the Gilbert equation on its translations gives
the Thiele equation

.. math::

    (G - \alpha_\mathrm{G} D)\, \mathbf{v} = \gamma_0 \mathbf{F},
    \qquad
    G_{ij} = \int \mathbf{m}\cdot(\partial_i\mathbf{m}\times\partial_j\mathbf{m})\, dA,
    \quad
    D_{ij} = \int \partial_i\mathbf{m}\cdot\partial_j\mathbf{m}\, dA,
    \quad
    F_i = \int \mathbf{H}_\mathrm{torque}\cdot\partial_i\mathbf{m}\, dA,

with the torque written as the field MagTense adds to the effective field. The
test evaluates :math:`G`, :math:`D` and :math:`\mathbf{F}` on the relaxed
skyrmion.

.. list-table::
   :widths: 30 26 26 18
   :header-rows: 1

   * - Current
     - :math:`\mathbf{v}` MagTense [m/s]
     - :math:`\mathbf{v}` mumax3 [m/s]
     - Hall angle (Thiele)
   * - Zhang-Li, :math:`\beta = 0`
     - (-19.488, 2.452)
     - (-19.488, 2.452)
     - 172.83° (172.84°)
   * - Zhang-Li, :math:`\beta = \alpha`
     - (-19.600, 0.002)
     - (-19.600, 0.002)
     - 179.99° (180°)
   * - Zhang-Li, :math:`\beta = 2\alpha`
     - (-19.331, -2.353)
     - (-19.331, -2.353)
     - -173.06° (-173.06°)
   * - spin-orbit, :math:`\theta_\mathrm{SH} = 0.1`
     - (-0.359, -2.855)
     - (-0.359, -2.855)
     - -97.17° (-97.16°)

with :math:`J = 4 \cdot 10^{11}\ \mathrm{A/m^2}`, :math:`P = 0.5` for the
Zhang-Li torque and :math:`J = 5 \cdot 10^{10}\ \mathrm{A/m^2}`,
:math:`t_F = 1` nm for the spin-orbit torque. MagTense agrees with mumax3 to
:math:`2 \cdot 10^{-4}` of the speed and with the Thiele equation to 0.02° in
the skyrmion Hall angle. The speeds are 0.8 to 1 % below the Thiele values in
both codes: the finite-difference gradient moves a profile only a few cells wide
slightly slower than the continuum one. With :math:`\beta = \alpha` the
skyrmion moves with the drift velocity :math:`\mathbf{u}`, without a Hall
angle, and reversing the current reverses the velocity.
