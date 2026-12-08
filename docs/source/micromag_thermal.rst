Thermal fluctuations
========================================

A finite temperature is modelled by including a stochastic field in the effective
field, i.e. by integrating the stochastic Landau-Lifshitz equation. The
temperature is specified per cell, so a temperature gradient or a partially
heated sample can be modelled.

.. list-table::
   :widths: 20 18 62
   :header-rows: 1

   * - Matlab
     - Python
     - Description
   * - ``temperature``
     - ``T``
     - Temperature of every cell in K. A scalar is expanded to all cells. The
       default is zero, i.e. no thermal field.
   * - ``rng_seed``
     - ``rng_seed``
     - Seed for the random number generator, see
       :ref:`Reproducible random numbers`.

The thermal field is switched on automatically whenever the temperature is
non-zero anywhere in the mesh (the test is ``T > 1e-15`` K), and the solver
reports ``Including thermal noise``. Two things then change:

* a Gaussian random field is added to :math:`\mathbf{H}_\mathrm{eff}`, redrawn
  once per step of the integration time grid;
* the magnetization is renormalised to :math:`|\mathbf{m}| = 1` after every
  step, which prevents the thermal kicks from slowly inflating or deflating the
  magnetization.

----------------------------------------
The stochastic field
----------------------------------------

Each Cartesian component of the thermal field in cell :math:`i` is drawn from a
normal distribution with zero mean and standard deviation

.. math::

    \sigma_i = \sqrt{\frac{2 k_B T_i \, \alpha}
                          {\mu_0 \left( \gamma^2 + \alpha^2 \right) V_i \, M_{s,i} \, \Delta t}},

where :math:`\gamma` and :math:`\alpha` are the two constants of the
Landau-Lifshitz equation (see :ref:`The equation that is solved`),
:math:`V_i` is the volume of the cell, :math:`\Delta t` is the spacing of
the integration time grid and :math:`k_B` is Boltzmann's constant. This is the
fluctuation-dissipation relation of the Landau-Lifshitz form, in which the
random field enters both the precession and the damping term: it makes the
Boltzmann distribution at :math:`T_i` the equilibrium of the equation that is
actually integrated, whatever :math:`\gamma` and :math:`\alpha` are, including
:math:`\gamma = 0`. With the LLG parameters of
:ref:`Gilbert damping and the Landau-Lifshitz parameters`,
:math:`\alpha/(\gamma^2 + \alpha^2) = \alpha_\mathrm{G}/\gamma_0`, which is
Brown's result :math:`\sigma^2 = 2 k_B T \alpha_\mathrm{G} / (\mu_0 \gamma_0 V M_s \Delta t)`.

The variance is fixed for the whole solve. With a tabulated damping
(``alpha`` = 0, see ``alphat``) the damping at the first time is used, and the
solver says so if the table is not constant.

.. note::
   Versions before December 2026 used
   :math:`\alpha_\mathrm{G}/\gamma` in place of :math:`\alpha/(\gamma^2 + \alpha^2)`,
   with :math:`\alpha_\mathrm{G}` recovered from
   :math:`\alpha = \gamma\,\alpha_\mathrm{G}/(1 + \alpha_\mathrm{G}^2)`. That
   made the effective temperature too high by about
   :math:`2(\alpha/\gamma)^2` (0.08 % at :math:`\alpha/\gamma = 0.02`, 2 % at
   0.1, 21 % at 0.3), and the field NaN for :math:`\alpha > \gamma/2`, for
   :math:`\gamma = 0` and with a tabulated damping.

Two consequences of the :math:`1/\sqrt{\Delta t}` factor are worth keeping in
mind:

* The prefactor assumes a **uniform** time grid. The step used is the total
  simulated time divided by the number of unique times in the integration grid,
  i.e. the union of the output times ``t`` and the convergence-check times
  ``t_conv``. Adding times through ``t_conv`` therefore changes the effective
  temperature unless those times are already in ``t``.
* Because the field scales as :math:`1/\sqrt{V_i}`, a coarser mesh gives
  smaller fluctuations per cell, as it should: each cell then represents a
  larger, more strongly averaged volume.

.. note::
   The thermal field lives on the time axis of the integration. It is used
   with the ``Dynamic`` solver and with ``ExplicitLL``, which relaxes at each
   constant applied field by time integration; see :ref:`Solver type`.

----------------------------------------
Reproducible random numbers
----------------------------------------

``rng_seed`` seeds the Fortran random number generator that both the thermal
field and the demagnetization-field noise (``CV``) draw from. Its three regimes
are:

.. list-table::
   :widths: 20 80
   :header-rows: 1

   * - Value
     - Behaviour
   * - ``0`` (default)
     - The compiler default sequence is used, as in earlier MagTense versions.
       It is the same in every process and keeps advancing between solves
       within one process.
   * - ``> 0``
     - The generator is seeded deterministically from this value. The same
       seed reproduces a run exactly; different seeds give independent runs.
       This is what a reproducible test needs.
   * - ``< 0``
     - The generator is seeded from the system clock, i.e. a fresh realisation
       on every run. This is what independent Monte-Carlo samples need.

.. note::
   The seed is applied inside Fortran. Quantities that Python draws itself,
   such as a randomly initialised ``m0``, follow NumPy's own seed.

----------------------------------------
Validation
----------------------------------------

The ``temperature_test`` example (available for both Matlab and Python) checks
the implementation against theory. It simulates a collection of
non-interacting cells with no anisotropy, initially all magnetised along z, and
compares the resulting angular distribution with the analytical solution of the
corresponding diffusion problem,

.. math::

    P(t, \theta) = \sin\theta \sum_{n=0}^{\infty} \frac{2n+1}{2}
        P_n(\cos\theta) \, e^{-n(n+1) D_\mathrm{LLG} t},

with :math:`D_\mathrm{LLG} = k_B T \alpha / (\mu_0 M_s V)`, which is
:math:`k_B T \gamma_0 \alpha_\mathrm{G} / ((1 + \alpha_\mathrm{G}^2) \mu_0 M_s V)`
for LLG parameters, and it extracts the diffusion constant from
:math:`\langle \cos\theta \rangle = e^{-2 D t}`. Since the cells are
independent, the N cells are N samples of the same random walk, so the
comparison is a Monte-Carlo one and its tolerances are set by sampling noise
rather than by solver accuracy.
