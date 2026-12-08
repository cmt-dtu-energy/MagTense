Micromagnetism
========================================

MagTense solves the Landau-Lifshitz (LL) equation on a mesh of tetrahedral or rectangular prism 
cells, using the same fully analytical demagnetization tensor that
is used by the magnetostatic framework. The micromagnetic model is implemented
in Fortran (sub-project ``MagTenseMicroMag``) and is driven either from Matlab
through the ``MagTenseLandauLifshitzSolver_mex`` MEX-file, or from Python
through the :code:`magtense.micromag.MicromagProblem` class.

This part of the manual describes the input parameters and features of the
micromagnetic model. The pages below go through the model one topic at a time;
:ref:`Micromagnetic parameter reference` lists every parameter with its Matlab
name, its Python name and its default value.

.. toctree::
   :maxdepth: 2

   micromag_setup
   micromag_grid
   micromag_material
   micromag_exchange
   micromag_dmi
   micromag_demag
   micromag_solvers
   micromag_pbc
   micromag_thermal
   micromag_sot
   micromag_stt
   micromag_output
   micromag_parameters
   micromag_examples

========================================
The equation that is solved
========================================

MagTense integrates the Landau-Lifshitz equation in the form

.. math::

    \frac{\partial \mathbf{m}}{\partial t} = -\gamma \, \mathbf{m} \times \mathbf{H}_\mathrm{eff}
    - \alpha \, \mathbf{m} \times \left( \mathbf{m} \times \mathbf{H}_\mathrm{eff} \right),

where :math:`\mathbf{m} = \mathbf{M}/M_s` is the reduced magnetization of a
cell, i.e. a unit vector. Both the precession constant :math:`\gamma` and the
damping constant :math:`\alpha` are given in units of :math:`\mathrm{m/(A\,s)}`,
i.e. this is the Landau-Lifshitz form and *not* the Gilbert form, and the two
numbers enter the equation exactly as given.

Gilbert damping and the Landau-Lifshitz parameters
--------------------------------------------------

The Landau-Lifshitz-Gilbert (LLG) equation,

.. math::

    \frac{\partial \mathbf{m}}{\partial t} = -\gamma_0 \, \mathbf{m} \times \mathbf{H}_\mathrm{eff}
    + \alpha_\mathrm{G} \, \mathbf{m} \times \frac{\partial \mathbf{m}}{\partial t},

with the gyromagnetic ratio :math:`\gamma_0` (:math:`\mu_0` times that of the
electron, :math:`2.211 \times 10^5` m/(A s)) and the dimensionless Gilbert
damping :math:`\alpha_\mathrm{G}`, is exactly the equation above when

.. math::

    \gamma = \frac{\gamma_0}{1 + \alpha_\mathrm{G}^2}, \qquad
    \alpha = \frac{\alpha_\mathrm{G} \, \gamma_0}{1 + \alpha_\mathrm{G}^2},

and conversely :math:`\alpha_\mathrm{G} = \alpha/\gamma` and
:math:`\gamma_0 = \gamma + \alpha^2/\gamma`. To reproduce a calculation stated
with :math:`\gamma_0` and :math:`\alpha_\mathrm{G}`, set *both* :math:`\gamma`
and :math:`\alpha` this way.

Setting instead :math:`\gamma = \gamma_0` and
:math:`\alpha = \alpha_\mathrm{G}\gamma_0`, as the defaults
(:math:`\gamma = 2.21 \times 10^5`, :math:`\alpha = 4.42 \times 10^3`, i.e.
:math:`\alpha_\mathrm{G} = 0.02`) and several of the examples do, solves the
original Landau-Lifshitz equation with the damping parameter
:math:`\alpha_\mathrm{G}`. The damping relative to the precession is the same,
but the precession, and with it every time scale of the dynamics, is faster
than in the LLG equation by the factor :math:`1 + \alpha_\mathrm{G}^2`; it is
the LLG equation with :math:`\gamma_0 (1 + \alpha_\mathrm{G}^2)` in place of
:math:`\gamma_0`.

.. list-table::
   :widths: 30 14 14 14 14 14
   :header-rows: 1

   * - :math:`\alpha_\mathrm{G}`
     - 0.01
     - 0.02
     - 0.1
     - 0.3
     - 1
   * - :math:`1 + \alpha_\mathrm{G}^2`
     - 1.0001
     - 1.0004
     - 1.01
     - 1.09
     - 2

For the low damping of most dynamic problems, e.g. standard problem 4 with
:math:`\alpha_\mathrm{G} = 0.02`, the difference is far below the accuracy of
the calculation; at large damping it is not. Equilibrium states do not depend
on :math:`\gamma` at all: relaxed states, hysteresis loops from relaxation or
from the energy minimizer are the same in both forms, and only the path to them
and the time it takes differ.

.. note::
   Earlier versions of this manual gave the relation
   :math:`\alpha = \gamma\,\alpha_\mathrm{G}/(1 + \alpha_\mathrm{G}^2)`
   with :math:`\gamma = \gamma_0`. Parameters set from it describe an LLG
   equation whose Gilbert damping is :math:`\alpha_\mathrm{G}/(1 + \alpha_\mathrm{G}^2)`,
   i.e. too small by the factor :math:`1 + \alpha_\mathrm{G}^2`.

.. note::
   Setting :math:`\gamma = 0` removes the precession term. Several of the
   quasi-static examples do this - among them the relaxation stage of standard
   problem 4 and the adaptive hysteresis example - since only the relaxed state
   is of interest there and dropping the precession makes the relaxation much
   faster.

The effective field is the sum of five contributions, all in :math:`\mathrm{A/m}`,

.. math::

    \mathbf{H}_\mathrm{eff} = \mathbf{H}_\mathrm{ext} + \mathbf{H}_\mathrm{exc}
    + \mathbf{H}_\mathrm{dem} + \mathbf{H}_\mathrm{ani} + \mathbf{H}_\mathrm{th},

being the applied (external) field, the exchange field, the demagnetization
field, the magnetocrystalline anisotropy field and the stochastic thermal
field. Each term is described on its own page below. The thermal term is only
included when a non-zero temperature is specified, see
:ref:`Thermal fluctuations`.

Three optional terms are added to these. The field of the
:ref:`Dzyaloshinskii-Moriya interaction` is part of the exchange field
:math:`\mathbf{H}_\mathrm{exc}`. The :ref:`Spin-orbit torque` of a current in an
adjacent heavy metal and the :ref:`Spin-transfer torque` of a current in the
ferromagnet itself (Zhang-Li) or through the layers of a spin valve
(Slonczewski) enter as further fields, which depend on :math:`\mathbf{m}` and
are not the gradient of an energy.

All quantities are in SI units. Note in particular that fields and
magnetizations are in :math:`\mathrm{A/m}` and not in tesla; multiply by
:math:`\mu_0` to convert.