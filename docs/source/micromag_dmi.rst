Dzyaloshinskii-Moriya interaction
========================================

The Dzyaloshinskii-Moriya interaction (DMI) favours a rotation of the
magnetization of a fixed handedness. MagTense has the two common forms, the
interfacial DMI of a thin film next to a heavy metal and the bulk DMI of
non-centrosymmetric crystals, and the two can be used together. Both work on
all three grid types and on the GPU.

.. list-table::
   :widths: 20 18 62
   :header-rows: 1

   * - Matlab
     - Python
     - Description
   * - ``dmi_D``
     - ``dmi_D``
     - Interfacial DMI constant in :math:`\mathrm{J/m^2}`: one value for all
       cells or one value per cell. The default 0 disables the term.
   * - ``dmi_n``
     - ``dmi_n``
     - Interface normal :math:`\mathbf{n}` of the interfacial DMI. The default
       is ``[0 0 1]``; it is normalised when used.
   * - ``dmi_D_bulk``
     - ``dmi_D_bulk``
     - Bulk DMI constant in :math:`\mathrm{J/m^2}`: one value for all cells or
       one value per cell. The default 0 disables the term.

----------------------------------------
DMI energy and sign convention
----------------------------------------

The energy densities are

.. math::

    w_\mathrm{int} = D \left[ (\mathbf{m}\cdot\mathbf{n})\, \nabla\cdot\mathbf{m}
                     - (\mathbf{m}\cdot\nabla)(\mathbf{m}\cdot\mathbf{n}) \right],
    \qquad
    w_\mathrm{bulk} = D_\mathrm{b}\; \mathbf{m}\cdot(\nabla\times\mathbf{m}).

For :math:`\mathbf{n} = \hat{\mathbf{z}}` the interfacial one is
:math:`D\,(m_z \nabla\cdot\mathbf{m} - \mathbf{m}\cdot\nabla m_z)`, which is the
convention of mumax3 (its ``Dind``). OOMMF, Fidimag and the standard problem
proposal of Cortés-Ortuño *et al.* write it with the opposite sign, so a
problem stated there with :math:`D = +3\ \mathrm{mJ/m^2}` is ``dmi_D = -3e-3``
in MagTense. MagTense keeps the mumax3 sign on purpose, so that results can be
compared with mumax3 directly; a value taken from OOMMF, Fidimag or that
proposal changes sign. The bulk energy density has the same sign in MagTense,
in mumax3 (``Dbulk``) and in that proposal.

With :math:`D > 0` and :math:`\mathbf{n} = \hat{\mathbf{z}}`, a film
magnetized along :math:`+z` tilts towards :math:`+x` at its free edge at the
low-:math:`x` end; with :math:`D_\mathrm{b} > 0` it tilts towards :math:`+y`
there.

The DMI field,

.. math::

    \mathbf{H}_\mathrm{DMI} = -\frac{1}{\mu_0 M_s}\frac{\delta w}{\delta \mathbf{m}},

is added to the exchange field: it is part of the returned ``H_exc`` and of
:math:`\mathbf{H}_\mathrm{exc}` in the effective field. The DMI *energy* is
returned on its own, as the fifth energy term, see
:ref:`Micromagnetic output`.

----------------------------------------
DMI requirements
----------------------------------------

* On a uniform grid the DMI is always available.
* On an unstructured grid (prisms or tetrahedra) it needs the symmetric
  exchange operator ``Sushi``, which is the default, see
  :ref:`Exchange on unstructured meshes`. The DMI operator is built from the
  cell gradient and the face values of that operator.
* The exchange stiffness has to be non-zero, and the exchange matrix must not
  be supplied from outside (``passExch``).

If one of these is not met the solver stops with a message rather than run
without the DMI.

----------------------------------------
DMI discretisation
----------------------------------------

With :math:`\mathbf{m}` uniform in a cell :math:`K` and the cell gradient of the
symmetric exchange operator, the DMI energy of the cell is a sum over its
faces :math:`s`,

.. math::

    E_K = \sum_s \mathbf{t}_s \cdot \left( \mathbf{m}_K \times \mathbf{m}_s \right),
    \qquad
    \mathbf{t}_s = |s| \left( D\, \mathbf{n}\times\mathbf{n}_{Ks} - D_\mathrm{b}\, \mathbf{n}_{Ks} \right),

where :math:`|s|` is the area of the face, :math:`\mathbf{n}_{Ks}` its outward
normal and :math:`\mathbf{m}_s` the value of the magnetization on it. On an
interior face that value is the interpolation the exchange operator uses. On a
free surface it is the value that minimises the exchange plus the DMI energy of
the cell, which is the discrete form of the boundary condition

.. math::

    \frac{\partial \mathbf{m}}{\partial n_b} = \frac{1}{2A}
    \left[ D\, (\mathbf{n}_b \times \mathbf{n}) + D_\mathrm{b}\, \mathbf{n}_b \right] \times \mathbf{m}

on a surface with outward normal :math:`\mathbf{n}_b`. Nothing has to be set
for it: the tilt of the magnetization at the edges follows from the energy.

The field is minus the gradient of this discrete energy, exactly and on any
mesh, as the exchange field of the symmetric operator is. The energy therefore
decreases monotonically under damping, and the energy minimizer can be used.
The energy converges at second order on all meshes. The field converges
pointwise at second order on prisms and at first order on regular tetrahedra;
on irregular tetrahedra the field of an energy-derived operator converges in
the energy norm, not pointwise.

On a uniform grid the symmetric exchange operator is identical to the 7-point
finite-difference Laplacian, so the DMI of a uniform grid is built by the same
routine and gives the same field as the same cells given as unstructured
prisms.

On the GPU the DMI operator is uploaded next to the exchange operator and
applied in the same step, in double precision.

----------------------------------------
DMI constant per cell
----------------------------------------

Both constants can be given per cell, for materials with different
:math:`D`, :math:`D = 0` included. Every cell carries the DMI energy of its own
constant, as it carries the exchange energy of its own ``A0``; no interface
value has to be given. Where :math:`D` jumps between two materials the
magnetization has a kink. For a film with perpendicular anisotropy :math:`K`,
a jump from :math:`D_1` to :math:`D_2` gives

.. math::

    \tan\frac{\theta}{2} = \tan\frac{\theta_i}{2}\; e^{-|x - x_0|/\Delta},
    \qquad
    \sin\theta_i = \frac{D_2 - D_1}{4\sqrt{AK}},
    \qquad \Delta = \sqrt{A/K},

half the tilt :math:`\sin\theta_e = D/(2\sqrt{AK})` of a free edge for the same
step in :math:`D`. An interface exchange ``A_int`` between materials enters the
DMI through the face values it shares with the exchange: with
``A_int = 0`` the interface is a free surface of both materials, with the
boundary condition of the DMI on each side.

----------------------------------------
DMI practical notes
----------------------------------------

* **Periodic directions.** With :ref:`Periodic exchange boundaries` a periodic
  direction needs at least three cells on a uniform grid and about four on an
  unstructured one. A periodic direction with a single cell, which the uniform
  exchange accepts, is refused when the DMI is on.
* **Thin films and wires.** The DMI acts on every free surface. A wire one
  cell wide therefore also carries the boundary condition of its side faces,
  and with the bulk DMI a film carries that of its top and bottom surfaces.
  A problem that is meant to be one- or two-dimensional has to be made
  periodic along the directions it does not resolve. The interfacial DMI with
  :math:`\mathbf{n}` normal to the film does not act on the top and bottom
  surfaces.
* **Stepped edges.** On a curved edge approximated by prisms the faces are not
  tangential, and the edge cells of a bulk-DMI skyrmion get a spurious radial
  component. A tetrahedral mesh that follows the edge does not show it.
* **Initial state.** A skyrmion or a wall of the wrong handedness for the sign
  of :math:`D` unwinds to the uniform state during the relaxation.

----------------------------------------
DMI example
----------------------------------------

A film with interfacial DMI on a uniform grid, in Python:

.. code-block:: python

    problem = MicromagProblem(res=[100, 4, 1], grid_L=[200e-9, 8e-9, 2e-9],
                              Ms=5.8e5, A0=1.5e-11, K0=6e5,
                              dmi_D=1.9e-3, exchPBC=[0, 1, 0],
                              usedemag=False, solver="explicit")

and on a tetrahedral mesh in Matlab, with :math:`D` in half of the cells only:

.. code-block:: matlab

    problem = DefaultMicroMagProblem(ntot, 1, 1);
    problem = problem.setMicroMagGridTetrahedron(nodes, elements);
    problem.dmi_D = 1.9e-3 * (problem.grid_pts(:,1) < 100e-9);
    problem.dmi_n = [0 0 1];

The energies of the solution then hold the DMI energy as their fifth term,
``problem.E_out[..., 4]`` in Python and ``solution.E(:,:,5)`` in Matlab.

----------------------------------------
DMI validation
----------------------------------------

``dmi_test`` checks the energy and the field of smooth states against their
integrals, the symmetry of the operator, the edge tilt and the kink at a jump
of :math:`D` against the profiles above, and the uniform grid against
unstructured prisms. The example ``DMI_standard_problem`` (Matlab) /
``dmi_standard_problem.py`` (Python), see :ref:`DMI and spin-torque examples`,
runs the problems of

`Cortés-Ortuño, D. et al.: Proposal for a micromagnetic standard problem for
materials with Dzyaloshinskii-Moriya interaction, New Journal of Physics, 20,
113015, 2018 <https://doi.org/10.1088/1367-2630/aaea1c>`_

.. list-table::
   :widths: 34 22 44
   :header-rows: 1

   * - Problem
     - MagTense
     - Reference
   * - 1D wire, interfacial and bulk: mean error of the tilted component
     - 0.16 %
     - The boundary value problem of the paper.
   * - 2D disk, skyrmion radius, tetrahedra / prisms
     - 21.97 / 21.98 nm
     - 22.03 nm (theory), 21.87 nm (OOMMF, Fidimag), 22.1 nm (mumax3). The bulk
       DMI gives 21.96 / 21.98 nm.
   * - FeGe cylinder, skyrmion radius in the mid plane
     - 15.59 nm
     - 14.9 nm (Fidimag), 15.9 nm (mumax3).
   * - Spin waves in a stripe: minimum of the dispersion
     - :math:`-0.1024\ \mathrm{nm^{-1}}`, 11.99 GHz
     - :math:`-0.1044\ \mathrm{nm^{-1}}`, 11.78 GHz for the model that is run,
       see below.

The spin-wave problem is run with two differences from the paper. The dipolar
field is replaced by its thin-film limit, an easy-plane anisotropy
:math:`-\mu_0 M_s^2/2` along :math:`z`, and the result is compared with the
dispersion of that model,

.. math::

    f(k) = \frac{\gamma}{2\pi}\left[ \sqrt{a\,(a + M_s)} - \frac{2D}{\mu_0 M_s} k \right],
    \qquad a = H + \frac{2A}{\mu_0 M_s} k^2,

for the magnetization along :math:`+y` and :math:`D` in the convention of
``dmi_D``. And the waves are excited by tilting the magnetization of the
central cells at :math:`t = 0` rather than by a local field pulse, with
undamped ends, since the applied field and the damping of the solver are
uniform in space. With the dipolar field the paper finds
:math:`-0.1036\ \mathrm{nm^{-1}}`, 12.41 GHz (theory) and between
:math:`-0.1001` and :math:`-0.1014\ \mathrm{nm^{-1}}`, 12.17 to 12.52 GHz
(OOMMF, Fidimag, mumax3).

Both tests are in the Matlab and the Python test suite, see
:ref:`Running the test suites`.
