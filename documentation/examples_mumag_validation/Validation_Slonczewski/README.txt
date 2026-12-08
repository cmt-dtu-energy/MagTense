Reference data for the Slonczewski spin-transfer torque: the test slonczewski_test (macrospins) and the
example Slonczewski_nanopillar (matlab/examples/Micromagnetism/Slonczewski_nanopillar,
python/examples/micromagnetism/Slonczewski_nanopillar).

mumax3 3.12 (https://mumax.github.io), run once by the MagTense developers; nothing in MagTense runs it.
Each mumax3_*.txt holds the table of the run of the same name (columns t, <m_x>, <m_y>, <m_z>).

macrospin_0..3.mx3: one cell, Ms = 800 kA/m, alpha = 0.1, Pol = 0.4, free layer thickness 2 nm,
J = 1e11 A/m^2, fixed layer along z, no field, fixed time step 0.1 ps, starting at theta = 2.5 rad,
phi = 0.3 rad; (Lambda, eps') = (2, 0), (1, 0.1), (2, 0.1), (1, 0).

nanopillar_0..1.mx3: free layer 100 x 50 x 3 nm (40 x 20 x 1 cells), Ms = 800 kA/m, A = 13 pJ/m,
alpha = 0.01, exchange and demagnetization, Pol = 0.5669, fixed layer in plane at 20 degrees to x, starting
from m = (1, 0.1, 0). Run 0: J = -1e11 A/m^2, Lambda = 2, eps' = 0.05 (precession of growing amplitude).
Run 1: J = -3e11 A/m^2, Lambda = 1, eps' = 0 (reversal; <m_x> crosses 0 at 1.098 ns).
