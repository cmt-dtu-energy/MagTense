Reference data for the example Domain_wall_current (matlab/examples/Micromagnetism/Domain_wall_current,
python/examples/micromagnetism/Domain_wall_current).

mumax3 3.12 (https://mumax.github.io), run once by the MagTense developers; nothing in MagTense runs it.
Each mumax3_*.txt holds the table of the run of the same number (columns t, <m_x>, <m_y>, <m_z>).

Spin-orbit torque, sot_wall_0..3.mx3: strip 1200 x 8 x 1 nm (600 x 4 x 1 cells), periodic along y,
Ms = 580 kA/m, A = 15 pJ/m, Ku = 0.6 MJ/m^3 along z, interfacial D = 1.91 mJ/m^2 (Dind), alpha = 0.3,
no demagnetization, the wall relaxed with minimize() before the current is switched on. The walls with
DMI start as Neel walls of the chirality the DMI favours (TwoDomain with m = (-1, 0, 0) in the wall):
minimize() keeps a wall of the other chirality as a metastable state, which the current then turns over
during the first 0.2 ns. MagTense's energy minimizer relaxes to the favoured chirality from either start. The damping-like torque is mumax3's Slonczewski torque with Pol = theta_SH,
Lambda = 1, eps' = 0, FixedLayer = sigma = (0, 1, 0), J along z and the cell thickness as t_F, which equals
MagTense's spin-orbit torque for a current along x. Runs 0..3: H_SH = 0.2, 0.5, 1, 2 alpha H_DMI.
sot_macrospin_sign.mx3 is the macrospin run that fixed the sign of this mapping.

Zhang-Li torque, stt_wall_0..4.mx3: the same strip and material, Pol = 0.5, xi = beta, J along x chosen
so that the drift velocity is u = 100 m/s.
Runs 0..2: no DMI (Bloch wall), beta = 0, 0.3, 0.6. Runs 3, 4: with DMI (Neel wall), beta = 0.3, 0.6.
