Reference data for the example Skyrmion_current (matlab/examples/Micromagnetism/Skyrmion_current,
python/examples/micromagnetism/Skyrmion_current).

mumax3 3.12 (https://mumax.github.io), run once by the MagTense developers; nothing in MagTense runs it.

  zl0.mx3, zl1.mx3, zl2.mx3   Zhang-Li torque, Pol = 0.5, J = 4e11 A/m^2 along x, xi (beta) = 0, 0.1, 0.2
  sot.mx3                     spin-orbit torque as a Slonczewski torque: Pol = theta_SH = 0.1, Lambda = 1,
                              eps' = 0, FixedLayer = sigma = (0, 1, 0), J = (0, 0, 5e10 A/m^2), cell thickness
                              = t_F = 1 nm. This equals MagTense's damping-like spin-orbit torque with
                              sigma = n x J/|J|, n = z, for J along x
  relaxed.ovf                 the starting state: the skyrmion relaxed by MagTense (energy minimizer), which
                              each run relaxes again with minimize() before the current is switched on
  mumax3_skyrmion_centre.txt  the skyrmion centre every 10 ps, see its header

All runs: 64 x 64 x 1 cells of 1 nm, periodic along x and y, Ms = 580 kA/m, A = 15 pJ/m,
Ku = 0.8 MJ/m^3 - mu0 Ms^2/2 along z (the demagnetization field replaced by its thin-film limit),
interfacial D = 3 mJ/m^2 (Dind; MagTense dmi_D has the same sign), alpha = 0.1, 0.4 ns.
