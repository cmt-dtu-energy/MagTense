"""The NdFeB material pair for the *_ndfeb campaigns (not a campaign itself).

Hard: NdFeB, mu0 Ms = 1.61 T, K = 4.3 MJ/m^3 (easy axis z), A = 7.7 pJ/m.
Soft: mu0 Ms = 0.5 T, K = 0, A = 7.7 pJ/m.

Characteristic lengths, against the 1 nm cells:
- hard: delta0 = sqrt(A/K) = 1.34 nm (cell/delta0 = 0.75), wall width pi delta0 = 4.2 nm,
  l_ex = sqrt(2A/mu0 Ms^2) = 2.73 nm, kappa = sqrt(K/Kd) = 2.04, mu0 H_K = 2K/Ms = 6.71 T
  (Stoner-Wohlfarth 6.57 T for the field 0.1 deg off the easy axis)
- soft: l_ex = 8.80 nm
- Kneller-Hawig b_cm = pi sqrt(A_soft / 2 K_hard) = 2.97 nm

The soft phase has a lower Ms than the hard phase, so the ideal (BH)max mu0 Msat^2/4, with
mu0 Msat = 1.61 - 1.11 f T, falls with the soft fraction f (515.7 kJ/m^3 for the hard phase alone).
"""
from dataclasses import replace

MATERIALS = dict(hard_ms_t=1.61, hard_k0=4.3e6, hard_a0=7.7e-12,
                 soft_ms_t=0.5, soft_k0=0.0, soft_a0=7.7e-12)


def with_ndfeb(runs):
    """The same runs (geometry, field, boundary, name and tags) with the NdFeB materials. The names stay those of the
    original campaign: the campaign folder (*_ndfeb) and each run's args.json tell the materials apart."""
    return [replace(r, **MATERIALS) for r in runs]
