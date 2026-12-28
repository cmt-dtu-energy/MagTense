"""Loop metrics, with the same definitions as the result notebooks. Fields and magnetisation in tesla (mu0 H, mu0 M)."""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi


def first_crossing(H, M, level):
    """Field where M first drops to `level` along the branch, interpolated between neighbouring points."""
    below = np.flatnonzero(M <= level)
    if below.size == 0:
        return np.nan
    i = below[0]
    if i == 0 or M[i - 1] == M[i]:
        return float(H[i])
    return float(H[i - 1] + (level - M[i - 1]) * (H[i] - H[i - 1]) / (M[i] - M[i - 1]))


def bh_max(H, M):
    """Maximum of -B H in the second quadrant [kJ/m^3]; B = H + M."""
    B = H + M
    quad = (H <= 0) & (B >= 0)
    return float((-B[quad] * H[quad] / MU0).max() / 1e3) if quad.any() else np.nan


def loop_metrics(H, M, M_sat, film_N=None, ascending=False) -> dict:
    """Metrics of one simulated branch. An ascending branch is mirrored (H, M -> -H, -M) first, so the numbers
    compare directly with a descending one.

    M_r: M at H = 0. H_nuc: first M < 0.99 M_sat. H_c: first M = 0. H_sw: first M = -0.9 M_sat.
    BH_max: from the applied field. BH_int: with the film's mean demag field removed, H - film_N M (NaN if film_N is
    unknown). BH_ideal: mu0 M_sat^2 / 4, the limit of a perfectly square loop.
    """
    H, M = np.asarray(H, float), np.asarray(M, float)
    if ascending:
        H, M = -H, -M
    order = np.argsort(H)
    return {
        "M_r": float(np.interp(0.0, H[order], M[order])),
        "Mr_over_Msat": float(np.interp(0.0, H[order], M[order])) / M_sat,
        "H_nuc": first_crossing(H, M, 0.99 * M_sat),
        "H_c": first_crossing(H, M, 0.0),
        "H_sw": first_crossing(H, M, -0.9 * M_sat),
        "BH_max": bh_max(H, M),
        "BH_int": bh_max(H - film_N * M, M) if film_N is not None else np.nan,
        "BH_ideal": M_sat ** 2 / (4 * MU0) / 1e3,
    }


# Moved unchanged from Bilayer_grain_pbc.py (now in archive/); used by microstructure_hysteresis.py.
def max_energy_product(H: np.ndarray, M: np.ndarray, mu0: float = MU0):
    """Same (BH)max extraction as grain_hysteresis.py: max of -B*H in 2nd quadrant."""
    H = np.asarray(H, dtype=float).ravel()
    M = np.asarray(M, dtype=float).ravel()
    B = mu0 * (H + M)
    mask = (H < 0.0) & (B > 0.0)
    if not np.any(mask):
        raise ValueError("No points in the second quadrant (H<0, B>0) found.")
    Hq, Bq, Mq = H[mask], B[mask], M[mask]
    BH = -Bq * Hq
    idx = int(np.argmax(BH))
    return BH[idx], Hq[idx], Bq[idx], Mq[idx]


def coercive_field(H: np.ndarray, M: np.ndarray) -> float:
    """Field of the first M=0 crossing along the sweep (linear interpolation)."""
    crossings = np.flatnonzero(M[:-1] * M[1:] <= 0.0)
    if crossings.size == 0:
        return np.nan
    i = crossings[0]
    if M[i] == M[i + 1]:
        return float(H[i])
    return float(H[i] - M[i] * (H[i + 1] - H[i]) / (M[i + 1] - M[i]))
