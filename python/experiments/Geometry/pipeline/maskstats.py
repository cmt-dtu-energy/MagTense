"""Geometry statistics of an inclusion mask (numpy and scipy only, so they also work outside the MagTense env)."""
from __future__ import annotations

import hashlib

import numpy as np
from scipy import ndimage


def periodic_labels(phase: np.ndarray, periodic_xy: bool = True, periodic_z: bool = False) -> tuple[np.ndarray, int]:
    """Face-connected clusters of a (z, y, x) boolean array; with periodic_xy, clusters joined across the x and y
    boundaries count as one (the supercell is one tile of a periodic film), and with periodic_z across z too."""
    labels, n = ndimage.label(phase)
    if not periodic_xy or n == 0:
        return labels, n
    faces = [(labels[:, :, 0], labels[:, :, -1]), (labels[:, 0, :], labels[:, -1, :])]
    if periodic_z:
        faces.append((labels[0], labels[-1]))
    parent = np.arange(n + 1)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in faces:
        for i, j in zip(a[(a > 0) & (b > 0)], b[(a > 0) & (b > 0)]):
            ri, rj = find(int(i)), find(int(j))
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)
    roots = np.array([find(i) for i in range(n + 1)])
    _, new = np.unique(roots, return_inverse=True)   # label 0 (background) stays 0, the rest renumbered 1..m
    return new.reshape(-1)[labels], int(new.max())


def mask_stats(soft: np.ndarray, shape_zyx: tuple[int, int, int], invert: bool = False,
               periodic_xy: bool = True, periodic_z: bool = False) -> dict:
    """Statistics of the inclusion phase (soft, or hard if invert) of a flat soft mask in MagTense's cell order."""
    soft3 = np.asarray(soft, bool).reshape(shape_zyx)
    incl = ~soft3 if invert else soft3
    labels, n = periodic_labels(incl, periodic_xy, periodic_z)
    sizes = np.bincount(labels.ravel())[1:] if n else np.array([0])
    return {
        "soft_cells": int(soft3.sum()),
        "soft_fraction": float(soft3.mean()),
        "incl_fraction": float(incl.mean()),
        "n_incl": n,
        "incl_cells_min": int(sizes.min()),
        "incl_cells_max": int(sizes.max()),
        # The inclusion phase reaches the top or bottom surface of the film (with 3D PBC there is no surface)
        "incl_at_surface": False if periodic_z else bool(incl[0].any() or incl[-1].any()),
        "mask_hash": hashlib.sha1(np.packbits(soft3.ravel()).tobytes()).hexdigest()[:12],
    }
