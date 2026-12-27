"""Method A/B: multipole axis via the angular-momentum matrix.

Computes the preferred axis of a multipole `ell` by diagonalizing the
3x3 matrix M_ij = <a| L_i L_j |a>, where L_i are the angular-momentum
operators in the |ell, m> basis.  The eigenvector with the largest
eigenvalue is the axis.

Reference: this is the standard "angular-momentum dispersion" axis
used in analyses of CMB quadrupole/octupole alignment.
"""
from __future__ import annotations

import numpy as np
import healpy as hp


def multipole_axis(alm: np.ndarray, ell: int, lmax: int) -> np.ndarray:
    """Return the preferred axis (unit vector) for multipole `ell`."""
    ms = np.arange(-ell, ell + 1)
    dim = len(ms)
    a = np.array([alm[hp.Alm.getidx(lmax, ell, m)] for m in ms])

    Lz = np.diag(ms.astype(complex))
    Lp = np.zeros((dim, dim), dtype=complex)
    Lm = np.zeros((dim, dim), dtype=complex)

    for i, m in enumerate(ms):
        if m + 1 <= ell:
            j = np.where(ms == m + 1)[0][0]
            Lp[j, i] = np.sqrt(ell * (ell + 1) - m * (m + 1))
        if m - 1 >= -ell:
            j = np.where(ms == m - 1)[0][0]
            Lm[j, i] = np.sqrt(ell * (ell + 1) - m * (m - 1))

    Lx = (Lp + Lm) / 2.0
    Ly = (Lp - Lm) / (2.0j)

    def expectation(Li: np.ndarray, Lj: np.ndarray) -> float:
        return float(np.real(np.conj(a) @ (Li @ Lj @ a)))

    Ls = [Lx, Ly, Lz]
    M = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            M[i, j] = expectation(Ls[i], Ls[j])

    _, eigvecs = np.linalg.eigh(M)
    axis = eigvecs[:, -1]
    return axis / np.linalg.norm(axis)


def angle_between_axes(axis1: np.ndarray, axis2: np.ndarray) -> float:
    """Angle between two axes (in degrees), accounting for sign ambiguity."""
    dot = float(np.abs(np.dot(axis1, axis2)))
    dot = float(np.clip(dot, 0.0, 1.0))
    return float(np.rad2deg(np.arccos(dot))) 
