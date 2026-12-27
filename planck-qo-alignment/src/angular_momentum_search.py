"""Method C2: preferred axis by maximizing angular-momentum dispersion.

Searches over directions on the sphere and picks the one that maximizes
sum_m m^2 |a_{ell m}|^2 in the rotated frame.  Uses healpy's Rotator.

NOTE: an earlier buggy version (C1) used a different Rotator convention
and produced ~31 degrees.  That version is intentionally NOT included;
only the corrected convention below is used.
"""
from __future__ import annotations

import numpy as np
import healpy as hp


def angular_momentum_dispersion(
    alm_coeffs: np.ndarray,
    ell: int,
    lmax: int,
    rotator: hp.Rotator | None = None,
) -> float:
    """Sum of m^2 |a_{ell m}|^2 in the (optionally rotated) frame.

    healpy stores only m >= 0.  Since |-m|^2 = m^2 and
    |a_{l,-m}|^2 = |a_{lm}|^2, we sum over m = 1..ell and double the
    result.  The m = 0 term contributes zero.
    """
    alm_rot = alm_coeffs.copy()
    if rotator is not None:
        rotator.rotate_alm(alm_rot, lmax=lmax, mmax=lmax, inplace=True)

    total = 0.0
    for m in range(1, ell + 1):
        idx = hp.Alm.getidx(lmax, ell, m)
        total += 2.0 * (m * m) * np.abs(alm_rot[idx]) ** 2
    return float(total)


def find_preferred_axis(
    alm_data: np.ndarray,
    ell: int,
    lmax: int,
    nside_search: int = 16,
    n_iter: int = 3,
) -> tuple[float, float, float]:
    """Return (theta, phi, value) of the preferred axis for multipole `ell`.

    `nside_search=16` gives 3072 starting pixels, enough for a global
    search before local refinement.
    """
    npix = hp.nside2npix(nside_search)
    best_val = -1.0
    best_theta = 0.0
    best_phi = 0.0

    for ipix in range(npix):
        theta, phi = hp.pix2ang(nside_search, ipix)
        rotator = hp.Rotator(
            rot=(-np.rad2deg(phi), -(90.0 - np.rad2deg(theta)), 0.0),
            deg=True,
        )
        val = angular_momentum_dispersion(alm_data, ell, lmax, rotator)
        if val > best_val:
            best_val = val
            best_theta = theta
            best_phi = phi

    for iteration in range(n_iter):
        nside_local = nside_search * (2 ** (iteration + 1))
        vec = hp.ang2vec(best_theta, best_phi)
        radius_deg = 0.3 if iteration == 0 else 0.06
        pix_list = hp.query_disc(
            nside_local, vec, np.deg2rad(radius_deg * 3)
        )

        for ipix in pix_list:
            theta, phi = hp.pix2ang(nside_local, ipix)
            rotator = hp.Rotator(rot=(phi, theta, 0.0), deg=False)
            val = angular_momentum_dispersion(alm_data, ell, lmax, rotator)
            if val > best_val:
                best_val = val
                best_theta = theta
                best_phi = phi

    return best_theta, best_phi, best_val


def axes_to_galactic(theta: float, phi: float) -> tuple[float, float]:
    """Convert healpy (theta, phi) to Galactic (l, b) in degrees."""
    b = 90.0 - np.rad2deg(theta)
    l = np.rad2deg(phi) % 360.0
    return l, b


def angle_between_directions(
    theta1: float, phi1: float, theta2: float, phi2: float
) -> float:
    """Angle (degrees) between two directions given in healpy (theta, phi)."""
    v1 = hp.ang2vec(theta1, phi1)
    v2 = hp.ang2vec(theta2, phi2)
    dot = float(np.abs(np.dot(v1, v2)))
    dot = float(np.clip(dot, 0.0, 1.0))
    return float(np.rad2deg(np.arccos(dot)))