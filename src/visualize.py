"""Method E: Mollweide projections of the quadrupole and octupole."""
from __future__ import annotations

import numpy as np
import healpy as hp
import matplotlib.pyplot as plt

from .io_utils import read_map, read_mask
from .multipole_axis import multipole_axis


def make_multipole_map(alm, ell, lmax, nside_vis=64):
    alm_ell = np.zeros_like(alm)
    for m in range(0, ell + 1):
        idx = hp.Alm.getidx(lmax, ell, m)
        alm_ell[idx] = alm[idx]
    return hp.alm2map(alm_ell, nside=nside_vis, lmax=lmax)


def plot_quadrupole_and_octupole(
    map_path,
    mask_path,
    lmax=10,
    nside_vis=64,
    output_prefix="planck_qo",
):
    """Create Mollweide projections of l=2 and l=3 with preferred axes marked.

    The preferred axes are computed automatically via multipole_axis,
    so the stars always match the canonical result.
    """
    map_data = read_map(map_path)
    mask = read_mask(mask_path)
    masked = map_data * mask

    try:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax, use_pixel_weights=True)
    except Exception:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax)

    axis2 = multipole_axis(alm, 2, lmax)
    axis3 = multipole_axis(alm, 3, lmax)

    map_q = make_multipole_map(alm, 2, lmax, nside_vis)
    map_o = make_multipole_map(alm, 3, lmax, nside_vis)

    plt.rcParams.update({"font.size": 12})

    def axis_to_theta_phi(axis):
        # axis is a unit vector in Cartesian; convert to healpy (theta, phi)
        theta = np.arccos(np.clip(axis[2], -1.0, 1.0))
        phi = np.arctan2(axis[1], axis[0])
        if phi < 0:
            phi += 2 * np.pi
        return theta, phi

    for name, m, axis, title in [
        ("quadrupole", map_q, axis2, "Quadrupole (l=2)"),
        ("octupole", map_o, axis3, "Octupole (l=3)"),
    ]:
        hp.mollview(
            m,
            coord=["G"],
            title=title,
            cmap="RdYlBu_r",
            unit=r"$\Delta T$ [$\mu$K]",
            remove_mono=True,
            remove_dip=True,
        )
        hp.graticule(dpar=30, dmer=30, alpha=0.3, color="gray")

        theta, phi = axis_to_theta_phi(axis)
        hp.projscatter(theta, phi, marker="*", color="white", s=200, edgecolor="black")
        hp.projscatter(np.pi - theta, phi + np.pi, marker="*", color="white", s=200, edgecolor="black")

        plt.savefig(f"{output_prefix}_{name}.png", dpi=150, bbox_inches="tight")
        plt.close()