"""Method E: Mollweide projections of the quadrupole and octupole."""
from __future__ import annotations

import numpy as np
import healpy as hp
import matplotlib.pyplot as plt

from .io_utils import read_map, read_mask


def make_multipole_map(
    alm: np.ndarray,
    ell: int,
    lmax: int,
    nside_vis: int = 64,
) -> np.ndarray:
    """Synthesize a map containing only multipole `ell`."""
    alm_ell = np.zeros_like(alm)
    for m in range(0, ell + 1):
        idx = hp.Alm.getidx(lmax, ell, m)
        alm_ell[idx] = alm[idx]
    return hp.alm2map(alm_ell, nside=nside_vis, lmax=lmax)


def plot_quadrupole_and_octupole(
    map_path: str,
    mask_path: str,
    lmax: int = 10,
    nside_vis: int = 64,
    axis2: tuple[float, float] | None = None,
    axis3: tuple[float, float] | None = None,
    output_prefix: str = "planck_qo",
) -> None:
    """Create and save Mollweide projections of l=2 and l=3.

    `axis2` and `axis3` are (theta, phi) in radians, if available.
    """
    map_data = read_map(map_path)
    mask = read_mask(mask_path)
    masked = map_data * mask

    try:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax, use_pixel_weights=True)
    except Exception:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax)

    map_q = make_multipole_map(alm, 2, lmax, nside_vis)
    map_o = make_multipole_map(alm, 3, lmax, nside_vis)

    plt.rcParams.update({"font.size": 12})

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
        if axis is not None:
            theta, phi = axis
            hp.projscatter(
                theta, phi, marker="*", color="white", s=200, edgecolor="black"
            )
            hp.projscatter(
                np.pi - theta,
                phi + np.pi,
                marker="*",
                color="white",
                s=200,
                edgecolor="black",
            )
        plt.savefig(f"{output_prefix}_{name}.png", dpi=150, bbox_inches="tight")
        plt.close()