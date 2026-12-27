"""Utilities for reading Planck CMB maps and masks."""
from __future__ import annotations

import os
from typing import Optional

import healpy as hp
import numpy as np


DEFAULT_MAP_PATH = "data/smica_map.fits"
DEFAULT_MASK_PATH = "data/planck_mask.fits"


def check_file(path: str, description: str) -> None:
    """Raise a helpful error if a required file is missing."""
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{description} not found at '{path}'.\n"
            "Please download the Planck data first — see data/README.md."
        )


def read_map(path: str = DEFAULT_MAP_PATH) -> np.ndarray:
    """Read the temperature map (field 0) from a Planck FITS file."""
    check_file(path, "Planck SMICA map")
    return hp.read_map(path, field=0, dtype=np.float64)


def read_mask(path: str = DEFAULT_MASK_PATH, threshold: float = 0.5) -> np.ndarray:
    """Read a Planck mask and binarize it at `threshold`."""
    check_file(path, "Planck mask")
    mask = hp.read_map(path, dtype=np.float64)
    return (mask > threshold).astype(float)


def read_tmask(path: str = DEFAULT_MAP_PATH) -> np.ndarray:
    """Read the built-in TMASK (field 3) from the SMICA FITS file."""
    check_file(path, "Planck SMICA map (for TMASK)")
    return hp.read_map(path, field=3, dtype=np.float64)


def downgrade_map_and_mask(
    map_data: np.ndarray,
    mask: np.ndarray,
    nside_out: Optional[int],
) -> tuple[np.ndarray, np.ndarray, int]:
    """Optionally downgrade map and mask to `nside_out`.

    Returns (map, mask, nside). Dipole is removed before downgrading.
    """
    nside_in = hp.get_nside(map_data)
    map_data = hp.remove_dipole(map_data)

    if nside_out is not None and nside_in > nside_out:
        map_data = hp.ud_grade(map_data, nside_out)
        mask = hp.ud_grade(mask, nside_out)
        mask = (mask > 0.5).astype(float)
        nside = nside_out
    else:
        nside = nside_in

    return map_data, mask, nside