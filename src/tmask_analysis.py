"""Method D: simplified analysis using the built-in TMASK (field 3)."""
from __future__ import annotations

import numpy as np
import healpy as hp

from .io_utils import read_map, read_tmask


def tmask_harmonics(
    map_path: str,
    lmax: int = 3,
) -> dict[int, dict[int, complex]]:
    """Compute a_{lm} for l=2 and l=3 using the built-in TMASK.

    Returns a dict {2: {m: a_2m}, 3: {m: a_3m}} with m >= 0.
    """
    map_data = read_map(map_path)
    tmask = read_tmask(map_path)
    masked = map_data * tmask

    alm = hp.map2alm(masked, lmax=lmax)

    result: dict[int, dict[int, complex]] = {}
    for ell in (2, 3):
        result[ell] = {}
        for m in range(0, ell + 1):
            idx = hp.Alm.getidx(lmax, ell, m)
            result[ell][m] = complex(alm[idx])
    return result