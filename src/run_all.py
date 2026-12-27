"""Command-line entry point for the Planck quadrupole-octupole analysis.

Usage examples:
    python -m src.run_all --method fast
    python -m src.run_all --method full
    python -m src.run_all --method search
    python -m src.run_all --method tmask
    python -m src.run_all --method visualize
    python -m src.run_all --method all
"""
from __future__ import annotations

import argparse
import json
import os

import healpy as hp
import numpy as np

from .io_utils import (
    DEFAULT_MAP_PATH,
    DEFAULT_MASK_PATH,
    read_map,
    read_mask,
    downgrade_map_and_mask,
)
from .multipole_axis import multipole_axis, angle_between_axes
from .angular_momentum_search import (
    find_preferred_axis,
    axes_to_galactic,
    angle_between_directions,
)
from .tmask_analysis import tmask_harmonics
from .visualize import plot_quadrupole_and_octupole


def run_multipole_axis(
    map_path: str,
    mask_path: str,
    nside_out: int | None,
    lmax: int,
    label: str,
) -> dict:
    """Method A (nside_out=256) or B (nside_out=None)."""
    map_data = read_map(map_path)
    mask = read_mask(mask_path)
    map_data, mask, nside = downgrade_map_and_mask(map_data, mask, nside_out)

    masked = map_data * mask
    try:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax, use_pixel_weights=True)
    except Exception:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax)

    axis2 = multipole_axis(alm, 2, lmax)
    axis3 = multipole_axis(alm, 3, lmax)
    angle = angle_between_axes(axis2, axis3)

    result = {
        "method": label,
        "nside": int(nside),
        "lmax": int(lmax),
        "angle_deg": float(angle),
        "axis_quadrupole": axis2.tolist(),
        "axis_octupole": axis3.tolist(),
        "mask_fraction": float(np.mean(mask)),
    }
    return result


def run_angular_momentum_search(
    map_path: str,
    mask_path: str,
    lmax: int,
    nside_search: int = 16,
    n_iter: int = 3,
) -> dict:
    """Method C2."""
    map_data = read_map(map_path)
    mask = read_mask(mask_path)
    masked = map_data * mask

    try:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax, use_pixel_weights=True)
    except Exception:
        alm = hp.map2alm(masked, lmax=lmax, mmax=lmax)

    theta2, phi2, val2 = find_preferred_axis(alm, 2, lmax, nside_search, n_iter)
    theta3, phi3, val3 = find_preferred_axis(alm, 3, lmax, nside_search, n_iter)

    l2, b2 = axes_to_galactic(theta2, phi2)
    l3, b3 = axes_to_galactic(theta3, phi3)
    angle = angle_between_directions(theta2, phi2, theta3, phi3)

    return {
        "method": "angular_momentum_search",
        "nside_search": int(nside_search),
        "lmax": int(lmax),
        "angle_deg": float(angle),
        "quadrupole_galactic": [float(l2), float(b2)],
        "octupole_galactic": [float(l3), float(b3)],
        "quadrupole_dispersion": float(val2),
        "octupole_dispersion": float(val3),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--method",
        choices=["fast", "full", "search", "tmask", "visualize", "all"],
        default="all",
        help="Which analysis to run.",
    )
    parser.add_argument("--map-path", default=DEFAULT_MAP_PATH)
    parser.add_argument("--mask-path", default=DEFAULT_MASK_PATH)
    parser.add_argument("--lmax", type=int, default=10)
    parser.add_argument("--outdir", default="results")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    results = []

    if args.method in ("fast", "all"):
        results.append(
            run_multipole_axis(
                args.map_path, args.mask_path, 256, args.lmax, "fast_nside256"
            )
        )

    if args.method in ("full", "all"):
        results.append(
            run_multipole_axis(
                args.map_path, args.mask_path, None, args.lmax, "full_nside2048"
            )
        )

    if args.method in ("search", "all"):
        results.append(
            run_angular_momentum_search(
                args.map_path, args.mask_path, args.lmax
            )
        )

    if args.method == "tmask":
        coeffs = tmask_harmonics(args.map_path, lmax=3)
        out = {str(k): {str(m): [v.real, v.imag] for m, v in d.items()}
               for k, d in coeffs.items()}
        results.append({"method": "tmask", "coefficients": out})

    if args.method in ("visualize", "all"):
        plot_quadrupole_and_octupole(
            args.map_path, args.mask_path, lmax=args.lmax
        )

    out_path = os.path.join(args.outdir, f"results_{args.method}.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(json.dumps(results, indent=2))
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()