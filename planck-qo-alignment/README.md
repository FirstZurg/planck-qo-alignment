# Planck Quadrupole–Octupole Alignment Analysis

Code accompanying the paper *"Topological Quantization of the Defect
Spectrum on the Manifold"*. It reproduces the quadrupole–octupole
alignment angle (~20.6–20.7°) from the Planck 2018 SMICA CMB map.

## Methods

- **A — fast (Nside=256)**: `multipole_axis` with downgraded map. ~minutes.
- **B — full (Nside=2048)**: `multipole_axis` at native resolution. ~10–20 min.
- **C2 — angular-momentum search**: maximizes `sum_m m^2 |a_{ell m}|^2`
  over directions (corrected Rotator convention). Canonical result: ~20.7°.
- **D — TMASK**: uses the built-in `field=3` mask from the SMICA FITS file.
- **E — visualization**: Mollweide projections of the l=2 and l=3 maps.

> **Note.** An earlier buggy version (C1) of the search used an incorrect
> Rotator convention and produced ~31°. It is intentionally excluded.

## Installation

```bash
pip install -r requirements.txt
```

## Data

The Planck maps are too large to ship with this repository.
Download them following `data/README.md`, then place them at:

- `data/smica_map.fits`
- `data/planck_mask.fits`

## Usage

```bash
# fast analysis (Nside=256)
python -m src.run_all --method fast

# full-resolution analysis (Nside=2048)
python -m src.run_all --method full

# angular-momentum search (C2)
python -m src.run_all --method search

# TMASK coefficients
python -m src.run_all --method tmask

# Mollweide visualizations
python -m src.run_all --method visualize

# everything
python -m src.run_all --method all
```

Results are written to `results/results_<method>.json`.

## Expected results

| Method | Angle (deg) |
|---|---|
| A (Nside=256) | ≈ 20.59 |
| B (Nside=2048) | ≈ 20.69 |
| C2 (search) | ≈ 20.70 |

## License

MIT — see `LICENSE`.
