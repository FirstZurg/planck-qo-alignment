# Data

The Planck SMICA map and mask are too large to ship with this repository.
Download them from the official sources below and place them in this
directory as `smica_map.fits` and `planck_mask.fits`.

## SMICA temperature map (field 0)

- Source: IRSA (Planck Legacy Archive)
- URL: https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb/COM_CMB_IQU-smica_2048_R3.00_full.fits
- Save as: `data/smica_map.fits`
- Size: ~1.9 GB

## Common mask (intensity)

- Source: ESA Planck Legacy Archive
- URL: http://pla.esac.esa.int/pla/aio/product-action?MAP.MAP_ID=COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits
- Save as: `data/planck_mask.fits`
- Size: ~200 MB

## Optional: small sample

For a quick smoke test without downloading 2 GB, you can create a
downgraded sample (Nside=64, ~1 MB):

```python
import healpy as hp
m = hp.read_map("data/smica_map.fits", field=0)
hp.write_map("data/sample/smica_nside64.fits", hp.ud_grade(m, 64))
```

Then run:

```bash
python -m src.run_all --method fast --map-path data/sample/smica_nside64.fits
```
