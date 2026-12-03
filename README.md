# GRSshallowat

[![Documentation](https://readthedocs.org/projects/grsshallowat/badge/?version=latest)](https://grsshallowat.readthedocs.io/en/latest/)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](https://github.com/Tristanovsk/GRSshallowat/blob/main/LICENSE)

**Remote sensing reflectance (Rrs) of optically shallow waters: forward model,
bottom reflectance library and retrieval of depth and bottom composition.**

GRSshallowat computes the above-water remote sensing reflectance of optically
shallow waters, where light reflected by the bottom reaches the surface, from
the inherent optical properties (IOPs) of the water column, the bottom
reflectance and the depth. It is built on
[invRrs](https://github.com/Tristanovsk/invRrs) for the optical properties of
pure seawater and the refractive index of water.

📖 **Documentation:** <https://grsshallowat.readthedocs.io>

## Features

- **Semi-analytical shallow water model** of Lee et al. (1998, 1999): water
  column and bottom contributions, with the path elongation factors of the
  upwelling photons and refracted sun and viewing angles.
- **Optically deep water reflectance from invRrs**: relationships fitted on
  vector radiative transfer computations (rough surface, polarization),
  normalized by the downwelling irradiance with an illumination term
  (diffuse fraction of the irradiance), `model='poly2_fd'` (default) or
  `'grow_pow_k_fd'` (absorbing minerals); interpolated at the sun and viewing
  geometry, with their fit error; used above the surface (0+), or below (0-)
  if needed. The former relationship of $b_b/a$ (`model='grow_pow'`, which
  includes the atmospheric transmittance of its simulations) is kept for
  reproducibility.
- **Pure seawater IOPs** corrected for temperature and salinity, from invRrs.
- **Bottom reflectance library**: 24 spectra of sand, mud, seagrass,
  macro-algae and cyanobacteria (Moreton Bay, PANGAEA 864310), spectrally
  smoothed with a noise-adaptive kernel so that the measurement noise is not
  propagated into the simulations (original spectra also available), with
  the metadata of each measurement.
- **Retrieval of depth and bottom composition** (linear mixture of
  end-members) by bounded least squares, for known IOPs.
- **Case study**: Thau lagoon (France), in situ IOPs (AC-S), TriOS and
  Sentinel-2 Rrs.

## Installation

GRSshallowat requires Python >= 3.9 and
[invRrs](https://github.com/Tristanovsk/invRrs) >= 1.6 (branch `release/1.6` until v1.6.0 is tagged), which is not on PyPI:

```bash
git clone --branch release/1.6 https://github.com/Tristanovsk/invRrs.git
pip install -e invRrs

git clone https://github.com/Tristanovsk/GRSshallowat.git
cd GRSshallowat
pip install -e .
```

## Quick start

```python
import numpy as np
import xarray as xr
import GRSshallowat as sw

wl = np.arange(400, 801, 5.)

# IOPs of the water column: pure seawater (invRrs) + CDOM/particles
a, bb = sw.water_iops(wl, a_nw=0.3 * np.exp(-0.015 * (wl - 440)), bb_p=0.01,
                      Twater=20, salinity=38)

# bottom reflectance from the spectral library
rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')

model = sw.ShallowWater(sza=30, vza=10, azi=135)  # geometry of the invRrs deep water model
depths = [0.5, 1, 2, 5, 10]
depth = xr.DataArray(depths, coords={'depth': depths})
Rrs = model.Rrs(a, bb, rho, depth)  # (wl, depth), sr-1
Rrs_deep = model.Rrs_deep(a, bb)    # optically deep water

# retrieve depth and fractions of sand/seagrass for known IOPs
em = sw.load_bottom(wl=wl).reflectance.sel(
    name=['Average White Sand', 'Average Zostera muelleri']).values
fit = model.fit_depth_bottom(Rrs.sel(depth=2), a, bb, em)
fit['depth'], fit['fractions']
```

## Repository layout

| Path | Content |
| --- | --- |
| `GRSshallowat/` | the package (`model`, `bottom`, data) |
| `GRSshallowat/insitu/` | processing scripts of the Thau field campaigns (2022-2023), not distributed |
| `examples/` | scripts reproducing the figures of `fig/` |
| `docs/` | Sphinx documentation (Read the Docs) |
| `tests/` | unit tests (`pytest`) |

## References

- Lee, Z., Carder, K. L., Mobley, C. D., Steward, R. G., & Patch, J. S. (1998).
  Hyperspectral remote sensing for shallow waters. I. A semianalytical model.
  *Applied Optics*, 37(27), 6329-6338.
- Lee, Z., Carder, K. L., Mobley, C. D., Steward, R. G., & Patch, J. S. (1999).
  Hyperspectral remote sensing for shallow waters. 2. Deriving bottom depths
  and water properties by optimization. *Applied Optics*, 38(18), 3831-3843.
- invRrs, T. Harmel: https://github.com/Tristanovsk/invRrs
- Lee, Z., Carder, K. L., & Arnone, R. A. (2002). Deriving inherent optical
  properties from water color: a multiband quasi-analytical algorithm for
  optically deep waters. *Applied Optics*, 41(27), 5755-5772.
- Roelfsema, C. M., & Phinn, S. R. (2017). Spectral reflectance library of
  selected biotic and abiotic coral reef features in Heron Reef and Moreton
  Bay. PANGAEA, https://doi.org/10.1594/PANGAEA.864310

## License

Apache 2.0, see [LICENSE](LICENSE).
