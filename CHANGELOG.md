# Changelog

All notable changes to shallowat are documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project follows [Semantic Versioning](https://semver.org/).

## [0.2.0] - 2026-11-08

### Added
- Installable package (`pyproject.toml`, `requirements.txt`), Apache-2.0 license.
- `shallowat.model`: shallow water model of Lee et al. (1998, 1999) as the
  `ShallowWater` class (`Rrs`, `rrs`, `rrs_components`, `Rrs_deep`,
  `attenuation`, `bottom_contribution`), with selectable deep water
  coefficients (`G_COEFS`: QAA, Lee et al. 1999, Gordon et al. 1988).
- `ShallowWater.fit_depth_bottom`: retrieval of the depth and of the fractions
  of bottom end-members for known IOPs.
- `shallowat.water_iops`: total IOPs from pure seawater (invRrs) and
  non-water components.
- `shallowat.bottom`: `load_bottom` and `moreton_bay_xlsx_to_netcdf` for the
  Moreton Bay spectral library.
- Unit tests, Read the Docs documentation with tutorials.

### Changed
- Pure (sea)water IOPs and water refractive index now come from
  [invRrs](https://github.com/Tristanovsk/invRrs); `shallowat.auxdata`
  re-exports them for backward compatibility. Note the keyword `Salinity` of
  `iopw.get_iopw` and the update of the pure water absorption (Pope and Fry,
  1997, reference temperature 22 °C).
- Scripts moved to `examples/`: `forward_model.py` becomes
  `thau_bottom_simulations.py` (rewritten with the package),
  `forward_model_Arthur.py` keeps its original content.

### Fixed
- Bottom library: the substrate `type` of the spectra was shifted in the
  netCDF file (e.g. *Calerpa Cupressoides* tagged as seagrass); it is now a
  coordinate along `name`, rebuilt from the original names.

### Removed
- Data and modules duplicated from invRrs (`data/iops`, `data/lut`,
  `data/pigments`, `data/water_refractive_index`) and
  `bottom_reflectance.py` (replaced by `shallowat.bottom`).
