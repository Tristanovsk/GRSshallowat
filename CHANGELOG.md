# Changelog

All notable changes to GRSshallowat (formerly shallowat) are documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project follows [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- Near infrared up to 880 nm (optional, defaults unchanged): `phyto_absorption`, `iop_model` and the inversions are
  defined above 800 nm, where the phytoplankton absorption is zero (it was NaN: the datasets of invRrs end at 800 nm,
  below 1e-18 m2 mg-1).
- `image.S2_NIR_BANDS` (740, 783, 865 nm), to add to `S2_SHALLOW_BANDS` in `open_grs_l2a`.
- `open_hgrs_enmap(wl_exclude=)`: ranges left out of `wl_range`, the oxygen A-band (755-775 nm,
  `image.EXCLUDED_RANGES`) by default. No effect with the default `wl_range=(400, 750)`; `wl_exclude=None` gives the
  former behaviour with a wider range.

### Fixed
- `ShallowWater(shallow='osoaa2026')`: the backscattering of pure water is kept per wavelength grid,
  temperature and salinity (`pure_water_bb`, read-only array). It was interpolated from the tables of invRrs at
  each call of `rrs_components`, `Rrs` and `invert`: 34 ms per call, now 0.6 ms. `invert_image` was not affected
  (it reads the tables once).

### Documentation
- New notebooks `notebook/lagoons/berre_sentinel2.ipynb` and `vaccares_sentinel2.ipynb` (not in the docs): the
  package applied to the Étang de Berre and the Étang du Vaccarès on Sentinel-2 (30 May 2025), with Chl-a and bbp
  taken from 100 m blocks of the image fitted as optically deep water, the noise within the image as `sigma_band`,
  and the deep-water test in step 1. Berre: a bottom on 8.4 km2 of shore belt (median depth 1.9 m). EnMAP 18 June
  2023 (hGRS 2.1.0, IOPs free) finds 22.3 km2; on the same EnMAP data convolved to Sentinel-2, the five-band
  method overestimates Chl-a about 4 times and bbp 1.4 times, and misses two thirds of the bottom, though its depths
  agree within 0.1 m where both find one; its vegetation cover is not reliable. Vaccarès: kept as a negative result
  (circular IOPs, depth 0.6 +/- 0.6 m). Not validated against field data.
- New notebook `notebook/lagoons/thau_sentinel2.ipynb` (not in the docs): the Étang de Thau on Sentinel-2 (S2A, 31
  and 11 August 2025, GRS 3.1.0 corrected to 3.1.1 and a flat near-infrared residual subtracted), validated against
  the isobaths of the 2009 survey of the Région Languedoc-Roussillon (the 1 m isobath within a median of 117 m of the
  shore of the image). Chl-a is fixed at 1.5 mg m-3: fitted free in the deep-water blocks, it went to 0.01 or
  21 mg m-3. The bottom is detected in water shallower than about 2 m (82-98 % below 1.5 m, about 10 % or less beyond
  3 m), mostly on the shelf along the lido. There the depth follows the bathymetry within a median of 0.32-0.33 m
  once a constant offset of -0.77 / -0.83 m is removed, and the two dates agree within 0.08 m. The offset holds with
  the residual fitted instead, mud end-members and a joint fit of the two dates. Only bounding or fixing the
  brightness of the bottom reduces it, and the spectra then fit worse. Seagrass canopy, the undocumented datum of
  2009 or changes since are left to test. The zone of shellfish tables is not retrievable.
- Bottom-cover tutorials (Sentinel-2, EnMAP, PRISMA): the depth of the sand of the south-east lobe was given as
  "about 1.5-2.5 m, seen in the field", but no field depth was measured there (the field shows only that the sand
  is visible from the boat, and EMODnet is off by 1-2 m at the stations of the flats). The texts now say so: the
  Sentinel-2 depth of the lobe (1.6 m) and the hyperspectral ones (3.35-3.6 m) are not validated.
- Sentinel-2 tutorial: the depth of the south-east lobe (1.55 m) is probably biased shallow. Its chl and bbp are
  fixed to those of EnMAP 10 June, a clearer day than 13 June, when the lobe and the deep water are brighter in the
  red and the near infrared; on 11 June, Sentinel-2 and EnMAP agree within about 10 %. On EnMAP 10 June and PRISMA
  2 June, neither the band offset, the sediment spectrum nor the forward model (invRrs, osoaa2026, Lee, SABER)
  brings the lobe below 3 m (3.05-4.4 m), and holding it at 1.4-1.7 m makes the fit 3.5-4 times worse.
- Tutorial *EnMAP: sensitivity of the retrieval to the algorithms and settings*: a section *Three scenes* compares
  the 30 variants on EnMAP 10 June with the same analysis on PRISMA 2 June and EnMAP 11 June (new notebooks
  `notebook/actium/prisma_sensitivity_20260602.ipynb` and `enmap_sensitivity_20260611.ipynb`, made from the tutorial;
  each writes its summary to `summary.csv`). The shallow-water depth holds on all three (median change below 0.1 m
  for 25-28 of the 30 variants), the fitted flat offset and the fractions summed to one move it most (0.31-0.42 m and
  0.09-0.36 m, the latter growing with the turbidity), and the transfer, the non-algal absorption, the starts and the
  solver change nothing. The cover depends on the scene: the band offset and the bands to 880 nm change a third of
  the classes on PRISMA only. In the turbid water of 11 June (bbp(550) 0.055 m-1) the bottom of the lobe is seen on
  27 % of it, and its depth comes from the prior.
- New tutorial *EnMAP: sensitivity of the retrieval to the algorithms and settings* (`tutorials/enmap_sensitivity`,
  notebook `notebook/actium/enmap_sensitivity.ipynb`): on EnMAP 10 June over the Lighthouse area, 30 variants of the
  configuration of the EnMAP tutorial, one setting at a time: band offset, `sigma_band`, `sigma_rel`, `band_corr`,
  spectral range (to 690 or 880 nm), forward model (`osoaa2026`, `sed_share`, transfer, deep-water model,
  phytoplankton absorption), the models of Lee 1999 and SABER (fitter of `forward_models.ipynb`), test of optically
  deep water, fractions summed to one, end-members (two, other sediment or seagrass, per-pixel selection), Chl-a and
  bbp fixed, non-algal absorption, fitted flat offset, starting depths and solver. The depth of the shallow water
  moves by at most 0.08 m (median) for 27 of the 30 variants; the spectral range and a fitted flat offset without
  prior change it most. The depth of the south-east lobe ranges from 3.06 to 4.40 m (forward model, band offset,
  band correlation, fitter, sediment spectrum), and the bands at 690-720 nm decide a third of the bottom classes.
- New tutorial *Awash zones of the Lighthouse flats* (`tutorials/awash_zones`, notebook
  `notebook/actium/awash_zones.ipynb`): where and how often the flats are emerged or awash, from the 129 GRS L2A
  products of 2026 (56 dates kept after screening clouds and sunglint on the lobe; a per-pixel glint mask would
  remove the flats, which GRS reads as glint). Each date is classed as water, very thin water over sand (bright at
  560 and 865 nm), very thin water over vegetation (bright at 865 nm, dark at 560 nm, with the red edge of
  vegetation), emerged (fails the GRS water test) or no data, and the frequencies give five zones, from never
  (46 % of the area) to almost always (30 %, the north-west flats). The land (dike, banks and part of the barrier,
  0.62 km2) is taken from ESA WorldCover 2021 (10 m, every class but permanent water and herbaceous wetland) and
  kept out of the zones. Off the land, the emerged area falls from spring to late summer (median 0.82 to
  0.43 km2) while the vegetation class grows (0.88 to 1.44 km2), so the emerged-or-awash area hardly changes. Also the check against EnMAP 11 June (88 % of the pixels
  in the same class as Sentinel-2 the same day) and PRISMA 2 June (81 % against 1 June).
- New tutorial *Sentinel-2: bottom cover of a seagrass meadow* (`tutorials/sentinel2_bottom_cover`): one GRS L2A
  image at 20 m (13 June 2026) over the Lighthouse area of the ACTIUM site (`open_grs_l2a`), the band uncertainty from
  the spread of three dates over deep water (`fusion`), chl and bbp fixed to the EnMAP retrieval and the CDOM fitted
  per pixel, sand and *Zostera* by `invert_image` over every water pixel with no test of optically deep water (the
  depth uncertainty and the share of the bottom in the signal show where the bottom is seen), and the map of the
  bottom cover, hatched where the bottom is barely seen. Over the deeper water of the south-east lobe, chl and bbp
  come from the single-scene retrieval of EnMAP 10 June (clear water, bbp550 0.014 m-1, blended by its depth; new
  script `notebook/actium/rerun_enmap_single_lighthouse.py`) instead of the joint fit (turbid water of 11 June,
  0.042 m-1). Also why a test of optically deep water calibrated on deep water (0.1 % false bottoms) is not used:
  it drops 20 % of the water, the dark seagrass meadows at 0.8 m with the bottom at 37 % of their signal, because a
  dark bottom looks like a more absorbing water on five bands. And the single-image retrieval of the 19 clear
  images of May-July: depth repeatable (0.07 m per pixel), seagrass cover 0.19 per pixel.
- New tutorials *EnMAP: bottom cover of a seagrass meadow* and *PRISMA: bottom cover of a seagrass meadow*
  (`tutorials/enmap_bottom_cover`, `tutorials/prisma_bottom_cover`): the basic single-scene processing of the
  hyperspectral scenes of the ACTIUM case study (hGRS 2.1.0 L2A of EnMAP 11 June and PRISMA 2 June 2026) over the
  same Lighthouse area, with three end-members (sand, *Zostera*, *Caulerpa*): band offset estimated on the deep water,
  `sigma_band` and `band_corr`, the three IOPs, the depth and the bottom cover by `invert_image` over every water
  pixel (no test of optically deep water: the bottom is visible down to about 2.5 m there), the depth uncertainty and
  the share of the bottom in the signal as its visibility, the map of the bottom cover hatched where the bottom is
  barely seen, and the comparison with the joint fit. PRISMA maps the sand of the south-east lobe (at 3.35 m); on
  EnMAP 11 June the turbid water hides it, and EnMAP 10 June sees it.
- New tutorial *The bottom library beyond 950 nm, up to 1200 nm* (`tutorials/bottom_library_1200nm`): the raw ASD
  spectra of the Moreton Bay library beyond 950 nm, the 24 spectra extended to 1200 nm (smoothed raw spectrum up to
  1015-1030 nm, then a continuum times the absorption of a film of water fitted at 870-1030 nm), the uncertainty from
  variants of the model (1-5 % at 1100 nm for the sediments, 10-60 % for the vegetation; *Udotea*, *Average White
  Sand* and *Rhizoclonium* not to be used beyond 950 nm), the depth error at 2 cm, and the Rrs of the five groups of
  bottoms from 2 cm to 5 m in a clear, a moderate and a turbid water, with the depth down to which the bottom exceeds
  the noise (1-1.2 m at 810 nm and 14-18 cm at 1070 nm, whatever the water). Linked from the bottom library page.

## [0.7.0] - 2026-12-20

New shallow-water form fitted on OSOAA, opt-in: the default stays `shallow='lee1999'`, with the
results of 0.6.3 (the compiled kernel gives them within 1e-16).

### Added
- Shallow-water form fitted on OSOAA (`shallow='osoaa2026'` of `ShallowWater`, `PixelInversion`,
  `invert_image` and the multi-date inversion; module `GRSshallowat.osoaa2026`): column term with the
  single-scattering slope at the surface and the diffuse fraction below the surface, bottom term with
  separate downward and upward transmittances (form F4 of the OSOAA shallow-water study,
  `OSOAA_profile` branch `research/shallow-water`). The scattering coefficient and the single
  scattering come from b_bp, with the particles of the fit (Mie phytoplankton and mineral particles of
  OSOAA, tables in `data/osoaa2026_chi.npz`). Default stays `'lee1999'`.
- Minnaert bottoms for that form (`minnaert_k`).
- Transfer across the surface written on the irradiance reflectance (`transfer='osoaa_eued'`): the
  bottom term is reflected back by the surface as a diffuse flux (within 1.7 % of OSOAA over bright
  bottoms, against up to 8 % for `'osoaa'`); same deep-water limit as `'osoaa'`.
- Share of the mineral particles tied to Chl-a for that form (`sed_share='chl'`): the phytoplankton
  part of b_bp(550) is that of the OSOAA phytoplankton of the fit, 0.001645 Chl^0.620 (at most
  b_bp(550)), the rest is mineral (`osoaa2026.share_from_chl`); the fit sets the share per pixel,
  with the exact Jacobian. It is the default of that form (`sed_share=None`), so that no share has
  to be chosen; the methods of `ShallowWater` taking `a`, `bb` then need `chl` (new argument), or set
  a number (`osoaa2026.SED_SHARE`, 0.85, the median share of the OSOAA waters with mineral particles).
  On ACTIUM (joint fit B) it gives the depths of the fixed share 0.85 within 0.03 m, with a share of
  0-0.4 in clear water and 0.7-1 in turbid water.

### Changed
- Compiled kernel (`_kernels`): the Lee coefficients `du_c, du_b` are replaced by `shape` (form,
  coefficients, transfer) and `ext` (inputs of the form per wavelength); same results for
  `'lee1999'` (within 1e-16). `PixelInversion.components` and the bottom share of the compiled
  solvers go through the kernel for any form. `shape` has 20 values and `ext` 5 + 2 n_iop rows
  (the share tied to Chl-a). In a development checkout, delete the numba cache
  (`GRSshallowat/__pycache__/*.nbi, *.nbc`) after changing `_kernels.py`: the cached compiled
  solvers of `_lm` keep the kernel they were compiled with.

### Documentation
- API page of `GRSshallowat.osoaa2026`; the stub of `phy_bbp550` is written as `phy_bbp550_func`
  (it would share the file of `PHY_BBP550` on case-insensitive file systems).

## [0.6.3] - 2026-12-13

Documentation release: no change in the package.

### Documentation
- ACTIUM case study (`tutorials/actium`): new subsection *Dates without a hyperspectral scene*
  (Sentinel-2 runs of 12-13 December): IOPs of the deep water interpolated into the shallows, the
  IOPs of another date times a turbidity factor per pixel, and that factor fitted over the
  optically deep water and spread to the shallows (right maps with the IOPs of another date, no
  bathymetry needed; the shallowest stations 0.4-0.5 m too shallow); table against joint fit B.
  Open points and reproducing updated.

## [0.6.2] - 2026-12-12

Documentation release: no change in the package.

### Documentation
- ACTIUM case study (`tutorials/actium`): Sentinel-2 rerun of 9-10 December with the IOPs of joint
  fit B (hGRS 2.1.0): figure of the confidence with the IOPs averaged over the dates or of EnMAP
  11 June and of the IOPs of each date over the deep water (`actium_fig/s2_iops.png`), table against
  joint fit B; the IOPs of the closest date, not their mean, and no offset or gain needed
  (false bottoms 0.17 %, station error 0.11 m). Conclusions, open points and reproducing updated.

## [0.6.1] - 2026-12-09

Documentation release: no change in behavior (docstrings and one error message reworded).

### Documentation
- Case study *Depth and seagrass of the Amvrakikos Gulf (ACTIUM²) from PRISMA, EnMAP and
  Sentinel-2* (`tutorials/actium`): data, workflow, joint fit of the hyperspectral scenes on hGRS 2.1.0
  (depth, uncertainty, confidence, habitats, stations), fusion against joint fit, Sentinel-2
  replication; figures by `notebook/actium/presentation/make_figures_docs.py`.
- invRrs links replaced by plain text (README, docs, docstrings, tutorials): the invRrs repository
  is private and has no Read the Docs project for now; the `git clone` install commands are kept.

## [0.6.0] - 2026-12-08

Image retrieval matured on the ACTIUM scenes (hGRS 2.1.0, GRS 3.1.1): flat offset, tabulated
spectral responses and GRS reader, fusion helpers, band-correlated errors, bounded bottom albedo
and the flags `black_bottom` and `bright_bottom`; default deep-water model `poly2_fd`; requires
invRrs >= 1.6 (tagged v1.6.0).

### Added
- Flag `bright_bottom` (bit 16 of `flags_shallowat`, helper
  `flags.bright_bottom`): shallow solutions whose sum of the bottom fractions
  is at its upper bound (every fraction at 1, or the albedo at the maximum of
  `albedo_bounds`), a bottom brighter than any end-member that a clear deep
  water column can mimic; low-confidence depth. Never set with `sum_to_one`
  (new attribute `sum_to_one` of the results). On the ACTIUM whitened joint
  fit: 2648 pixels (1.5 % of the shallow water), median 9.4 m, 3.0 m deeper
  than EMODnet where it exists (22 px), 2523 of them at the west end.
- `albedo_bounds=(a_min, a_max)` of `PixelInversion` (`invert_image`,
  `invert_image_multi`; attribute `albedo_bounds` of the results): bottom
  fractions parametrized as an albedo within the bounds times a composition
  summing to one (stick-breaking), as many parameters as the independent
  fractions, in the scipy and compiled fits (`mix_mode` 2 of the `_lm` /
  `_lm_multi` kernels, formerly the boolean `sum_to_one`). It bounds the sum
  of the fractions, which the independent fractions let go from 0 (black
  bottoms, flag `black_bottom`) to the number of end-members (bottoms brighter
  than any of them: on the ACTIUM joint fit 1.5 % of the shallow water at a
  sum of 2, at 5-17 m, about 3 m deeper than EMODnet). Exclusive with
  `sum_to_one` ((1, 1)); default None, results unchanged.
- Flag `black_bottom` (bit 15 of `flags_shallowat`, threshold
  `black_bottom_max` 1e-3 of `retrieval_flags`, helper `flags.black_bottom`):
  shallow solutions whose bottom fractions sum to almost zero, a black bottom
  darkening a turbid water column with no bottom signal. On the ACTIUM
  whitened joint fit: 4161 pixels (2.3 % of the shallow water), with the
  deep station AW1 (20 m, retrieved at 4.5 m) but also AR2 (1.4 m, at 2.1 m):
  a low-confidence depth, not optically deep.
- `tau` in the results of `PixelInversion.fit` / `fit_many` (scipy and
  `solver='lm'`) and of `invert_image`: integrated autocorrelation time of
  the weighted residuals of the retained fit along the bands
  (`_lm.autocorr_time`, Sokal window, same estimate as
  `invRrs.inverse.residual_autocorr_time` of invRrs `feature/fluorescence`).
- **Correlated errors between bands**: `PixelInversion(band_corr=...)`, a
  correlation length (nm), a pair (length, correlated share) or a matrix
  (`image.band_correlation`). The residuals divided by $\sigma$ and the
  Jacobian are whitened by the inverse Cholesky factor of the correlation on
  the valid bands of each pixel (generalized least squares, uncertainties
  $(J^T C^{-1} J)^{-1}$), in the scipy and `solver='lm'` fits,
  `invert_image` (attribute `band_corr`) and `MultiDateInversion` /
  `invert_image_multi` (block-diagonal over the dates, `date_kw`). Monte
  Carlo (2 % errors correlated over 10-30 nm, 51-111 bands, 2.5 and 6 m):
  std(depth) / `depth_sd` 0.91-1.12 instead of 1.5-3.7, whitened $\chi^2_\nu$
  0.97-0.98, scatter of the 6 m depths down by up to 27 %; a length wrong by
  2-3 times gives 1.15-1.35. Without the option, the results are unchanged.
- `backend='threads'` in `invert_image` and `invert_image_multi`: the
  compiled fit (`solver='lm'`) releases the GIL, so threads share the data and
  the models (built once per geometry bin under a lock); same results as the
  processes, better efficiency with few workers. Default unchanged
  ('processes').
- `fusion.repeatability_correlation(S, mask)`: correlation of the deviations
  of the scenes to their per-pixel median between the bands (relative by
  default), and `fusion.fit_band_correlation(R)`: length and correlated share
  of an exponential model fitted to it.
- `PixelInversion(sd_scale='tau')`: `depth_sd`, `*_log10_sd` and `offset_sd`
  multiplied by $\sqrt{\tau}$. Off by default (results unchanged). A lower
  bound only: in a Monte Carlo with Rrs errors of 2 % correlated over
  10-30 nm, the scatter of the retrieved depth is 1.6-3.7 times `depth_sd`
  and $\sqrt{\tau}$ recovers at most a factor 1.4 (ROADMAP 3ter): use
  `band_corr`. Not supported by `MultiDateInversion` (raises).
- Spectrally flat offset of $R_{rs}$ fitted with the IOPs
  (`PixelInversion(offset=True)`, `solver='lm'`): one parameter $\delta$
  (sr-1) added to the band-integrated model, also in the fit without bottom,
  for the residual of the atmospheric and glint corrections that the L2A
  leaves over the water (ACTIUM: 1-1.5e-3 sr-1 at 1000-1100 nm over deep
  water with EnMAP and PRISMA), instead of subtracting a baseline beforehand.
  Optional Gaussian prior `offset_prior` ± `offset_sd` (e.g. the SWIR
  $R_{rs}$), one more residual counted as an observation; free within
  `offset_bounds` without it. Per pixel in `fit`/`fit_many` and as maps or
  variable names in `invert_image`; results `offset` and `offset_sd`.
  `MultiDateInversion` and `invert_image_multi`: one offset per date, priors
  per date (`date_kw`). Without the option, the results are unchanged.
- Tabulated spectral responses: `load_srf(sensor)` (S2A/S2B MSI, Landsat
  8/9 OLI, S3A/S3B OLCI, 1 nm; S2C uses S2A with a warning; table of aqua3cs
  bundled as `data/srf_multispectral.nc`) and `Bands.from_srf(srf, bands)`,
  with the irradiance weighting of `Bands`.
- `open_grs_l2a`: GRS L2A of Sentinel-2 / Landsat (Zarr via grstbx, netCDF
  or Dataset) in the layout of `open_hgrs_enmap` (Rrs B1-B5, mask, glint
  threshold, angles in the invRrs convention, `Rrs_nir` / `Rrs_swir`
  residuals, attribute `srf_sensor`); `grs_sensor`, `bands_of`.
  `invert_image` and `invert_image_multi` now build their default bands with
  `bands_of`: tabulated responses for datasets with `srf_sensor`, Gaussians
  of `fwhm` otherwise (unchanged for the hyperspectral readers).
- `GRSshallowat.fusion` (from the ACTIUM fusion notebooks): `band_matrix`,
  `harmonize`, `common_bands`, `stack`, `fusion_stats`, `repeatability`,
  `fused_input`, `outlier_scenes`, and `repeatability_sigma` (spread of the
  scenes per band as `sigma_band`).
- ROADMAP section 0: status of the work packages and next steps.
- Chl-dependent phytoplankton absorption of Bricaud et al. (1998),
  `species='B98'`: `phyto_absorption(wl, 'B98', chl=...)`
  ($a^*_{phy} = A_\phi\,\mathrm{Chl}^{E_\phi-1}$, coefficients of
  `invRrs.forward.bricaud1998_aphy_coef`), exact in `iop_model` and
  `fit_iops_depth_bottom`; in `PixelInversion` (model linear in Chl) the
  shape is taken at `chl_ref` (default 1 mg m-3). Bricaud1995, still the
  default, corresponds to Chl about 17 and underestimates oligotrophic
  absorption up to an order of magnitude.
- Model error in the weights: `PixelInversion(sigma_model=...)`, a relative
  error added in quadrature to `sigma_rel`; `'invRrs'` takes the error of
  the deep water relationship at the geometry (`DeepWater.rmse_rel`, rmse of
  $\ln R_{rs}$, about 0.07, models `*_fd` only). Conservative over a bright
  shallow bottom. Off by default.
- Irradiance-weighted band integration: `Bands(center, fwhm, sza=...)`
  weights the Gaussian responses by the smooth downwelling irradiance of
  invRrs (`invRrs.forward.smooth_downwelling_irradiance`), or by
  `irradiance=` (array on `wl_hr` or function of the wavelength), as the
  band integration of invRrs ($\int R_{rs} E_d S / \int E_d S$). Off by
  default; small for EnMAP/PRISMA, up to about 1 % on the wide bands of
  Sentinel-2.
- `open_hgrs_enmap(masks=True)`: the `water_mask` and `cloud_mask` of
  hGRS >= 1.2 are read and applied (Rrs NaN outside the water and on
  clouds); products of hGRS 1.1.x (no mask) are unchanged.
  `invert_image_multi` warns when the dates come from different
  `hgrs_version`.
- ROADMAP section 3bis: findings of invRrs, hGRS, GRS, grstbx, GRSl2bgen,
  radcalnet_oc and aqua3cs since 2026-10-25 (reprocessing needed, Rrs
  uncertainty numbers, SRF sources, O2-A band, Chl-dependent $a^*_{phy}$,
  Raman, validation data).

### Changed
- Threshold `depth_sd_max` of the flag `high_depth_sd` by default (0.8 m,
  40 %) for the whitened fits (`band_corr` in `invert_image`, on a date of
  `invert_image_multi`), (0.4 m, 25 %) otherwise as before; written in the
  attribute `depth_sd_max` of the results (the value of `flag_kw` if given)
  and read back by `retrieval_flags`, which falls back on the attribute
  `band_corr` (`flags.default_depth_sd_max`, `flags.DEPTH_SD_MAX`,
  `DEPTH_SD_MAX_WHITENED`). The whitened `depth_sd` is conservative: on the
  ACTIUM joint fit (0.4, 0.25) flagged 6/9 of the shallow stations within 2u
  and 14.6 % of the shallow water; (0.8, 0.4) none of them, 2.6 % of the
  shallow water (89 % of it low confidence), AW1 (20 m at 4.5 m) still flagged.
- **invRrs >= 1.6 is required** (`git clone --branch v1.6.0`): `species='B98'` needs
  `invRrs.forward.bricaud1998_aphy_coef`, formerly only on invRrs
  `feature/fluorescence`, now merged into `release/1.6`. invRrs 1.6 adds a
  water term by default to `poly2_fd` above the surface; `DeepWater` keeps the
  relationship of the article (the comparison test passes `water_term=False`).
  README and installation page updated.
- Compiled kernels (`_kernels`, `_lm`, `_lm_multi`): `error_model='numpy'` and
  the fast-math flags that keep inf and nan (`_kernels.JIT`), about 10 % faster
  on the full fits, results within 1e-9 m; the whitening multiplies by the
  blocks of the dates only (block-diagonal correlation), 1.2 times faster for
  three dates.
- `invert_image_multi`: `deep_margin` defaults to 0 when a date has `band_corr`
  (in `kw` or `date_kw`), 24 otherwise as before. The margin of 24 compensated the
  false bottoms of the unwhitened joint fit; on top of the whitening it rejects real
  bottoms (ACTIUM, PRISMA + EnMAP 06-10 + 06-11 with an offset per date and
  `band_corr` (20, 0.9): margin 24, 4/10 shallow stations and 15.5 % of the water
  with a bottom; margin 0, 10/10, MdAD 0.60 m, 27.8 %, false bottoms in the clearly
  deep water 0.6 %, all of low confidence). An explicit `deep_margin` is kept.
- `invert_image_multi`: threshold of the flag `weak_date` (attribute
  `date_gain_min`) 2 when a date has `band_corr`, twice the number of shared
  parameters (6) otherwise. Whitened ACTIUM fit: the false bottoms of the clearly
  deep water gain at most 0.2 on their weakest date (99th percentile) and are all
  flagged with 2; with 6, the real bottoms of 5/10 shallow stations (gains
  2.5-4.8) were flagged too and classed `low`. `flag_kw` overrides it.
- **Default deep-water model `poly2_fd`** (was `grow_pow`) in `DeepWater`
  and `ShallowWater`: invRrs 1.4.0 documents that `grow_pow` includes the
  atmospheric transmittance of its simulations (spectral bias of about -12 %
  at 350 nm to +7 % in the red). Results change; pass `model='grow_pow'` to
  reproduce earlier ones. The new default needs the wavelengths: IOPs as
  `xarray.DataArray` with a `wl` coordinate, or the `wl` argument
  (`PixelInversion`, `fit_iops_depth_bottom` and the image functions pass
  their own).
- invRrs (after 1.4.0, 3d987e7) refitted its Ed-normalized table on five
  imaginary refractive indices of the minerals: $c$ about 20 % lower,
  $k_{sed}$ 0.136 → 0.145, deep-water reflectance of `poly2_fd` /
  `grow_pow_k_fd` changed by -2 to +2 %. GRSshallowat reads the table, so
  only docs and tests changed.
- Tests: `model='grow_pow'` pinned where they check its coefficients, `wl`
  passed with numpy IOPs; the bias of the fit without offset is tested as a
  factor on Chl rather than a direction.

## [0.5.0] - 2026-11-20

### Added
- Deep water relationships of invRrs fitted on reflectances normalized by the
  downwelling irradiance, with an illumination term $(1 + c f_d)$:
  `DeepWater(model='poly2_fd')` (polynomial of $u = b_b/(a+b_b)$) and
  `model='grow_pow_k_fd'` (saturating power law of $x_k = b_b/(a + k\,a_{sed})$,
  `a_sed` argument of `DeepWater.__call__`), also through
  `ShallowWater(model=...)`. $f_d$, the diffuse fraction of the downwelling
  irradiance, is the table of invRrs for the atmosphere of the simulations at
  the sun zenith angle (`DeepWater.diffuse_fraction`), or given with `fd`.
  These models need the wavelengths: IOPs as `xarray.DataArray` with a `wl`
  coordinate, or the new `wl` argument of `rrs_deep`, `Rrs_deep`,
  `rrs_components`, `rrs`, `Rrs`, `bottom_contribution` and
  `fit_depth_bottom` (`fit_iops_depth_bottom` passes its own). Coefficients and
  illumination factor identical to those of `invRrs.solver.Rrs_inversion`.
  The default stays `model='grow_pow'`, whose reflectance (simulations
  normalized at the top of the atmosphere) includes the atmospheric
  transmittance of the simulations: for a moderately absorbing water
  (sza 30°, vza 10°), `poly2_fd` differs from it by +0.5 % at 400 nm, -3 % at
  550 nm and -7 % at 650 nm, `grow_pow_k_fd` by +15 %, +8 % and +4 %.
- `DeepWater.c` (illumination coefficient) and `DeepWater.illumination(wl)`.
- Transfer across the surface depending on the geometry: coefficients
  $\eta$, $\gamma$ of Lee et al. (2002) fitted on OSOAA per sun zenith angle
  (0-80°) and viewing zenith angle in air (0-60°) (`TRANSFER_OSOAA_SZA`,
  `TRANSFER_OSOAA_VZA`, `TRANSFER_OSOAA_ETA`, `TRANSFER_OSOAA_GAMMA`,
  bilinear interpolation by `transfer_coefficients(sza, vza)`), with
  `rrs2Rrs(rrs, sza=..., vza=...)`, `Rrs2rrs(Rrs, sza=..., vza=...)` and
  `ShallowWater(transfer='osoaa')` (updated by `set_geometry`). Against
  OSOAA, $R_{rs}(0^+)$ from $r_{rs}(0^-)$ is unbiased within 0.4 % up to
  sza 70° and vza 60° (RMS 1.2-1.7 %; +1 % at sza 80°), against -2.3 to
  +8.4 % (RMS up to 8.6 %) with the constant coefficients, and +17 to +19 %
  at sza 80°. Default of `ShallowWater` (see Changed); `rrs2Rrs` and
  `Rrs2rrs` keep the constants of Lee et al. (2002) unless `sza` and `vza`
  are given. Fitting script:
  `docs/source/tutorials/research/data/fit_transfer_osoaa.py`.
- `shallowat.image` (prototype): retrieval on L2A images.
  `read_enmap_metadata` / `open_hgrs_enmap` complete the hGRS L2A of EnMAP
  with the band FWHM and the angles of the L1C METADATA.XML; `Bands`
  integrates the model over Gaussian band responses; `PixelInversion` fits
  the IOPs, the depth and the bottom fractions (several initial depths,
  uncertainties from the Jacobian, optically deep test against a fit without
  bottom, $\chi^2$ scaled by $\max(\chi^2_\nu, 1)$), optionally with the
  absorption of non-algal particles (`nap=True`) and per-band bias or extra
  uncertainty (`band_bias`, `sigma_band`); `invert_image` runs it in
  parallel over the water pixels with one model per geometry bin.
- `ROADMAP.md`: draft roadmap for the processing of GRS / hGRS L2A images.
- Notebook `notebook/actium/actium_enmap_20260610.ipynb`: first retrieval on an
  EnMAP crop of the ACTIUM campaign (Arachtos delta), residual spectra, L2A
  band offset, deep/shallow test, non-algal particles; cached inputs and
  retrievals in `notebook/actium/data` (not versioned).

- `PixelInversion(jac=...)`: 'analytic' (default) or '2-point' (finite
  differences of scipy, previous behaviour), and `use_numba` (default: if
  numba is installed); `PixelInversion.evaluate(x, jac=True)` returns the
  fine-grid Rrs and its Jacobian. `invert_image(dtype=...)`, floating type of
  the results (float32 by default).
- Optional dependency `fast` (numba).
- `PixelInversion(solver='lm')`: the whole fit of a pixel compiled with numba
  (new module `shallowat._lm`): bounded Levenberg-Marquardt from each initial
  depth, fit without bottom, Akaike test, uncertainties and bottom share.
  `invert_image(..., solver='lm')` on 6322 EnMAP pixels of the ACTIUM
  campaign (8 processes): 9.5 s against 84 s with scipy (204 s in
  shallowat 0.4); same deep/shallow decision everywhere, median depth
  difference 3e-6 m, 0.5 % of the pixels > 10 cm apart (at the same
  chi-square: depth poorly constrained), 3 pixels with a chi-square > 1 %
  higher (another local minimum). The default stays `solver='scipy'`.
  `fit_many(parallel=True)` fits in numba threads, which do not scale yet.
- `PixelInversion(fixed_iops={name: value})`: IOPs held at given values
  instead of fitted (`chl`, `ag440`, `bbp550`, `anap440`), with both solvers.
  The fixed IOPs do not count in the degrees of freedom (validity of a pixel,
  reduced chi-square), and the optically deep test fits the remaining free
  IOPs (evaluated only if all are fixed). `fixed_iops_sd={name: sd}`
  (standard deviation of log10; per pixel with `iops_sd`, or maps in
  `invert_image`) is propagated to first order into the uncertainties of the
  fitted parameters (depth, fractions, free IOPs):
  C_f = (Jf^T Jf)^-1 + S diag(sd^2) S^T, S = -(Jf^T Jf)^-1 Jf^T Jt; the
  `log10_sd` of a fixed IOP is its given sd (0 without: taken as exact),
  capped at the sd of a uniform distribution over its bounds,
  (log10 max - log10 min) / sqrt(12) (an IOP not constrained by the retrieval
  that gave it can come with a meaningless sd). A value
  `None` is given per pixel: `fit(Rrs, iops=...)`, `fit_many(Rrs, iops=...)`,
  and in `invert_image` a (y, x) array, `DataArray` or the name of a variable
  of the dataset as value of `fixed_iops`; status -3 (flag `fit_failed`)
  where a fixed IOP has no value. The IOPs fixed carry the attribute
  `fixed_iop` and never raise `<iop>_at_bound`; attribute `fixed_iops` of the
  results. Needed for one Sentinel-2 spectrum: 5 bands below the surface
  against 6 parameters with free IOPs. Not supported by `MultiDateInversion`
  (NotImplementedError).
- Bitmask flags of the retrieval, convention of GRS and GRSl2bgen (new module
  `shallowat.flags`): `invert_image` adds the `uint32` bit field
  `flags_shallowat` (`flag_names`, `flag_descriptions`; bits: nodata,
  too_few_bands, fit_failed, not_converged, optically_deep, depth_at_min,
  depth_at_max, chl/ag440/bbp550/anap440_at_bound, high_chi2,
  high_depth_sd, low_bottom_share; thresholds with `flag_kw`), the fraction
  of the pixels raising each flag (`flag_<name>` attributes), the bounds of
  the fit (`bounds_<parameter>` attributes) and copies the L2A `flags` of the
  input. `retrieval_flags` recomputes them on a saved retrieval with other
  thresholds, `create_mask` (as GRSl2bgen, bits by number or name) gives a
  binary mask.
- Joint retrieval over several dates or sensors on the same grid (new module
  `GRSshallowat._lm_multi`, compiled with numba): `MultiDateInversion`
  (one `PixelInversion` per date: bands, geometry, uncertainties of its own)
  fits one depth and one bottom per pixel, the IOPs per date, the depth
  corrected by the tide of each date (`tide`). A date with too few valid
  bands for a pixel is left out of its fit. `invert_image_multi(datasets,
  endmembers, ...)` runs it over images on the same (y, x) grid (e.g. PRISMA
  regridded on EnMAP) in processes, as `invert_image`; IOPs, `chi2_date`,
  `bottom_share` and `chi2_gain_date` (gain of the bottom on each date) on
  (date, y, x), depth and fractions on (y, x).
  - `deep_margin` is 24 by default in `invert_image_multi`: the errors of
    the model common to the dates are absorbed by the shared bottom. ACTIUM
    gulf, EnMAP 2026-06-10 and PRISMA 2026-06-02: false bottoms in 61.5 % of
    the clearly deep water with margin 0, 6.8 % with 24, against 11.9 % for
    the pixels shallow in both separate retrievals (`combine`), with more
    shallow pixels (49.6 % against 47.0 % of the pixels seen by both).
  - Flag `weak_date` (bit 14): shallow, but the bottom lowers the chi-square
    of one date by less than `date_gain_min` (attribute, twice the number of
    shared parameters). Used as a confidence downgrade: 5.6 of the 6.8 % of
    false bottoms are flagged, as are the 0.7-0.8 m stations KE6 and KE7,
    poorly seen by PRISMA. `date_test=True` turns these pixels optically deep
    instead (1.2 % of false bottoms but 30.9 % shallow, KE6 and KE7 lost).
  - Where both the joint fit and `combine` find a bottom, the depths agree
    (median +0.10 m) with a lower uncertainty (median 0.41 m against
    0.51 m); high-confidence area 13.1 % of the water against 5.9 %.

### Changed
- **Renamed GRSshallowat** (import `GRSshallowat`, distribution
  `GRSshallowat`, as GRSl2bgen), as a component of the GRS processing chain:
  `import shallowat` becomes `import GRSshallowat` (package folder, docs,
  notebooks, tests and examples updated). Documentation in the scheme of the
  GRS projects: logo "GRS / SHALLOWAT" (light and dark, favicon following the
  browser theme), title in the logo, tables of `custom.css`; the API
  reference now includes `GRSshallowat.image` and `GRSshallowat.flags`.
  Repository <https://github.com/Tristanovsk/GRSshallowat>, documentation
  <https://grsshallowat.readthedocs.io>. Re-install an editable copy with
  `pip uninstall shallowat; pip install -e .`.
- `invert_image` returns float32 results by default (was float64; 7
  significant digits, half the memory and file size); `dtype=np.float64`
  gives the previous type.
- **`ShallowWater` uses the transfer across the surface fitted on OSOAA by
  default** (`transfer=None`: 'osoaa', or 'lee2002' when `eta` or `gamma` is
  given; for vza 60-62.4° the coefficients at vza 60°). The constant transfer
  of Lee et al. (2002) stays available with `transfer='lee2002'` or
  `eta=0.52, gamma=1.7`. With `level=1`, $R_{rs}$ changes where the bottom
  contributes (about +2 % at sza 30°, vza 10°, little at vza 50°, -5 to -8 %
  at sza 70°), not in optically deep water; with `level=0`, at all depths.
  Tutorials re-executed (retrieved depths in the deep water models tutorial
  change by up to 5 % at 8-12 m).
- **invRrs >= 1.4 is required.** invRrs 1.4 split its `solver` module into
  `invRrs.forward` (forward model) and `invRrs.inverse` (retrieval);
  shallowat now imports the forward model directly (`ForwardModel`,
  `load_lut`, `LUT_BB_A_FILE`, `LUT_ED_FD_FILE` from `invRrs.forward`) instead
  of the backward-compatible `invRrs.solver`, and `DeepWater` derives from
  `invRrs.forward.ForwardModel` instead of `invRrs.solver.Rrs_inversion`
  (it never used the inversion). Results are unchanged: the deep water
  reflectance is identical to that of the invRrs 1.4 forward model for
  `grow_pow`, `poly2_fd` and `grow_pow_k_fd` at both levels (new test
  `test_deep_water_matches_invRrs_forward`). With an older invRrs, importing
  shallowat raises an `ImportError` asking for the update. The models
  `poly2_fd` and `grow_pow_k_fd` use the Ed-normalized coefficient LUT of
  invRrs.
- `DeepWater` interpolates the coefficients and the fit error with its own
  trilinear interpolator (same values as `xarray.interp`) instead of
  `invRrs.solver.Rrs_inversion.set_coef`, so that it no longer depends on the
  private attributes of the invRrs solver.

### Fixed
- `PixelInversion` with the deep water models `poly2_fd` and `grow_pow_k_fd`
  raised a `ValueError` (the fine-grid wavelengths were not passed to the
  deep water model).
- **Changes results for `level=0`:** the coefficients of the relationship
  below the surface are tabulated against the viewing angle in water
  (convention of invRrs, `set_coef(vza_air=True)`): `DeepWater` and
  `ShallowWater` now refract the viewing angle with `nw` for `level=0`,
  instead of using the angle in air. The subsurface deep water reflectance
  changes by -0.2 % at vza 10°, -3 % at 30°, -6 % at 40° and -11 % at 50°
  (sza 30°). `level=1` (default) is unchanged.
- `invert_image` and `invert_image_multi` with `n_jobs != 1` no longer start
  their worker processes with `fork` from a multi-threaded parent (numba,
  BLAS), which could deadlock (Python 3.12 `DeprecationWarning`). They now use
  `forkserver` (`spawn` where it is not available), with the package
  preloaded in the server so that the workers do not import it again.

### Performance
- The pure (sea)water IOP tables of invRrs are read once per process instead
  of at every call of `water_iops`, `iop_model` and `fit_iops_depth_bottom`.
- `DeepWater.set_coef` interpolates the fit error `rmse` with a trilinear
  interpolator built once per level (same values as `xarray.interp`), and
  `ShallowWater` no longer sets the geometry twice at creation:
  `set_geometry` is ~8x faster, `ShallowWater()` ~3x.
- `fit_depth_bottom` computes the deep water reflectance and the attenuations
  once (the IOPs are fixed) and uses the analytic Jacobian (~1.5-2x faster;
  results identical within the solver tolerance).
- `iop_model` and `water_iops` are ~2x faster, `fit_iops_depth_bottom` ~2x.
- `PixelInversion.fit` uses the exact Jacobian of the band-integrated model
  (new module `shallowat._kernels`, compiled with numba if installed, numpy
  otherwise with the same results) instead of the finite differences of
  scipy: ~2.4x faster (~1.8x with `sum_to_one`) on EnMAP spectra of the
  ACTIUM campaign, and `invert_image` the same with its processes. Results
  unchanged within the solver tolerance (median depth difference 4e-8 m on
  6322 pixels, one pixel off by 0.2 m; same deep/shallow decision), and the
  uncertainties now come from the exact Jacobian (median relative change
  1e-6).
- `invert_image` no longer copies the reflectance of the image: the spectra
  of a chunk are gathered when it is sent to a process and at most
  `4 * n_jobs` chunks are pending. For a full EnMAP scene (1198 x 1450 x 60)
  in memory, the memory used beyond the image drops from 1.3 GB to 0.12 GB
  (the results).

### Documentation
- Retrieval page: offset of the reflectance (`offset`, `offset_prior`,
  `offset_sd`).
- Read the Docs: build on Ubuntu 24.04 with Python 3.12 and pip
  (`docs/requirements.txt`) instead of the deprecated `mambaforge-22.9`
  conda image; PDF and EPUB formats (HTMLZip is no longer offered);
  minimum versions of Sphinx, sphinx-book-theme, myst-nb and myst-parser.
- Retrieval page: fixed IOPs (`fixed_iops`, `fixed_iops_sd`) and the
  first-order propagation of their uncertainty.
- Documentation requirements: Sphinx >= 8.2, myst-nb >= 1.2, myst-parser >= 4.0
  (built without warnings with Sphinx 9.1, myst-nb 1.4, myst-parser 5.2,
  sphinx-book-theme 1.4).
- Installation page and README: invRrs >= 1.4 (`git clone --branch v1.4.0`),
  with a note on the split of `invRrs.solver`. Model page: `DeepWater` and
  the invRrs forward model, and band integration of the monochromatic
  reflectance for multispectral comparisons.
- Tutorials re-executed with invRrs 1.4.0 (outputs unchanged), with the
  versions of shallowat and invRrs printed in the first cell. Fixed the
  tutorial `deep_water_models`, which no longer ran: the `rrs_deep` and
  `Rrs_deep` overrides of its literature model lacked the new `wl`
  argument. Research notebook `vertical_profiles`: removed a NumPy
  deprecation warning (array-to-scalar conversion).
- Research notebook `level_comparison`: invRrs relationship beneath (`level=0`)
  or above (`level=1`) the surface in the shallow water model, against the
  OSOAA reflectances of both levels (`data/osoaa_levels.nc`, extracted from
  the invRrs LUTs by `data/make_osoaa_levels.py`): surface transfer of
  Lee et al. (2002) (bias -1.3 to -1.9 % for sza <= 50°, +6.7 % at 70°),
  fit errors, deep water accuracy of both routes, shallow water forward
  model, sensitivity of the retrievals (synthetic and Thau TriOS spectra) and
  computational cost, and the transfer depending on the sun and viewing
  angles (section 8). Conclusion: keep `level=1` (unbiased at 0+); the two levels of
  `grow_pow` are not consistent through the surface; with
  `transfer='osoaa'` (sun and viewing angles), both levels are unbiased at
  both levels within 1 %.
- Model page and `ShallowWater` docstring: the larger absolute fit error of
  `level=0` comes from the larger subsurface reflectance (relative errors are
  similar), not from a worse fit.
- Tutorial `forward_model`: bottom fractions summing to one, and retrieval of
  the IOPs, depth and bottom (`fit_iops_depth_bottom`) on simulated spectra.
- Tutorial `thau_lagoon`: retrieval of the IOPs, depth and bottom from the
  TriOS spectra, compared with the in situ IOPs.
- Retrieval page: fixed the `fit_iops_depth_bottom` example (it reused `Rrs`
  on another wavelength grid) and corrected the reduction of the scatter of
  the fractions with `sum_to_one` (2 to 4, not 3 to 6).

## [0.4.0] - 2026-11-13

### Added
- `ShallowWater.fit_iops_depth_bottom`: retrieval of the IOPs, the depth and
  the bottom fractions together (Lee et al., 1999), with the three-parameter
  IOP model `iop_model` (Chl-a, absorption of CDOM and detritus at 440 nm,
  particulate backscattering at 550 nm, fitted in log10; fixed slopes `S_g`
  and `Y`) and the Chl-a specific phytoplankton absorption of invRrs
  (`phyto_absorption`).
- `sum_to_one` argument of `fit_depth_bottom` (and `fit_iops_depth_bottom`):
  constrains the bottom fractions to sum to one (stick-breaking
  parametrization). Default `False`, results unchanged: on the Thau lagoon
  spectra, the end-members are brighter than the bottom and the constraint
  degrades the fits.
- `ShallowWater.Twater` and `ShallowWater.salinity` attributes.

### Changed
- invRrs >= 1.2.0 is required (`invRrs.solver.load_lut`).
- `DeepWater.set_coef` takes the coefficients from the public attribute `B` of
  `invRrs.solver.Rrs_inversion.set_coef` instead of its private `_B_np`.

## [0.3.1] - 2026-11-09

### Documentation
- Tutorial `deep_water_models`: comparison of the invRrs deep water
  reflectance with the relationships of Gordon et al. (1988), Lee et al.
  (1999) and the QAA, as a function of $b_b/a$, of the geometry, for three
  water types, and impact on shallow water simulations and depth retrieval.

## [0.3.0] - 2026-11-09

### Changed
- **The optically deep water reflectance now comes from invRrs** (`DeepWater`):
  relationship `grow_pow` of $b_b/a$ (`iop_var='bb_a'`) fitted on OSOAA vector
  radiative transfer computations, interpolated at the sun zenith, viewing
  zenith and relative azimuth angles. It is used above the surface (0+,
  `level=1`, default) and converted below the surface with `Rrs2rrs`, so that
  the shallow water model tends exactly to the invRrs reflectance for large
  depths; the subsurface (0-) relationship is available with `level=0`.
  The above-water deep water Rrs is about 5-10 % higher than with the former
  QAA coefficients in the visible.
- `ShallowWater` takes the relative azimuth `azi` (default 135°) and checks
  that the geometry is within the invRrs look-up table (sza ≤ 80°, vza ≤ 62.4°).
- The fit error of the deep water relationship is available as `model.deep.rmse`.

### Removed
- Literature relationships $r_{rs} = g_0 u + g_1 u^2$: `G_COEFS`
  (QAA, Lee et al. 1999, Gordon et al. 1988), `u_to_rrs`, `rrs_to_u` and the
  `g` argument of `ShallowWater`.

### Added
- Spectrally smoothed bottom library (`MoretonBay_Spectra.nc`, default of
  `load_bottom`): Gaussian-weighted local quadratic regression with a
  wavelength-dependent width (6 nm FWHM from 450 to 850 nm, up to 25-30 nm at
  the noisy ends), oxygen A-band (753-771 nm) bridged, regular 1 nm grid from
  350 to 950 nm. It avoids propagating the measurement noise into the
  simulated Rrs (about 3 times less high-frequency noise in shallow water for
  the noisiest spectra).
- Variables `reflectance_noise` (noise estimate of the original spectra) and
  `smoothing_fwhm`; per-spectrum metadata of the measurements from the
  original file (location, date, field of view, sample storage...) and
  `taxon` (corrected spelling) as coordinates; CF/source attributes.
- `MoretonBay_Spectra_raw.nc` with the original spectra, loaded with
  `load_bottom(raw=True)`.
- `bottom.smooth_spectra`, `bottom.fwhm_default`, `bottom.read_moreton_bay_xlsx`,
  `bottom.build_moreton_bay_library`.

### Changed (bottom library)
- `bottom.moreton_bay_xlsx_to_netcdf` replaced by `bottom.build_moreton_bay_library`.
- The exact duplicate `'Average White sand'` is removed from the default library
  (kept in the raw file).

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
  invRrs; `shallowat.auxdata`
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
