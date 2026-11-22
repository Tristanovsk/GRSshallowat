# Roadmap (draft): GRSshallowat on GRS / hGRS L2A images

*Draft, 2026-11-15; upstream findings added 2026-11-21 (section 3bis); status and next steps 2026-11-22 (section 0).*

## 0. Status and next steps (2026-11-22)

Where each work package stands, from the GRSshallowat history and the
related repositories (invRrs, hGRS, GRS, grstbx, GRSl2bgen, radcalnet_oc,
aqua3cs; section 3bis). The ACTIUM fusion study has its own plan:
[`notebook/actium/ROADMAP_fusion.md`](notebook/actium/ROADMAP_fusion.md).

| WP | Done | Open |
| --- | --- | --- |
| WP0 inputs | EnMAP FWHM and angles from METADATA.XML; hGRS ≥ 1.2 water/cloud masks, `hgrs_version` checked across dates; ACTIUM reprocessed with hGRS e186d8d (17 Nov) | Reprocessing with hGRS **2.1.0** (running; EnMAP 10 June within 1.1 % of e186d8d) and S2 with GRS ≥ **3.1.1** (glint fix); PRISMA angle reader; measured Rrs uncertainty per band (WP0.3) |
| WP1 image engine | `PixelInversion`, `invert_image` (geometry bins, forkserver workers), compiled LM solver (~20× scipy), Jacobian uncertainties scaled by max(χ²ν, 1), optically-deep test, bitmask flags, Gaussian band integration (irradiance-weighted option) | **Tabulated SRFs** (S2, Landsat); GRS L2A reader in the package; dask/`CompactGrid` interface for GRSl2bgen |
| WP2 strategy | Multi-date joint fit (`invert_image_multi`, `weak_date`, tide per date); per-scene offset with prior; fixed IOPs with propagated uncertainty; NAP option; `poly2_fd` default; B98 a*phy; invRrs model error in σ | IOPs from the optically deep neighbours (S2 dates without hyperspectral); hierarchical time windows (bottom per season); multi-start on IOPs and fractions; Raman |
| WP3 habitats | Akaike-weight bottom probability, habitat classes and kappa (notebooks) | Site libraries (Thau 2020, ACTIUM 2026) in `load_bottom`; third end-member; photo-quadrat labels |
| WP4 water quality | — | `optically_shallow` flag in GRSl2bgen |
| WP5 validation | ACTIUM: 8/10 stations within 2u (EnMAP + PRISMA); S2 with fixed IOPs within 0.12-0.13 m of the hyperspectral depth; Thau TriOS IOPs | Rerun on hGRS 2.1.0 / GRS 3.1.1 inputs; ACTIUM Optosky Rrs processed by aqua3cs (22 Nov, `/data/insitu/actium/field_trip/Rrs/optosky/aqua3cs/`, band Rrs for S2A/S2B/EnMAP with uncertainty 6-9 %): with a shallow-water term in the 3C fit (depth from the station sheet, Moreton Bay sand + seagrass), 4 shallow stations pass its validation mask (AW2, AW5, KE6, KE7; 3C/field 0.92/0.96/0.91 at 443/560/665 nm), 7 of 13 shallow spectra with the Chl-dependent a*phy of Bricaud et al. (1998) and Chl >= 0.05 (the lower bound alone changes nothing: Chl is unconstrained over the bright bottom); Optosky IDs matched by time where the GPS fix repeats (ID12 = DW1, ID13 = unnamed 4.2 m sand station, ID14 = KE7, ID5 = AW3; ID10, 20, 24 without station); TS/SL depths taken from the gulf best estimate and fitted within ±u by aqua3cs (TS 0.26-0.98 m from the Optosky spectra vs 0.56-0.73 ± 0.3-0.5 m from EnMAP + PRISMA: consistent; fit RMS 12-17 % → 2-6 % in the lagoon); TriOS (Thau) still to do |
| WP6 operations | — | GRSl2bgen module, L3 composites, S2 archive 2016-2025 |

**Next steps, in order** (the first four started 2026-11-22):

1. **Reprocess the ACTIUM hyperspectral scenes with hGRS 2.1.0** (EnMAP 10
   and 11 June, PRISMA 2 June, EnMAP with `vnir_ramp`):
   `/data/satellite/hgrs_reprocessing/actium_v2.1.0`, code snapshot of the
   tag `v2.1.0`, same script as the e186d8d run. EnMAP 10 June done
   (22 Nov): masks written, Rrs within 1.1 % of e186d8d, so the gulf
   results should hold; the band offset remains to be explained (residual
   of the aerosol correction over dark water, detector offsets: test
   `vnir_ramp` and the soft non-negativity with CAMS prior).
2. **Tabulated spectral responses** in `Bands` (`Bands.from_srf`,
   `load_srf`), with the S2A/S2B MSI and Landsat 8/9 OLI responses bundled,
   so that S2 is no longer integrated on Gaussians (B2 is 66 nm wide).
3. **GRS L2A reader in the package** (`open_grs_l2a`), from the notebook
   reader of the fusion study: Rrs, angles in the invRrs convention, masks,
   glint threshold, NIR/SWIR residual as offset prior.
4. **Fusion helpers in the package** (`GRSshallowat.fusion`: band matrix,
   harmonization, per-pixel statistics, repeatability), and the
   repeatability spectrum as `sigma_band`.
5. Rerun the gulf and fusion notebooks on the 2.1.0 scenes; S2 with GRS ≥
   3.1.1; re-estimate band offsets; decide the reference product (joint fit
   vs fused median).
6. IOPs from the optically deep neighbours per date; then the S2 time
   series (2016-2025) with seasonal windows.
7. Site libraries (Thau, ACTIUM) and the habitat validation with the
   photo-quadrats.
8. `optically_shallow` flag in GRSl2bgen; then the L2B module.

## Goal

Process satellite L2A images, from **GRS** (Sentinel-2, Landsat-8/9) and
**hGRS** (EnMAP, PRISMA), into L2B/L3 maps of:

- **shallow waters (priority):**
  - bathymetry $H$, with its uncertainty and a flag where the bottom cannot be
    retrieved (optically deep);
  - bottom fractions and bottom reflectance, giving **benthic habitat** maps
    (seagrass, macroalgae, sand, mud);
  - IOPs of the water column (Chl-a, $a_g(440)$, $b_{bp}(550)$).
- **deep waters:** IOPs and water quality parameters from the invRrs inversion
  (Chl-a, SPM / $a_{sed}$, CDOM).

The shallow-water core is **GRSshallowat**: the model of Lee et al. (1998, 1999),
with the invRrs deep-water reflectance and the surface transfer fitted on
OSOAA. It fits $H$, the bottom fractions and, optionally, the three IOP
parameters on one $R_{rs}(0^+)$ spectrum. In ACTIUM it plays the role of the
"HOPE" step (Lee et al.); the Bayesian SABER approach can be benchmarked
against it on the same inputs.

**Pilot sites** (in situ data already on this machine):

| Site | In situ data | Satellite data |
| --- | --- | --- |
| **Amvrakikos Gulf (ACTIUM²)**, campaign 9-11 June 2026 | 34 stations (`/data/insitu/actium/field_trip`): depth 0.7-2.3 m on seagrass/sand, 17-20 m deep; bottom type; photo-quadrats of *Z. noltii* and *Cymodocea*; IOP filters, SPM, HPLC; Optosky above-water Rrs (17 stations), FloX; EMODnet bathymetry (about 115 m) | EnMAP L2A-hGRS 10 and 11 June 2026; PRISMA 2 June 2026; **Sentinel-2 not processed yet** |
| **Thau lagoon (Malaïgue)** | TriOS Rrs and AC-S IOPs (Nov 2022, Jun 2023); bottom spectral library 2020 (*Z. marina*, *Z. noltei*, *Halopitys*, sand, mud, shells); isobaths of 2009 | EnMAP 2025-2026 (L2A-hGRS); Sentinel-2 subsets |

Possible extensions: the SUPERCOLAGE lagoons (Venice, Berre, Albufera, ...),
the OBS2CO coastal zone, the DestinE demonstrator, and CHIME.

## 1. Where we start from (gaps)

| Component | Ready | Missing for this use (L2A taken as is: see WP0 for where it comes from) |
| --- | --- | --- |
| **GRSshallowat** | Forward model; `fit_depth_bottom` (4 ms per spectrum); `fit_iops_depth_bottom` (40 ms); analytic Jacobian; bottom library (Moreton Bay); transfer depending on sun and viewing angles | **No image API**: one spectrum at a time, and `ShallowWater()` takes 6 ms to build (water refractive index). No band integration on the sensor SRFs at image scale. No uncertainty output. No local bottom library. No deep/shallow classification. |
| **GRS L2A** | $R_{rs}(0^+)$ (sr-1), per-pixel `sza`, `vza`, `raa`, `flags`/`mask`, `BRDFg`, `aot550`, netCDF or zarr pyramid | No SRF in the product (SRFs are in GRSdriver). No per-pixel uncertainty. Viewing angles averaged over the bands. No adjacency correction (matters in the narrow Amvrakikos Gulf). int16 quantization of 1e-5 sr-1. |
| **hGRS L2A** | $R_{rs}(0^+)$, 400-1150 nm, glint and diffuse path removed; AERONET-OC validation (MAPD of Rrs(560) 12-18 %) | **No angles**: none for EnMAP, a scalar sza for PRISMA. **No FWHM** in the product. Masks only from v1.2 (on disk: v1.1.x, masks only as NaNs). No uncertainty. The ACTIUM and Thau scenes were processed with v1.1.x (code at 2.0.0). |
| **GRSl2bgen** | Lazy dask chain; module interface (`__init__(raster, ...)`, `process()` → `self.output`, `self.flags`); `CompactGrid` packing of the water pixels; OWT, Chl, SPM, CDOM, Kd, Zsd | No shallow-water module. No optically-shallow flag (the `bottom_limited` flag of `Zsd_Lee15` needs a bathymetry that is never passed): the existing L2B products are biased wherever the bottom is visible, without a flag. |

## 2. Processing chain (target)

```
L2A (GRS nc/zarr, hGRS nc)
  │  reader: grstbx (L2grs, hGRS reader) → xr.Dataset Rrs[wl,y,x], sza/vza/raa[y,x], mask
  ▼
1. Pixel selection: water, no cloud/shadow, glint below a threshold, neg_rrs excluded
2. Spectral set-up: SRF band integration of the model (S2/Landsat: GRSdriver SRFs;
   EnMAP/PRISMA: Gaussian FWHM); bands kept: 400-720 nm (S2: B1-B5)
3. Geometry: ShallowWater per angle bin (angles vary slowly: bins of 1°)
4. Optically deep or shallow
   - deep candidate: invRrs inversion (a, bb, a_sed) → IOPs, Chl, SPM, CDOM
   - bottom contribution test (GRSshallowat.bottom_contribution at H_max) → flag
5. Shallow pixels
   - hyperspectral: fit_iops_depth_bottom (H, fractions, Chl, ag440, bbp550)
   - multispectral: IOPs constrained (deep-water neighbours, OWT, multi-date),
     fit_depth_bottom (H, 2 fractions)
6. Outputs per pixel: H, σ_H, fractions, ρ_bottom(λ), IOPs, χ², bottom contribution,
   optically-deep flag, fit status
  ▼
L2B (GRSl2bgen module, flags_l2b) → L3 (multi-date composites, tide-corrected H, habitat classes)
```

**Design choice (to confirm):**
- The **image engine lives in GRSshallowat**: it takes an `xarray.Dataset` of
  Rrs, angles and mask, and depends on neither GRS nor hGRS. Small readers
  complete the hGRS L2A with the angles and FWHM of the sensor metadata
  (WP0).
- **GRSl2bgen gets a thin module** `Shallow` that follows its interface and
  carries the flags into `flags_l2b`.
- hGRS gets an L2B entry point through grsmm, its multi-mission front-end.

## 3. Work packages

### WP0. Inputs from the L2A (no change to GRS or hGRS)

GRSshallowat starts from the L2A as it is. What the files lack comes from the
sensor metadata or from the GRSshallowat side. No code change is needed in
the processors.

1. **Geometry.**
   - GRS: per-pixel `sza`, `vza`, `raa` are in the L2A.
   - hGRS (none for EnMAP, a scalar sza for PRISMA): read the angles from
     EnMAP METADATA.XML or from the PRISMA L1/L2C delivered with the L2A.
   - One value per scene is enough: a 30 km scene spans about ±1.5° in vza and
     a fraction of a degree in sza. hGRS itself uses scene-mean angles for its
     final transmittances.
2. **Spectral response.**
   - S2 and Landsat: SRFs per sensor and band, from GRSdriver or the ESA/USGS
     tables.
   - EnMAP: FWHM from METADATA.XML.
   - PRISMA: `List_Fwhm_Vnir` from the L1.
   - Gaussian SRFs for the hyperspectral sensors.
3. **Uncertainty of Rrs, modelled in GRSshallowat.** A first per-pixel model:
   $\sigma(\lambda) = \sigma_{AC}(\lambda) + k\,R_{rs}$.
   - $\sigma_{AC}$ comes from the AERONET-OC statistics, per band and per
     processor (validation of hGRS, GRS).
   - It is modulated by the aerosol and glint variables of the L2A
     (`aot_ref_std` / `brdfg_std` for hGRS, `aot550` / `BRDFg` for GRS).
   - This feeds the weights of the fits and $\sigma_H$.
4. **Masks.** GRS: `mask`/`flags`. hGRS v1.1.x: non-water pixels are NaN;
   cloud masks from v1.2.
5. **Processing runs (not code changes).**
   - Reprocess the pilot scenes (ACTIUM, Thau) with the current hGRS.
   - Process Sentinel-2 over ACTIUM with GRS: dates within ±10 days of the
     campaign, plus the 2016-2026 archive for the time series.

*Optional, later (operational use):* writing the angles and FWHM in the hGRS
L2A and the SRFs in the GRS L2A would make the L2A self-sufficient for the L2B
step. It is a convenience, not a prerequisite.

### WP1. GRSshallowat image engine (`GRSshallowat.image`)

1. **Image API**: `retrieve(ds, endmembers, mode='hyper'|'multi', ...)` →
   `xr.Dataset`.
   - It runs lazily on dask blocks (`map_blocks`) or on the water pixels
     packed by `CompactGrid`.
   - Outputs carry CF attributes, and parameters are written in the GRSl2bgen
     style (units, ranges, references).
2. **Speed.** About 1e6 water pixels per S2 tile at 20 m: 11 h at 40 ms per
   pixel on one core. Targets: < 1 ms per pixel for `fit_depth_bottom` and
   < 5 ms per pixel for the full fit. Levers:
   - cache `ShallowWater` per angle bin and the refractive index (6 ms →
     about 0);
   - a **vectorized Levenberg-Marquardt** over all the pixels of a block
     (Jacobian already analytic, bounds by change of variable as for the
     fractions);
   - **initial guesses**: deep-water inversion, the previous pixel, a coarse
     LUT of $(H, f)$;
   - dask processes for the per-pixel scipy fallback.
3. **Band integration** on the SRFs or FWHMs, with the model computed on 1 nm
   then convolved. The Jacobian is convolved the same way (linear).
4. **Uncertainties**: covariance from $(J^T W J)^{-1}$ at the solution, which
   gives $\sigma_H$ and $\sigma_f$; χ² and residuals per band; fit status.
5. **Optically deep / shallow decision**:
   - $H_{max}$, where the bottom contribution drops below the noise
     ($\sigma$), from `bottom_contribution`;
   - "deep" when the fit reaches the bound, or $\sigma_H/H$ > 30 %;
   - output $H$ as "> $H_{max}$" in that case.
6. Tests on synthetic images: known H, f and IOPs, S2 and EnMAP bands, noise
   from WP0.3.

### WP2. Inversion strategy per sensor

**Multispectral (S2, Landsat).** At 20 m, S2 has 5 bands below the water
surface (B1 at 60 m, B2-B5): too few for H + 2 fractions + 3 IOPs.

- **IOPs constrained**:
  - interpolated from the deep-water pixels around the shallow area (invRrs
    inversion);
  - or a single free parameter (turbidity, $b_{bp}$) with Chl and $a_g$ tied
    by the OWT;
  - then `fit_depth_bottom` for $H$ and 2 endmembers summing to one (bright
    sand against dark vegetation).
- **Multi-date joint fit**:
  - $H$ and the bottom are common to all clear dates, the IOPs are per date,
    and $H$ is corrected for the tide (small in the Ionian Sea, about
    0.1-0.3 m, but not negligible at 1-2 m).
  - This is the main lever for conditioning on S2. It needs a time-series
    reader (grstbx datacube).
  - Prototype done on EnMAP and PRISMA (`invert_image_multi`, Nov 2026):
    `deep_margin=24` and the flag `weak_date` as a confidence downgrade.
    Next: S2 time series, tide model, IOPs constrained between dates.
  - Fusion study (PRISMA + 2 EnMAP, then Sentinel-2 from `grstbx-s3`):
    [`notebook/actium/ROADMAP_fusion.md`](notebook/actium/ROADMAP_fusion.md).
- **Empirical baseline**: the band-ratio method (Stumpf) calibrated on the
  field depths, to compare against the physics-based retrieval and to
  initialize it.
- Resolution: 20 m with B5, or 10 m with B2-B4 only (finer for the
  fragmented meadows, but weaker on depth). Compare both on ACTIUM.

**Hyperspectral (EnMAP, PRISMA, 30 m).**

- Full fit (`fit_iops_depth_bottom`) with 3-4 site endmembers.
- Discrimination of seagrass, macroalgae and sand: test on the field
  endmembers whether their spectral shapes (pigments, 550-600 nm features)
  remain separable after propagation through 1-5 m of water and the
  hGRS noise (WP1 synthetic tests).
- This answers the ACTIUM question "can seagrass and macroalgae be told
  apart".
- Spectral smoothing of the Rrs, or a reduced band set, against residual
  stripes and detector offsets (hGRS fix in Unreleased).

### WP3. Bottom reflectance libraries and habitat mapping

1. **Site libraries** in the `load_bottom` format:
   - Thau 2020 (ENVI library, 25 spectra);
   - ACTIUM bottom reflectance (Magellium profiling-radiometer protocol), with
     the photo-quadrat labels.
   - Keep Moreton Bay as a generic fallback.
2. **Endmember variability.** The Thau tutorial fits fractions that sum to
   0.1-0.4 with the Moreton Bay endmembers: the endmembers are too bright.
   Options:
   - per-site endmembers;
   - a brightness scale factor (free sum, already supported);
   - MESMA-type selection of the best pair or triplet per pixel.
3. **Retrieved bottom reflectance**: $\rho_b(\lambda)$ obtained by inverting
   the model at the fitted $H$ and IOPs. It is the input of the ACTIUM
   machine-learning classifier, together with $H$ and the fractions.
4. **Habitat classes**: dense/sparse seagrass, macroalgae, sand, mud.
   - Classify from the fractions and $\rho_b$, or with a supervised classifier
     trained on the photo-quadrats.
   - Validate with confusion matrices and kappa; compute area and
     fragmentation metrics (ACTIUM WP).

### WP4. Water quality, deep and shallow

1. **Deep pixels**: invRrs inversion → $a$, $b_b$, $a_{sed}$ → Chl, SPM,
   CDOM. Compare with the GRSl2bgen algorithms (OC, Nechad, $a_{cdom}$) and
   check continuity across the deep/shallow boundary.
2. **Shallow pixels**: IOPs from the WP2 fit, flagged as less certain
   (correlated with $H$ and the fractions; report the correlation from the
   covariance).
3. **`optically_shallow` flag in GRSl2bgen**, from the GRSshallowat bottom
   contribution, or simply from $H$ and $K_d$ when a bathymetry is available
   (EMODnet / retrieved $H$).
   - This is an **immediate, low-cost benefit** for all the existing L2B
     products, which are biased over a visible bottom.
   - It is also what the `bottom_limited` flag of `Zsd_Lee15` was meant for.

### WP5. Validation

| What | Reference | Site |
| --- | --- | --- |
| Rrs L2A (AC: GRS, hGRS; ACOLITE, POLYMER in ACTIUM) | Optosky and FloX Rrs, 9-11 June 2026 | ACTIUM |
| $H$ | Field depths at 34 stations (tide-corrected); EMODnet raster for 5-20 m | ACTIUM |
| $H$ | Isobaths of 2009 (to check against recent surveys) | Thau |
| Habitats, fractions | Photo-quadrats (13 stations), bottom type of the stations | ACTIUM |
| IOPs, Chl, SPM | Filters (absorption), HPLC, SPM | ACTIUM |
| IOPs | AC-S | Thau |
| Model itself | OSOAA or Hydrolight with a reflecting bottom (open item of the research notebook `level_comparison`) | Synthetic |

Metrics:
- $H$: bias, MAPD and RMSD per depth class (0-2, 2-5, 5-10 m), and the share
  of pixels correctly declared optically deep;
- habitats: kappa;
- IOPs: MAPD in log.

**Error budget**: AC, endmembers, IOPs, geometry and quantization, from the
synthetic tests of WP1.

### WP6. Operational integration and outputs

1. GRSl2bgen module `Shallow` (interface `__init__` / `process`, flags into
   `flags_l2b`, int16 packing, STAC, quicklooks). Register it in grsmm for
   EnMAP and PRISMA.
2. L3 products:
   - multi-date composites: median $H$ over clear dates, persistence of
     vegetation cover;
   - S2 time series 2016-2026 of meadow extent (ACTIUM, Thau);
   - open GeoTIFF / netCDF maps for the ACTIUM deliverables.
3. Documentation:
   - a GRSshallowat tutorial "From L2A to bathymetry and habitats": an EnMAP
     ACTIUM scene, then S2;
   - a notebook validating on the ACTIUM stations.

## 3bis. Upstream findings (survey of 2026-11-21)

Survey of the commits of invRrs, hGRS, GRS, grstbx, GRSl2bgen,
radcalnet_oc, aqua3cs, coxmunk and surface_sky_radiance_ratio since
2026-10-25. Taken into GRSshallowat 0.6 (see CHANGELOG): `poly2_fd` as the
default deep-water model; the refitted invRrs Ed table ($k$ = 0.145); hGRS
masks and `hgrs_version`, with a warning when versions are mixed;
irradiance-weighted band integration (`Bands(sza=...)`); the per-scene
offset (`offset=True`). Still open:

**Inputs to reprocess (WP0.5).**
- **hGRS 2.1.0** (EnMAP, PRISMA): fixes a double convolution of the EnMAP
  F0 (up to 2.7 % near the Fraunhofer lines), Gaussian widths √2 too wide, log-log LUT interpolation (~10 % →
  ~1 % in the visible), Rayleigh pressure scaling; cloud mask where the 865
  and 940 nm OmniCloudMask runs agree (5 % instead of 9.6 % of the water
  masked). These fixes were already in the e186d8d run of 17 November,
  which left the ACTIUM band offset unchanged; EnMAP 10 June with 2.1.0
  differs from e186d8d by < 1.1 % (ratio 0.989-0.999 over water, largest
  at 693-714 nm): the band offset is not explained by the F0 convolution.
  1.2.0 vs 1.1.2:
  Rrs -6.8 % at 418 nm, -0.8 to -1.8 % at 459-577 nm.
- **EnMAP over dark water (hGRS 2.x)**: AOT at its lower bound, VNIR TOA
  below the Rayleigh path beyond ~720 nm (up to 3.5e-3 at 890 nm), SWIR
  3e-3 to 1.3e-2 above the VNIR in the 975-990 nm overlap. Experimental,
  off by default: `enmap_detector_offset`, `aerosol: nonnegativity: soft` +
  `prior: cams` (Lucinda: 98 % → 4 % of the mega-pixels at the bound). Try on
  ACTIUM; until then treat EnMAP > ~680 nm as biased (`sigma_band`).
- **O2-A band**: EnMAP 763.7 nm off by +0.109 ± 0.023 at TOA (60/60
  RadCalNet-OC matchups; probable gain 16 % low), PRISMA +4-6e-3 sr-1 peak
  at 765 nm. Keep 684-700 and 755-775 nm out of the fits (default
  `wl_range=(400, 750)`).
- **GRS ≥ 3.1.1** (Sentinel-2, Landsat): only 0.89 of the S2 sunglint was
  removed before 0d76249 (~2e-3 sr-1 left in the green), Landsat glint
  divided twice; log-log Rayleigh interpolation. Probably the residual glint
  of the ACTIUM S2 runs: reprocess before the S2 fusion. GRS flags: `neg_rrs`
  moved from bit 18 to 23, clouds from OmniCloudMask (bits 11-13);
  `flags.py` resolves bits by name, never hard-code them.

**Uncertainty of Rrs (WP0.3).** Numbers now available for
$\sigma = \sigma_{AC} + k R_{rs}$:
- GRS S2 vs AERONET-OC AAOT (3.1.1, N = 503), RMSD 2.3 / 1.9 / 1.8 / 1.0e-3
  sr-1 at 443 / 490 / 560 / 665 nm, bias -0.8e-3 at 560 nm; NIR noise-
  dominated (r ≈ 0). HYPERNETS: slopes 0.64-0.82, bias -0.7 to -1.3e-3. →
  $\sigma_{AC}$ floor 1-2e-3 in the visible for S2.
- radcalnet_oc S2 TOA model gap per glint level and sza
  (`data/auxdata/model_uncertainty_s2.csv`): 1.4e-3 / 2.8e-3 / 5-7e-3 at
  865 nm without / moderate / high glint; at 443 nm 0.2 / 1.2 / 2.6e-3 for
  sza < 40 / 40-55 / > 55°. Divide by about $\pi\, t\, T_{diff}$ for the
  surface. Glint models `cm_iso_mix` (Cox-Munk + 5 % wide slopes) explain S2
  glint beyond 25° of the specular direction: residual glint expected
  there, absorbed by the offset or flagged.
- invRrs: model error `rmse_ln` ≈ 7 % (1.5 × for absorbing minerals): now
  `PixelInversion(sigma_model='invRrs')`, applied to the whole Rrs (to
  restrict to the water-column term later); invRrs recommends $\sigma = 0.05 R_{rs} + 2\times10^{-5}$
  with the NIR offset removed.
- GRSl2bgen `neg_rrs_low/medium/high/swir` thresholds (1e-4 / 5e-4 / 2e-3):
  reuse for an "L2A suspect" flag near the shores (adjacency).

**Spectral responses (WP1.3).** S2 SRFs: grstbx 2.8 `validation.band_srf`
(from the `SRF` variable of the GRSdriver L1C) and `convolve_srf`; aqua3cs
`data/srf/srf_multispectral.nc` (S2A/B/C, OLCI, OLI, Gaussian EnMAP/PACE).
`Bands` takes only Gaussian responses for now: add tabulated SRFs, with
the irradiance weighting (invRrs integrates Rrs computed on 1 nm, weighted
by $E_d$: averaging the IOPs over the bands changed S2 Rrs by up to 1 % at
490 nm and 12-15 % in B8).

**Forward model and inversion (WP2).**
- Chl-dependent $a^*_{phy}$ (Bricaud et al., 1998): now `species='B98'`
  (exact in `fit_iops_depth_bottom`, at `chl_ref` in `PixelInversion`; a
  Chl-dependent kernel is still to do). The Bricaud1995 $a^*$ (default)
  corresponds to Chl ≈ 17 and underestimates oligotrophic
  absorption up to 12 times (elastic Rrs -15 to -30 % at 412-490 nm). Matters
  for the clear waters of the Amvrakikos Gulf.
- Raman scattering (invRrs `set_raman`): 20-30 % of Rrs in the green and red
  for oligotrophic water, < 1 % in turbid water. Not in the Lee model; to
  consider for clear shallow water.
- Multi-start from a LUT of forward runs (invRrs `start_lut`): with one
  start 19 % of the solutions end > 10 % above the best cost, 1 % with 2
  more starts. Extend the depth starts of `PixelInversion` to the IOPs and
  fractions.

**Validation data (WP5).** None of the repositories processed the ACTIUM or
Thau in situ data. aqua3cs now gives per-spectrum Rrs uncertainty (linear
propagation within 1 % of Monte-Carlo) and a `SATELLITE_VALIDATION_MASK`
(MAPD vs HYPERNETS 6.8 / 3.1 / 9.6 % at 443 / 560 / 665 nm with it):
process the ACTIUM Optosky (17 stations) and Thau TriOS spectra with it.

**Interfaces.** hGRS L2A: no angles, FWHM or uncertainty yet (keep
`read_enmap_metadata`); `hgrs.Driver` deprecated for
`hgrs.drivers.EnmapDriver` / `PrismaDriver`. GRSl2bgen: still no
optically-shallow flag (`bathymetry` of `Zsd_Lee15` never passed); OWT
variables renamed `owt_index_invRrsWT` / `owt_dist_invRrsWT` (5ea6d09).
trishna_tbx `io.open_grs_l2a(level=...)` reads the GRS v3 Zarr pyramid.

## 4. Phasing (proposal, 2026-11-15; superseded by the next steps of section 0)

| Phase | Period | Content | Milestone |
| --- | --- | --- | --- |
| 1 | Dec 2026 - Jan 2027 | WP0.1-0.2 and 0.5 (angles and FWHM from the sensor metadata, reprocessing; S2 ACTIUM with GRS); WP1.1-1.3 (image API, cache, band integration); WP3.1 (site libraries) | First maps of $H$ and fractions on the EnMAP ACTIUM scenes |
| 2 | Feb - Mar 2027 | WP1.2 vectorized solver, WP1.4-1.5 uncertainties and deep/shallow flag; WP2 S2 strategy (constrained IOPs, multi-date); WP5 first validation (field depths, Optosky Rrs) | ACTIUM validation of $H$ (S2 and EnMAP) |
| 3 | Apr - Jun 2027 | WP3.2-3.4 habitats (classifier, photo-quadrats); WP4 (water quality, `optically_shallow` flag in GRSl2bgen); WP0.3 Rrs uncertainty | ACTIUM paper: bathymetry and seagrass maps |
| 4 | H2 2027 | WP6: GRSl2bgen module, L3 time series, extension to Thau and the SUPERCOLAGE lagoons, DestinE demonstrator | Operational L2B/L3 shallow-water products |

ACTIUM planned its article for Nov-Dec 2026; in this plan the maps arrive
in phases 1-3. The plan would need to be squeezed if the article deadline holds.

## 5. Risks and open points

- **Atmospheric correction in the blue-green**:
  - an error of 1e-4 sr-1 in the bands that reach the bottom maps directly
    into $H$ at 3-10 m;
  - adjacency effects are not corrected in the narrow Amvrakikos Gulf near
    the coast;
  - mitigation: AC benchmark (ACTIUM), adjacency flag (distance to the
    coast).
- **Underdetermination on S2**: mitigated by the multi-date fit and the IOPs
  constrained by the deep-water neighbours.
- **Representativeness of the endmembers** (epiphytes, sparse meadows,
  microphytobenthos); the fractions then absorb errors of the bottom
  brightness.
- **Tide and date of the bathymetry references** (EMODnet, isobaths of 2009).
- **Stratified water column or a turbid bottom layer**: biases $H$ by +6 to
  +8 % (`vertical_profiles` notebook).
- **Model level**: keep `level=1` and `transfer='osoaa'` (`level_comparison`
  notebook); the level remains a systematic uncertainty of 1-4 % on Rrs.
- **Computing cost**: see WP1.2. Without the vectorized solver, a full S2 tile
  is out of reach in the hyperspectral mode.

## 6. Decisions to take

1. Image engine in GRSshallowat with a thin GRSl2bgen module (proposed), or a
   module fully inside GRSl2bgen?
2. Priority sensor for the first results: EnMAP (data ready, matches the
   campaign) or S2 (core of ACTIUM)?
3. Role of SABER: an alternative inversion on the same inputs and
   validation, or a later step (fluorescence, inelastic signals)?
4. Rrs uncertainty modelled on the GRSshallowat side (WP0.3), or later from
   the processors if they add one?
