# Roadmap (draft): GRSshallowat on GRS / hGRS L2A images

*Draft, 2026-11-15.*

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

## 4. Phasing (proposal)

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
