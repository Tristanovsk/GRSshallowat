# Roadmap (draft): GRSshallowat on GRS / hGRS L2A images

*The roadmap 2027 (status of 0.6.3, package family, provenance and release sets, schedule, decisions) is on Overleaf (project 6b187f65472be9f16246cb89; clone in `reports/roadmap_2026-12`, figures `scripts/roadmap_2026-12/make_figures.py`, sync `scripts/roadmap_2026-12/sync.sh`).*

*Draft, 2026-11-15; upstream findings added 2026-11-21 (section 3bis); status and next steps 2026-11-22 (section 0); hGRS 2.1.0 rerun, stations AW5 and AW1, flag `black_bottom` 2026-12-05 (section 3ter); status of 0.6.1 2026-12-09, of 0.6.2 2026-12-12, of 0.6.3 2026-12-13 and of 0.7.0 2026-12-20 (section 0); deep-neighbour IOPs for S2 2026-12-12, turbidity factor and deep-water factor 2026-12-13 and habitat turbidity 2026-12-14 (section 3ter).*

## 0. Status and next steps (2026-11-22; updated for 0.6.1 on 2026-12-09, 0.6.2 on 2026-12-12, 0.6.3 on 2026-12-13 and 0.7.0 on 2026-12-20)

**Status of 0.7.0 (2026-12-20).**
- **0.6.0 (2026-12-08):**
  - default `poly2_fd`;
  - flat Rrs offset with a prior;
  - tabulated spectral responses (`Bands.from_srf`) and the GRS L2A reader;
  - the `fusion` module;
  - B98 a\*phy;
  - correlated band errors (`band_corr`, whitening);
  - bounded bottom albedo;
  - flags `black_bottom` and `bright_bottom`;
  - invRrs >= 1.6.
- **0.6.1 (2026-12-09), documentation only:**
  - ACTIUM case study on Read the Docs (`tutorials/actium`): joint fit B on hGRS 2.1.0, 9/10 shallow stations
    within 2u, habitats, fusion against the joint fit, Sentinel-2 replication;
  - invRrs links replaced by plain text.
- **0.6.2 (2026-12-12), documentation only:** the S2 rerun with the IOPs of joint fit B in the ACTIUM case study
  (figure `actium_fig/s2_iops.png`, table against B): IOPs of the closest date, not their mean; no offset or gain
  needed (false bottoms 0.17 % with black bottoms read as deep, station MdAE 0.11 m).
- **0.6.3 (2026-12-13), documentation only:** the S2 dates without a hyperspectral scene in the ACTIUM case
  study (subsection and table against B): IOPs of the deep water interpolated, the IOPs of another date times a
  turbidity factor per pixel, and that factor fitted over the optically deep water and spread (right maps with
  the IOPs of another date, no bathymetry; the shallowest stations 0.4-0.5 m too shallow).
- **0.7.0 (2026-12-20):** the shallow-water form fitted on OSOAA (form F4 of the `OSOAA_profile` study,
  `shallow='osoaa2026'`, module `osoaa2026`), as an option: the default stays `lee1999`. Minnaert bottoms
  (`minnaert_k`), the surface transfer on Eu/Ed (`transfer='osoaa_eued'`), the share of the mineral particles
  tied to Chl-a (`sed_share='chl'`, the default of the form). On ACTIUM joint fit B (R4, 19-20 December,
  `notebook/actium/ROADMAP_fusion.md`): 7/10 shallow stations within 2u (B: 9/10), MdAE 0.44 m (B: 0.60 m),
  1.3 % false bottoms; not decisive (canopy over the flats), so the maps keep `lee1999`. Making it the
  default is left to a later release, after the canopy heights (Overleaf roadmap, R5).
- **S2 rerun (2026-12-09/10, section 3ter):** with an offset per date and the IOPs of joint fit B,
  the S2 depth matches B within 0.06-0.08 m (bias +0.21 -> -0.04 m). The offset changes little. With the IOPs of one
  date (EnMAP 06-11) the false bottoms of the clearly deep water fall to 6 %, all black (0.01 % read as deep);
  averaging the IOPs over dates makes dark false bottoms (20 %). A fixed gain instead of the offset removes more
  false bottoms (0.7 % with the offset) but degrades the stations (MdAE 0.10 -> 0.37-0.45 m): not adopted.
- **IOPs from the deep neighbours for S2 (2026-12-12, section 3ter):** not a substitute for the IOPs of a
  hyperspectral date. Interpolated from the clearly deep water, the EnMAP 06-11 IOPs are too low over the flats
  (bias +0.13 m, stations 0.24 m against 0.11 m). S2 alone puts the deep-water absorption on chl instead of
  CDOM (5 bands): 6.3 % false bottoms. Without bathymetry the "deep" neighbours include the flats: 50-60 %.
  Next: the partition of the closest hyperspectral date with one free turbidity factor.
- **Turbidity factor for S2 (2026-12-13, section 3ter):** half a solution. One factor k per pixel on the three
  IOPs of a hyperspectral date removes the false bottoms and restores the deep/shallow split whatever the
  date of the IOPs (PRISMA 06-02, 4-19 days from the S2 dates: false bottoms 30 -> 1 %, same class 65 -> 95 %,
  kappa 0.26 -> 0.56, stations 0.36 -> 0.27 m). Over the shallows k is not constrained by the 5 bands (it goes
  to the lower edge, log10 -0.5, even with the right IOPs) and does not correct the flats: with the deep-neighbour
  IOPs the bias stays +0.14 m, stations 0.23 m. Next: k from the optically deep water, spread to the shallows.
- **Deep-water factor for S2 (2026-12-13, section 3ter):** k fitted where the water is optically deep and spread
  to the shallows works for the maps, without bathymetry: with the IOPs of another date (PRISMA 06-02) the IOPs
  over the shallows come within 0.03-0.09 log10 of 06-11 (ag440, bbp550), bias -0.03 m, MdAD 0.09 m, 96 % same
  class, 0.8 % false bottoms (30 % without k). The stations get worse (0.48 m, 5 stations, against 0.27 m with k
  per pixel): the shallowest (0.7-0.9 m) come out 0.4-0.5 m too shallow. The turbid flats are not corrected
  (k about 1 there). Proposed for the S2 dates without a hyperspectral scene; next: the time series.
- **Habitat turbidity for S2 (2026-12-14, section 3ter):** a weak signal. One factor on bbp550 per habitat
  class (bare, sparse, dense seagrass) and depth bin of joint fit B, on top of k_d, fitted per group over the
  whole image (determined, unlike k per pixel). With PRISMA 06-02 x k_d no habitat difference (log10 f -0.09
  to +0.18), stations 0.48 -> 0.42 m. With the deep-neighbour IOPs the turbid flats get more bbp over bare and
  sparse sediment (x1.7) than over dense seagrass (x1.1), the expected direction: bias +0.13 -> +0.09 m, MdAD
  0.21 -> 0.17 m, stations unchanged (0.22 m); the cost curves are shallow at 0-1 m. Habitat and depth not yet
  separated (depth-only control); a habitat factor needs in situ calibration (SPM, turbidity per habitat).
- **invRrs:** it stays private, without a Read the Docs project, while its article is under review. Only the
  article version will be published if it is accepted.
- **This table:** it gives the state of 2026-11-22. Items done since are marked *done* with their date or
  release.

Where each work package stands, from the GRSshallowat history and the
related repositories (invRrs, hGRS, GRS, grstbx, GRSl2bgen, radcalnet_oc,
aqua3cs; section 3bis). The ACTIUM fusion study has its own plan:
[`notebook/actium/ROADMAP_fusion.md`](notebook/actium/ROADMAP_fusion.md).

| WP | Done | Open |
| --- | --- | --- |
| WP0 inputs | EnMAP FWHM and angles from METADATA.XML; hGRS ≥ 1.2 water/cloud masks, `hgrs_version` checked across dates; ACTIUM reprocessed with hGRS e186d8d (17 Nov) | Reprocessing with hGRS **2.1.0** (*done 2026-12-05*: all three scenes; EnMAP 10 June within 1.1 % of e186d8d) and S2 with GRS ≥ **3.1.1** (glint fix); PRISMA angle reader; measured Rrs uncertainty per band (WP0.3) |
| WP1 image engine | `PixelInversion`, `invert_image` (geometry bins, forkserver workers), compiled LM solver (~20× scipy), Jacobian uncertainties scaled by max(χ²ν, 1), optically-deep test, bitmask flags, Gaussian band integration (irradiance-weighted option) | **Tabulated SRFs** (S2, Landsat) and GRS L2A reader in the package (*done, 0.6.0*); dask/`CompactGrid` interface for GRSl2bgen |
| WP2 strategy | Multi-date joint fit (`invert_image_multi`, `weak_date`, tide per date); per-scene offset with prior; fixed IOPs with propagated uncertainty; NAP option; `poly2_fd` default; B98 a*phy; invRrs model error in σ | IOPs for the S2 dates without hyperspectral (deep neighbours tested 2026-12-12, not sufficient; turbidity factor per pixel 2026-12-13: removes the false bottoms, not the bias over the flats; factor of the deep water spread to the shallows 2026-12-13: maps right with another date, stations 0.48 m; habitat factor on bbp550 2026-12-14: weak, bias over the turbid flats +0.13 -> +0.09 m; next: time series with it); hierarchical time windows (bottom per season); multi-start on IOPs and fractions; Raman |
| WP3 habitats | Akaike-weight bottom probability, habitat classes and kappa (notebooks) | Site libraries (Thau 2020, ACTIUM 2026) in `load_bottom`; third end-member; photo-quadrat labels |
| WP4 water quality | — | `optically_shallow` flag in GRSl2bgen |
| WP5 validation | ACTIUM: 8/10 stations within 2u (EnMAP + PRISMA); S2 with fixed IOPs within 0.12-0.13 m of the hyperspectral depth; Thau TriOS IOPs | Rerun on hGRS 2.1.0 / GRS 3.1.1 inputs; ACTIUM Optosky Rrs processed by aqua3cs (22 Nov, `/data/insitu/actium/field_trip/Rrs/optosky/aqua3cs/`, band Rrs for S2A/S2B/EnMAP with uncertainty 6-9 %): with a shallow-water term in the 3C fit (depth from the station sheet, Moreton Bay sand + seagrass), 4 shallow stations pass its validation mask (AW2, AW5, KE6, KE7; 3C/field 0.92/0.96/0.91 at 443/560/665 nm), 7 of 13 shallow spectra with the Chl-dependent a*phy of Bricaud et al. (1998) and Chl >= 0.05 (the lower bound alone changes nothing: Chl is unconstrained over the bright bottom); Optosky IDs matched by time where the GPS fix repeats (ID12 = DW1, ID13 = unnamed 4.2 m sand station, ID14 = KE7, ID5 = AW3; ID10, 20, 24 without station); TS/SL depths taken from the gulf best estimate and fitted within ±u by aqua3cs (TS 0.26-0.98 m from the Optosky spectra vs 0.56-0.73 ± 0.3-0.5 m from EnMAP + PRISMA: consistent; fit RMS 12-17 % → 2-6 % in the lagoon); TriOS (Thau) still to do |
| WP6 operations | ACTIUM case study in the docs (0.6.1; S2 rerun in 0.6.2, S2 dates without hyperspectral in 0.6.3) | GRSl2bgen module, L3 composites, S2 archive 2016-2025 |

**Next steps, in order** (the first four started 2026-11-22):

1. **Reprocess the ACTIUM hyperspectral scenes with hGRS 2.1.0** (EnMAP 10
   and 11 June, PRISMA 2 June, EnMAP with `vnir_ramp`):
   `/data/satellite/hgrs_reprocessing/actium_v2.1.0`, code snapshot of the
   tag `v2.1.0`, same script as the e186d8d run. EnMAP 10 June done
   (22 Nov): masks written, Rrs within 1.1 % of e186d8d, so the gulf
   results should hold; the band offset remains to be explained (residual
   of the aerosol correction over dark water, detector offsets: test
   `vnir_ramp` and the soft non-negativity with CAMS prior). **Done
   (2026-12-05):** all three scenes (and EnMAP 10 June `vnir_ramp`)
   reprocessed; the whitened joint fit is unchanged on 2.1.0 (section 3ter,
   `notebook/actium/rerun_hgrs_v210.py`).
2. **Tabulated spectral responses** in `Bands` (`Bands.from_srf`,
   `load_srf`), with the S2A/S2B MSI and Landsat 8/9 OLI responses bundled,
   so that S2 is no longer integrated on Gaussians (B2 is 66 nm wide).
   **Done (0.6.0).**
3. **GRS L2A reader in the package** (`open_grs_l2a`), from the notebook
   reader of the fusion study: Rrs, angles in the invRrs convention, masks,
   glint threshold, NIR/SWIR residual as offset prior. **Done (0.6.0).**
4. **Fusion helpers in the package** (`GRSshallowat.fusion`: band matrix,
   harmonization, per-pixel statistics, repeatability), and the
   repeatability spectrum as `sigma_band`. **Done (0.6.0).**
5. Rerun the gulf and fusion notebooks on the 2.1.0 scenes; S2 with GRS ≥
   3.1.1; re-estimate band offsets; decide the reference product (joint fit
   vs fused median). *Joint fit B and band offsets rerun on 2.1.0
   (2026-12-05): identical results; the notebooks still read the e186d8d
   caches.*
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
     ACTIUM scene, then S2 (the ACTIUM case study of 0.6.1 to 0.6.3 shows the
     results and the workflow; the runnable tutorial is still to do);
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

## 3ter. Upstream findings (survey of 2026-11-27)

invRrs only: `master` / `develop` unchanged since 3bis (ed34f77, 1.4.0). New
work on three unmerged branches: `feature/fluorescence` (to 3b12a36,
11-22), `feature/article` (to e82b774, 11-24, article figures only) and
`research/clearest_waters` (to 947c5fd, 11-27).

**OSOAA ocean capped at 25 m (clearest_waters, 67d874c).** Since 2019
(OSOAA_profile 85a3848, `CTE_NZ_MAX` 25000 → 2500 with a 0.01 m step) every
OSOAA_profile run is a 25 m ocean over a black bottom, whatever
`SEA.Depth`. Fixed builds agree with HydroLight-based references (Lee et
al. 2011) within 5-8 %; the "+134 % in the clearest waters" of the deep
relationships was this artefact. Consequences here:
- the training set of `poly2_fd` (DeepWater) is hardly affected (92-96 % of
  the runs keep < 0.1 % of Ed at 25 m, at most 5.5 %): no change;
- any OSOAA run used to check GRSshallowat in deep or clear water deeper
  than 25 m is suspect (the deep limit of the shallow model, `optically_deep`
  test): re-run with a fixed OSOAA_profile before using it;
- no clear-water correction of the deep term before the S3 clear runs are
  redone upstream. The remaining clear-water gap is in situ: water-dominated
  points (η_w > 0.5) are underestimated by about 25 % (Valente v4, Casey
  2020), cause open.

**Correlated residuals (fluorescence, 60835a4).** invRrs
`inverse.residual_autocorr_time` and `information_scale` =
$\sqrt{\tau\,\chi^2_\nu}$: τ = 12-50 on HYPERNETS spectra (~1000 points),
so $(J^TJ)^{-1}$ is too small by about τ. Taken into GRSshallowat
(Unreleased): `tau` in every result, opt-in `sd_scale='tau'`. Checked here
by Monte Carlo (`PixelInversion`, sand/seagrass 0.6/0.4 at 2.5 and 6 m,
420-750 nm, $\sigma$ = 2 % Rrs, 300 draws, AR(1) errors of 2 %):

| bands | correlation | std(depth) / median `depth_sd` | median τ | with $\sqrt{\tau}$ | with $\sqrt{\tau\chi^2}$ | $\chi^2_\nu$ |
|---|---|---|---|---|---|---|
| 51 / 111 | white | 1.0-1.1 | 1.0 | 1.0-1.1 | 1.0-1.1 | 0.98 |
| 51 | 10 nm | 1.6-1.8 | 1.0 | 1.5-1.8 | 1.8-2.0 | 0.74 |
| 51 | 30 nm | 1.9-2.3 | 1.0 | 1.8-2.3 | 2.8-3.6 | 0.40 |
| 111 | 10 nm | 2.3-2.8 | 1.6 | 1.8-2.4 | 2.2-2.8 | 0.72 |
| 111 | 30 nm | 2.9-3.7 | 2.0-2.1 | 2.0-2.7 | 3.1-4.1 | 0.40 |

Columns 5-6: std(depth) over the scaled `depth_sd` (1 = calibrated).
- With white errors `depth_sd` is calibrated.
- With correlated errors it is 1.6-3.7 times too small, and τ of the
  residuals after the fit hardly sees it: the parameters absorb the smooth
  part of the error, and the residuals left oscillate (negative
  autocorrelation from lag ~3), so the integrated time stays near 1 with
  EnMAP/PRISMA band counts. `information_scale` is worse than nothing here,
  because $\chi^2_\nu$ drops (0.4-0.7) as the error is absorbed. τ = 12-50 in
  invRrs comes from ~1000 points and a misfit of the model, not of the data.
- **Done (Unreleased): band covariance whitening**, `band_corr` of
  `PixelInversion` / `invert_image` / `invert_image_multi` (per date, block
  diagonal), estimated with `fusion.repeatability_correlation` and
  `fusion.fit_band_correlation`. Same Monte Carlo with the true correlation:

  | bands | correlation | std(depth) / `depth_sd` | $\chi^2_\nu$ | std(depth) at 6 m, without → with |
  |---|---|---|---|---|
  | 51 | 10 / 30 nm | 0.98-1.03 / 0.91-0.98 | 0.98 | 0.55 → 0.52 / 0.72 → 0.53 m |
  | 111 | 10 / 30 nm | 1.00-1.12 / 1.03-1.04 | 0.97-0.98 | 0.62 → 0.55 / 0.81 → 0.59 m |

  Misspecified (111 bands, true 30 nm): assumed 10 nm 1.25-1.28, 60 nm
  1.15-1.18, (30 nm, 50 %) 1.30-1.35, (30 nm, 90 %) 1.04-1.07; the
  whitened $\chi^2_\nu$ shows it (0.35-0.38 too little correlation, 1.87 too
  much). Cost: the bottom must now beat a smooth error, so fewer 6 m
  pixels are kept shallow (0.86-0.97 instead of 0.99-1.00 at 30 nm).
- **`band_corr` estimated on ACTIUM (2026-11-27)**, clearly deep water of
  the gulf (`at.clearly_deep`, 112 k pixels), deviations of each scene to
  the per-pixel median: PRISMA 06-02, EnMAP 06-10 and 06-11 (band offsets
  applied, common bands 446-704 nm, 32 bands, FWHM 10 nm), and the 3 S2
  dates with >= 60 % of the gulf water valid (S2A 06-13, S2B 06-06, S2C
  06-21). Scripts and figures:
  scratchpad `band_corr/estimate.py`, `decompose.py`, `test_configs.py`.
  - Raw deviations are nearly fully correlated over the whole spectrum
    (adjacent bands 0.86-0.98, still 0.2-0.6 at 250 nm; fitted L 250-800 nm,
    f 0.8-1, L unconstrained beyond the range): a level shift dominates.
  - Split per scene (1e-4 sr-1): scene-wide bias spectrum, nearly flat
    (PRISMA -11, EnMAP 06-10 +11, EnMAP 06-11 -0.3, S2 -2.6 to +5); pixel
    part std 2.5-7.5 (hyper), 3.8-5.3 (S2), itself mostly a flat shift per
    pixel; after removing a flat offset per pixel, std 1.7-3.9 (hyper),
    2.3-3.5 (S2), correlated over L ≈ 18-27 nm on the hyperspectral bands
    (adjacent, 8 nm: 0.61-0.78) and nearly independent between the S2
    bands (0.01-0.22).
  - Hence: the flat part is the `offset` (per pixel and date), the rest is
    `band_corr` ≈ (20 nm, 0.9) for EnMAP/PRISMA; for S2 the offset alone
    (not tested on S2 yet). Real IOP changes between dates are counted in the
    deviations: an upper bound of the error of the joint fit.
  - Single-scene fits on the native bands (`sigma_band` 5e-4 > 690 nm,
    4000 clearly deep and 4000 EMODnet 0.3-3 m pixels):

    | scene | setup | false bottoms deep (%) | χ²ν deep | τ deep | shallow kept (%) | `depth_sd` (m) | H − EMODnet median / MdAD (m) |
    |---|---|---|---|---|---|---|---|
    | EnMAP 06-10 | default | 58.9 | 0.34 | 2.38 | 35.8 | 0.92 | +2.73 / 2.73 |
    | | offset | 0.1 | 0.17 | 1.16 | 21.5 | 1.08 | +2.66 / 2.66 |
    | | corr (20, 0.9) | 13.8 | 0.34 | 2.09 | 23.0 | 0.91 | +2.39 / 2.39 |
    | | offset + corr | 0.15 | 0.25 | 1.00 | 11.2 | 0.84 | +0.37 / 1.38 |
    | PRISMA 06-02 | default | 43.3 | 0.71 | 1.00 | 83.9 | 0.87 | +2.52 / 2.52 |
    | | offset | 26.9 | 0.66 | 1.00 | 56.2 | 0.81 | +1.85 / 1.88 |
    | | corr (20, 0.9) | 19.8 | 1.24 | 1.00 | 54.5 | 0.79 | +2.12 / 2.12 |
    | | offset + corr | 4.4 | 1.21 | 1.00 | 20.6 | 0.45 | +0.60 / 0.82 |

    Offset + correlation removes the false bottoms (59 → 0.15 %, 43 →
    4.4 %) and the +2.5-2.7 m bias against EMODnet of the depths kept, with
    τ = 1 (the whitening matches the residual structure), but keeps only
    11-21 % of the EMODnet < 3 m pixels as shallow (36-84 % before; how
    many of those are turbid / optically deep is unknown). EnMAP χ²ν 0.25:
    its `sigma` is too large (sigma_rel 5 %); PRISMA 1.2-1.9.
- **Stations and dropped pixels (2026-11-27,** scratchpad `band_corr/stations.py`,
  `dropped.py`, `prior.py`). 12 stations with a field depth (9 distinct
  pixels; the Optosky depths are not independent of the sheet / best
  estimate). Free offset + corr (20, 0.9) vs default: both deep stations
  (AW1 20 m, DW1 16.7 m) deep in every scene (default: false bottoms at
  3.7-8.5 m on PRISMA and EnMAP 06-11); shallow stations kept 9/10 (AR1,
  1.7 m, Arachtos mouth, dropped on EnMAP 06-10 and PRISMA, kept at 1.56 m on
  EnMAP 06-11); MdAD 1.17 → 0.60 (EnMAP 06-10), 0.50 → 0.43 (06-11),
  1.26 → 0.66 m (PRISMA); within 2 `depth_sd` 70 → 78, 36 → 60, 33 → 56 %.
  AW5 (2.3 m, "optically deep sandy bottom") at 0.1-0.25 m in every setup.
  But over the EMODnet 0.3-3 m sample the dropped pixels are not more
  turbid than the kept ones, and PRISMA keeps 38 % of the Tsoukaliou lagoon
  (0.3-1 m) instead of 99 %: real bottoms are lost there (EnMAP keeps < 7 %
  of the lagoon in every setup). In the dropped pixels the free offset goes
  to about -1e-3 and bbp rises instead of a bottom.
  A Gaussian prior on the offset (deep-water value of the scene, sd 3 or
  5e-4) does not fix it: it lowers the station retention (EnMAP 5/10, PRISMA
  7/10), the lagoon stays at 47-54 % (PRISMA), and the +1.4-2.5 m bias
  against EMODnet comes back; without `band_corr` the prior keeps 66 % /
  89 % (lagoon) but with 27 % false bottoms (PRISMA). Both the free offset
  and the whitening lower the retention. Keep offset + corr (free) as the
  candidate; diagnose the lagoon first.
- **Tsoukaliou lagoon diagnosed (2026-11-27,** scratchpad `band_corr/lagoon.py`,
  `prisma_pattern.py`, `lagoon_em.py`, `smile.py`, `unscaled.py`; lagoon =
  region box ∩ EMODnet 0.3-3 m).
  - EnMAP (06-10 and 06-11) sees no bottom in the lagoon with any setup
    (χ² gain of the bottom 0.5 for a penalty of 6; χ²ν 0.25 with and
    without bottom); the water is brighter than on PRISMA (Rrs(560) 11 vs
    7e-3): data, not method. Its χ²ν 0.25 everywhere (σ too large) also
    makes the bottom test conservative on the whole gulf.
  - PRISMA: the bottom is in the data (unscaled gain 19.5 > 6 for 91 % of
    the pixels with offset + corr) but the Akaike test divides it by the
    whitened χ²ν = 3.7 (1.85 unwhitened): 42 % kept. The misfit is a
    band-to-band structure of ±10-15 % (446, 482/490 nm; -40 to -60 % at
    674-684, +107 % at 694 nm; +45 % at the first band, 439 nm) that the
    smooth correlation model finds improbable. Ruled out: the end-members
    (mud, Caulerpa, Rhizoclonium, Lyngbya, Udotea used at 25-61 % but χ²ν
    3.8-4.5), the red edge (< 670 nm: χ²ν 4.4), a fixed PRISMA band pattern
    (deep-water high-pass pattern uncorrelated with the lagoon one, r 0.01;
    `band_bias` from it: no change), a spectral shift (Δλ +1.3 nm fitted,
    0-3 % of the residual variance).
  - Trade-offs (PRISMA, offset + corr): unscaled test → lagoon 89 %, other
    shallow 58 %, stations unchanged (9/10, deep 0/2), false bottoms in the
    clearly deep water 3 → 15 %; f = 0.5 → lagoon 63 %, stations 7/10, false
    bottoms 8 %. EnMAP is not affected by the scaling (χ²ν < 1).
- **PRISMA co-registration ruled out; the misfit is PRISMA noise
  (2026-11-27,** scratchpad `band_corr/coreg.py`, `prisma_noise.py`). The
  spectral roughness (band minus the interpolated mean of its neighbours)
  regressed on the spatial gradients of the band: shifts ≤ 0.07 px, ≤ 0.33 %
  of its variance explained, inconsistent between the gulf and the lagoon
  (r 0.3); same for EnMAP. The roughness does not follow the 3x3
  heterogeneity (map: a diagonal texture over the gulf). It is 14 % of Rrs
  everywhere for PRISMA (deep, other shallow and lagoon alike; EnMAP 4-6 %),
  3.7e-4 sr-1 over the deep water and 5.5e-4 in the brighter lagoon, largest
  at 432-440, 475-497 and 694-704 nm: band-dependent random noise, 1-6e-4
  (`prisma_band_noise.npy`), that `sigma` did not contain and
  `band_corr` (20, 0.9) took for improbable.
  With this noise in `sigma_band`: χ²ν 0.4-0.6 deep, 1.2-1.9 lagoon (3.7
  before), but the bottom is not recovered: lagoon 35-59 %, other shallow
  19-32 %, stations 5/10 (MdAD 0.57-0.67 m, deep stations 0/2) for f
  0.9-0.5; without offset and corr, the noise σ keeps 99 % / 83 % / 10/10
  with 38 % false bottoms. With an honest PRISMA σ, a free offset plus the
  water explains most of the lagoon and other shallow spectra as well as a
  bottom does: the offset-bottom degeneracy, not the noise model, limits a
  single PRISMA scene.
- **Joint fit PRISMA + EnMAP 06-10 + 06-11 (2026-11-27,** scratchpad
  `band_corr/joint.py`; pixels valid in the 3 scenes, 1500 per class; 11
  stations, DW1 outside the common footprint). A: notebook joint fit; B:
  offset per date, PRISMA noise in `sigma_band`, `band_corr` (20, 0.9) per
  date; C: B with EnMAP σ halved; D: C without `band_corr`.

  | | A | B | C | D |
  |---|---|---|---|---|
  | false bottoms, clearly deep (%) | 46.3 | 0.5 | 0.3 | 4.7 |
  | χ²ν deep, P / E10 / E11 | 0.73 / 0.49 / 0.69 | 0.60 / 0.23 / 0.52 | 0.60 / 0.84 / 1.96 | 0.40 / 0.51 / 2.33 |
  | lagoon / other shallow kept (%) | 98.5 / 85.9 | 32.9 / 25.8 | 8.3 / 21.5 | 33.7 / 30.9 |
  | stations: shallow kept, within 2 sd | 10/10, 0/10 | 10/10, 6/10 | 10/10, 6/10 | 10/10, 1/10 |
  | stations: MdAD, median H − field (m) | 0.82, +0.46 | 0.60, +0.12 | 0.61, +0.20 | 0.96, +0.81 |
  | AW1 (20 m) | deep | 4.49 m | 4.55 m | 4.68 m |
  | offset deep, P / E10 / E11 (1e-4) | | −1.1 / +7.4 / −0.5 | −1.1 / +7.1 / −0.4 | −1.3 / +7.3 / 0.0 |
  | offset lagoon, P / E10 / E11 (1e-4) | | −10.4 / +1.3 / +0.9 | −15.4 / +0.3 / +0.7 | −14.0 / +1.5 / +1.2 |

  B is the best compromise: the false bottoms of the clearly deep water go
  from 46 % to 0.5 %, all the shallow stations are kept, the depths are
  closer (MdAD 0.60 m, bias +0.12 m) and their uncertainties now cover the
  field depth (6/10 within 2 sd against 0/10), but AW1 (20 m, EMODnet 9.8 m)
  gets a 4.5 m bottom. The deep-water offsets per date are those of the
  scene biases (EnMAP 06-10 +7e-4). The joint fit does not recover the
  lagoon: EnMAP sees no bottom there on 10-11 June (brighter, probably more
  turbid water), and PRISMA still trades the bottom for an offset of
  -1e-3; giving EnMAP more weight (C) lowers the lagoon to 8 %. Without
  `band_corr` (D) the uncertainties are overconfident again (1/10 within
  2 sd). Against EMODnet the depths are +1.8-2.6 m too deep in every setup,
  but only +0.1-0.2 m against the stations: EMODnet (~115 m) is not a
  reference below 3 m. Halving the EnMAP σ suits 06-10 (χ²ν 0.84) but not
  06-11 (1.96): σ per scene.
- **B on the whole gulf (2026-11-27,** `data/actium/fusion/retrieval_joint3_B.nc`
  and `_B0.nc`, scratchpad `band_corr/gulf_B.py`, `gulf_B0.py`; 24 min on the
  shared machine). `invert_image_multi` sets `deep_margin` 24 by default (the
  patch of the unwhitened joint fit, 62 → 7 % false bottoms): with B it
  rejects real bottoms (stations AW4, AR1, AR2, KE6, KE7 deep; 15.5 % of the
  water with a bottom). With `deep_margin=0`:

  | | A (notebook joint, margin 24) | B, margin 24 | B, margin 0 |
  |---|---|---|---|
  | water with a bottom (%) | 44.4 | 15.5 | 27.8 |
  | false bottoms, clearly deep (%) | 8.2 | 0.0 | 0.6 (all `low`) |
  | shallow stations kept | 10/10 | 4/10 | 10/10 |
  | within 2u (`joint_best`) | 7/10 | 3/4 | 9/10 |
  | stations MdAD (m) | 1.54 | | 0.60 |
  | deep stations | DW1 8.9 m (medium) | both deep | AW1 4.5 m (low), DW1 deep |
  | high / medium / low (km²) | 79 / 75 / 102 | 56 / 19 / 14 | 60 / 45 / 55 |
  | shallow: Arachtos / Koronisia / Tsoukaliou (%) | 53 / 45 / 61 | 26 / 29 / 35 | 34 / 32 / 53 |

  Where both are shallow (153 k px) B is 0.39 m shallower than A; median
  `depth_sd` 0.25 m (A 0.42 m). Offsets over the clearly deep water: PRISMA
  -1.05, EnMAP 06-10 +6.72, 06-11 -0.64e-4. B with margin 0 is the new
  candidate for the ACTIUM product: the residual false bottoms (0.6 % and
  AW1) are all in the `low` class. AW5 (2.3 m, "optically deep sandy
  bottom") stays at 0.21 m.
- **Confidence classes recalibrated on B (2026-11-27,** scratchpad
  `band_corr/calib.py`). `deep_margin` 0 by default with `band_corr` (done).
  Random part: retrievals of single dates with the B settings, spread of
  (H1 - H2) / sqrt(sd1² + sd2²) on 4000 pixels: 0.26 (EnMAP 06-10 vs 06-11),
  0.53-0.64 (EnMAP vs PRISMA) against 1.3-1.65 unwhitened: the whitened
  `depth_sd` is conservative (EnMAP σ about twice too large, errors shared by
  the two EnMAP dates). Shared part from the stations: with `depth_sd` only
  6/10 within 2u, consistent errors per site (AW -0.55 to -0.65 m, AR +0.4 to
  +0.66 m); `u_sys` (0.3 m, 20 %) of `joint_best` kept: 9/10 (0.2 m: 7/10;
  0.4 m: no `high` left; the 20 % term is not constrained by stations of
  0.2-2.1 m). `chi2_max` 3 kept (whitened χ²ν median 0.84, 1.7 % > 3).
  `weak_date`: all the false bottoms of the clearly deep water are flagged
  (min gain over the dates: median -3, p99 0.2), but with the threshold of 6
  also 5/10 shallow stations (gains 2.5-4.8): `date_gain_min` 2 by default
  with `band_corr`. Result (B, margin 0, gain 2): high / medium / low 66 /
  61 / 33 km² (gain 6: 60 / 45 / 55), shallow stations 4 high, 6 medium,
  9/10 within 2u, false bottoms 0.6 % all `low`, AW1 `low`, DW1 deep.
  `retrieval_joint3_B0.nc` reflagged with 2.
- **Speed of the joint fit (2026-11-28/29,** scratchpad `perf/`,
  `band_corr/gulf_B4*.py`, `starts/`). Done (9b7db7f, 53eb0c3): compiler
  options of the kernels (+10 %), whitening per date block (x1.2 on 3
  dates), `backend='threads'` (96 / 76 % efficiency at 4 / 8 workers
  against 61 / 51 % for the processes; equal at 32 on a loaded machine).
  The model kernel is near the scalar limit (about 80 ns per wavelength), so
  the cost scales with the fine grid: `Bands(step=4)` on the whole gulf
  (B, margin 0) gives the same map: 27.7 % with a bottom (1 nm: 27.8 %),
  false bottoms 0.57 % all `low`, high / medium / low 66.2 / 60.8 / 32.8
  km², stations identical (AR1 2.12 m instead of 2.11), depths within 2.3
  cm (p99; 57 px > 0.5 m, max 7.7 m, two close minima), deep/shallow
  changed on 0.07 % (near the threshold, mostly `low` or deep): 451 s
  with threads against 1462 s (2.3 times faster on the same machine state,
  800-pixel test). `retrieval_joint3_B0_step4.nc`. Tried and dropped:
  the Jacobian on the accepted steps only (same results, no gain: most
  steps are accepted); fewer depth starts (1 m alone saves 35 % of the
  evaluations but the 8 m start wins on 17 % of the shallow pixels by a
  median 7 % of χ², not detectable from the χ² of the first fit: 11 % of
  the shallow depths move > 0.1 m; adaptive second start for χ²ν > 1:
  still 6 %); a third start at 3 m (lower χ² on 0.45 % of the water, 1.3 %
  of the shallow depths move > 0.1 m, stations unchanged except AW5 0.21 ->
  0.10 m, about 35 % slower): `depth_starts` (1, 8) kept.
- **Next:** ~~AW1: inspect the spectra of the three dates~~ (done
  2026-12-05, below); the lagoon (53 % shallow with B): accept as partly
  unresolved on these dates; ~~lower `sigma_rel` for
  EnMAP until χ²ν ≈ 1~~ (2026-12-05: not reachable with `sigma_rel`;
  `sigma_abs` per date gets there but adds doubtful bottoms: B's σ kept, below); run the joint 3-scene fit with `offset=True` and
  `band_corr=(20, 0.9)` per date; test S2 with the offset alone; then
  ~~recalibrate `depth_sd_max` of the flags~~ (done 2026-12-05, below). `tau` / `sd_scale` stay
  diagnostics.

**Joint fit B on the hGRS 2.1.0 scenes (2026-12-05,**
`notebook/actium/rerun_hgrs_v210.py`, caches `data/actium/hgrs_v2.1.0`,
`data/actium/fusion_v2.1.0`; GRSshallowat 0.5.0, invRrs 1.6.0). Over the
clearly deep water the 2.1.0 Rrs are within 0.6 % of e186d8d for EnMAP 10
June (0.989-0.998 at 443-705 nm), identical for EnMAP 11 June, and within
2 % for PRISMA (0.981 at 665 nm, 1.013 at 705 nm); same water masks and grid.
The band offsets are unchanged (rms 3.30 / 3.45 / 3.81 against 3.28 / 3.45 /
3.79e-4 sr-1) and so is the joint fit (1595 s): 27.7 % of the water with a
bottom, false bottoms 0.6 % (all `low`), 9/10 shallow stations within 2u,
MdAE 0.60 m, high / medium / low 66.4 / 60.6 / 33.0 km2; where both runs are
shallow (177 k px) the median difference is 0.00 m, the stations move by
0.02 m at most. The deep-water offset of EnMAP 10 June stays at +6.3e-4
(PRISMA -1.1, EnMAP 11 June -0.7): the band offsets and the scene bias do
not come from what changed in hGRS between e186d8d and 2.1.0. invRrs 1.6
changes nothing here: the pixel model of GRSshallowat takes only the pure
water of invRrs (`get_iopw` with `bbw_model='smith_baker1981'`, no water
term, no Raman); adopting the 1.6 defaults (Zhang 2009 seawater bbw, salinity
35, water term, Raman) would be a change of the model of GRSshallowat.

**Stations AW5 and AW1 (2026-12-05,** joint fit B on 2.1.0; refits of the
station pixels with the B settings).
- **AW5** (2.3 m, "Optically deep sandy bottom", 2.0 NTU; retrieved 0.21 m,
  `high`): very likely a **position mismatch**. At the recorded position all
  three dates see a bright, very shallow bottom: Rrs(705)/Rrs(665) 1.4-1.6
  (the bottom shows through in the red edge), the 7x7 neighbourhood at
  0.1-0.35 m, EMODnet 0 m (coastline); bottom share at 560 nm 0.83-1.0,
  χ² gain of the bottom 35-62 per date; with the depth fixed at 2.3 m the fit
  is clearly worse (χ²ν 1.73 against 0.52, IOPs at their bounds), and other
  end-members (wet sand, *Cymodocea*, mud) stay at 0.1-0.2 m. The Optosky
  spectrum of the station (ID8, 9 June 08:04, passes the aqua3cs mask) differs
  by 36-62 % (relative rmsd, 440-690 nm) from the station pixel; the pixels
  matching it best (8-11 %) are 700-800 m south, in optically deep water, and
  2.1-2.4 m is first retrieved 270-300 m south of the recorded position (the
  drop-off of the plateau). To do: check the GPS track and the timestamps of
  the photo-quadrats (B36/45, ...); until then AW5 is a position mismatch in
  the station validation, not a retrieval error.
- **AW1** (20 m, "Deep water", EMODnet 9.8 m; retrieved 4.5 m, `low`): a
  **black-bottom solution**. Both bottom fractions are 0 (bottom share 0 on
  every date): the fit darkens a turbid column (bbp550 0.05-0.06 m-1) with a
  black bottom at 4.5 m; the fit without bottom is about as good (χ²ν 0.42
  against 0.37, 0.43 with the depth fixed at 20 or 9.8 m), u 3.7 m. The pixel
  is at the foot of the slope of the Arachtos West plateau; northwards the
  same solution goes on for 240 m (1.7-4.5 m). Its satellite Rrs are about
  twice the Optosky ones of the station (ID1, ID2, 9 June, outside the
  aqua3cs mask) and three times the clearly deep median at 560 nm.
- **Black bottoms, gulf-wide:** 4161 shallow pixels (2.3 % of the shallow
  water) have fractions summing to < 1e-3 (median depth 3.3 m, 5-95 %
  1.9-4.4 m; bbp550 0.07 m-1 on EnMAP 10 June), all `low` (2472) or `medium`
  (1689), none in the clearly deep water. They include AW1 but also **AR2a/b**
  (1.4 m, Arachtos mouth, retrieved 2.08 m, within 2u); AR1 (1.7 m) is nearly
  black (*Zostera* 0.016, bottom share 0.005). Read as optically deep, they
  fix AW1 (deep stations 2/2) but lose AR2 (shallow stations within 2u
  9/10 -> 7/10; Arachtos shallow 33.9 -> 28.5 %). **Done:** flag
  `black_bottom` (bit 15, `black_bottom_max` 1e-3) in `GRSshallowat.flags`,
  and `actium_tools.joint_best(black_bottom='low')` by default: their depth
  is kept in the `low` class (1.5 km2 medium -> low, AR2 low, stations and
  false bottoms unchanged); `black_bottom='deep'` reads them as optically
  deep. Next: ~~a lower bound on the bottom albedo (sum of the fractions) as
  an alternative~~ (2026-12-06: `albedo_bounds`, no gain, below), and the
  black bottoms of the S2 fits.

**σ of EnMAP in the joint fit B (2026-12-05,** hGRS 2.1.0; scratchpad
`sigrel/sweep.py`, `sweep_abs.py`: refits of a sample of 4530 pixels, 1500
each of the clearly deep water, of B's other deep water and of B's shallow
water, plus the station pixels; PRISMA unchanged). With B (`sigma_abs` 3e-4,
`sigma_rel` 0.05) the median χ²ν per date is 0.32 for EnMAP 10 June and 0.57
for EnMAP 11 June, against 1.02 for PRISMA (whole gulf).

| EnMAP σ | χ²ν E10 clear / deep / shallow | χ²ν E11 clear / deep / shallow | false bottoms (clear) | B deep → shallow | B shallow kept | stations within 2u | median `depth_sd` |
|---|---|---|---|---|---|---|---|
| B: abs 3e-4, rel 0.05 | 0.24 / 0.29 / 0.45 | 0.50 / 0.62 / 0.49 | 0.3 % | 0 | 100 % | 9/10 | 0.25 m |
| rel 0.03 | 0.31 / 0.40 / 0.65 | 0.60 / 0.80 / 0.75 | 0.1 % | 1.2 % | 96.3 % | 9/10 | 0.21 m |
| rel 0.02 | 0.35 / 0.46 / 0.78 | 0.66 / 0.90 / 0.93 | 0.1 % | 2.3 % | 95.5 % | 8/10 | 0.19 m |
| rel 0.01 | 0.38 / 0.52 / 0.90 | 0.69 / 0.98 / 1.10 | 0.1 % | 3.9 % | 94.9 % | 7/10 | 0.17 m |
| rel 0 | 0.39 / 0.54 / 0.94 | 0.70 / 1.01 / 1.17 | 0.1 % | 4.5 % | 94.6 % | 7/10 | 0.17 m |
| abs 2e-4 (rel 0.05) | 0.35 / 0.44 / 0.66 | 0.83 / 0.99 / 0.65 | 0.1 % | 1.7 % | 94.9 % | 9/10 | 0.23 m |
| abs 1.5e-4 | 0.44 / 0.55 / 0.80 | 1.12 / 1.29 / 0.76 | 0.1 % | 2.7 % | 93.1 % | 9/10 | 0.22 m |
| abs 1e-4 | 0.57 / 0.69 / 1.00 | 1.54 / 1.69 / 0.90 | 0.3 % | 4.7 % | 92.3 % | 9/10 | 0.20 m |
| abs 5e-5 | 0.71 / 0.88 / 1.25 | 2.24 / 2.19 / 1.03 | 1.5 % | 8.0 % | 92.9 % | 9/10 | 0.19 m |

- **`sigma_rel` cannot bring EnMAP to χ²ν ≈ 1.** At these Rrs (a few 1e-3
  sr-1) the floor `sigma_abs` dominates σ: with `sigma_rel` 0 the deep water
  of 10 June stays at 0.39-0.54. Only the shallow pixels reach 1 (1-2 %),
  where the model error over a bottom fills the gap; there the smaller
  `depth_sd` drops AW2 and AW6 (0.33-0.34 m for 1.0-1.1 m, u at its floor)
  out of 2u. The ROADMAP item "`sigma_rel` until χ²ν ≈ 1" is dropped.
- **`sigma_abs` is the lever, and the two EnMAP dates differ.** The deep
  water of 11 June reaches 1 at about 2e-4, while 10 June stays below 1 even
  at 5e-5 (its noise is lower, or its band offsets absorb more of it). The
  stations stay at 9/10 for every `sigma_abs` (`depth_sd` 0.19-0.23 m; AW1
  read as deep at 5e-5), and the depths move little (MdAD 0.01-0.03 m against
  B). The cost is more bottoms in B's deep water (1.7 % at 2e-4, 8 % at 5e-5;
  in the clearly deep water 0.1 % up to 1e-4, then 1.5 %).
- **`sigma_abs` per date, 1e-4 for 10 June and 2e-4 for 11 June** (scratchpad
  `sigrel/sweep_pair.py`, `where.py`): χ²ν E10 0.57 / 0.70 / 0.99, E11 0.83 /
  0.99 / 0.66 (clear / deep / shallow), PRISMA unchanged; false bottoms of the
  clearly deep water 0.1 %, stations 9/10, MdAE 0.56 m (B 0.60), depths
  within 0.02 m of B (MdAD), median `depth_sd` 0.21 m (B 0.25). But 6.5 % of
  B's shallow pixels turn deep and 2.7 % (42) of B's other deep pixels turn
  shallow, and those **do not look like real bottoms**. 30 are at the west
  end of the grid (x < 479 km, around the strait), where EMODnet has no data
  and there is no clearly deep mask: retrieved at 5-17 m (`depth_sd` 1-5 m),
  with both fractions at their upper bound (sum 2, the brightest bottom
  allowed) and χ²ν of the fit with bottom 0.8-2.6 against 0.3-1.1 with B: a
  saturated bright bottom absorbing a misfit that B's larger σ tolerated.
  Of the 8 with EMODnet, 5 are on the coastline (EMODnet -0.1-0.75 m,
  retrieved 2.9-4.8 m, bottom share 0.96-0.98: a bottom, but the depth
  disagrees), 2 at EMODnet 8.6-9.8 m are retrieved at 4.7 m, and 1 is a black
  bottom (3 of the 42 in all). Conclusion: **B's σ is kept**. Its χ²ν < 1 on
  EnMAP makes its uncertainties conservative, and a better-calibrated χ²ν does
  not improve the stations, so it is not worth the doubtful bottoms. The
  saturated fractions (sum 2) at 10-17 m belong with the bound on the bottom
  albedo (AW1 above), here as an upper bound. Not run on the whole gulf.

**`depth_sd_max` of the flag `high_depth_sd` (2026-12-05,** joint fit B on
2.1.0, no refit; scratchpad `sdmax/stats.py`, `cand.py`, `reflag.py`). The
default (0.4 m, 25 %) dates from the fits with independent errors; the
whitened `depth_sd` is conservative (spread of independent dates 0.26-0.64 of
it, above). On B it flagged 14.6 % of the shallow water, including 6 of the 9
shallow stations within 2u (AW4, AR1, AR2a/b, KE6, KE7: `depth_sd` 0.56-0.68
m at 0.9-2.1 m), for 64 % of the false bottoms, all already `low` through
`weak_date`.

| `depth_sd_max` | (0.4, 0.25) | (0.6, 0.35) | (0.8, 0.4) | (0.9, 0.45) | (1.0, 0.5) |
|---|---|---|---|---|---|
| flagged, % of the shallow water | 14.6 | 4.9 | 2.6 | 1.7 | 1.1 |
| % of low / medium / high flagged | 42 / 15 / 0 | 17 / 3.6 / 0 | 11 / 0.8 / 0 | 7.7 / 0.1 / 0 | 5.1 / 0 / 0 |
| false bottoms (clearly deep) flagged | 64 % | 16 % | 3 % | 0.6 % | 0.2 % |
| stations within 2u flagged | 6/9 | 2/9 | 0/9 | 0/9 | 0/9 |
| flagged pixels in the low class | 62 % | 73 % | 89 % | 98 % | 100 % |
| EMODnet MdAD kept / flagged (m) | 1.76 / 2.55 | 1.90 / 2.66 | 1.91 / 2.85 | 1.92 / 3.00 | 1.94 / 3.12 |

EMODnet (0.5-10 m, 14.8 k px) hardly discriminates (MdAD about 1.9 m at any
threshold, mostly its own coastal errors); the stations and the classes decide.
The class rule of `joint_best` (`low` above u = max(1 m, 0.5 H), u_sys 0.3 m,
20 %) corresponds to `depth_sd` about max(0.9 m, 0.45 H). **Done:** default
(0.8 m, 0.4) for the whitened fits in GRSshallowat (`band_corr` in
`invert_image` or on a date of `invert_image_multi`, attribute
`depth_sd_max` of the results, `flags.default_depth_sd_max`); (0.4, 0.25)
kept without `band_corr`, where `depth_sd` is calibrated. AW1 (`depth_sd`
2.7 m at 4.5 m) still flagged. `retrieval_joint3_B0_step4.nc` (2.1.0)
reflagged with (0.8, 0.4): `high_depth_sd` 25947 -> 4546 px, and the bit
`black_bottom` set (4159 px; the run predates the flag).

**Bounded bottom albedo (2026-12-05/06,** scratchpad `albedo/fsum.py`,
`em_test.py`, `ab_sweep.py`; refits of a sample of 4528 pixels with the B
settings: 1000 clearly deep, 1000 other deep, 1500 shallow with a sum of the
fractions of 0.1-1.5, 500 black, 500 at a sum of 2, and the stations). The
sum of the fractions (bottom albedo relative to white sand and *Zostera*) of
B's shallow water: median 0.53, 71 % at 0.1-0.8; the good stations 0.25-0.64
(AW, KE: about 0.3 x *Zostera*), AR1 0.016, AR2 0. Both ends are wrong in
different ways: sums of 1.5-2 (3.3 % of the shallow water, 2523 of the 2648
pixels at 2 at the west end, x < 479 km) are bright bottoms at 5-12 m in
clear water (bbp550 0.01), 2.9-3.1 m deeper than EMODnet; the black ones (2.3
%) dark bottoms at 3.3 m in turbid water (bbp550 0.07), +1.6 m. The bottom
is systematically darker than the library (as on the Thau TriOS spectra,
0.1-0.4): `sum_to_one` with a dark mud (0.05 at 560 nm) removes both ends
(AR2 pure mud at 2.02 m, medium; AW1 deep; EMODnet bias +1.09 -> +0.48 m)
but loses KE6/7 (0.28 x *Zostera* at 0.9 m, darker than any library
material): stations 7/10. **Done:** `albedo_bounds=(a_min, a_max)` in
GRSshallowat (albedo a times a composition summing to one, as many
parameters as the free fractions, scipy and compiled fits). Sweep:

| | B | (0, 1) | (0, 1.2) | (0, 1.5) | (0.1, 1.2) | + mud (0, 1.2) | + mud (0.1, 1.2) |
|---|---|---|---|---|---|---|---|
| B's sum-2 pixels still shallow (median H) | 100 % (9.3 m) | 51 % (7.9) | 92 % (8.6) | 99 % (9.2) | 92 % (8.6) | 61 % (8.1) | 61 % (8.1) |
| B's black pixels still shallow (median H) | 100 % (3.2 m) | 100 % (3.2) | 100 % (3.2) | 100 % (3.2) | 98 % (3.1) | 78 % (3.0) | 76 % (2.9) |
| B's other shallow pixels kept | 100 % | 99.4 | 99.9 | 99.9 | 99.9 | 91.0 | 91.1 |
| H - EMODnet median / MdAD (m) | +1.09 / 2.39 | +0.95 / 2.38 | +1.07 / 2.39 | +1.14 / 2.47 | +1.00 / 2.36 | +0.48 / 2.24 | +0.40 / 2.20 |
| stations within 2u | 9/10 | 9/10 | 9/10 | 9/10 | 9/10 | 9/10 | 9/10 |
| AW1 (20 m) | 4.53 low | 4.53 low | 4.53 low | 4.53 low | 4.48 low | deep | deep |
| AR2a/b (1.4 m) | 2.08 low | 2.08 low | 2.08 low | 2.08 low | 2.00 medium | 2.08 low | 2.04 medium |

The bound does not break the degeneracy: the depth rests on the darkening or
brightening of the water column, and the solutions move to the bound at
almost the same depth (20-23 % of the shallow sample at a_max). Only a_max 1
sends half of the sum-2 pixels deep. The lower bound mostly hides the
symptom: AW1 becomes *Zostera* 0.1 at 4.48 m and would lose the flag
`black_bottom`. The gains with the mud come from the third end-member (the
Akaike penalty of one more parameter: AW1 deep), at the cost of 9 % of the
shallow pixels and AW2/3 high -> medium. **Decision:** `albedo_bounds` stays
an option of the package (default None, e.g. a_max 1 where the library is
representative of the bottom), not used for ACTIUM; both ends are flagged
instead: `black_bottom`, and `bright_bottom` (every fraction at its upper
bound). **Done (2026-12-06):** flag `bright_bottom` (bit 16) in
GRSshallowat, `actium_tools.joint_best(bright_bottom='low')` by default:
2648 px (1.5 % of the shallow water, 2523 at the west end, 1 in the clearly
deep water), median 9.4 m (5-95 % 5.3-12.6 m), +3.0 m against EMODnet (22
px); 2.3 km2 medium/high -> low, stations and false bottoms unchanged
(`'deep'`: same). `retrieval_joint3_B0_step4.nc` (2.1.0) reflagged (bit 16
only).

**Black and bright bottoms in the S2 fits (2026-12-06).** Checked on the
existing runs of `actium_fusion_s2.ipynb` (19-20 November, before the 2.1.0
IOPs and the offset per date). The joint S2 fit (3 dates, free IOPs) is
almost all deep (2378 shallow px over the gulf, 0/10 stations within 2u),
so the flags do not matter there. With the IOPs fixed to the hyperspectral
fusion (whole gulf), the black bottoms are mostly false bottoms of deep
water: S2 (0.90-0.94 of EnMAP on the same day) is darker than the model of
the deep water, and the fit adds a black bottom at about 4 m.

| whole gulf, IOPs fixed | one date | fused median |
|---|---|---|
| black, % of shallow (median H) | 13 % (3.9 m) | 22 % (4.0 m) |
| black pixels deep in B | 97 % | 96 % |
| black share of the false bottoms (clearly deep) | 64 % | 89 % |
| bright, % of shallow (median H, vs EMODnet) | 0.6 % (7.2 m, +6.3 m) | 1.4 % (6.1 m, +5.3 m) |
| false bottoms, clearly deep: `'low'` -> `'deep'` | 8.8 -> 3.2 % | 10.0 -> 1.1 % |
| shallow area (km2) | 143 -> 123 | 123 -> 94 |
| H - EMODnet median / MdAD (m) | -1.25 / 1.58 -> -1.20 / 1.51 | -0.33 / 1.55 -> -0.09 / 1.45 |
| stations within 2u | 8/10 -> 8/10 | 7/10 -> 7/10 |

The Arachtos delta runs differ: 1-4 % black (median 2.4-2.9 m), false
bottoms already 0.2-0.6 %, and `'deep'` loses AR2a/b (real black bottom,
1.4 m) in the one-date run (6/8 -> 4/8; fused median 7/8 either way).
**Decision:** `actium_fusion_s2.ipynb` uses
`joint_best(black_bottom='deep', bright_bottom='deep')` for the whole gulf
and `'low'` for the Arachtos delta (setting `BOTTOM_ENDS`); joint fit B keeps
`'low'`. The cause, the S2/hyperspectral level mismatch, remains: S2 rerun
with an offset per date and the 2.1.0 hyperspectral IOPs (next steps).

**S2 rerun with an offset per date and the 2.1.0 IOPs (2026-12-09/10).**
- **Setup:**
  - script `notebook/actium/rerun_s2_offset.py`, run from pinned worktrees (GRSshallowat 503d115 to 0da7b37, package
    code of 0.6.1; invRrs v1.6.0);
  - products, scores and log in `data/actium/fusion_s2/offset_v2.1.0`;
  - whole gulf, the same three S2 dates as on 20 November (06-06 S2B, 06-13 S2A, 06-21 S2C);
  - offset per date with a prior Rrs(1610) ± 5e-4 sr-1;
  - IOPs fixed to joint fit B on hGRS 2.1.0 instead of the e186d8d fusion.
- **Scoring:** every run is scored against joint fit B (`joint_best`, black and bright bottoms `'low'`). False bottoms
  are counted in the clearly deep water; the second value has the black and bright bottoms read as deep.

| fused median of the S2 dates, unless noted | false bottoms (%) | MdAD vs B (m) | same deep/shallow (%) | shallow (km2) | stations: MdAE (m), within 2u | habitat kappa |
|---|---|---|---|---|---|---|
| 20 Nov: e186d8d fusion IOPs, no offset | 10.6 / 1.2 | 0.21 (bias +0.21) | 78 | 123 | 0.18, 6 | 0.38 |
| B IOPs (geometric mean of 3 dates), no offset | 22.8 / 18.1 | 0.08 | 84 | 180 | 0.26, 6 | 0.55 |
| B IOPs (mean of 3 dates), offset | 20.3 / 16.1 | 0.07 | 86 | 170 | 0.58, 7 | 0.58 |
| same, IOPs exact (no IOP sd) | 20.3 / 16.1 | 0.08 | 86 | 170 | 0.58, 6 | 0.58 |
| one date (06-06 S2B), B IOPs (mean), offset | 18.0 / 14.3 | 0.07 | 83 | 172 | 0.37, 7 | 0.55 |
| **B IOPs of EnMAP 06-11, offset** | **6.0 / 0.01** | **0.06** | **93** | 97 | **0.10, 7** | 0.57 |
| **same, gaps of 06-11 filled with 06-10** | **5.8 / 0.01** | **0.06** | **93** | 100 | **0.10, 7** | 0.58 |
| joint fit of the 3 dates, free IOPs, offset | 0 | 0.07 | 75 | 3 | none retrieved | 0.03 |

- **The offset changes little.**
  - On the fused median it lowers the false bottoms from 22.8 to 20.3 % and adds one station within 2u.
  - It keeps almost all the false bottoms at low confidence: 196 medium against 2389 without it.
  - The fitted offsets over the clearly deep water are 0.9-1.4e-4 sr-1 per date in the joint fit (close to the
    prior), 2e-4 for the fused median and 5.4e-4 for one date. They do not absorb the S2/hyperspectral level
    difference.
  - The joint fit with free IOPs stays almost all deep (3 km2 shallow, no station).
- **The IOPs of joint fit B remove the +0.2 m depth bias.** MdAD against B is 0.06-0.08 m, the medium-high area in
  common doubles, and the habitat kappa goes from 0.38 to 0.55-0.58.
- **The geometric mean of the three dates makes false bottoms.**
  - It gives 17-19 thousand false bottoms against 8.5 thousand on 20 November: partly dark bottoms (fractions summing
    to 0.24, median 3.4 m) that the flag `black_bottom` misses.
  - The IOP sd is not the cause: with the IOPs exact the fit is the same. Only `depth_sd` changes (median 0.81 ->
    0.29 m), and 10x more of the false bottoms reach the medium class. Propagating the IOP sd is worth keeping.
  - The cause is the averaging. Over deep water one date cannot separate chl and CDOM, and the dates split the
    absorption differently: EnMAP 06-11 has chl 0.01 (at the lower bound) and ag440 0.31, the mean of the dates chl
    0.54 and ag440 0.25.
  - Averaging chl, ag440 and bbp550 separately gives a water that matches no date, too weakly absorbing in the blue;
    the fit fills it with a dark bottom.
- **With the IOPs of one date (EnMAP 06-11, same day as S2C):**
  - false bottoms 6 %, all black (fractions summing to 0.00, median 4.3 m) and all low confidence, so read as deep
    they vanish (0.01 %);
  - 93-95 % same deep/shallow class and the best stations (MdAE 0.10 m, 7 within 2u).
  - Filling the 78 580 pixels without 06-11 IOPs with those of 06-10 changes nothing, 5.8 %, so the gain is not
    a loss of coverage. 35 thousand pixels covered by the mean of the dates remain without IOPs there (no EnMAP IOPs: 454 against 489 thousand pixels fitted).
- **Decision (proposed):** fix the S2 IOPs to one consistent hyperspectral date, the closest in time (gaps from the
  next one), with its own log10 sd, and read the S2 black bottoms as deep over the gulf. Never average the IOPs one by
  one over dates.
- **Open:**
  - the shallow area is 100 km2 (82 km2 with the black bottoms read as deep) against 160 km2 shallow in B, and 15 %
    of the S2 shallow water is a black bottom: S2 still loses the deeper bottoms;
  - ~~the gain test~~ (done 2026-12-10, below);
  - ~~IOPs from the optically deep neighbours of each date~~ (done 2026-12-12, below: not a substitute for
    the IOPs of a hyperspectral date);
  - ~~turbidity factor on the IOPs of a hyperspectral date~~ (done 2026-12-13, below: removes the false
    bottoms, not the bias over the flats);
  - ~~factor of the deep water spread to the shallows~~ (done 2026-12-13, below: maps right with the IOPs of
    another date, stations worse);
  - ~~turbidity factor per habitat class~~ (done 2026-12-14, below: weak signal, in the expected direction
    over the turbid flats; depth-only control and in situ calibration to do).

**Gain instead of the offset on S2 (2026-12-10).**
- **Setup:**
  - fused median of the same S2 dates, IOPs of EnMAP 06-11 from joint fit B (gaps filled with 06-10);
  - the gain is fixed, not fitted: S2 divided by it before the fit (`band_bias` = gain - 1), with no package change;
  - per-band gain: the median ratio S2C / EnMAP 06-11 over the 152 thousand water pixels seen by both on the same
    day (hGRS 2.1.0, band offsets of joint fit B, EnMAP harmonized to the S2 bands): 1.38, 0.91, 0.90, 0.85, 0.93 at
    443-705 nm;
  - it is not a clean gain: over the clearly deep water the ratio is 1.65, 1.00, 0.87, 0.84, 1.57, and B1 is higher
    by an additive 13-17e-4 sr-1 everywhere;
  - pins 4f6dee1 (killed by the OOM killer at 10 GB) and 1e0d58c, which frees the S2 dates before the fits (8.6 GB peak, cap 14 GB).

| fused median, EnMAP 06-11 IOPs | false bottoms (%) | of which medium | MdAD vs B (m), bias | same deep/shallow (%) | shallow (km2) | stations: MdAE (m), within 2u | chi2 median, clearly deep | kappa |
|---|---|---|---|---|---|---|---|---|
| neither gain nor offset (control) | 5.3 / 0.17 | 135 | 0.06, -0.04 | 93 | 108 | 0.11, 7 | 1.42 | 0.60 |
| offset | 5.8 / 0.01 | 0 | 0.06, -0.04 | 93 | 100 | 0.10, 7 | 0.89 | 0.58 |
| per-band gain | 2.6 / 2.4 | 1984 | 0.06, -0.01 | 94 | 108 | 0.42, 7 | 1.89 | 0.56 |
| per-band gain + offset | **0.66 / 0.01** | 2 | 0.06, -0.01 | **96** | 90 | 0.37, 7 | 0.99 | 0.60 |
| flat gain 0.90 | 0.70 / 0.56 | 467 | 0.06, 0.00 | 96 | 96 | 0.45, 7 | 2.57 | 0.60 |

(False bottoms in the clearly deep water, with the black and bright bottoms kept `'low'` / read as deep.)

- **Without a gain, the offset is not needed either:** the control already has 5.3 % false bottoms, nearly all black
  and low (0.17 % read as deep), with the same depths and stations as the offset run.
- **A gain alone makes dark, confident false bottoms.**
  - The false bottoms fall to 2.6 % (per band) or 0.7 % (flat), but they are dark bottoms (fractions summing to
    0.41-0.44), not black ones, and most reach the medium class (1984 and 467 pixels). Reading black bottoms as deep
    no longer removes them.
  - The fit of the deep water worsens: chi2 median 1.42 -> 1.89 (per band) and 2.57 (flat).
- **Gain + offset has the fewest false bottoms** (0.66 %, all black and low, 0.01 % read as deep) and the best
  deep/shallow agreement (96 %). But the fitted offset doubles (1.7 -> 4.0e-4 sr-1 over the deep water) to undo the
  gain there.
- **Every gain degrades the stations:** MdAE 0.10-0.11 -> 0.37-0.45 m, 7 within 2u kept only through larger
  uncertainties. The bias against B goes from -0.04 to -0.01 m: the gain is right for the shallow water as a whole,
  not at the stations.
- **Hence:** the S2/EnMAP difference is spectral and depends on the water (a gain over the shallows, close to 1 at
  490 nm over the deep water, an additive excess at B1). Neither a fixed gain nor a flat offset fits it, and a fitted
  gain per date is not justified by these runs.
- **Decision (proposed):** S2 with the IOPs of the closest hyperspectral date, no gain, no offset (or the offset with
  its prior, equivalent), black bottoms read as deep over the gulf: 0.17 % false bottoms, stations MdAE 0.11 m.
  The S2/hyperspectral level difference stays an open question for the two processors (hGRS, GRS), not for the fit.

**IOPs from the optically deep neighbours for S2 (2026-12-12).**
- **Question:** can S2 run without a hyperspectral scene, with IOPs taken from the optically deep water
  around each shallow pixel?
- **Setup:**
  - `rerun_s2_offset.py`, pins 5d841c4 / ea9cf04 (test window) and e133bf6 (whole gulf; package code of
    0.6.2 = 0.6.1), invRrs v1.6.0; products in `fusion_s2/offset_v2.1.0`, log in `run.log`;
  - fused median of the same S2 dates, no offset, no gain;
  - deep IOPs of S2: a free fit of the fused median with one end-member (white sand, `sum_to_one`). The full
    model (3 IOPs, depth, 2 fractions) has more parameters than the 5 S2 bands (status -1, nothing fitted);
    with 4 parameters the test of the optically deep water runs and its pixels return the IOPs of the fit
    without bottom;
  - interpolation: log10 IOPs of the neighbour pixels spread by a normalized Gaussian average (2 km, then
    8 km for the pixels still too far), log10 sd = sqrt(local variance + mean fit sd^2);
  - neighbours: the clearly deep water (EMODnet, bathymetry known), or the pixels optically deep in the S2
    free fit (no bathymetry);
  - control of the interpolation alone: the EnMAP 06-11 IOPs of joint fit B (gaps 06-10), kept only on the
    clearly deep neighbours and interpolated the same way.

| fused median, no offset, no gain | false bottoms (%) | MdAD vs B (m), bias | same deep/shallow (%) | shallow (km2) | stations: MdAE (m), within 2u | kappa |
|---|---|---|---|---|---|---|
| EnMAP 06-11 IOPs at each pixel (reference run, above) | 5.3 / 0.17 | 0.06, -0.04 | 93 | 108 | 0.11, 7 | 0.60 |
| EnMAP 06-11 IOPs of the clearly deep neighbours (control) | 3.4 / 0.09 | 0.21, +0.13 | 77 | 190 | 0.24, 7 | 0.47 |
| S2 IOPs of the clearly deep neighbours | 7.1 / 6.3 | 0.17, +0.07 | 67 | 260 | 0.19, 7 | 0.29 |
| S2 IOPs of the optically deep neighbours (no bathymetry) | 60 / 50 | 0.12, +0.09 | 48 | 318 | 0.10, 7 | 0.13 |

(False bottoms in the clearly deep water with the black and bright bottoms kept `'low'` / read as deep; the
other columns with them kept `'low'`.)

- **The water over the flats is not the water of the deep gulf.** Even with the hyperspectral IOPs (control),
  those of the deep neighbours are lower than the local ones over the medium-high shallow water of B: log10
  difference -1.76 (chl, partly the lower bound of 06-11 over deep water), -0.47 (ag440), -0.87 (bbp550). A
  clearer water puts the bottom deeper: bias +0.13 m against B, stations 0.11 -> 0.24 m, 190 against 108 km2
  shallow. The false bottoms stay low (0.09 % read as deep).
- **S2 alone cannot retrieve the deep-water IOPs.** Over the clearly deep water its fit without bottom gives
  chl 22.5, ag440 0.048, bbp550 0.026 against 0.01, 0.31 and 0.013 for EnMAP 06-11 on the same day: with five
  bands the absorption goes to phytoplankton instead of CDOM (log10 difference +3.1 for chl, -1.8 for ag440),
  and the sand-only fit calls only 56 % of the clearly deep water optically deep. Interpolated into the
  shallows, these IOPs give 6.3 % false bottoms that reading the black bottoms as deep does not remove, and
  kappa 0.29.
- **Without bathymetry the neighbours are not deep.** The S2 free fit calls 94 % of the water optically deep,
  flats included: their IOPs absorb the bottom signal, and the fit then finds false bottoms over half of the
  clearly deep water.
- **Hence:** the IOPs of the deep neighbours are not a substitute for the IOPs of a hyperspectral date at
  ACTIUM, neither from the hyperspectral fit (water of the flats different, +0.13 m) nor from S2 (chl/CDOM
  partition lost with five bands).
- **Next (proposed):** for S2 dates without a hyperspectral scene, keep the chl/CDOM/particle partition of the
  closest hyperspectral date and fit one free turbidity factor per pixel (common scale of the three IOPs,
  log10 prior from the deep neighbours); or take the partition from a sensor with more bands on the same day
  (OLCI). Test on the three S2 dates against the reference run. *Tested 2026-12-13 (below), without the
  prior: the factor is profiled freely.*

**Turbidity factor for S2 (2026-12-13).**
- **Question:** for the S2 dates without a hyperspectral scene, can one factor per pixel on the IOPs of another
  date (or of the deep neighbours) absorb the change of the water?
- **Setup:**
  - `rerun_s2_offset.py`, pin 6271493 (package code of 0.6.2), invRrs v1.6.0; products in
    `fusion_s2/offset_v2.1.0` (profile runs in `tf/`), log in `run.log`;
  - fused median of the same S2 dates, no offset, no gain;
  - IOPs = partition x k, k common to chl, ag440 and bbp550. GRSshallowat has no such parameter, so k is
    profiled: one fit per log10 k in -0.5, -0.25, ..., 1.25 (8 runs); per pixel the cost of the retained model,
    min(chi2 with bottom + Akaike penalty, chi2 without bottom), totals; parabola through the lowest grid point
    and its neighbours (grid point at the edges); final fit with the IOPs x k, log10 sd of k (curvature,
    delta chi2 = 1) added in quadrature to that of the IOPs;
  - partitions: the 06-11 IOPs of the clearly deep neighbours (the control of 2026-12-12: does k bring back the
    more turbid water of the flats?), the 06-11 IOPs at each pixel (does k stay at 1 where the IOPs are right?),
    PRISMA 06-02 at each pixel (another date, 4-19 days from the S2 dates), also without k;
  - variant: chl and ag440 of the deep neighbours fixed, bbp550 free (a fitted turbidity of the particles only).

| fused median, no offset, no gain | false bottoms (%) | MdAD vs B (m), bias | same deep/shallow (%) | shallow (km2) | stations: MdAE (m), within 2u | kappa |
|---|---|---|---|---|---|---|
| EnMAP 06-11 IOPs at each pixel (reference run) | 5.3 / 0.17 | 0.06, -0.04 | 93 | 108 | 0.11, 7 | 0.60 |
| EnMAP 06-11 IOPs at each pixel x k | 0 / 0 | 0.08, +0.04 | 95 | 83 | 0.13, 7 | 0.57 |
| EnMAP 06-11 IOPs of the clearly deep neighbours (2026-12-12) | 3.4 / 0.09 | 0.21, +0.13 | 77 | 190 | 0.24, 7 | 0.47 |
| EnMAP 06-11 IOPs of the clearly deep neighbours x k | 0 / 0 | 0.20, +0.14 | 89 | 125 | 0.23, 7 | 0.49 |
| PRISMA 06-02 IOPs at each pixel | 30 / 30 | 0.09, +0.03 | 65 | 224 | 0.36, 5 | 0.26 |
| PRISMA 06-02 IOPs at each pixel x k | 1.0 / 1.0 | 0.13, +0.06 | 95 | 104 | 0.27, 6 | 0.56 |
| chl, ag440 of the clearly deep neighbours, bbp550 free | 11.6 / 3.2 | 0.13, +0.04 | 89 | 117 | 0.28, 7 | 0.55 |

(As above: false bottoms with the black and bright bottoms kept `'low'` / read as deep, other columns `'low'`.)

- **Over the deep water k is well determined** (log10 sd about 0.09) and right: -0.06 against the 06-11 IOPs
  (median log10 k -0.06 with them, -0.05 with their deep-neighbour interpolation), +0.23 for the clearer water
  of 06-02. It removes the false bottoms and the black bottoms with every partition: PRISMA 06-02 goes from
  30 to 1 % false bottoms, same class 65 -> 95 %, kappa 0.26 -> 0.56.
- **Over the shallows k is not determined.** On the medium-high shallow water of B the median log10 k is at the
  lower edge of the grid (-0.50) for the three partitions, the 06-11 IOPs at each pixel included: with five
  bands, a clearer water is traded against the depth and the bottom (11-40 % of the pixels at a grid edge). The
  depth is not very sensitive to it (06-11 at each pixel: bias -0.04 -> +0.04 m, stations 0.11 -> 0.13 m, 83
  against 108 km2 shallow), but k cannot bring back the turbid water of the flats: with the deep-neighbour IOPs
  the bias stays +0.14 m and the stations 0.23 m (log10 difference to 06-11 over the shallows -1.46 chl,
  -0.85 ag440, -1.24 bbp550, worse than without k), with 6 % bright bottoms.
- **bbp550 free with chl and ag440 of the neighbours:** bias +0.04 m but stations 0.28 m and 3-12 % false
  bottoms: no better.
- **Hence:** k fitted per pixel is useful for the deep/shallow decision and the false bottoms of a mismatched
  date, not for the depth over water that differs from the deep gulf.
- **Next (proposed):** k fitted only where the water is optically deep (well determined there) and spread to the
  shallows like the deep-neighbour IOPs, or a lower bound (k >= 1) next to the flats; the turbid water that only
  exists over the flats still needs a hyperspectral date (or OLCI). *First option tested 2026-12-13 (below).*

**Deep-water factor for S2 (2026-12-13).**
- **Question:** k is determined over the optically deep water only: spread from there, does it give the IOPs of
  the shallows on the S2 dates?
- **Setup:**
  - `rerun_s2_offset.py`, pin 06e3ebc (package code of 0.6.2), invRrs v1.6.0; the profiles of k of the run above
    (cached in `tf/`); products `retrieval_s2_fused_tfd_*.nc` (with the spread `log10_k`), log in `run.log`;
  - source pixels: those optically deep (chi2_deep < 3) in the fit with k per pixel, among the clearly deep
    water (EMODnet) or all of them (no bathymetry: 265 000-356 000 px against 73 000-84 000);
  - log10 k of the source pixels spread by the normalized Gaussian average of the deep-neighbour IOPs (2 then
    8 km), log10 sd = sqrt(local variance + mean sd^2) added in quadrature to that of the IOPs; then the
    partition of the pixel times that k, fixed (no offset, no gain);
  - partitions: the 06-11 IOPs at each pixel, PRISMA 06-02 at each pixel, the 06-11 IOPs of the clearly deep
    neighbours (clearly deep water only).

| fused median, no offset, no gain | false bottoms (%) | MdAD vs B (m), bias | same deep/shallow (%) | shallow (km2) | stations: MdAE (m), within 2u | kappa |
|---|---|---|---|---|---|---|
| EnMAP 06-11 IOPs at each pixel (reference run) | 5.3 / 0.17 | 0.06, -0.04 | 93 | 108 | 0.11, 7 | 0.60 |
| EnMAP 06-11 x k of the clearly deep water | 0.56 / 0.25 | 0.06, -0.03 | 95 | 106 | 0.25, 6 | 0.62 |
| EnMAP 06-11 x k of the optically deep water | 0.70 / 0.16 | 0.06, -0.03 | 95 | 99 | 0.15, 7 | 0.57 |
| PRISMA 06-02 IOPs at each pixel | 30 / 30 | 0.09, +0.03 | 65 | 224 | 0.36, 5 | 0.26 |
| PRISMA 06-02 x k per pixel | 1.0 / 1.0 | 0.13, +0.06 | 95 | 104 | 0.27, 6 | 0.56 |
| PRISMA 06-02 x k of the clearly deep water | 0.87 / 0.86 | 0.11, -0.05 | 95 | 106 | 0.52, 5 | 0.47 |
| PRISMA 06-02 x k of the optically deep water | 0.79 / 0.78 | 0.09, -0.03 | 96 | 105 | 0.48, 5 | 0.50 |
| 06-11 IOPs of the clearly deep neighbours x k of the clearly deep water | 0.47 / 0.13 | 0.21, +0.13 | 83 | 171 | 0.22, 7 | 0.45 |

(As above: false bottoms with the black and bright bottoms kept `'low'` / read as deep, other columns `'low'`.)

- **Spread from the deep water, k gives the right turbidity to another date.** With PRISMA 06-02, the spread
  log10 k is +0.21 over the medium-high shallow water of B (+0.28 over the clearly deep water), where k per pixel
  went to the lower edge (-0.50): ag440 and bbp550 over the shallows within +0.09 / +0.02 log10 of 06-11 (-0.55 /
  -0.63 with k per pixel). The map follows B: bias -0.03 m, MdAD 0.09 m, 96 % same class, 105 km2 shallow, 0.8 %
  false bottoms (30 % without k), kappa 0.50.
- **No bathymetry needed:** the optically deep pixels of the fit with k (flats included) give the same k as the
  clearly deep water (+0.19 against +0.21 over the shallows) and equal or better scores.
- **With the right partition it costs little:** 06-11 x k of the optically deep water, MdAD 0.06 m, stations
  0.15 m (0.11 m without k), false bottoms 0.70 / 0.16 % (5.3 / 0.17 %).
- **The stations get worse with another date:** 0.48-0.52 m over 5 stations, against 0.27 m with k per pixel
  and 0.36 m without k. The shallowest stations (AW4, KE6, KE7, 0.7-0.9 m) come out 0.4-0.5 m too shallow (within
  0.15 m with 06-11): scaled up, the 06-02 partition (chl +0.9 log10 over the shallows against 06-11) attenuates
  too much over the shallowest bottoms. The flats differ from the deep water in partition, not only in turbidity.
- **The turbid flats are not corrected:** with the deep-neighbour IOPs k is about 1 over the shallows (-0.07):
  bias +0.13 m, stations 0.22 m, as without k.
- **Hence (proposed):** for the S2 dates without a hyperspectral scene, the partition of the closest
  hyperspectral date times the k of the optically deep water, spread (no bathymetry): right maps and deep/shallow
  split, <1 % false bottoms; the station error of the shallowest bottoms (about 0.5 m) is the cost of the
  partition change, to be checked over more dates.
- **Next:** the S2 time series with this configuration, scored on the dates that have a hyperspectral scene
  (partition from another date); the chl/CDOM partition from OLCI on the same day for the shallowest bottoms.

**Habitat turbidity for S2 (2026-12-14).**
- **Question:** seagrass canopies damp currents and waves and trap sediment, so the water over a meadow should be
  less turbid than over bare sediment at the same depth. Known from elsewhere, can the habitat constrain the
  turbidity that the 5 S2 bands cannot separate from the depth and the bottom over the flats?
- **What the data showed before the test:**
  - in situ turbidity (R1-R3) is higher at the seagrass stations (2.1-6.8) than at the two sand stations (about
    2.0), but the seagrass stations are 0.7-1.1 m deep and near the delta and the outlets: confounded;
  - joint fit B (medium-high confidence, 0-1 m) has bbp550 0.23 over dense seagrass against 0.12 m-1 over bare
    sediment (ag440 1.9 against 0.73), 10-20 times the deep gulf: the fit compensates a dark bottom with the
    water, it does not measure the turbidity.
- **Setup:**
  - `rerun_s2_offset.py`, pin 5fdb610 (package code of 0.6.3), invRrs v1.6.0; products
    `retrieval_s2_fused_hab_*.nc` (with `log10_f_habitat`), profiles in `hab/`, log in `run.log`;
  - groups: habitat class of joint fit B (`ft.habitat`: bare, sparse, dense) x depth bin of B (0-1, 1-2, > 2 m,
    confidence >= 2), at least 200 px; other pixels (optically deep, low confidence, macroalgae) factor 1;
  - bbp550 of the IOPs x k_d times 10^f per group, chl and ag440 unchanged; f profiled on log10 -1 to +1 (step
    0.25) by the cost of the retained model summed over the group, parabola at the minimum; then a final fit;
  - two partitions: PRISMA 06-02 x k of the optically deep water (the proposed configuration) and the 06-11 IOPs
    of the clearly deep neighbours x k of the clearly deep water (the turbid-flats case).

| group (B) | px (P0602) | log10 f, PRISMA 06-02 x k_d | log10 f, deep neighbours x k_d |
|---|---|---|---|
| bare 0-1 m | 13 333 | -0.09 | +0.24 (shallow curve) |
| sparse 0-1 m | 27 487 | -0.06 | +0.22 (shallow) |
| sparse 1-2 m | 400 | -0.15 | +0.39 (shallow) |
| dense 0-1 m | 28 545 | -0.07 | +0.04 (shallow) |
| dense 1-2 m | 9 991 | +0.05 | -0.61 (nearly flat: not determined) |
| bare / sparse / dense > 2 m | 2 903 / 2 107 / 951 | +0.18 / +0.11 / +0.01 | +0.03 / +0.02 / 0.00 |

| fused median, no offset, no gain | false bottoms (%) | MdAD vs B (m), bias | same deep/shallow (%) | shallow (km2) | stations: MdAE (m), within 2u | kappa |
|---|---|---|---|---|---|---|
| EnMAP 06-11 IOPs at each pixel (reference run) | 5.3 / 0.17 | 0.06, -0.04 | 93 | 108 | 0.11, 7 | 0.60 |
| PRISMA 06-02 x k of the optically deep water | 0.79 / 0.78 | 0.09, -0.03 | 96 | 105 | 0.48, 5 | 0.50 |
| ... x habitat factor on bbp550 | 0.79 / 0.78 | 0.10, +0.02 | 95 | 104 | 0.42, 5 | 0.50 |
| 06-11 IOPs of the clearly deep neighbours x k of the clearly deep water | 0.47 / 0.13 | 0.21, +0.13 | 83 | 171 | 0.22, 7 | 0.45 |
| ... x habitat factor on bbp550 | 0.47 / 0.13 | 0.17, +0.09 | 83 | 171 | 0.22, 7 | 0.45 |

(As above: false bottoms with the black and bright bottoms kept `'low'` / read as deep, other columns `'low'`;
with the black bottoms read as deep the PRISMA stations go 0.50 -> 0.40 m over 4.)

- **The factor of a group is determined** where the factor per pixel was not: with PRISMA 06-02 the summed cost
  rises steeply on both sides in every group, most toward more turbid water.
- **With PRISMA 06-02 x k_d no habitat difference:** dense seagrass and bare sediment at 0-1 m get the same factor
  (-0.07 and -0.09 log10, about 15-20 % less bbp than k_d gives). The shallowest stations come out a little less
  shallow (KE6 -0.41 -> -0.33 m, KE7 -0.51 -> -0.43 m, AW2 -0.53 -> -0.37 m; AW4 and AW6 unchanged), far from the
  0.11 m of the same-day partition: their error is the partition (chl/CDOM), not the particles.
- **With the deep-neighbour IOPs the expected direction, weakly:** over the turbid flats the spectra want more
  particles over bare and sparse sediment (x1.7) than over dense seagrass (x1.1), a 0.2 log10 difference. Bias
  over the flats +0.13 -> +0.09 m, MdAD 0.21 -> 0.17 m; same class, shallow area, false bottoms and stations
  unchanged. The cost curves are shallow at 0-1 m (0.2-0.7 per pixel over the whole range): loosely determined.
- **Caveats:** habitat and depth bins come from B, which also scores the maps (the stations are the independent
  check); habitat and depth are not separated (a factor per depth bin alone could give the same gain); the
  canopy and the epiphytes can add particles too.
- **Hence:** not adopted as a fitted correction. The S2 spectra show the effect only weakly; the factor per
  habitat needs in situ calibration: SPM with blanks and volumes, turbidity over meadows and bare sediment at
  equal depth, the IOP filters, wind and waves on the image dates. Kept as a line of the proposals 2027
  (habitat-conditioned turbidity, `reports/proposals_2027`).
- **Next:** the depth-only control (same test, depth bins only); the habitat from a source independent of B
  (multi-date S2 composite, photo-quadrats); the in situ calibration.

**Bricaud 1998 a*phy (fluorescence).** Resolved 2026-12-03:
`forward.bricaud1998_aphy_coef`, on which `species='B98'` relies, was only on
invRrs `feature/fluorescence`; that branch is merged into invRrs
`release/1.6` and the requirement raised to `invRrs>=1.6` (v1.6.0 tagged 2026-12-03).

**Other findings relevant to WP2/WP5.**
- Raman (clearest_waters 03): 3 % of Rrs at 443 nm to 15.5 % at 560-709 nm
  for ultra-oligotrophic water, < 0.3 % for turbid types: confirms the
  open Raman item of 3bis for the clear shallow waters of the Amvrakikos
  Gulf.
- bbw conventions: invRrs/OSOAA use Smith & Baker (1981) without salinity or
  temperature; most in situ providers derive bbw from Zhang et al. (2009),
  0.88 times Smith & Baker in seawater. GRSshallowat inherits Smith & Baker
  through `_pure_water` (`iopw.get_iopw`: temperature and salinity correct
  the absorption only, bbw = b/2 of the table). Check which bbw the ACTIUM
  in situ bbp were derived with before comparing them.
- `invRrs/utils.py` imports `cmocean` at import time: invRrs fails to import
  in an environment without it (the base anaconda one).

## 3quater. Upstream findings: OSOAA version comparison (2026-12-10)

OSOAA_profile develop 328acd0, `docs/source/tutorials/research/version_comparison.ipynb`: 5 builds (2023, Nov 22, Dec 5, develop, develop + pseudo-spherical) x 9 cases, relative change |b/a - 1|, vza <= 60.
- **Shallow 5 m column (bottom albedo 0.3):** <= 0.002 % at every step since 2023: the shallow model's
  references are not affected by any code change except the depth cap.
- **Flat sea (sediment case, 550 nm):** upward L(0+) up to 5 % and sky radiance up to 10 % at sza 80 (Fresnel fix
  of 2026-12-05); r_rs(0-) <= 0.04 %. Only runs at wind 0 are concerned.
- **Depth cap (3ter):** not measured by the comparison (20 m columns everywhere, because the old builds stop at
  25 m). OSOAA_profile reran its capped LUTs at 200 m and swapped them in on 2026-12-09 (91 LUTs,
  `exe/notebook/logs/depthcap_rerun_luts.csv`). Check that `osoaa_levels.nc` and the eta/gamma fit inputs come
  from runs dated after the swap, or from columns that were shallower than 25 m, before using them for the deep limit.
- **Pseudo-spherical:** opt-in; < 0.2 % up to sza 60, so it does not matter for the eta/gamma fit (sza 0-80) except
  at the highest sun zeniths (r_rs(0-) < 0.06 %).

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
