# Roadmap (proposal): multi-sensor fusion study, ACTIUM

*Proposal, 2026-11-19; status updated 2026-12-09 (GRSshallowat 0.6.1), S2 rerun 2026-12-10, 0.6.2 and deep-neighbour IOPs 2026-12-12, turbidity factor, deep-water factor and 0.6.3 2026-12-13, habitat turbidity 2026-12-14, shallow-water form fitted on OSOAA (R4) 2026-12-19/20, 0.7.0 2026-12-20 and its S2 runs 2026-12-20/21. Details the WP2/WP3/WP5
items of [`ROADMAP.md`](../../ROADMAP.md) for the Amvrakikos Gulf.*

## Status (2026-12-13, GRSshallowat 0.6.3; R4 and 0.7.0 2026-12-20)

- **Phase 0: done (20 November).** Both notebooks were run on the whole gulf.
- **Phase A: milestone reached.** The reference product is **joint fit B**:
  - PRISMA (2 June) and EnMAP (10 and 11 June) fitted together, with a tide-corrected depth;
  - a flat offset per date and band errors whitened by `band_corr` (20 nm, 0.9);
  - rerun on hGRS 2.1.0 on 5 December, with the same results (`rerun_hgrs_v210.py`, products in
    `data/actium/fusion_v2.1.0`);
  - 9/10 shallow stations within 2u (median absolute error 0.60 m) and 0.6 % false bottoms in the
    clearly deep water, all of low confidence;
  - high / medium / low confidence: 66.3 / 57.0 / 36.7 km2;
  - habitats: 81 km2 dense seagrass, 49 km2 sparse seagrass, 24 km2 bare sediment.

  Still open: the geometry test (A.2), the site end-members and the photo-quadrats (A.5).
- **Phase B: started.** With the hyperspectral IOPs, S2 reproduces the hyperspectral depth to
  0.08 m and the habitats with kappa 0.67 (fused median, run of 20 November). With free IOPs, it
  sees almost no bottom. The black bottoms that S2 adds over deep water were analyzed on
  6 December (ROADMAP.md, section 3ter).

  **S2 rerun done (2026-12-09/10)**, `rerun_s2_offset.py`, details in ROADMAP.md section 3ter:
  - with an offset per date and the IOPs of joint fit B, the S2 depth matches B within
    0.06-0.08 m; the +0.21 m bias of 20 November is gone and the habitat kappa rises from 0.38
    to 0.58;
  - the offset itself changes little (false bottoms 22.8 -> 20.3 %, fitted offsets 1-5e-4 sr-1);
  - averaging the IOPs of the three hyperspectral dates makes dark false bottoms in the deep
    water (20 %), because each date splits the absorption between chl and CDOM differently;
  - with the IOPs of one date (EnMAP 06-11, same day as S2C; gaps from 06-10), the false bottoms
    fall to 6 %, all black and low (0.01 % read as deep): 93 % same deep/shallow class, station
    MdAE 0.10 m, 7 within 2u.

  ![S2 with the IOPs of joint fit B averaged over the dates or of EnMAP 06-11](../../docs/source/tutorials/actium_fig/s2_iops.png)

  *Top: confidence of joint fit B and of the S2 fused median (no offset, black bottoms read as
  deep) with the IOPs of B averaged over the three dates (18 % false bottoms, stations 0.27 m) or
  of EnMAP 06-11 (0.17 %, 0.11 m). Bottom: chl, ag440 and bbp550 of each date of B and their
  geometric mean over the clearly deep water: the mean matches no date. Figure:
  `scripts/roadmap_2026-12/make_figures.py s2_iops` (roadmap 2027, Fig. 5).*

  - a fixed gain instead of the offset (S2C / EnMAP 06-11 per band, or flat 0.90; 2026-12-10)
    removes more false bottoms (0.7 % with the offset) but turns them into dark, partly
    medium-confidence bottoms without the offset, and degrades the stations (MdAE 0.10 ->
    0.37-0.45 m): not adopted. Without a gain the offset is not needed either (control: 0.17 %
    false bottoms with black read as deep, MdAE 0.11 m).

  Next: S2 still finds less shallow water than B (about 100 against 160 km2; 15 % of it black
  bottoms); the S2/hyperspectral level difference is spectral and goes back to the processors
  (hGRS, GRS).

  - IOPs from the optically deep neighbours (2026-12-12), for the S2 dates without a
    hyperspectral scene: **not a substitute** for the IOPs of a hyperspectral date (fused median,
    no offset; false bottoms with the black bottoms read as deep):
    - EnMAP 06-11 IOPs of the clearly deep water, interpolated (control): 0.09 % false bottoms,
      but the water over the flats is more turbid than in the deep gulf, so the depth is biased
      +0.13 m against B, stations MdAE 0.24 m (0.11 m with the local IOPs), kappa 0.47;
    - S2 IOPs of the clearly deep water: with five bands the fit without bottom puts the
      absorption on chl (22.5) instead of CDOM (EnMAP: chl 0.01, ag440 0.31): 6.3 % false
      bottoms, kappa 0.29;
    - without bathymetry, the S2 "optically deep" pixels include the flats: 50 % false bottoms.
  - Turbidity factor (2026-12-13): the IOPs of a hyperspectral date (or of its deep neighbours)
    times one factor k per pixel, common to the three IOPs, profiled over log10 k from -0.5 to
    1.25 and refitted (ROADMAP section 3ter):
    - over the deep water k is well determined (log10 sd 0.09) and right (-0.06 against the
      06-11 IOPs, +0.23 for the clearer 06-02 water). It removes the false and black bottoms
      with every partition: PRISMA 06-02 (4-19 days from the S2 dates) goes from 30 to 1 %
      false bottoms, same class 65 -> 95 %, kappa 0.26 -> 0.56, stations 0.36 -> 0.27 m;
    - over the shallows k is not determined by the 5 bands: it goes to the lower edge of the
      grid (log10 -0.5), even with the 06-11 IOPs at each pixel (bias -0.04 -> +0.04 m,
      stations 0.11 -> 0.13 m). With the deep-neighbour IOPs it does not bring back the turbid
      water of the flats: bias +0.14 m, stations 0.23 m;
    - bbp550 free with chl and ag440 of the deep neighbours: no better (stations 0.28 m, 3-12 %
      false bottoms).

  - Deep-water factor (2026-12-13): k kept where the fit with k calls the water optically deep
    (where it is determined), spread to the shallows like the deep-neighbour IOPs, times the
    partition of the pixel (ROADMAP section 3ter):
    - with another date (PRISMA 06-02) the maps follow B: spread log10 k +0.21 over the
      shallows, ag440 and bbp550 there within 0.1 log10 of 06-11, bias -0.03 m, MdAD 0.09 m,
      96 % same class, 0.8 % false bottoms (30 % without k);
    - no bathymetry needed: the optically deep pixels of the fit give the same k;
    - the stations get worse (0.48 m over 5, against 0.27 m with k per pixel): the shallowest
      (0.7-0.9 m) come out 0.4-0.5 m too shallow, as the 06-02 partition scaled up attenuates
      too much there; with the same-day partition, 0.15 m (0.11 m without k);
    - the turbid flats are not corrected (k about 1 there with the deep-neighbour IOPs).

  - Habitat turbidity (2026-12-14): seagrass traps sediment, so less turbid water over the
    meadows; one factor on bbp550 per habitat class and depth bin of joint fit B, on top of k_d,
    fitted per group over the whole image (ROADMAP section 3ter):
    - the factor of a group is determined, unlike k per pixel;
    - with PRISMA 06-02 x k_d no habitat difference (log10 f -0.09 to +0.18); the shallowest
      stations a little less shallow (0.48 -> 0.42 m over 5), still the partition error;
    - with the deep-neighbour IOPs the expected direction, weakly: more particles over bare and
      sparse flats (x1.7) than over dense seagrass (x1.1); bias +0.13 -> +0.09 m, MdAD 0.21 ->
      0.17 m, stations unchanged (0.22 m); shallow cost curves at 0-1 m;
    - not adopted as a fitted correction: needs the depth-only control, a habitat source
      independent of B and in situ calibration (SPM, turbidity per habitat at equal depth, wind).

  Next: S2 still finds less shallow water than B. Proposed for the dates without a hyperspectral
  scene: the partition of the closest hyperspectral date times the k of the optically deep water,
  spread; then the S2 time series, scored on the dates with a hyperspectral scene, and the
  partition from OLCI on the same day for the shallowest bottoms.
- **Shallow-water form fitted on OSOAA (R4, 2026-12-19/20, `rerun_osoaa2026.py`).** Joint fit B
  rerun with `shallow='osoaa2026'` and `transfer='osoaa_eued'` (form F4 of the OSOAA study,
  released as an option in GRSshallowat 0.7.0; runs at 7274265, same results), same inputs and
  setup as B; products in `data/actium/fusion_osoaa2026`:

  | Run | Stations within 2u | MdAE / bias (m) | False bottoms (clear) | Habitat kappa vs B |
  |---|---|---|---|---|
  | B (Lee 1999) | 9/10 | 0.60 / +0.14 | 0.58 % | - |
  | F4, share 0.85 | 8/10 | 0.38 / -0.38 | 1.25 % | 0.65 |
  | F4, share 0.3 | 7/10 | 0.31 / +0.01 | 1.13 % | 0.58 |
  | F4, share from Chl | 7/10 | 0.44 / -0.44 | 1.26 % | 0.64 |

  - With the share from Chl (the default of the form), the share of the mineral particles is
    0.73-0.97 in turbid water and 0-0.43 in clear water; its depths are those of the share 0.85
    within 0.03 m.
  - The depth difference F4 - B split by turbidity and habitat (`split_turbidity_habitat.csv`):
    within 0.1 m (median) in most classes; F4 shallower over the deeper dense seagrass
    (b_bp(550) 0.01-0.02 of B, B at 3.7 m: -0.27 m with the share from Chl); the share 0.3 deeper
    in turbid water (b_bp(550) > 0.08: +0.12 to +0.17 m) and over bare sediment, with the habitat
    agreement there down to 47-48 %.
  - The stations do not decide: the misses are on the flats, where the canopy may set the depth.
    The maps keep B (Lee 1999); the decision on the default waits for the canopy height or stations
    away from dense seagrass (ACTIUM article, Sect. on F4 maps; Overleaf roadmap, R4).
  - **Sentinel-2 (2026-12-20, `rerun_s2_osoaa2026.py`).** The adopted S2 configuration (fused
    median of 06-06 S2B, 06-13 S2A, 06-21 S2C; IOPs of EnMAP 06-11, gaps from 06-10; no offset),
    run from pinned code (GRSshallowat v0.7.0 = a86024e, invRrs 01c3f63, both recorded in the
    `setup` attribute of each product); products and `scores.csv` in `data/actium/fusion_s2/osoaa2026`.
    The control `lee_check` reproduces `offset_v2.1.0/retrieval_s2_fused_B0611f0610iops.nc`
    (depth within 1e-6 m, chi2 identical, same NaN pattern). Against B, black and bright bottoms
    as low:

    | S2 run | IOPs of | Stations within 2u | MdAE / bias (m) | False bottoms (clear) | Same deep/shallow as B |
    |---|---|---|---|---|---|
    | `lee_check` (Lee 1999) | B | 7/7 | 0.11 / +0.01 | 5.3 % | 93.4 % |
    | `F4chl_Biops` | B | 5/7 | 0.39 / -0.39 | 7.7 % | 92.2 % |
    | `F4chl` | F4 joint fit, share from Chl | 5/7 | 0.48 / -0.48 | 7.7 % | 90.9 % |
    | `F4s085` | F4 joint fit, share 0.85 | 4/7 | 0.51 / -0.51 | 7.4 % | 91.3 % |

    F4 agrees no better with its own hyperspectral fit (90.4-90.8 % same deep/shallow) than with
    B: the S2 maps keep Lee 1999 as well.
  - **High chi2 of the F4 S2 runs (checked 2026-12-21).** Lee never exceeds chi2 78; F4 does at
    205 (`F4chl_Biops`), 60 (`F4chl`) and 30 (`F4s085`) of about 470,000 water pixels (the 99th
    percentile stays at 6.5-7.5 in all four runs), with almost no overlap between runs. Two
    populations, both from the fixed IOPs, not from the S2 data:
    - `F4chl_Biops`: very turbid, very shallow edge pixels (fixed IOPs of B: Chl 6.7, ag440 3.5,
      bbp550 0.65, medians); 179 of 203 at the depth floor 0.1 m, black bottom. F4 cannot get
      down to the observed Rrs with IOPs fitted with Lee. Lee also fits them poorly (median chi2
      14): expected for the run of the model alone.
    - `F4chl`, `F4s085`: ag440 of the F4 joint fit at its upper bound (5 m-1) at two thirds of
      them; S2 classes them optically deep and cannot fit (median chi2 250-340), where Lee finds
      them shallow and fits (0.6) and the EnMAP F4 fit fits too (0.8): the hyperspectral F4 fit
      probably put the bottom signal into CDOM. Only 39 of the ~4,400 pixels with ag440 at the
      bound in the F4 joint fit end up with a high chi2.

    Too few to change the scores. If F4 is ever adopted: treat the IOPs at a bound of the source
    fit as gaps, or widen the ag440 bound of the joint fit.
- **Phase D: mostly done in 0.6.0.** That release added:
  - the `fusion` module, including `repeatability_sigma` for `sigma_band`;
  - `Bands.from_srf` and `load_srf`;
  - `open_grs_l2a`.

  Habitat classes as an L2B output are still to do (WP6).
- **Documentation:** the results are on Read the Docs as the case study `tutorials/actium`
  (0.6.1, figures by `presentation/make_figures_docs.py`). The fusion section and the first S2
  part come from the 20 November runs. 0.6.2 (2026-12-12) added the S2 rerun of 9-10 December
  with the IOPs of joint fit B: the S2 IOP figure (`actium_fig/s2_iops.png`, by
  `scripts/roadmap_2026-12/make_figures.py s2_iops`) and a table against B, with the black
  bottoms read as deep (IOPs of EnMAP 06-11: 0.17 % false bottoms, station MdAE 0.11 m). 0.6.3
  (2026-12-13) added the S2 dates without a hyperspectral scene: a subsection and a table against
  B for the IOPs of the deep neighbours, the turbidity factor per pixel and the factor of the
  optically deep water (PRISMA 06-02 x k_d: 0.78 % false bottoms, depth within 0.09 m of B, the
  shallowest stations 0.4-0.5 m too shallow).
- **Meeting deck (2026-12-13):** `presentation/actium_meeting_2026-12.pptx` (20 slides, built by
  `presentation/make_presentation_meeting.py`, helpers in `presentation/deck_tools.py`) for the
  partners' meeting: results to date, open problems, options and questions. The S2 figure
  without a hyperspectral scene is `scripts/roadmap_2026-12/make_figures.py s2_no_hyper`.

## Goal

Answer three questions of the ACTIUM article and of the operational chain:

1. **Reproducibility of the L2A Rrs.** How much do the hGRS Rrs of PRISMA (2 June 2026) and EnMAP
   (10 and 11 June 2026) differ, per band, over the deep water and over the bottom? This spread
   is the empirical uncertainty that the retrieval needs (WP0.3).
2. **Value of the fusion.** Does a fused Rrs (median or mean of the scenes) give better depth and
   habitat maps than one scene, or than the joint fit of the scenes (`invert_image_multi`)?
3. **Sentinel-2 replication.** Can the GRS L2A of Sentinel-2 in the bucket `grstbx-s3`
   (34SDJ/34SEJ, 2026) reproduce the hyperspectral maps? If so, the 10 m / 5-day archive gives
   the time series of the meadows; if not, where it breaks (bands, IOPs, atmospheric correction).

## Deliverables

| Item | File | State |
|---|---|---|
| Shared helpers: regridding, spectral harmonization, fusion statistics, habitat classes, S2 reader, Stumpf baseline | `notebook/actium/fusion_tools.py` | written; generic parts moved to `GRSshallowat.fusion` (0.6.0) |
| Hyperspectral fusion study | `notebook/actium/actium_fusion_hyper.ipynb` | whole gulf run (20 Nov); joint fit B rerun on hGRS 2.1.0 by `rerun_hgrs_v210.py` (5 Dec) |
| Sentinel-2 replication | `notebook/actium/actium_fusion_s2.ipynb` | whole gulf run (20 Nov) with the hyperspectral IOPs (B.0 done); rerun with the offset per date and the IOPs of joint fit B by `rerun_s2_offset.py` (9-10 Dec, `fusion_s2/offset_v2.1.0`) |
| Products: depth, u, confidence, habitat (netCDF + GeoTIFF) | `data/actium/fusion/actium_fusion_*`, `data/actium/fusion_v2.1.0` | per run |
| Meeting deck, December 2026 | `presentation/make_presentation_meeting.py` -> `actium_meeting_2026-12.pptx` (not in git) | built 13 Dec |
| Joint fit B with the form fitted on OSOAA (R4) | `notebook/actium/rerun_osoaa2026.py` | 4 runs (19-20 Dec, `fusion_osoaa2026`), split by turbidity and habitat |
| Sentinel-2 with the form fitted on OSOAA (R4) | `notebook/actium/rerun_s2_osoaa2026.py` | 4 runs (20 Dec, `fusion_s2/osoaa2026`), pinned v0.7.0; products checked 21 Dec |
| Case study for the docs | `docs/source/tutorials/actium.rst`, figures by `presentation/make_figures_docs.py` | on Read the Docs (0.6.1; S2 rerun in 0.6.2; S2 dates without hyperspectral in 0.6.3) |

## Phases

### Phase 0: runs (end of November 2026), done 20 November

- Fix the environment: the editable install of GRSshallowat in `py12` points to the old folder
  `insitu_app/GRSshallowat` (`pip install -e .` from this repository).
- Run `actium_fusion_hyper.ipynb` on the whole gulf (`AREA = None`; about 6 retrievals of
  ~5 min on 38 cores with `solver='lm'`, plus the joint fit of the 3 scenes).
- Run `actium_fusion_s2.ipynb` on the Arachtos delta, then on all the regions.
- Fill the summary tables of both notebooks.

### Phase A: hyperspectral fusion, results for the article (December 2026)

1. **Repeatability spectrum** (deep water, shallow flats) and outlier scenes; compare with the
   AERONET-OC uncertainty of hGRS (MAPD of Rrs(560) 12-18 %). *Done: band offsets of
   3-4e-4 sr-1 over the deep water, `fusion.repeatability_sigma`.*
2. **Geometry of the fused spectrum.** The scenes differ in viewing angle (PRISMA ~2°, EnMAP
   22-27°) and azimuth: averaging spectra mixes their bidirectional and surface-transfer effects.
   Quantify with the forward model (Rrs at each scene geometry for typical IOPs, H and bottoms);
   if the difference exceeds the spread, normalize each scene to a common geometry before the
   statistics (ratio of modelled Rrs), or keep the joint fit as the physical fusion and the
   statistics only as uncertainty.
3. **Tide** between 2, 10 and 11 June: tide model in `invert_image_multi(tide=...)`; for the
   fused spectrum, tide-correct the retrieved depth with the mean tide of the valid scenes.
   *Done for the joint fit (tide per date).*
4. **Decision of the reference product** (fused median "σ spread" or joint fit), from the
   stations, the false bottoms in the clearly deep water and the medium-high area. *Decided:
   joint fit B (123 km2 medium-high against 78 km2 for the fused median with the spread).*
5. **Habitats**: third end-member (*Caulerpa*) and the separability test; then the ACTIUM site
   end-members (bottom reflectances of the campaign) and the photo-quadrats (13 stations) to
   label more than the 9 stations with a bottom type; confusion matrix and kappa. *Third
   end-member done (< 1 km2 of macroalgae, separable down to about 3 m); site end-members and
   photo-quadrats open.*

Milestone: depth, uncertainty and habitat maps of the gulf from the three hyperspectral scenes,
with the repeatability spectrum as their error budget.

### Phase B: Sentinel-2 replication (December 2026 - January 2027)

**First results (Arachtos delta, 25 May - 25 June 2026, 19 November):**
- 16 dates of 34SDJ with tile cloud cover <= 30 %, 5 kept (67-95 % of the water valid), all of
  relative orbit R093. The dates of R136 (relative azimuth ~30 deg, near the specular direction)
  are glint-dominated (BRDFg ~0.12): tile cloud cover is not a usable date filter here.
- S2 (GRS) is brighter than the hyperspectral fusion (hGRS) convolved to its bands, over the
  clearly deep water: +30 % at 490 nm, +10 % at 560 nm, +44 % at 665 nm. **Investigated
  (19 November 2026):** it comes from the reference, not from S2.
  - Same day (S2C and EnMAP, 11 June, 50 min apart, 17 700 water pixels): S2 / EnMAP = 0.94,
    0.92, 0.93, 0.90 at 492, 560, 665, 705 nm (r = 0.99 at 560 nm): S2 is 6-10 % darker, not
    brighter. Only B1 (443 nm, 60 m) is high, +21 % here and +16 to +35 x 1e-4 sr-1 against every
    hyperspectral scene: to de-weight or drop in the retrieval.
  - The three hyperspectral scenes differ as much: over the same deep pixels EnMAP 10 June is
    1.3-2x brighter than PRISMA 2 June and EnMAP 11 June (65 / 45 / 50 x 1e-4 sr-1 at 492 nm). The
    fused median is pulled down by PRISMA, from which a flat SWIR baseline (glint residual,
    1.8 x 1e-3 sr-1 here) is subtracted: S2 is 1.4-2.3x brighter than PRISMA one day apart, and
    1.0-1.2x at 492-560 nm with the baseline added back (but 0.5-0.7x at 665-705 nm: the
    residual is not flat).
  - Both processors leave about 1e-3 sr-1 where the water is black (deep water, 11 June): S2
    Rrs(865) 1.0-1.2 and Rrs(1610) 0.5-0.6 x 1e-3, EnMAP Rrs(1000-1100) 0.9-1.4 x 1e-3, uniform
    with the distance to land (0.3 to 8 km): not adjacency, a scene-wide residual (glint, sky
    reflection or aerosol). Only PRISMA is corrected for it in the study.
  - Tested in `actium_fusion_s2.ipynb` (section 3b, flat NIR/SWIR baseline removed from every
    sensor, 3x3 smoothing): it makes the agreement worse. Same day, S2 / EnMAP goes from 0.94,
    0.92, 0.93, 0.90 (raw, nearly constant: a gain difference, not an offset) to 1.06, 1.00, 1.17,
    1.14 at 492-705 nm, and the EnMAP red turns negative over the deep water: the residuals of the
    sensors differ (EnMAP 1000-1100 nm ~1e-3, S2 1610 nm 0.1-0.3e-3 sr-1) and are not flat. Raw
    PRISMA is within 4-18 % of S2C one day apart (492-665 nm); with the baseline removed, S2 is
    1.4-1.8x brighter. **The flat baseline removed from PRISMA in `actium_fusion_hyper.ipynb` is
    what makes PRISMA and the fused median too dark**. Dropping it (whole gulf, 20 Nov 2026) raises
    the false bottoms in the clearly deep water: PRISMA 43 → 81 %, fused median 8 → 51 %, σ spread
    0 → 7 %. Kept (`PRISMA_GLINT_BASE = True`) until the residual is handled in the fit (free
    additive term per scene, or in σ); the no-baseline caches are in
    `data/actium/fusion*/no_prisma_glintbase/`.
  - S2 retrievals now with `SWIR_BASELINE = False` and B1 down-weighted (`B1_SIGMA` 3e-3 sr-1).
    Fused median with the hyperspectral IOPs (Arachtos): depth MdAD 0.09 m to the hyperspectral
    depth (0.17 m before), 92 % same deep/shallow class, 0.2 % false bottoms, 6 shallow stations
    retrieved (4 before), MdAE 0.29 m, 5 within 2u. The joint fit of the S2 dates loses with B1
    down-weighted (1 530 medium-high pixels against 4 400, no station): B1 carried part of the
    IOP information of the joint fit.
- Joint fit of the 5 dates: no false bottom in the clearly deep water, depth within 0.24 m
  (median absolute difference) of the hyperspectral fusion where both are medium-high
  confidence, but 3x less shallow area (5.9 against 18.4 km2) and only 2 stations retrieved.
- Stumpf, calibrated on the hyperspectral depths: median absolute difference 0.83 m.

0. **Prerequisite (package): fewer parameters for one spectrum.** *Done 19 November 2026:
   `PixelInversion(fixed_iops=...)`, maps per pixel in `invert_image`. In the S2 notebook with the
   IOPs of the hyperspectral fusion (parameters chl, a_g(440), b_bp(550) passed as they are; the
   model is computed on 1 nm and only the reflectance is band-integrated), Arachtos: depth within
   0.12-0.13 m (median absolute difference) of the hyperspectral fusion on 9-11 thousand
   medium-high pixels, 88-89 % same deep/shallow class, < 0.2 % false bottoms, habitat kappa
   0.53-0.58, 3-4 shallow stations (MdAE 0.33 m). The joint S2 fit finds very different IOPs
   (chl x21, a_g / 6, b_bp x1.9 in the median): IOPs and depth trade off with 5 bands.
   Uncertainty of the fixed IOPs propagated into the depth (`fixed_iops_sd`, first order, capped
   at the bounds range / sqrt(12)): median depth sd 0.10 -> 0.45 m at 0-1 m, 0.20 -> 0.27 m at
   1-2 m; medium-high pixels 12 694 -> 10 685. The hyperspectral Chl-a is unconstrained over the
   shallow bottom (median log10 sd 254, capped at 1.15): the first-order propagation is only
   indicative there. Next: IOPs from the deep-water neighbours for the dates without
   hyperspectral data (*tested 2026-12-12: not sufficient; turbidity factor 2026-12-13: removes the false bottoms, not the bias over the flats; factor of the deep water spread: maps right, shallowest stations 0.4-0.5 m too shallow; habitat factor on bbp550 2026-12-14: weak, bias over the turbid flats +0.13 -> +0.09 m; see the status*), and the change of the water between the periods in the IOP sd.* `PixelInversion` needs more
   valid bands than parameters; with 3 IOPs, the depth and 2 fractions it has 6 for the 5 S2
   bands, so one date or the fused median cannot be inverted at all. Add IOPs fixed per pixel
   (from the deep-water neighbours or the multi-date fit) or tied to one parameter (turbidity,
   with Chl and a_g from the OWT), as foreseen in ROADMAP WP2.
1. Campaign window (25 May - 25 June 2026): QC of the dates, multi-date statistics, consistency
   with the hyperspectral fusion convolved to the S2 bands (bias per band).
2. Strategies: joint fit of up to 8 dates (runs now), then one date and the fused median with
   the IOPs fixed (after B.0), and the Stumpf baseline; verdict table of the notebook (bias,
   MdAD on 0-3 m, deep/shallow agreement, false bottoms, stations, habitat kappa).
3. If the verdict is positive at 30 m, repeat at 20 m (`RES20 = True`), and at 10 m with B2-B4
   only.
4. Improvements to test in order of expected gain:
   - *done (2026-12-10)*: offset per date (small effect); IOPs of one hyperspectral date, not
     their mean over dates (false bottoms 20 -> 6 %); fixed gain (fewer false bottoms, worse
     stations: not adopted);
   - IOPs interpolated from the deep-water neighbours (per pixel) instead of scene-wide bounds;
   - the true SRFs of S2A/B/C (GRSdriver) instead of Gaussian bands (B2 is 66 nm wide)
     (*available since 0.6.0*: `Bands.from_srf`);
   - the tide per date;
   - date selection by the agreement of each date with the joint fit (`chi2_date`).

Milestone: a documented answer to "can S2 replicate the hyperspectral study", with the depth
range and the habitats where it holds.

### Phase C: time series and second site (February - April 2027)

1. GRS processing of the 34SDJ archive 2016-2025 into the bucket (the bucket holds 2026 only),
   STAC catalogue rebuilt.
2. Seasonal multi-date fusions (median per season and year), with the S2 strategy retained in
   Phase B; persistence of the vegetated bottom, change of the meadow extent.
3. Replication on the **Thau lagoon** (31TEJ already in the bucket; EnMAP 2025-2026; in situ
   TriOS, AC-S, 2020 bottom library, isobaths of 2009).

Milestone: S2 time series of the meadows of Amvrakikos, and the method tested on a second site.

### Phase D: from notebooks to the package (in parallel, from January 2027)

Move what the notebooks validated into GRSshallowat, with tests (*done in 0.6.0 except the
habitat classes*):

- `GRSshallowat.fusion`: `band_matrix`, `harmonize`, `fusion_stats`, `repeatability`
  (independent of ACTIUM);
- `Bands.from_srf(wl, srf)`: band integration on tabulated responses (S2, Landsat);
- a reader of the GRS L2A (`sza`, `vza`, `raa` → `azi`, `mask`), next to `open_hgrs_enmap`;
- a per-band uncertainty input of `invert_image` from the repeatability spectrum (WP0.3);
- habitat classes as an output of the L2B module (WP6).

## Decisions to take

1. Reference of the multi-scene information: **joint fit** (physically consistent: one depth,
   IOPs per date, own geometry and bands per scene) or **fused spectrum** (simpler, robust to an
   outlier scene, but mixes the geometries). Proposed: joint fit for the maps, fusion
   statistics for the uncertainty and the QC. *Adopted: joint fit B is the reference product.*
2. Common band set of the fusion: the broadest sensor (PRISMA, as proposed) or a fixed 10 nm grid
   shared with other studies.
3. Acceptance criteria of the S2 replication (table of `actium_fusion_s2.ipynb`, section 7).
   Proposed (2026-12-10): S2 IOPs fixed to the closest hyperspectral date, never averaged over
   dates; no gain, no offset needed; S2 black bottoms read as deep over the gulf. The IOPs of
   the deep neighbours alone are not enough for the dates without a hyperspectral scene
   (2026-12-12); a turbidity factor per pixel on the IOPs of another date removes their false
   bottoms but not the bias over the flats (2026-12-13); proposed: the partition of the closest
   hyperspectral date times the factor of the optically deep water, spread (maps right, <1 %
   false bottoms, stations 0.48 m; 2026-12-13). A factor on the particles per habitat class
   (2026-12-14) is only weakly supported by the S2 spectra: kept for in situ calibration, not
   fitted.
4. Priority of the S2 archive processing (Phase C) against the ACTIUM article schedule.

## Risks

- **Geometry and BRDF** in the fused spectrum (Phase A.2).
- **Atmospheric correction differences** between hGRS (PRISMA/EnMAP) and GRS (S2): a bias of
  1e-4 sr-1 in the blue-green maps into the depth at 3-10 m; section 3 of the S2 notebook
  measures it.
- **Water changes** between dates (river plume of the Arachtos): handled by the joint fit, not
  by the fused spectrum (the spread then grows, the pixel is down-weighted).
- **Few labelled stations** for the habitats: photo-quadrats needed.
- **S2 underdetermination**: 5 bands; the joint fit and the IOP constraints are the levers.
