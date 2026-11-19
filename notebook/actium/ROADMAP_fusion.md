# Roadmap (proposal): multi-sensor fusion study, ACTIUM

*Proposal, 2026-11-19. Details the WP2/WP3/WP5 items of [`ROADMAP.md`](../../ROADMAP.md)
for the Amvrakikos Gulf.*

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
| Shared helpers: regridding, spectral harmonization, fusion statistics, habitat classes, S2 reader, Stumpf baseline | `notebook/actium/fusion_tools.py` | written |
| Hyperspectral fusion study | `notebook/actium/actium_fusion_hyper.ipynb` | runs end to end on the Arachtos delta (9 min); whole gulf not run |
| Sentinel-2 replication | `notebook/actium/actium_fusion_s2.ipynb` | runs end to end on the Arachtos delta; single-spectrum S2 retrieval blocked (see Phase B.0) |
| Products: depth, u, confidence, habitat (netCDF + GeoTIFF) | `data/actium/fusion/actium_fusion_*` | per run |

## Phases

### Phase 0: runs (end of November 2026)

- Fix the environment: the editable install of GRSshallowat in `py12` points to the old folder
  `insitu_app/GRSshallowat` (`pip install -e .` from this repository).
- Run `actium_fusion_hyper.ipynb` on the whole gulf (`AREA = None`; about 6 retrievals of
  ~5 min on 38 cores with `solver='lm'`, plus the joint fit of the 3 scenes).
- Run `actium_fusion_s2.ipynb` on the Arachtos delta, then on all the regions.
- Fill the summary tables of both notebooks.

### Phase A: hyperspectral fusion, results for the article (December 2026)

1. **Repeatability spectrum** (deep water, shallow flats) and outlier scenes; compare with the
   AERONET-OC uncertainty of hGRS (MAPD of Rrs(560) 12-18 %).
2. **Geometry of the fused spectrum.** The scenes differ in viewing angle (PRISMA ~2°, EnMAP
   22-27°) and azimuth: averaging spectra mixes their bidirectional and surface-transfer effects.
   Quantify with the forward model (Rrs at each scene geometry for typical IOPs, H and bottoms);
   if the difference exceeds the spread, normalize each scene to a common geometry before the
   statistics (ratio of modelled Rrs), or keep the joint fit as the physical fusion and the
   statistics only as uncertainty.
3. **Tide** between 2, 10 and 11 June: tide model in `invert_image_multi(tide=...)`; for the
   fused spectrum, tide-correct the retrieved depth with the mean tide of the valid scenes.
4. **Decision of the reference product** (fused median "σ spread" or joint fit), from the
   stations, the false bottoms in the clearly deep water and the medium-high area.
5. **Habitats**: third end-member (*Caulerpa*) and the separability test; then the ACTIUM site
   end-members (bottom reflectances of the campaign) and the photo-quadrats (13 stations) to
   label more than the 9 stations with a bottom type; confusion matrix and kappa.

Milestone: depth, uncertainty and habitat maps of the gulf from the three hyperspectral scenes,
with the repeatability spectrum as their error budget.

### Phase B: Sentinel-2 replication (December 2026 - January 2027)

**First results (Arachtos delta, 25 May - 25 June 2026, 19 November):**
- 16 dates of 34SDJ with tile cloud cover <= 30 %, 5 kept (67-95 % of the water valid), all of
  relative orbit R093. The dates of R136 (relative azimuth ~30 deg, near the specular direction)
  are glint-dominated (BRDFg ~0.12): tile cloud cover is not a usable date filter here.
- S2 (GRS) is brighter than the hyperspectral fusion (hGRS) convolved to its bands, over the
  clearly deep water: +30 % at 490 nm, +10 % at 560 nm, +44 % at 665 nm (+15, +5, +6 x 1e-4
  sr-1). Atmospheric correction or a change of the water between the periods: to resolve before
  any depth comparison.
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
   hyperspectral data, and the change of the water between the periods in the IOP sd.* `PixelInversion` needs more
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
   - IOPs interpolated from the deep-water neighbours (per pixel) instead of scene-wide bounds;
   - the true SRFs of S2A/B/C (GRSdriver) instead of Gaussian bands (B2 is 66 nm wide);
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

Move what the notebooks validated into GRSshallowat, with tests:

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
   statistics for the uncertainty and the QC.
2. Common band set of the fusion: the broadest sensor (PRISMA, as proposed) or a fixed 10 nm grid
   shared with other studies.
3. Acceptance criteria of the S2 replication (table of `actium_fusion_s2.ipynb`, section 7).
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
