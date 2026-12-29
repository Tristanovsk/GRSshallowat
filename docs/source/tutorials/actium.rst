.. _actium:

Case study: depth and seagrass of the Amvrakikos Gulf (ACTIUM²) from PRISMA, EnMAP and Sentinel-2
=================================================================================================

*Status of 8 December 2026, GRSshallowat 0.6.0, hGRS 2.1.0, GRS 3.1.x, invRrs 1.6.0.*

This page shows GRSshallowat on real images: the bathymetry, its uncertainty and
the benthic habitats of a whole gulf, retrieved from three hyperspectral scenes
(PRISMA and two EnMAP) and replicated with Sentinel-2. It summarizes the
notebooks of ``notebook/actium`` in the repository, which hold the full analysis.
The satellite and field data are not distributed with the package.

The site and the data
---------------------

ACTIUM² (*Ambracian Coastal-waTer Inversion for
Underwater Meadows Mapping*; PNTS 2026, PI S. Oiry, Nantes Université / ISOMer,
with Magellium, CNR Trieste and FORTH) maps the seagrass meadows
(*Zostera noltei*, *Cymodocea nodosa*) of the Amvrakikos Gulf, a semi-enclosed
bay of about 405 km² in north-western Greece. Its waters range from clear to
turbid (plumes of the Louros and Arachthos rivers, CDOM from the lagoons), and
no reliable map of the meadows existed.

- **Field campaign, 9-11 June 2026**: 34 stations, with depths of 0.7-2.3 m on
  seagrass and sand and 17-20 m in deep water, bottom type, photo-quadrats, IOP
  filters, and above-water :math:`R_{rs}` (Optosky).
- **Hyperspectral images**: PRISMA on 2 June and EnMAP on 10 and 11 June 2026,
  atmospherically corrected by hGRS 2.1.0 (L2A :math:`R_{rs}(0^+)`), on the 30 m
  EnMAP grid. Bands from 432 to 720 nm are used.
- **Sentinel-2**: GRS L2A of S2A, S2B and S2C (tiles 34SDJ and 34SEJ); three
  dates pass the glint and coverage selection (6, 13 and 21 June).
- **EMODnet** bathymetry (about 115 m) only defines the *clearly deep water*
  (deeper than 20 m and more than 1 km from the 10 m isobath), where any bottom
  retrieved is a false bottom. It is too coarse to validate depths: it is off by
  1-10 m at the stations.

.. figure:: actium_fig/scenes.png
   :width: 100%

   EnMAP (10 June) and PRISMA (2 June) over the gulf, EMODnet with the clearly
   deep water (cyan), the three regions of the study and the stations.

Workflow
--------

1. **Read the L2A** with its geometry and spectral responses:
   :func:`~GRSshallowat.image.open_hgrs_enmap` (angles and FWHM from the EnMAP
   METADATA.XML, hGRS water and cloud masks) and
   :func:`~GRSshallowat.image.open_grs_l2a` (Sentinel-2, tabulated responses).
   PRISMA takes its FWHM from the L1 and its angles from the L2C product.
2. **Remove the band-to-band offset** of each L2A: the median residual of
   forced-deep fits over the deep water, high-pass filtered (a few
   10\ :sup:`-4` sr\ :sup:`-1`, stable over the scene and with the hGRS
   version).
3. **Fit the three hyperspectral dates together**
   (:func:`~GRSshallowat.image.invert_image_multi`): one depth (corrected for
   the tide of each date) and one bottom (sand and *Zostera* end-members) per
   pixel, IOPs and a flat :math:`R_{rs}` offset per date, band errors correlated
   over 20 nm and whitened (``band_corr``), PRISMA band noise in ``sigma_band``.
4. **Classify** each pixel: best-estimate depth, uncertainty
   :math:`u` (the Jacobian standard deviation plus a systematic term of
   0.3 m + 20 %), and a confidence class from :math:`u`, :math:`\chi^2_\nu` and
   the quality flags (:mod:`GRSshallowat.flags`: ``weak_date``,
   ``black_bottom``, ``bright_bottom``); habitat classes from the bottom
   fractions.
5. **Sentinel-2**: the same model with the IOPs fixed to those of the
   hyperspectral retrieval of the closest date and their uncertainty propagated
   (``fixed_iops``, ``fixed_iops_sd``): five bands cannot constrain the depth,
   the bottom and the IOPs together.

.. code-block:: python

   import GRSshallowat as sw
   from GRSshallowat.image import Bands, invert_image_multi

   # scenes: {'PRISMA 06-02': ds_prisma, 'EnMAP 06-10': ds_enmap10, 'EnMAP 06-11': ds_enmap11},
   # on the same grid, Rrs(wl, y, x) with sza, vza, azi and fwhm, band offset removed
   em = sw.load_bottom().reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri'])
   bands = [Bands(d.wl.values, d.fwhm.values, step=4.) for d in scenes.values()]
   date_kw = [{'band_corr': (20., 0.9), 'sigma_band': prisma_noise},   # PRISMA
              {'band_corr': (20., 0.9)}, {'band_corr': (20., 0.9)}]     # EnMAP
   res = invert_image_multi(list(scenes.values()), em, names=list(scenes), bands=bands,
                            date_kw=date_kw, offset=True, deep_margin=0., n_jobs=32,
                            backend='threads')

The whole gulf (about 400 000 water pixels per scene) takes 27 minutes on
32 cores with the compiled solver.

Depth and confidence from the hyperspectral scenes
--------------------------------------------------

.. figure:: actium_fig/actium_jointB.png
   :width: 100%

   Joint fit of PRISMA and EnMAP (hGRS 2.1.0): depth of medium and high
   confidence, uncertainty :math:`u`, confidence class and habitat class.
   Crosses: stations with a field depth.

- The confident depths cover the northern flats and lagoons, the seagrass
  habitat: 66 km² of high confidence (median depth below 1 m) and 57 km² of
  medium confidence. The open gulf is optically deep (417 km²), and 37 km² are of
  low confidence: a bottom may be seen there, but its depth is not reliable.
- False bottoms in the clearly deep water: 0.6 %, all of low confidence.
- 9 of the 10 shallow stations are within :math:`2u` of their field depth, with a
  median absolute error of 0.60 m.

.. list-table:: Stations with a field depth (joint fit, hGRS 2.1.0)
   :header-rows: 1
   :widths: 14 14 14 14 18 14

   * - Station
     - Field (m)
     - :math:`H` (m)
     - :math:`u` (m)
     - Confidence
     - Within :math:`2u`
   * - AW2
     - 1.0
     - 0.35
     - 0.38
     - high
     - yes
   * - AW3
     - 0.9
     - 0.35
     - 0.38
     - high
     - yes
   * - AW4
     - 0.9
     - 1.06
     - 0.67
     - medium
     - yes
   * - AW6
     - 1.1
     - 0.46
     - 0.33
     - high
     - yes
   * - KE6, KE7
     - 0.7, 0.8
     - 0.91
     - 0.77
     - medium
     - yes
   * - AR1
     - 1.7
     - 2.14
     - 0.85
     - medium
     - yes
   * - AR2a, AR2b
     - 1.4
     - 2.08
     - 0.82
     - low
     - yes
   * - AW5
     - 2.3
     - 0.21
     - 0.31
     - high
     - no
   * - AW1
     - 20.0
     - 4.53
     - 3.66
     - low
     - no
   * - DW1
     - 16.7
     - deep
     -
     - optically deep
     -

The two misses are understood:

- **AW5** is very likely a position mismatch. All three dates see a bright,
  very shallow bottom at the recorded position. The Optosky spectrum of the
  station matches pixels 700-800 m to the south, and a depth of 2.1-2.4 m is
  first reached 270-300 m south of the position.
- **AW1** is a *black-bottom* solution: the fit darkens a turbid column with a
  bottom whose fractions are all zero. Such pixels are flagged
  ``black_bottom`` (2.3 % of the shallow water) and kept at low confidence.
  Reading them as optically deep would fix AW1 but would lose the real dark
  bottom of AR2.

Habitats
--------

The bottom fractions, normalized to their sum, give four classes: bare
sediment, sparse seagrass (cover of 0.3-0.6), dense seagrass (above 0.6) and
macroalgae (with a third end-member). On the joint fit, 81 km² of dense and
49 km² of sparse seagrass and 24 km² of bare sediment are mapped on the
northern flats. A third end-member (*Caulerpa*) maps less than 1 km² of
macroalgae. Against the noise of the fused reflectance, *Zostera* and
*Caulerpa* remain separable down to about 3 m (2 m with one scene).

.. figure:: actium_fig/fusion_habitats.png
   :width: 100%

   Habitat classes from the bottom fractions: EnMAP 10 June, PRISMA 2 June,
   fused median with the scene spread, joint fit, and the fused median with three
   end-members (run of 20 November, hGRS 2.0).

The habitat classes still need a validation with the photo-quadrats: only nine
stations carry a bottom type on the field sheet.

Fusion or joint fit?
--------------------

Two ways of using several scenes were compared (run of 20 November): fusing
them into one spectrum per pixel, or fitting them jointly.

- **Fused median.** It has fewer false bottoms than any single scene (8 %,
  against 11-43 %). With the spread between the scenes added to the
  uncertainty of each band (:func:`~GRSshallowat.fusion.repeatability_sigma`),
  no false bottom is left and the station error is the lowest (0.40 m), but the
  confident area shrinks.
- **Joint fit.** It needs consistent scenes. With the flat offset per date and
  the correlated band errors (0.6.0), it keeps a much larger confident area
  (123 km² of medium and high confidence, against 78 km² for the fused median
  with the spread) for 0.6 % of false bottoms, and it is the reference product.

.. figure:: actium_fig/fusion_depth_confidence.png
   :width: 100%

   Depth (top) and confidence (bottom): EnMAP 10 June alone, fused median, fused
   median with the scene spread in :math:`\sigma`, joint fit of the three scenes
   (run of 20 November, before the offset per date and ``band_corr``).

The scene-to-scene band offsets of the L2A over the deep water
(3-4 × 10\ :sup:`-4` sr\ :sup:`-1`) are the empirical floor of the
:math:`R_{rs}` uncertainty, and they limit the depth beyond 3-5 m.

.. figure:: actium_fig/band_offset.png
   :width: 75%

   Additive band offset of EnMAP over the open deep water.

Replication with Sentinel-2
---------------------------

Sentinel-2 offers the 10-20 m resolution and the 2016-2026 archive needed for
the time series of the meadows, but only five bands reach the bottom.

.. figure:: actium_fig/s2_vs_hyper_scatter.png
   :width: 75%

   Sentinel-2 :math:`R_{rs}` (GRS, fused median of three dates) against the
   hyperspectral :math:`R_{rs}` convolved to the MSI bands, at 490 and 560 nm.

.. list-table:: Sentinel-2 against the hyperspectral product (run of 20 November)
   :header-rows: 1

   * -
     - Depth difference, median (m)
     - Same deep/shallow class
     - False bottoms
     - Habitat :math:`\kappa`
     - Station error, median (m)
   * - Joint fit of 3 dates, free IOPs
     - 0.12
     - 79 %
     - 0 %
     - 0.03
     - no station retrieved
   * - One date, hyperspectral IOPs
     - 0.08
     - 78 %
     - 10 %
     - 0.48
     - 0.16
   * - Fused median, hyperspectral IOPs
     - 0.08
     - 86 %
     - 11 %
     - 0.67
     - 0.18
   * - Stumpf ratio, calibrated on the hyperspectral depths
     - 0.33
     -
     -
     -
     -

.. figure:: actium_fig/s2_depth_confidence.png
   :width: 100%

   Sentinel-2 depth and confidence: joint fit of three dates, one date and the
   fused median of the dates, both with the hyperspectral IOPs.

- **With free IOPs, Sentinel-2 sees almost no bottom**: five bands cannot
  separate depth, bottom and water column.
- **With the hyperspectral IOPs, it reproduces the hyperspectral depth** to
  0.08 m on the confident pixels, and the habitats with :math:`\kappa` = 0.67.
- **The levels of the two L2A differ**: the ratio of Sentinel-2 to the
  hyperspectral :math:`R_{rs}` over the deep water ranges from about 0.9 to 1.25
  depending on the band, the date and the PRISMA glint baseline. With the
  hyperspectral IOPs, Sentinel-2 is darker than the deep-water model, and the fit
  adds black bottoms at about 4 m in the deep water (flag ``black_bottom``). Read as optically deep
  over the gulf, they bring the false bottoms from 9-10 % down to 1-3 % without
  losing a station. In the Arachtos delta they stay at low confidence, because
  real dark bottoms exist there.

Rerun with the IOPs of joint fit B (December)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The same three dates were refitted on 9-10 December over the whole gulf, with
the IOPs of joint fit B (hGRS 2.1.0) instead of the earlier fusion, and with an
offset per date or a gain to correct the level difference. Each run is scored
against joint fit B, with the black bottoms of Sentinel-2 read as optically deep.

.. figure:: actium_fig/s2_iops.png
   :width: 100%

   Top: confidence of joint fit B and of the Sentinel-2 fused median with the
   IOPs of B averaged over the three dates, or with those of EnMAP 11 June (the
   day of S2C; gaps filled from 10 June). Bottom: the IOPs of each date of B
   and their geometric mean over the clearly deep water.

.. list-table:: Sentinel-2 fused median against joint fit B (runs of 9-10 December)
   :header-rows: 1

   * - IOPs of B
     - Level correction
     - False bottoms
     - Depth difference, median (m)
     - Station error, median (m)
   * - Mean of the 3 dates
     - none
     - 18 %
     - 0.08
     - 0.27
   * - EnMAP 11 June
     - none
     - 0.17 %
     - 0.06
     - 0.11
   * - EnMAP 11 June
     - offset per date
     - 0.01 %
     - 0.06
     - 0.10
   * - EnMAP 11 June
     - gain per band and offset
     - 0.01 %
     - 0.06
     - 0.20

- **The IOPs of one date, not their mean.** Over deep water, each date splits
  the absorption differently between phytoplankton and CDOM (EnMAP 11 June has
  its chlorophyll at the lower bound). The mean of each IOP matches no date and
  leaves dark false bottoms. The IOPs of the closest date bring them to 0.17 %,
  with 95 % of the pixels in the same deep/shallow class as B.
- **No level correction is needed.** With those IOPs, the offset per date stays
  close to its prior and changes nothing. A gain (the Sentinel-2 to EnMAP ratio
  on the same day, or a flat 0.90) degrades the stations to 0.20-0.34 m
  (0.37-0.45 m with the black bottoms kept at low confidence): the ratio
  depends on the band and on the water, so no gain describes it.
- Sentinel-2 still finds less shallow water than B (about 100 against
  160 km²): it misses the deeper bottoms.

The level difference between the two L2A processors (GRS and hGRS) remains a
question for the processors, not for the fit.

The tutorial :doc:`sentinel2_bottom_cover` maps the bottom cover of one part of the
delta from single Sentinel-2 images at the native 20 m, with the chlorophyll and
backscattering of EnMAP 11 June and the CDOM fitted on each image.

Dates without a hyperspectral scene (December)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Most Sentinel-2 dates have no hyperspectral scene, so their IOPs have to come
from elsewhere. Five bands cannot fit the three IOPs together with the depth and
the bottom, and the deep-water fit of Sentinel-2 alone puts the absorption on
phytoplankton instead of CDOM. Three ways were tested on 12-13 December. To
stand in for a date without its own scene, the IOPs of EnMAP 11 June were kept
only over the deep water, or the IOPs of PRISMA 2 June (4 to 19 days from the
Sentinel-2 dates) were used:

- **IOPs of the deep water, interpolated into the shallows.** The water over the
  flats is more turbid than in the deep gulf: the bottom comes out too deep.
- **The IOPs of another date times one turbidity factor** :math:`k` per pixel,
  common to the three IOPs. It removes the false bottoms, but over the shallows
  the five bands cannot separate :math:`k` from the depth and the bottom.
- **The same factor fitted over the optically deep water only**, where it is
  well determined, and spread to the shallows. It needs no bathymetry: the pixels
  that the fit calls optically deep are enough.

.. list-table:: Sentinel-2 fused median against joint fit B, without the IOPs of its own day (runs of 12-13 December)
   :header-rows: 1

   * - IOPs
     - False bottoms
     - Depth difference, median (m)
     - Station error, median (m)
   * - EnMAP 11 June (same day, reference)
     - 0.17 %
     - 0.06
     - 0.11
   * - EnMAP 11 June of the deep water, interpolated
     - 0.09 %
     - 0.21
     - 0.24
   * - PRISMA 2 June
     - 30 %
     - 0.09
     - 0.36
   * - PRISMA 2 June, factor per pixel
     - 1.0 %
     - 0.13
     - 0.27
   * - PRISMA 2 June, factor of the deep water
     - 0.78 %
     - 0.09
     - 0.50
   * - EnMAP 11 June, factor of the deep water
     - 0.16 %
     - 0.06
     - 0.15

- **The factor of the deep water gives the maps of another date.** It raises the
  IOPs of 2 June by a factor of about 1.6, which brings the CDOM and the
  particles over the shallows within 0.1 in :math:`\log_{10}` of those of
  11 June. The depth then follows B (median difference 0.09 m, 96 % of the pixels
  in the same deep/shallow class), with fewer than 1 % false bottoms.
- **The shallowest stations suffer.** At 0.7 to 0.9 m, three stations come out
  0.4 to 0.5 m too shallow: over the flats, the water differs from the deep
  water in its chlorophyll/CDOM partition, not only in its turbidity. With the
  partition of the same day, the factor costs little (0.11 to 0.15 m).
- **No factor fixes the turbid flats** when the IOPs themselves come from the
  deep water.

Proposed for the Sentinel-2 time series: the IOPs of the closest hyperspectral
date times the factor of the optically deep water. The error over the shallowest
bottoms still has to be checked over more dates.

What this study shows
---------------------

- The physics-based retrieval gives the depth of the seagrass flats within about
  0.2-0.5 m, with an uncertainty that holds at the stations (9/10 within
  :math:`2u`) and confidence classes that keep the false bottoms out of the
  confident area.
- The difficult cases are flagged rather than hidden: optically deep water,
  depths resting on one date (``weak_date``), black bottoms in turbid plumes,
  and bottoms brighter than any end-member (``bright_bottom``).
- Several scenes matter more than the spectral resolution of one scene: the joint
  fit, with an offset per date and correlated band errors, removes most of the
  false bottoms of single scenes.
- Sentinel-2 can replicate the hyperspectral maps once its IOPs are fixed to
  those of the closest hyperspectral date (within 0.06 m of the joint fit,
  station error 0.11 m), without any level correction.

Open points
-----------

- The site end-members measured during the campaign, instead of the Moreton Bay
  library: the library *Zostera* is too bright for the flat.
- The validation of the habitats with the photo-quadrats.
- The adjacency effect near the coast and in the lagoons.
- The IOPs of Sentinel-2 dates without a hyperspectral scene over the
  shallowest bottoms (the chlorophyll/CDOM partition of the flats), and the
  deeper bottoms that Sentinel-2 misses.
- The level difference between the GRS and hGRS reflectances.

The plan is in the
`roadmap <https://github.com/Tristanovsk/GRSshallowat/blob/main/ROADMAP.md>`_.

Reproducing
-----------

The notebooks of ``notebook/actium`` run each step:

- ``actium_enmap_20260610.ipynb``: first EnMAP crop and diagnosis;
- ``actium_gulf.ipynb``: whole gulf;
- ``actium_fusion_hyper.ipynb``: fusion and joint fit;
- ``actium_fusion_s2.ipynb``: Sentinel-2;
- ``rerun_hgrs_v210.py``: the joint fit on hGRS 2.1.0;
- ``rerun_s2_offset.py``: the Sentinel-2 reruns with the IOPs of joint fit B, and without those of their day (deep neighbours, turbidity factor);
- ``very_shallow_water.ipynb``: depth of the very shallow water (a few centimetres, one or two
  depths per pixel) from the bands of EnMAP and PRISMA at 780-1105 nm;
- ``bottom_library_1200nm.ipynb``: the bottom library extended to 1200 nm
  (tutorial: :doc:`bottom_library_1200nm`);
- ``awash_zones.ipynb``: where and how often the flats are emerged or awash, from the Sentinel-2
  images of 2026 (tutorial: :doc:`awash_zones`);
- ``enmap_sensitivity.ipynb``: sensitivity of the retrieval to the algorithms and settings, on EnMAP
  10 June, compared with PRISMA 2 June and EnMAP 11 June (tutorial: :doc:`enmap_sensitivity`);
- ``prisma_sensitivity_20260602.ipynb``, ``enmap_sensitivity_20260611.ipynb``: the same analysis on PRISMA 2 June
  and EnMAP 11 June (run them before ``enmap_sensitivity.ipynb``, which reads their summaries);
- ``actium_tools.py`` and ``fusion_tools.py``: shared code.

The figures of this page are made by ``notebook/actium/presentation/make_figures_docs.py``,
except the December Sentinel-2 figure (``scripts/roadmap_2026-12/make_figures.py s2_iops``).
