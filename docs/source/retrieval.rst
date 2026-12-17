.. _retrieval:

Depth and bottom retrieval
==========================

When the IOPs of the water column are known (in situ measurements, or
retrieved over nearby optically deep water), the depth :math:`H` and the
composition of the bottom can be retrieved from :math:`R_{rs}` with
:py:meth:`GRSshallowat.model.ShallowWater.fit_depth_bottom`.

The bottom reflectance is a linear mixture of :math:`n` end-members:

.. math::

   \rho = \sum_{i=1}^{n} f_i\, \rho_i, \qquad 0 \le f_i \le 1

and :math:`(H, f_1, \dots, f_n)` minimize

.. math::

   \chi^2 = \sum_{\lambda} \left(\frac{R_{rs}^{mod}(\lambda) - R_{rs}(\lambda)}{\sigma(\lambda)}\right)^2

with bounded least squares (:py:func:`scipy.optimize.least_squares`).
By default, the fractions are not forced to sum to one, so that their sum also
absorbs a bias of the end-member brightness: on the TriOS spectra of the Thau
lagoon (:doc:`tutorials/thau_lagoon`), the fitted fractions sum to 0.1-0.4,
the bottom being darker than the library end-members.

With ``sum_to_one=True``, the fractions are constrained to
:math:`\sum_i f_i = 1` (parametrized by stick-breaking, so that the bounds of
the least squares are enough). A dark shallow bottom can then no longer mimic
a bright deep one, which tightens the retrieval when the end-members are
representative of the bottom (on the simulated spectra of
:doc:`tutorials/forward_model`, the scatter of the fractions is divided by 2
to 4 with two end-members), but degrades it when they are too bright.

Between the two, ``albedo_bounds=(a_min, a_max)`` of
:class:`~GRSshallowat.image.PixelInversion` (and so of
:func:`~GRSshallowat.image.invert_image` and
:func:`~GRSshallowat.image.invert_image_multi`) bounds the sum of the
fractions, the albedo of the bottom relative to the end-members: the
fractions are :math:`f_i = a\, c_i` with :math:`a_{min} \le a \le a_{max}`
and a composition :math:`\sum_i c_i = 1` (stick-breaking), as many
parameters as the independent fractions. The free fractions allow any sum from
0 (a black bottom, which only darkens a turbid water column, flag
``black_bottom``) to the number of end-members (all of them at 1, a bottom
brighter than any of them, which a clear deep water column can mimic);
``albedo_bounds`` excludes either end while keeping the darkening seen above.
``(1, 1)`` is ``sum_to_one``, with which it is exclusive.

.. code-block:: python

   import numpy as np
   import GRSshallowat as sw

   wl = np.arange(400, 801, 5.)
   a, bb = sw.water_iops(wl, a_nw=0.3 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
   model = sw.ShallowWater(sza=30, vza=10)

   bottom = sw.load_bottom(wl=wl)
   em = bottom.reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri']).values

   # Rrs: measured spectrum on wl (here simulated: 2 m, 70 % sand, 30 % seagrass)
   Rrs = model.Rrs(a, bb, 0.7 * em[0] + 0.3 * em[1], 2.)   # a, bb: DataArrays on wl

   fit = model.fit_depth_bottom(Rrs, a, bb, em, sigma=0.05 * Rrs + 2e-5)
   fit['depth'], fit['fractions'], fit['Rrs']

.. note::

   The depth is retrievable only where the bottom contributes to the signal
   (:py:meth:`~GRSshallowat.model.ShallowWater.bottom_contribution`), i.e. in the
   most transparent bands and for depths smaller than a few times
   :math:`1/K_B`. The tutorial :doc:`tutorials/forward_model` shows the
   sensitivity of the retrieval to noise.

Retrieval of the IOPs, depth and bottom
---------------------------------------

When the IOPs are unknown, they are retrieved with the depth and the bottom
(Lee et al., 1999) by
:py:meth:`GRSshallowat.model.ShallowWater.fit_iops_depth_bottom`, with the
three-parameter IOP model of :py:func:`GRSshallowat.model.iop_model`:

.. math::

   a &= a_w + \mathrm{Chl}\, a^*_{phy}(\lambda) + a_{g}(440)\, e^{-S_g(\lambda - 440)} \\
   b_b &= b_{bw} + b_{bp}(550) \left(\frac{550}{\lambda}\right)^Y

where :math:`a^*_{phy}` is a Chl-a specific absorption spectrum of invRrs
(:py:func:`GRSshallowat.model.phyto_absorption`, Bricaud et al., 1995 by
default), and the slopes :math:`S_g` (0.015 nm\ :sup:`-1`) and :math:`Y` (1)
are fixed. Chl, :math:`a_g(440)` and :math:`b_{bp}(550)` are fitted in log10,
together with :math:`H` and the bottom fractions.

.. code-block:: python

   # same Rrs, wl, em and model as above; wavelengths above 750 nm left out
   Rrs_fit = np.where(wl <= 750, Rrs, np.nan)

   fit = model.fit_iops_depth_bottom(Rrs_fit, wl, em, sigma=0.05 * Rrs + 2e-5)
   fit['chl'], fit['ag440'], fit['bbp550'], fit['depth'], fit['fractions']

.. note::

   With more unknowns, several combinations of IOPs, depth and bottom can give
   nearly the same :math:`R_{rs}`, mostly for deep or dark bottoms: compare
   ``fit['result'].cost`` between several initial values (``depth_init``,
   ``chl_init``). With a single slope, Chl and :math:`a_g(440)` are weakly
   separated: their sum, the non-water absorption, is better retrieved than
   each of them (:doc:`tutorials/forward_model`). On the TriOS spectra of the
   Thau lagoon (450-700 nm, :doc:`tutorials/thau_lagoon`),
   :math:`a_{nw}(440)` and :math:`b_{bp}(550)` agree with the in situ values
   (with :math:`b_{bp} = 0.015\, b_p`) within 25 % and 40 % at six of the ten
   stations, and are overestimated at the four others.

Images and quality flags
------------------------

:func:`GRSshallowat.image.invert_image` runs
:class:`GRSshallowat.image.PixelInversion` over the water pixels of an L2A
image (e.g. :func:`GRSshallowat.image.open_hgrs_enmap`), in parallel
processes. ``solver='lm'`` (with numba, ``pip install GRSshallowat[fast]``)
compiles the whole fit of a pixel, about 20 times faster than the default
``solver='scipy'``.

.. note::

   The worker processes are started with ``forkserver`` (``spawn`` where
   it is not available), not ``fork``: in a Python script, put the calls to
   ``invert_image`` and ``invert_image_multi`` under
   ``if __name__ == '__main__':``, otherwise each worker runs the script
   again. Notebooks and interactive sessions need nothing; ``n_jobs=1`` runs
   without subprocesses.

   .. code-block:: python

      from GRSshallowat.image import invert_image, open_hgrs_enmap

      if __name__ == '__main__':
          ds = open_hgrs_enmap('ENMAP01-____L2A-..._HGRS.nc')
          res = invert_image(ds, endmembers, solver='lm')
          res.to_netcdf('depth.nc')

**Inputs of hGRS.** :func:`~GRSshallowat.image.open_hgrs_enmap` applies the
masks of hGRS >= 1.2 (``water_mask``, ``cloud_mask``; ``masks=False`` keeps
all the pixels) and keeps the attribute ``hgrs_version``.
:func:`~GRSshallowat.image.invert_image_multi` warns when the dates were
processed with different hGRS versions, whose reflectances differ (-7 % at
418 nm from 1.1.2 to 1.2.0; hGRS 2.1.0 also fixed a double convolution of the
EnMAP solar irradiance, up to 2.7 % near the Fraunhofer lines). Keep the
default ``wl_range=(400, 750)``: it excludes the O\ :sub:`2`-A band
(755-775 nm), where EnMAP is off by about +11 % at the top of the
atmosphere (probable gain error of the 763.7 nm band) and PRISMA has a peak of
4-6 × 10\ :sup:`-3` sr\ :sup:`-1` after hGRS 2.0. Above about 680 nm over
dark water, EnMAP reflectances of hGRS 2.x may still be biased (VNIR below
the Rayleigh path, VNIR/SWIR detector offset): down-weight these bands with
``sigma_band`` or fit an ``offset``.

**Near infrared (up to 880 nm).** Optional: ``wl_range=(400, 880)`` for EnMAP
(755-775 nm left out, ``wl_exclude``), ``bands=S2_SHALLOW_BANDS + S2_NIR_BANDS``
for Sentinel-2. Water absorbs 2-5 m\ :sup:`-1` there: the bottom is seen
above about 1 m only, and elsewhere these bands constrain the offset (residual
glint) and the backscattering. Fit the ``offset`` and raise ``sigma_band`` in
the near infrared, where the errors of the atmospheric correction are correlated.

**Phytoplankton absorption and model error.** The default
:math:`a^*_{phy}` (Bricaud et al., 1995) corresponds to Chl about 17 mg
m\ :sup:`-3`; for clear sites use ``species='B98'`` (Bricaud et al., 1998),
exact in :meth:`~GRSshallowat.model.ShallowWater.fit_iops_depth_bottom` and
taken at ``chl_ref`` in :class:`~GRSshallowat.image.PixelInversion`.
``sigma_model='invRrs'`` adds the relative error of the deep water
relationship (about 7 %) in quadrature to ``sigma_rel``.

**Inputs of GRS (Sentinel-2, Landsat).** :func:`~GRSshallowat.image.open_grs_l2a`
opens a GRS L2A (Zarr or netCDF) in the same layout: Rrs of B1-B5, the GRS
``mask`` and an optional ``BRDFg`` threshold, angles in the invRrs
convention, and ``Rrs_nir`` / ``Rrs_swir`` as offset priors. Use GRS >=
3.1.1 (sunglint fix). The dataset carries ``srf_sensor``, so that
:func:`~GRSshallowat.image.invert_image` integrates the model on the
tabulated responses of the sensor (:func:`~GRSshallowat.image.load_srf`,
:meth:`Bands.from_srf <GRSshallowat.image.Bands.from_srf>`) instead of
Gaussians.

.. code-block:: python

   from GRSshallowat.image import invert_image, open_grs_l2a

   s2 = open_grs_l2a('S2B_..._GRS.zarr', bbox=bbox, glint_max=0.02)
   res = invert_image(s2, endmembers, solver='lm', fixed_iops=iops,
                      offset=True, offset_prior='Rrs_swir', offset_sd=5e-4)

**Several scenes, empirical uncertainty.** :mod:`GRSshallowat.fusion`
harmonizes scenes to a common band set and computes per-pixel statistics of
the fused reflectance; over the clearly deep water,
:func:`~GRSshallowat.fusion.repeatability_sigma` gives the spread of the
scenes per band, to pass as ``sigma_band``.

**Correlated errors between bands.** The errors of the atmospheric and glint
corrections are smooth along the wavelength: with independent errors, the
fit takes them for signal and ``depth_sd`` is too small (in a Monte Carlo
with errors of 2 % correlated over 10-30 nm, the scatter of the depths is
1.6-3.7 times ``depth_sd``). ``band_corr`` gives the correlation of the
errors between the bands, as a correlation length in nm, a pair (length,
correlated share) or a matrix; the residuals are whitened and the fit is a
generalized least squares, whose ``depth_sd`` matches the scatter (0.9-1.1
in the same Monte Carlo; 1.15-1.35 with a length wrong by a factor of 2-3).
Estimate it from the deviations of the scenes over the optically deep water:

.. code-block:: python

   from GRSshallowat import fusion

   S = fusion.stack(scenes)
   corr = fusion.repeatability_correlation(S, deep_mask)
   L, f = fusion.fit_band_correlation(corr)   # smooth, positive definite model
   res = invert_image(ds, endmembers, solver='lm', band_corr=(L, f),
                      sigma_band=fusion.repeatability_sigma(fusion.fusion_stats(S), deep_mask))

The whitened ``chi2`` should be close to 1 and ``tau`` close to 1;
``chi2`` well below 1 means too little correlation is assumed, above 1 too
much (or ``sigma`` too small). With :func:`~GRSshallowat.image.invert_image_multi`,
give ``band_corr`` per date (``date_kw``); the dates are taken as
independent of each other.

**Performance.** The retrieval of a pixel with ``solver='lm'`` costs 70-90
evaluations of the compiled model and its Jacobian (EnMAP, 52 bands: about
8 ms; joint fit of PRISMA and two EnMAP dates: about 25-30 ms), most of it
proportional to the fine wavelength grid. Recipes, measured on the ACTIUM
scenes:

- ``backend='threads'`` in :func:`~GRSshallowat.image.invert_image` and
  :func:`~GRSshallowat.image.invert_image_multi`: the compiled fit releases
  the GIL, so threads share the reflectance and the models, without
  start-up nor copies; same results as the processes. Parallel efficiency
  96 / 76 % with 4 / 8 workers against 61 / 51 % for the processes on short
  runs; equal at 32 workers on a loaded machine. Keep the processes with
  ``solver='scipy'``, whose fit holds the GIL.
- ``Bands(center, fwhm, step=2)`` for EnMAP and PRISMA (FWHM 6-12 nm): the
  model on a 2 nm grid is 1.1-1.5 times faster; the deep/shallow decisions
  are unchanged and the depths within 6 mm (99th percentile; 0.05 % of the
  pixels move by more than 0.1 m, very shallow pixels with close local
  minima). ``step=4`` is 2.3 times faster than 1 nm on the joint
  PRISMA + EnMAP fit, with the depths within 2 cm (99th percentile, at
  most 7 cm on 800 ACTIUM pixels), well below the systematic uncertainty
  of the depth (0.3 m); a pixel close to the deep/shallow threshold may
  change class (0-0.25 % of the pixels from 3 to 5 nm). Keep 1 nm for
  narrow bands.
- ``band_corr`` adds about 25 % (one date) to 40 % (three dates) to the
  fit.
- dask brings nothing on one machine (its threads scheduler and a
  ``LocalCluster`` of processes perform as the threads backend). On a
  cluster, split the image in blocks of rows and call
  :func:`~GRSshallowat.image.invert_image` on each block in a dask task
  (``n_jobs=1``, or ``backend='threads'`` with the cores of the worker),
  then concatenate the results along ``y``.

:class:`~GRSshallowat.image.Bands` integrates the
model over Gaussian spectral responses. With ``Bands(center, fwhm,
sza=...)`` (or ``irradiance=``), the integration is weighted by the
downwelling irradiance, :math:`\int R_{rs} E_d S_k / \int E_d S_k`, as the
band reflectance of a sensor and the band integration of invRrs are. The
effect is small for the hyperspectral bands of EnMAP and PRISMA and up to
about 1 % on the wide bands of Sentinel-2; pass the weighted bands to
:func:`~GRSshallowat.image.invert_image` with ``bands=``.

The quality of each pixel is written, as in GRS and GRSl2bgen, in the
``uint32`` bit field ``flags_shallowat`` (:mod:`GRSshallowat.flags`), with
the attributes ``flag_names`` and ``flag_descriptions`` and the fraction of
the pixels raising each flag (``flag_<name>`` attributes of the dataset); the
L2A ``flags`` of the input are copied unchanged. A binary mask of the
good-quality depths:

.. code-block:: python

   from GRSshallowat.flags import create_mask, retrieval_flags

   res = invert_image(ds, endmembers, solver='lm')
   bad = create_mask(res.flags_shallowat,
                     tomask=['nodata', 'too_few_bands', 'fit_failed', 'not_converged',
                             'optically_deep', 'depth_at_min', 'depth_at_max',
                             'high_chi2', 'high_depth_sd'])
   depth = res.depth.where(bad == 0)

   # other thresholds on a saved retrieval
   flags = retrieval_flags(res, chi2_max=2., depth_sd_max=(0.3, 0.2))

``high_depth_sd`` flags the depths whose standard deviation exceeds
max(absolute, relative x depth), ``depth_sd_max`` (attribute of the results):
(0.4 m, 25 %) by default, and (0.8 m, 40 %) when the fit has ``band_corr``
(:func:`~GRSshallowat.flags.default_depth_sd_max`). The whitened ``depth_sd``
is conservative (the depths of independent dates differ by 0.26-0.64 of what
it predicts on ACTIUM), so the lower threshold flagged 6 of the 9 shallow
stations whose field depth lies within the uncertainty (``depth_sd`` 0.56-0.68
m at 0.9-2.1 m), for false bottoms that ``weak_date`` already marks; with
(0.8 m, 40 %) none of them is flagged, 2.6 % of the shallow water is, and the
deep station read at 4.5 m still is.

``black_bottom`` marks the shallow solutions whose bottom fractions sum to
almost zero (below ``black_bottom_max``, 0.001): the fit darkens a turbid
water column with a black bottom, and the depth rests on that darkening only,
with no bottom signal (``bottom_share`` 0). On the ACTIUM joint fit they are
2.3 % of the shallow water, on the slopes and in the turbid Arachtos water,
and they include a real bottom (1.4 m, retrieved at 2.1 m) as well as a false
one (20 m, at 4.5 m): read their depths as of low confidence, or add
``'black_bottom'`` to `tomask`.

``bright_bottom`` marks the other end: shallow solutions whose sum of the
fractions is at its upper bound (every fraction at 1, or the albedo at the
maximum of ``albedo_bounds``), a bottom brighter than any end-member that a
clear deep water column can mimic. On the ACTIUM joint fit they are 1.5 % of
the shallow water, at 5-13 m, about 3 m deeper than EMODnet where it exists;
bounding the albedo only moves them to the bound at almost the same depth, so
they are flagged rather than constrained. Never set with ``sum_to_one``.

Fixed IOPs
----------

A multispectral spectrum has too few bands to fit the IOPs with the depth and
the bottom (Sentinel-2: 5 bands below the surface against 6 parameters with
two end-members). ``fixed_iops`` holds some or all of the IOPs (``chl``,
``ag440``, ``bbp550``, ``anap440``) at given values, e.g. those retrieved
from a hyperspectral scene or over the nearby optically deep water. They do
not count in the degrees of freedom (validity of a pixel, reduced
:math:`\chi^2`), and the optically deep test fits the IOPs left free.

``fixed_iops_sd`` gives their uncertainty (standard deviation of
:math:`\log_{10}`), propagated to first order into the uncertainty of the
fitted parameters :math:`p` (depth, fractions, free IOPs):

.. math::

   C_p = (J_p^T J_p)^{-1} + S\, \mathrm{diag}(\sigma_t^2)\, S^T, \qquad
   S = -(J_p^T J_p)^{-1} J_p^T J_t

with :math:`J_p` and :math:`J_t` the Jacobians of the weighted residuals with
respect to the fitted parameters and to the fixed IOPs. The sd of a fixed IOP
is capped at that of a uniform distribution over its bounds
(:math:`(\log_{10} \max - \log_{10} \min)/\sqrt{12}`). Without
``fixed_iops_sd``, the fixed IOPs are taken as exact.

In :func:`~GRSshallowat.image.invert_image`, values and uncertainties are
scalars, (y, x) arrays, ``DataArray`` or names of variables of the dataset.
A pixel where a fixed IOP is NaN gets status -3 (flag ``fit_failed``).

.. code-block:: python

   # IOPs of a hyperspectral retrieval on the Sentinel-2 grid
   iops = {n: hyper[n] for n in ('chl', 'ag440', 'bbp550')}
   iops_sd = {n: hyper[n + '_log10_sd'] for n in iops}
   res = invert_image(s2, endmembers, solver='lm', fixed_iops=iops, fixed_iops_sd=iops_sd)

Fixed IOPs are not available in :class:`~GRSshallowat.image.MultiDateInversion`.

Several dates
-------------

:func:`GRSshallowat.image.invert_image_multi` fits several dates or sensors
on the same grid together (:class:`GRSshallowat.image.MultiDateInversion`,
numba needed): one depth (corrected by the tide of each date) and one bottom
per pixel, the IOPs per date. The shared bottom also absorbs the model errors
common to the dates, so the deep/shallow test is stricter than for one date
(``deep_margin=24`` by default). A pixel found shallow where one of the dates
barely sees the bottom is flagged ``weak_date``: its depth rests on the other
dates and is of low confidence.

.. code-block:: python

   from GRSshallowat.image import invert_image_multi

   res = invert_image_multi([enmap, prisma], endmembers,
                            names=['EnMAP 2026-06-10', 'PRISMA 2026-06-02'],
                            tide=[tide_enmap, tide_prisma],
                            date_kw=[dict(sigma_band=s) for s in (sig_enmap, sig_prisma)])
   # depths supported by each date
   bad = create_mask(res.flags_shallowat,
                     tomask=['nodata', 'optically_deep', 'high_chi2', 'weak_date'])

Offset of the reflectance
-------------------------

The atmospheric and glint corrections often leave a residual over the water,
nearly flat in wavelength (e.g. :math:`R_{rs}` of 1-2 :math:`10^{-3}`
sr\ :sup:`-1` at 1000-1100 nm over deep water with EnMAP and PRISMA). Left in
the spectrum, it is fitted as a bright bottom (false bottoms in deep water);
subtracted beforehand, its error passes into the spectrum without
uncertainty. With ``offset=True`` (``solver='lm'``), a flat term
:math:`\delta` is added to the band-integrated :math:`R_{rs}` of the model
and fitted with the IOPs (also in the fit without bottom):

.. math::

   R_{rs}^{mod}(\lambda_k) = \int R_{rs}(\lambda)\, w_k(\lambda)\, d\lambda + \delta

Free, the offset trades with the bottom brightness. ``offset_sd`` gives it a
Gaussian prior :math:`\mathcal{N}(\delta_0, \sigma_\delta)` centred on
``offset_prior`` (e.g. the SWIR reflectance of the scene, smoothed), added as
one residual :math:`(\delta - \delta_0)/\sigma_\delta` counted as an
observation; without it, :math:`\delta` is bounded by ``offset_bounds``. The
results hold ``offset`` and ``offset_sd``, and the fitted ``Rrs`` includes the
offset.

.. code-block:: python

   from GRSshallowat.flags import create_mask
   from GRSshallowat.image import invert_image, invert_image_multi

   # prior: SWIR median of the scene, variable of the dataset (or a map)
   res = invert_image(ds, endmembers, solver='lm', offset=True,
                      offset_prior='Rrs_swir', offset_sd=5e-4)

   # several dates: one offset per date (solver 'lm' implied)
   res = invert_image_multi([enmap, prisma], endmembers, offset=True,
                            date_kw=[dict(offset_prior='Rrs_swir', offset_sd=5e-4)] * 2)

On the ACTIUM scenes (Arachtos delta), the offset with a prior of
:math:`\pm 5\, 10^{-4}` sr\ :sup:`-1` on the SWIR median lowers the false
bottoms in the clearly deep water from 30 % (PRISMA) and 23 % (EnMAP), with
the SWIR baseline subtracted, to 7 %, with similar depths at the shallow
stations; a free offset takes part of the bottom signal (depths too shallow).
