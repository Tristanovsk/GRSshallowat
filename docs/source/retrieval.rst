.. _retrieval:

Depth and bottom retrieval
==========================

When the IOPs of the water column are known (in situ measurements, or
retrieved over nearby optically deep water), the depth :math:`H` and the
composition of the bottom can be retrieved from :math:`R_{rs}` with
:py:meth:`shallowat.model.ShallowWater.fit_depth_bottom`.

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

.. code-block:: python

   import numpy as np
   import shallowat as sw

   wl = np.arange(400, 801, 5.)
   a, bb = sw.water_iops(wl, a_nw=0.3 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
   model = sw.ShallowWater(sza=30, vza=10)

   bottom = sw.load_bottom(wl=wl)
   em = bottom.reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri']).values

   # Rrs: measured spectrum on wl (here simulated: 2 m, 70 % sand, 30 % seagrass)
   Rrs = model.Rrs(a.values, bb.values, 0.7 * em[0] + 0.3 * em[1], 2.)

   fit = model.fit_depth_bottom(Rrs, a, bb, em, sigma=0.05 * Rrs + 2e-5)
   fit['depth'], fit['fractions'], fit['Rrs']

.. note::

   The depth is retrievable only where the bottom contributes to the signal
   (:py:meth:`~shallowat.model.ShallowWater.bottom_contribution`), i.e. in the
   most transparent bands and for depths smaller than a few times
   :math:`1/K_B`. The tutorial :doc:`tutorials/forward_model` shows the
   sensitivity of the retrieval to noise.

Retrieval of the IOPs, depth and bottom
---------------------------------------

When the IOPs are unknown, they are retrieved with the depth and the bottom
(Lee et al., 1999) by
:py:meth:`shallowat.model.ShallowWater.fit_iops_depth_bottom`, with the
three-parameter IOP model of :py:func:`shallowat.model.iop_model`:

.. math::

   a &= a_w + \mathrm{Chl}\, a^*_{phy}(\lambda) + a_{g}(440)\, e^{-S_g(\lambda - 440)} \\
   b_b &= b_{bw} + b_{bp}(550) \left(\frac{550}{\lambda}\right)^Y

where :math:`a^*_{phy}` is a Chl-a specific absorption spectrum of invRrs
(:py:func:`shallowat.model.phyto_absorption`, Bricaud et al., 1995 by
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
