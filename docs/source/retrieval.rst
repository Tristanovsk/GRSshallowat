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
The fractions are not forced to sum to one, so that their sum also absorbs a
bias of the end-member brightness.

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
