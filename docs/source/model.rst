.. _shallow-water-model:

Shallow water model
===================

In optically shallow waters, part of the light leaving the surface has been
reflected by the bottom. shallowat implements the semi-analytical model of
Lee et al. (1998, 1999), in :py:class:`shallowat.model.ShallowWater`.

.. mermaid::

   flowchart LR
     A["water IOPs<br/>a, b<sub>b</sub>"] --> M["ShallowWater"]
     B["bottom reflectance ρ"] --> M
     H["depth H"] --> M
     G["geometry<br/>θ<sub>s</sub>, θ<sub>v</sub>"] --> M
     M --> R["R<sub>rs</sub> (above water)"]
     W["invRrs<br/>pure seawater a<sub>w</sub>, b<sub>bw</sub>, n<sub>w</sub>"] --> A
     W --> G

Optical properties of the water column
--------------------------------------

The total absorption and backscattering coefficients are the sum of the pure
seawater and non-water contributions (:py:func:`shallowat.model.water_iops`):

.. math::

   a = a_w(T, S) + a_{nw}, \qquad b_b = b_{bw} + b_{bp}

with :math:`a_w` corrected for temperature :math:`T` and salinity :math:`S`
(Röttgers et al., 2014) and :math:`b_{bw}` from
:py:class:`invRrs.data.auxdata.iopw`. The attenuation and the backscattering
albedo are

.. math::

   \kappa = a + b_b, \qquad u = \frac{b_b}{a + b_b}

Optically deep water
--------------------

The subsurface remote sensing reflectance of optically deep water is a
second-order polynomial of :math:`u`:

.. math::
   :label: rrs_deep

   r_{rs}^{dp} = g_0\, u + g_1\, u^2

.. list-table:: Coefficients available in :py:data:`shallowat.model.G_COEFS`
   :header-rows: 1
   :widths: 25 15 15 45

   * - Name
     - :math:`g_0`
     - :math:`g_1`
     - Reference
   * - ``qaa`` (default)
     - 0.089
     - 0.125
     - Lee et al. (2002)
   * - ``lee1999``
     - 0.084
     - 0.17
     - Lee et al. (1999)
   * - ``gordon1988``
     - 0.0949
     - 0.0794
     - Gordon et al. (1988)

Shallow water
-------------

The subsurface remote sensing reflectance is the sum of the water column and
bottom contributions (Lee et al., 1999, Eq. 9):

.. math::
   :label: rrs_shallow

   r_{rs} = \underbrace{r_{rs}^{dp}\left[1 - e^{-K_C H}\right]}_{\text{water column}}
          + \underbrace{\frac{\rho}{\pi}\, e^{-K_B H}}_{\text{bottom}}

where :math:`H` is the depth, :math:`\rho` the bottom irradiance reflectance
and

.. math::

   K_{C} = \kappa\left(\frac{1}{\cos\theta_w} + \frac{D_u^C}{\cos\theta_v}\right),
   \qquad
   K_{B} = \kappa\left(\frac{1}{\cos\theta_w} + \frac{D_u^B}{\cos\theta_v}\right)

with the path elongation factors of the upwelling photons scattered by the
water column and reflected by the bottom:

.. math::

   D_u^C = 1.03\,(1 + 2.4\,u)^{0.5}, \qquad D_u^B = 1.04\,(1 + 5.4\,u)^{0.5}

The sun and viewing zenith angles in water, :math:`\theta_w` and
:math:`\theta_v`, are refracted (Snell's law) with the refractive index of
seawater at 550 nm (:py:meth:`invRrs.data.water_refractive_index.auxdata.WaterRefractiveIndex.n_harmel`).
Eq. :eq:`rrs_shallow` tends to Eq. :eq:`rrs_deep` for :math:`H \to \infty`
and to :math:`\rho/\pi` for :math:`H \to 0`.

Above-water reflectance
-----------------------

The above-water remote sensing reflectance accounts for the transmission
through the surface and the internal reflection (Lee et al., 2002):

.. math::

   R_{rs} = \frac{\eta\, r_{rs}}{1 - \gamma\, r_{rs}}, \qquad \eta = 0.52,\ \gamma = 1.7

and :py:func:`shallowat.model.Rrs2rrs` gives the inverse relationship.

Usage
-----

All inputs broadcast against each other, with numpy arrays or
``xarray.DataArray``. Give the depth with its own dimension to get one
spectrum per depth:

.. code-block:: python

   import numpy as np
   import xarray as xr
   import shallowat as sw

   wl = np.arange(400, 801, 5.)
   a, bb = sw.water_iops(wl, a_nw=0.3 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
   rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')

   model = sw.ShallowWater(sza=30, vza=10, g='qaa')
   depths = [0.5, 1, 2, 5, 10]
   depth = xr.DataArray(depths, coords={'depth': depths})
   Rrs = model.Rrs(a, bb, rho, depth)                 # (wl, depth)
   frac = model.bottom_contribution(a, bb, rho, depth)  # share of the bottom

References
----------

- Gordon, H. R., Brown, O. B., Evans, R. H., Brown, J. W., Smith, R. C.,
  Baker, K. S., & Clark, D. K. (1988). A semianalytic radiance model of ocean
  color. *Journal of Geophysical Research*, 93(D9), 10909-10924.
- Lee, Z., Carder, K. L., Mobley, C. D., Steward, R. G., & Patch, J. S. (1998).
  Hyperspectral remote sensing for shallow waters. I. A semianalytical model.
  *Applied Optics*, 37(27), 6329-6338.
- Lee, Z., Carder, K. L., Mobley, C. D., Steward, R. G., & Patch, J. S. (1999).
  Hyperspectral remote sensing for shallow waters. 2. Deriving bottom depths
  and water properties by optimization. *Applied Optics*, 38(18), 3831-3843.
- Lee, Z., Carder, K. L., & Arnone, R. A. (2002). Deriving inherent optical
  properties from water color: a multiband quasi-analytical algorithm for
  optically deep waters. *Applied Optics*, 41(27), 5755-5772.
- Röttgers, R., McKee, D., & Utschig, C. (2014). Temperature and salinity
  correction coefficients for light absorption by water in the visible to
  infrared spectral region. *Optics Express*, 22(21), 25093-25108.
