.. _shallow-water-model:

Shallow water model
===================

In optically shallow waters, part of the light leaving the surface has been
reflected by the bottom. GRSshallowat implements the semi-analytical model of
Lee et al. (1998, 1999), in :py:class:`GRSshallowat.model.ShallowWater`.

.. mermaid::

   flowchart LR
     A["water IOPs<br/>a, b<sub>b</sub>"] --> M["ShallowWater"]
     B["bottom reflectance ρ"] --> M
     H["depth H"] --> M
     G["geometry<br/>θ<sub>s</sub>, θ<sub>v</sub>, φ"] --> M
     M --> R["R<sub>rs</sub> (above water)"]
     W["invRrs<br/>pure seawater a<sub>w</sub>, b<sub>bw</sub>, n<sub>w</sub>"] --> A
     W --> G
     D["invRrs<br/>deep water R<sub>rs</sub>(b<sub>b</sub>/a, θ<sub>s</sub>, θ<sub>v</sub>, φ)"] --> M

Optical properties of the water column
--------------------------------------

The total absorption and backscattering coefficients are the sum of the pure
seawater and non-water contributions (:py:func:`GRSshallowat.model.water_iops`):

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

The remote sensing reflectance of optically deep water comes from
`invRrs <https://github.com/Tristanovsk/invRrs>`__
(:py:class:`GRSshallowat.model.DeepWater`). By default (``model='poly2_fd'``,
since GRSshallowat 0.6), it is the relationship fitted on the reflectances
normalized by the downwelling irradiance, a polynomial of
:math:`u = b_b/(a+b_b)` times an illumination term:

.. math::
   :label: rrs_deep

   R_{rs}^{dp} = (g_1 u + g_2 u^2)\,(1 + c\, f_d)

(see `Relationships normalized by the downwelling irradiance`_ below). The
former default, the saturating power law of :math:`x = b_b/a` of the
invRrs article (``model='grow_pow'``),
:math:`R_{rs}^{dp} = g_1 x^{g_3}/(g_2 + x^{g_3})`, remains available: its
simulations were normalized at the top of the atmosphere, so that its
reflectance includes the atmospheric transmittance of the simulations, a
spectral bias of about -12 % at 350 nm to +7 % in the red (invRrs 1.4.0).
Use it only to reproduce results obtained before GRSshallowat 0.6.

Its coefficients were fitted on OSOAA vector radiative transfer computations
of the coupled atmosphere-surface-water system (polarization, rough sea
surface) for a wide range of turbidity, and are tabulated as a function of
the sun zenith angle (0-80°), viewing zenith angle (0-62.4°) and relative
azimuth (0-180°). They are interpolated at the geometry of the
:py:class:`~GRSshallowat.model.ShallowWater` model, with the root mean square
error of the fit (``model.deep.rmse``, about 1.4 × 10\ :sup:`-3` sr\ :sup:`-1`
above the surface for ``poly2_fd``, 1.7 × 10\ :sup:`-3` for ``grow_pow``;
about 7 % in relative terms, 1.5 times more for strongly absorbing minerals,
invRrs ``rmse_ln``).

:py:class:`~GRSshallowat.model.DeepWater` derives from the forward model of
invRrs (:py:class:`invRrs.forward.ForwardModel`, invRrs >= 1.4) and gives
the same reflectance for every relationship and level (checked in the unit
tests), but it loads only the coefficient look-up table: the reflectance
is monochromatic, at the wavelengths of the IOPs. To compare it with
multispectral data, compute it on a fine grid and integrate it over the
spectral responses of the bands (as ``invRrs.forward.ForwardModel.band_integrate``
does since invRrs 1.4), rather than computing it from IOPs averaged over the
bands: the reflectance is nonlinear in the IOPs.

The relationship is used **above the surface** (level 0+, ``level=1``,
default): it includes the transmission through the rough surface computed by
the radiative transfer, and the shallow water model of Lee et al. reaches
exactly the invRrs reflectance for large depths. The subsurface
reflectance needed by the shallow water model is obtained with the inverse
of the surface transfer (Lee et al., 2002):

.. math::

   r_{rs}^{dp} = \frac{R_{rs}^{dp}}{\eta + \gamma R_{rs}^{dp}}

with :math:`\eta` and :math:`\gamma` depending on the sun and viewing
zenith angles (see `Above-water reflectance`_).

The relationship fitted **just below the surface** (level 0-, ``level=0``)
gives :math:`r_{rs}^{dp}` directly. Its absolute fit error is larger (median
3 × 10\ :sup:`-3` sr\ :sup:`-1` for ``poly2_fd``, 4 × 10\ :sup:`-3` for ``grow_pow``), but only because the
subsurface reflectance is about 1.9 times larger: the relative errors of both
levels are similar (6-7 %). Against OSOAA, each level is unbiased where it
was fitted. With the constant transfer of Lee et al. (2002), the other level
inherits its bias (about -2 % for :math:`\theta_s \le 50°`, +7 % at 70°);
with the default transfer fitted on OSOAA, both levels are unbiased within
0.6 %, but the two fits still differ (about 1 % in moderate waters, 4 % in
turbid waters). As the observable is :math:`R_{rs}(0^+)`, keep ``level=1`` unless the subsurface
reflectance is wanted. Choosing the other level changes the retrieved depth
by a few percent and :math:`b_{bp}` by 3-9 %; the two levels of ``grow_pow``
are not consistent with each other through the surface (use the Ed-normalized
models for ``level=0``). See the research notebook
:doc:`tutorials/research/level_comparison`.

.. code-block:: python

   model = sw.ShallowWater(sza=30, vza=10, azi=135)   # level=1 (0+), default
   model.deep.B, model.deep.c, model.deep.rmse        # (g1, g2), illumination coefficient, fit error (sr-1)
   model.set_geometry(sza=45, vza=20, azi=90)         # new geometry, coefficients updated

Relationships normalized by the downwelling irradiance
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The simulations of the ``grow_pow`` relationship were normalized at the top of
the atmosphere (:math:`I/(\pi\mu_0)`), so that its reflectance includes
the atmospheric transmittance of the simulations (0.73 at 350 nm, 0.95 at
560 nm for :math:`\theta_s = 30°`). The relationships fitted
on the reflectances normalized by the downwelling irradiance
(:math:`L_u(0^-)/E_d(0^-)` and :math:`L_w(0^+)/E_d(0^+)`) are free of it, with an
illumination term:

.. math::

   R_{rs}^{dp} = F\,(1 + c\, f_d)

with :math:`F = g_1 u + g_2 u^2`, :math:`u = b_b/(a+b_b)`
(``model='poly2_fd'``, default) or :math:`F = g_1 x_k^{g_3}/(g_2 + x_k^{g_3})`,
:math:`x_k = b_b/(a + k\, a_{sed})`, :math:`k` = 0.145 (attribute ``k_sed`` of the
invRrs table) (``model='grow_pow_k_fd'``), and
:math:`f_d = 1 - E_{d,dir}/E_d` the diffuse fraction of the downwelling
irradiance above the surface: the reflectance increases with the share of
sky light. By default, :math:`f_d` is the table of invRrs for the atmosphere
of the simulations (fine aerosol, AOT(550) = 0.1) at the sun zenith angle; a
measured or modelled one can be given with ``fd``. The table of
coefficients is the one of invRrs fitted on five imaginary refractive
indices of the mineral particles (invRrs after 1.4.0: :math:`c` about 20 %
lower and :math:`k` = 0.145 instead of 0.136; deep water reflectance changed
by -2 to +2 %). These models need the
wavelengths of the IOPs (``xarray.DataArray`` with a ``wl`` coordinate, or
the ``wl`` argument):

.. code-block:: python

   model = sw.ShallowWater(sza=30, vza=10, azi=135)   # model='poly2_fd', default
   model.deep.B, model.deep.c                     # (g1, g2), illumination coefficient
   model.deep.diffuse_fraction([443, 560, 665])   # f_d of the invRrs table
   Rrs = model.Rrs(a, bb, rho, depth=2)           # a, bb: DataArrays with a wl coordinate
   Rrs = model.Rrs(a.values, bb.values, rho, depth=2, wl=wl)

The viewing zenith angle of the coefficients below the surface
(``level=0``) is the angle in water: :py:class:`~GRSshallowat.model.DeepWater`
refracts the viewing angle given in air.

The tutorial :doc:`tutorials/deep_water_models` compares this relationship
with those of Gordon et al. (1988), Lee et al. (1999) and the QAA
(Lee et al., 2002).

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
Eq. :eq:`rrs_shallow` tends to the deep water reflectance
(Eq. :eq:`rrs_deep`) for :math:`H \to \infty` and to :math:`\rho/\pi` for
:math:`H \to 0`.

Above-water reflectance
-----------------------

The above-water remote sensing reflectance of the shallow water accounts
for the transmission through the surface and the internal reflection (Lee et
al., 2002):

.. math::

   R_{rs} = \frac{\eta\, r_{rs}}{1 - \gamma\, r_{rs}}

and :py:func:`GRSshallowat.model.Rrs2rrs` gives the inverse relationship
(used for the invRrs deep water reflectance, see above). Lee et al. (2002)
use the constants :math:`\eta = 0.52` and :math:`\gamma = 1.7`.

**Transfer depending on the geometry (default).** Against OSOAA radiative transfer
computations (reflectances of the same simulations beneath and above the
surface, normalized by :math:`E_d` at each level), the constant coefficients
underestimate :math:`R_{rs}` by about 2 % for :math:`\theta_s \le 50°` and
overestimate it by 6-8 % at 70° and 17-19 % at 80°, the more so at large
viewing angles: :math:`\eta` decreases with the sun and viewing zenith
angles, and :math:`\gamma` increases with the sun zenith angle. The
coefficients fitted on OSOAA per sun and viewing zenith angle
(:py:data:`GRSshallowat.model.TRANSFER_OSOAA_ETA`,
:py:data:`GRSshallowat.model.TRANSFER_OSOAA_GAMMA`, bilinear interpolation by
:py:func:`GRSshallowat.model.transfer_coefficients`, sza 0-80°, vza 0-60°)
reduce the bias to less than 0.4 % up to sza 70° (1 % at 80°), with an RMS
of 1.2-1.7 %. Values at nadir and at a viewing angle of 50°:

.. list-table::
   :header-rows: 1

   * - :math:`\theta_s` (deg)
     - 0
     - 20
     - 40
     - 50
     - 60
     - 70
     - 80
   * - :math:`\eta`, :math:`\theta_v = 0°`
     - 0.533
     - 0.533
     - 0.532
     - 0.527
     - 0.515
     - 0.486
     - 0.438
   * - :math:`\eta`, :math:`\theta_v = 50°`
     - 0.523
     - 0.523
     - 0.521
     - 0.517
     - 0.506
     - 0.478
     - 0.43
   * - :math:`\gamma`, :math:`\theta_v = 0°`
     - 1.57
     - 1.62
     - 1.72
     - 1.79
     - 1.88
     - 2.04
     - 2.42
   * - :math:`\gamma`, :math:`\theta_v = 50°`
     - 1.57
     - 1.59
     - 1.64
     - 1.67
     - 1.73
     - 1.85
     - 2.2

.. code-block:: python

   model = sw.ShallowWater(sza=60, vza=10)        # default: eta, gamma of OSOAA, follow set_geometry
   Rrs = sw.rrs2Rrs(rrs, sza=60, vza=10)          # same coefficients for the standalone function

   # constant transfer of Lee et al. (2002)
   model = sw.ShallowWater(sza=60, vza=10, transfer='lee2002')     # or eta=0.52, gamma=1.7
   Rrs = sw.rrs2Rrs(rrs)                                           # no angles: eta=0.52, gamma=1.7

:py:class:`GRSshallowat.model.ShallowWater` uses the coefficients fitted on
OSOAA by default (``transfer='osoaa'``; for viewing angles of 60-62.4°, those
at 60°); giving ``eta`` or ``gamma``, or ``transfer='lee2002'``, selects the
constant transfer. :py:func:`GRSshallowat.model.rrs2Rrs` and
:py:func:`GRSshallowat.model.Rrs2rrs` keep the constants unless ``sza`` and
``vza`` are given. Compared with the constant transfer, the default changes
:math:`R_{rs}` where the bottom dominates by about +2 % at sza 30° and vza
10°, little at vza 50°, and -5 to -8 % at sza 70° (``level=1``; with
``level=0``, at all depths). See the research notebook
:doc:`tutorials/research/level_comparison` (section 8).

Usage
-----

All inputs broadcast against each other, with numpy arrays or
``xarray.DataArray``. Give the depth with its own dimension to get one
spectrum per depth:

.. code-block:: python

   import numpy as np
   import xarray as xr
   import GRSshallowat as sw

   wl = np.arange(400, 801, 5.)
   a, bb = sw.water_iops(wl, a_nw=0.3 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
   rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')

   model = sw.ShallowWater(sza=30, vza=10, azi=135)
   depths = [0.5, 1, 2, 5, 10]
   depth = xr.DataArray(depths, coords={'depth': depths})
   Rrs = model.Rrs(a, bb, rho, depth)                 # (wl, depth)
   frac = model.bottom_contribution(a, bb, rho, depth)  # share of the bottom

References
----------

- invRrs, T. Harmel: inversion of the remote sensing reflectance of clear to
  extremely turbid waters, https://github.com/Tristanovsk/invRrs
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
