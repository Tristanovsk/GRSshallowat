r'''
Semi-analytical model of the remote sensing reflectance of optically shallow
waters (Lee et al., 1998, 1999), with the optically deep water reflectance of
`invRrs <https://github.com/Tristanovsk/invRrs>`__.

The subsurface remote sensing reflectance :math:`r_{rs}` is the sum of the
contribution of the water column and of the bottom:

.. math::

    r_{rs} = r_{rs}^{dp}\left[1 - e^{-\left(\frac{1}{\cos\theta_w}
             + \frac{D_u^C}{\cos\theta_v}\right)\kappa H}\right]
             + \frac{\rho}{\pi}\, e^{-\left(\frac{1}{\cos\theta_w}
             + \frac{D_u^B}{\cos\theta_v}\right)\kappa H}

with :math:`\kappa = a + b_b`, :math:`u = b_b/\kappa`, the depth :math:`H`,
the bottom irradiance reflectance :math:`\rho` and the underwater sun and
viewing zenith angles :math:`\theta_w` and :math:`\theta_v`.

The optically deep water reflectance :math:`r_{rs}^{dp}` comes from the
relationship of invRrs fitted on vector radiative transfer computations
(:class:`DeepWater`). The optical properties of pure seawater and the
refractive index of water also come from invRrs.
'''

import numpy as np

from invRrs.data.auxdata import iopw
from invRrs.data.water_refractive_index.auxdata import WaterRefractiveIndex
from invRrs.solver import Rrs_inversion, load_lut, LUT_BB_A_FILE

#: Coefficients :math:`(D_0, D_1)` of the path elongation factor
#: :math:`D_u^C = D_0 (1 + D_1 u)^{0.5}` of the water column (Lee et al., 1999)
DU_COLUMN = (1.03, 2.4)
#: Coefficients :math:`(D_0, D_1)` of the path elongation factor
#: :math:`D_u^B = D_0 (1 + D_1 u)^{0.5}` of the bottom (Lee et al., 1999)
DU_BOTTOM = (1.04, 5.4)


def Rrs2rrs(Rrs, eta=0.52, gamma=1.7):
    r'''
    Convert the above-water remote sensing reflectance into the subsurface one
    (Lee et al., 2002):

    .. math:: r_{rs} = \frac{R_{rs}}{\eta + \gamma R_{rs}}

    :param Rrs: above-water remote sensing reflectance (sr-1)
    :param eta: water-to-air transmittance factor
    :param gamma: internal reflection factor
    :return: subsurface remote sensing reflectance (sr-1)
    '''
    return Rrs / (eta + gamma * Rrs)


def rrs2Rrs(rrs, eta=0.52, gamma=1.7):
    r'''
    Convert the subsurface remote sensing reflectance into the above-water one,
    inverse of :func:`Rrs2rrs`:

    .. math:: R_{rs} = \frac{\eta\, r_{rs}}{1 - \gamma r_{rs}}

    :param rrs: subsurface remote sensing reflectance (sr-1)
    :param eta: water-to-air transmittance factor
    :param gamma: internal reflection factor
    :return: above-water remote sensing reflectance (sr-1)
    '''
    return eta * rrs / (1 - gamma * rrs)


def theta_air2water(theta, nw=1.34):
    r'''
    Refracted zenith angle below the surface (Snell's law):
    :math:`\sin\theta_w = \sin\theta / n_w`.

    :param theta: zenith angle in air (deg)
    :param nw: water refractive index
    :return: zenith angle in water (deg)
    '''
    return np.degrees(np.arcsin(np.sin(np.radians(theta)) / nw))


def Du(u, coef):
    r'''
    Path elongation factor of upwelling photons (Lee et al., 1999):
    :math:`D_u = D_0 (1 + D_1 u)^{0.5}`.

    :param u: backscattering albedo :math:`b_b/(a+b_b)`
    :param coef: (D0, D1), :data:`DU_COLUMN` for the water column or
        :data:`DU_BOTTOM` for the bottom
    '''
    return coef[0] * (1 + coef[1] * u) ** 0.5


def water_iops(wl, a_nw=0., bb_p=0., Twater=20, salinity=0):
    r'''
    Total absorption and backscattering coefficients of the water column,
    adding the pure (sea)water contribution of
    :py:class:`invRrs.data.auxdata.iopw` to the non-water components:

    .. math::

        a = a_w(T, S) + a_{nw}, \quad b_b = b_{bw} + b_{bp}

    :param wl: wavelength (nm)
    :param a_nw: non-water absorption (m-1), scalar or array on `wl`
    :param bb_p: particulate backscattering (m-1), scalar or array on `wl`
    :param Twater: water temperature (deg C)
    :param salinity: salinity (PSU)
    :return: a, bb (xarray.DataArray on `wl`, m-1)
    '''
    wl = np.asarray(wl, dtype=float)
    aw, bbw = iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
    a = (aw + a_nw).rename('a')
    bb = (bbw + bb_p).rename('bb')
    return a, bb


class DeepWater(Rrs_inversion):
    r'''
    Remote sensing reflectance of optically deep water from invRrs: the
    saturating power law of :math:`x = b_b/a` (``iop_var='bb_a'``,
    ``model='grow_pow'``)

    .. math::

        R_{rs}^{dp} = \frac{g_1\, x^{g_3}}{g_2 + x^{g_3}}

    whose coefficients were fitted on OSOAA vector radiative transfer
    computations (polarization, rough sea surface) and are interpolated at the
    observation geometry (:py:meth:`invRrs.solver.Rrs_inversion.set_coef`).

    Only the look-up table of the coefficients is loaded: the other
    attributes of :py:class:`invRrs.solver.Rrs_inversion` (constituent IOPs,
    sensor bands) are not needed.

    :param sza: sun zenith angle (deg), 0 to 80
    :param vza: viewing zenith angle (deg), 0 to 62.4
    :param azi: relative azimuth angle between sun and viewing directions
        (deg), 0 to 180
    :param level: 1 for above water (0+, default), 0 for just below the surface (0-)
    '''
    iop_var = 'bb_a'
    model = 'grow_pow'

    def __init__(self, sza=30., vza=0., azi=135., level=1):
        if level not in (0, 1):
            raise ValueError('level must be 0 (0-) or 1 (0+), got {!r}'.format(level))
        self.level = level
        lut = load_lut(LUT_BB_A_FILE).sel(level=level).squeeze()
        self.lut_coef = lut
        self._rmse_lut = lut.rmse.sel(model=self.model)
        self.set_coef(sza=sza, vza=vza, azi=azi)

    def set_coef(self, sza=30., vza=0., azi=135.):
        '''
        Interpolate the coefficients of the relationship at the geometry
        (see :py:meth:`invRrs.solver.Rrs_inversion.set_coef`) and the root
        mean square error of the fit (`rmse`, sr-1).
        '''
        super().set_coef(sza=sza, vza=vza, azi=azi)
        # numpy coefficients so that grow_pow keeps the coordinates of its input
        B = np.asarray(self.B, dtype=float)
        if not np.all(np.isfinite(B)):
            raise ValueError('geometry outside the invRrs look-up table: sza={}, vza={}, azi={} '
                             '(sza 0-80, vza 0-62.4, azi 0-180 deg)'.format(sza, vza, azi))
        self.B = B
        self.sza, self.vza, self.azi = sza, vza, azi
        #: root mean square error of the fitted relationship (sr-1)
        self.rmse = float(self._rmse_lut.interp(sza=sza, vza=vza, azi=azi))

    def __call__(self, a, bb):
        '''
        Remote sensing reflectance of optically deep water (sr-1), above water
        for `level=1`, just below the surface for `level=0`.

        :param a: total absorption coefficient (m-1)
        :param bb: total backscattering coefficient (m-1)
        '''
        return self.grow_pow(bb / a)


class ShallowWater:
    r'''
    Forward model of the remote sensing reflectance of optically shallow
    waters of Lee et al. (1998, 1999), with the optically deep water
    reflectance of invRrs (:class:`DeepWater`).

    With ``level=1`` (default), the above-water deep water reflectance of
    invRrs is converted into :math:`r_{rs}^{dp}` with :func:`Rrs2rrs`, so that
    :meth:`Rrs` tends exactly to the invRrs reflectance for large depths. With
    ``level=0``, the subsurface relationship of invRrs gives
    :math:`r_{rs}^{dp}` directly (its fit error is about twice larger).

    :param sza: sun zenith angle (deg), 0 to 80
    :param vza: viewing zenith angle (deg), 0 to 62.4
    :param azi: relative azimuth angle between sun and viewing directions (deg)
    :param level: level of the invRrs deep water relationship, 1 (0+) or 0 (0-)
    :param nw: water refractive index used to refract the angles; if None,
        computed at 550 nm from `Twater` and `salinity` with
        :py:meth:`invRrs.data.water_refractive_index.auxdata.WaterRefractiveIndex.n_harmel`
    :param Twater: water temperature (deg C)
    :param salinity: salinity (PSU)
    :param eta: water-to-air transmittance factor (see :func:`rrs2Rrs`)
    :param gamma: internal reflection factor (see :func:`rrs2Rrs`)

    Example::

        import numpy as np
        import shallowat as sw

        wl = np.arange(400, 801, 5.)
        a, bb = sw.water_iops(wl, a_nw=0.1 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
        rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')
        Rrs = sw.ShallowWater(sza=30, vza=10, azi=135).Rrs(a, bb, rho, depth=2)
    '''

    def __init__(self, sza=30., vza=0., azi=135., level=1, nw=None, Twater=20, salinity=35,
                 eta=0.52, gamma=1.7):
        if nw is None:
            nw = float(WaterRefractiveIndex().n_harmel(np.array([550.]), temp_C=Twater,
                                                       salinity=salinity)[0])
        self.nw = nw
        self.eta = eta
        self.gamma = gamma
        self.deep = DeepWater(sza=sza, vza=vza, azi=azi, level=level)
        self.level = level
        self.set_geometry(sza, vza, azi)

    def set_geometry(self, sza, vza=0., azi=135.):
        '''
        Set the sun and viewing zenith angles and the relative azimuth (deg),
        the refracted angles and the coefficients of the deep water relationship.
        '''
        self.deep.set_coef(sza=sza, vza=vza, azi=azi)
        self.sza, self.vza, self.azi = sza, vza, azi
        self.sza_w = theta_air2water(sza, self.nw)
        self.vza_w = theta_air2water(vza, self.nw)
        self.mu_s = np.cos(np.radians(self.sza_w))
        self.mu_v = np.cos(np.radians(self.vza_w))

    def rrs_deep(self, a, bb):
        r'''
        Subsurface remote sensing reflectance of optically deep water
        :math:`r_{rs}^{dp}` (sr-1).

        :param a: total absorption coefficient (m-1)
        :param bb: total backscattering coefficient (m-1)
        '''
        if self.level == 1:
            return Rrs2rrs(self.deep(a, bb), self.eta, self.gamma)
        return self.deep(a, bb)

    def Rrs_deep(self, a, bb):
        '''
        Above-water remote sensing reflectance of optically deep water (sr-1).
        '''
        if self.level == 1:
            return self.deep(a, bb)
        return rrs2Rrs(self.deep(a, bb), self.eta, self.gamma)

    def attenuation(self, a, bb):
        r'''
        Attenuation coefficients (m-1) of the upwelling signal from the water
        column :math:`K_C` and from the bottom :math:`K_B`, such that the
        two-way transmittances are :math:`e^{-K_C H}` and :math:`e^{-K_B H}`:

        .. math::

            K_{C,B} = \kappa \left(\frac{1}{\cos\theta_w} + \frac{D_u^{C,B}}{\cos\theta_v}\right)

        :return: K_C, K_B
        '''
        kappa = a + bb
        u = bb / kappa
        K_C = kappa * (1 / self.mu_s + Du(u, DU_COLUMN) / self.mu_v)
        K_B = kappa * (1 / self.mu_s + Du(u, DU_BOTTOM) / self.mu_v)
        return K_C, K_B

    def rrs_components(self, a, bb, rho, depth):
        r'''
        Contributions of the water column and of the bottom to the subsurface
        remote sensing reflectance (sr-1).

        Inputs broadcast against each other: give, e.g., `depth` as an
        ``xarray.DataArray`` with a ``depth`` dimension to get a spectrum per
        depth.

        :param a: total absorption coefficient (m-1)
        :param bb: total backscattering coefficient (m-1)
        :param rho: bottom irradiance reflectance (unitless)
        :param depth: bottom depth (m)
        :return: rrs_column, rrs_bottom
        '''
        K_C, K_B = self.attenuation(a, bb)
        rrs_column = self.rrs_deep(a, bb) * (1 - np.exp(-K_C * depth))
        rrs_bottom = rho / np.pi * np.exp(-K_B * depth)
        return rrs_column, rrs_bottom

    def rrs(self, a, bb, rho, depth):
        '''
        Subsurface remote sensing reflectance (sr-1); see :meth:`rrs_components`.
        '''
        rrs_column, rrs_bottom = self.rrs_components(a, bb, rho, depth)
        return rrs_column + rrs_bottom

    def Rrs(self, a, bb, rho, depth):
        '''
        Above-water remote sensing reflectance (sr-1); see :meth:`rrs_components`.
        '''
        return rrs2Rrs(self.rrs(a, bb, rho, depth), self.eta, self.gamma)

    def bottom_contribution(self, a, bb, rho, depth):
        '''
        Fraction of the subsurface remote sensing reflectance coming from the
        bottom (0 to 1).
        '''
        rrs_column, rrs_bottom = self.rrs_components(a, bb, rho, depth)
        return rrs_bottom / (rrs_column + rrs_bottom)

    def fit_depth_bottom(self, Rrs, a, bb, rho_endmembers, depth_init=2., depth_bounds=(0.01, 30.),
                         sigma=None):
        r'''
        Retrieve the depth and the fractions of bottom end-members from an
        above-water remote sensing reflectance, the IOPs of the water column
        being known (bounded least squares, :py:func:`scipy.optimize.least_squares`).

        The bottom reflectance is a linear mixture
        :math:`\rho = \sum_i f_i \rho_i` with :math:`0 \le f_i \le 1`.

        :param Rrs: above-water remote sensing reflectance (sr-1), array on `wl`
        :param a: total absorption coefficient (m-1), array on `wl`
        :param bb: total backscattering coefficient (m-1), array on `wl`
        :param rho_endmembers: bottom reflectances, array of shape (n_endmembers, n_wl)
        :param depth_init: initial depth (m)
        :param depth_bounds: (min, max) depth (m)
        :param sigma: uncertainty of `Rrs` to weight the residuals (scalar or
            array); the fit error of the deep water relationship
            (`self.deep.rmse`) is a reasonable lower bound
        :return: dict with `depth`, `fractions`, `Rrs` (fitted) and the scipy
            `result`
        '''
        from scipy.optimize import least_squares

        Rrs = np.asarray(Rrs, dtype=float)
        a = np.asarray(a, dtype=float)
        bb = np.asarray(bb, dtype=float)
        rho_em = np.atleast_2d(np.asarray(rho_endmembers, dtype=float))
        n_em = rho_em.shape[0]
        sig = 1. if sigma is None else np.asarray(sigma, dtype=float)
        valid = np.isfinite(Rrs) & np.isfinite(a) & np.isfinite(bb) & np.all(np.isfinite(rho_em), axis=0)

        def model(x):
            return self.Rrs(a, bb, x[1:] @ rho_em, x[0])

        def residual(x):
            res = (model(x) - Rrs) / sig
            return res[valid]

        x0 = np.concatenate([[depth_init], np.full(n_em, 1. / n_em)])
        lower = np.concatenate([[depth_bounds[0]], np.zeros(n_em)])
        upper = np.concatenate([[depth_bounds[1]], np.ones(n_em)])
        result = least_squares(residual, x0, bounds=(lower, upper))
        return {'depth': result.x[0], 'fractions': result.x[1:], 'Rrs': model(result.x), 'result': result}
