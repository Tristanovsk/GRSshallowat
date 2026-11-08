r'''
Semi-analytical model of the remote sensing reflectance of optically shallow
waters (Lee et al., 1998, 1999).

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

Pure water optical properties and refractive index come from
`invRrs <https://invrrs.readthedocs.io>`_.
'''

import numpy as np
import xarray as xr

from invRrs.data.auxdata import iopw
from invRrs.data.water_refractive_index.auxdata import WaterRefractiveIndex

#: Coefficients :math:`(g_0, g_1)` of :math:`r_{rs}^{dp} = (g_0 + g_1 u)\, u`
G_COEFS = {
    'qaa': (0.089, 0.125),  # Lee et al. (2002), QAA
    'lee1999': (0.084, 0.17),  # Lee et al. (1999)
    'gordon1988': (0.0949, 0.0794),  # Gordon et al. (1988)
}

#: Coefficients :math:`(D_0, D_1)` of the path elongation factor
#: :math:`D_u^C = D_0 (1 + D_1 u)^{0.5}` of the water column (Lee et al., 1999)
DU_COLUMN = (1.03, 2.4)
#: Coefficients :math:`(D_0, D_1)` of the path elongation factor
#: :math:`D_u^B = D_0 (1 + D_1 u)^{0.5}` of the bottom (Lee et al., 1999)
DU_BOTTOM = (1.04, 5.4)


def _get_g(g):
    if isinstance(g, str):
        try:
            return G_COEFS[g]
        except KeyError:
            raise ValueError('unknown g coefficients {}, choose from {}'.format(g, list(G_COEFS)))
    return tuple(g)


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


def u_to_rrs(u, g='qaa'):
    r'''
    Subsurface remote sensing reflectance of optically deep water:

    .. math:: r_{rs}^{dp} = g_0 u + g_1 u^2, \quad u = \frac{b_b}{a + b_b}

    :param u: backscattering albedo :math:`b_b/(a+b_b)`
    :param g: name of the coefficient set in :data:`G_COEFS` or tuple (g0, g1)
    :return: :math:`r_{rs}^{dp}` (sr-1)
    '''
    g0, g1 = _get_g(g)
    return g0 * u + g1 * u ** 2


def rrs_to_u(rrs, g='qaa'):
    r'''
    Backscattering albedo from the subsurface remote sensing reflectance,
    positive root of :func:`u_to_rrs`:

    .. math:: u = \frac{-g_0 + \sqrt{g_0^2 + 4 g_1 r_{rs}}}{2 g_1}

    :param rrs: subsurface remote sensing reflectance (sr-1)
    :param g: name of the coefficient set in :data:`G_COEFS` or tuple (g0, g1)
    :return: :math:`u = b_b/(a+b_b)`
    '''
    g0, g1 = _get_g(g)
    return (-g0 + np.sqrt(g0 ** 2 + 4 * g1 * rrs)) / (2 * g1)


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


class ShallowWater:
    r'''
    Forward model of the remote sensing reflectance of optically shallow
    waters of Lee et al. (1998, 1999).

    :param sza: sun zenith angle (deg)
    :param vza: viewing zenith angle (deg)
    :param g: coefficients of the deep water :math:`r_{rs}(u)` relationship,
        name in :data:`G_COEFS` or tuple (g0, g1)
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
        rho = sw.bottom.load_bottom().reflectance.sel(name='Average White Sand').interp(wl=wl)
        Rrs = sw.ShallowWater(sza=30).Rrs(a, bb, rho, depth=2)
    '''

    def __init__(self, sza=30., vza=0., g='qaa', nw=None, Twater=20, salinity=35,
                 eta=0.52, gamma=1.7):
        if nw is None:
            nw = float(WaterRefractiveIndex().n_harmel(np.array([550.]), temp_C=Twater,
                                                       salinity=salinity)[0])
        self.nw = nw
        self.g = _get_g(g)
        self.eta = eta
        self.gamma = gamma
        self.set_geometry(sza, vza)

    def set_geometry(self, sza, vza=0.):
        '''
        Set the sun and viewing zenith angles (deg) and their refracted values.
        '''
        self.sza, self.vza = sza, vza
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
        return u_to_rrs(bb / (a + bb), self.g)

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

    def Rrs_deep(self, a, bb):
        '''
        Above-water remote sensing reflectance of optically deep water (sr-1).
        '''
        return rrs2Rrs(self.rrs_deep(a, bb), self.eta, self.gamma)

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
        :param sigma: uncertainty of `Rrs` to weight the residuals (scalar or array)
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
