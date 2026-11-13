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

import functools
import threading

import numpy as np
from scipy.interpolate import RegularGridInterpolator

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


@functools.lru_cache(maxsize=None)
def _iopw():
    # tables of pure (sea)water read once per process (iopw() reads several csv files)
    return iopw()


_iopw_lock = threading.Lock()


def _pure_water(wl, Twater, salinity):
    # get_iopw stores its results as attributes of the shared iopw instance
    with _iopw_lock:
        return _iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)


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
    aw, bbw = _pure_water(wl, Twater, salinity)
    a = (aw + a_nw).rename('a')
    bb = (bbw + bb_p).rename('bb')
    return a, bb


@functools.lru_cache(maxsize=None)
def _aphy_star(species):
    from invRrs.utils import data
    return data().load_iop_phyto(species)[0]


def phyto_absorption(wl, species='Bricaud1995'):
    r'''
    Chl-a specific absorption coefficient of phytoplankton
    :math:`a^*_{phy}(\lambda)` (m2 mg-1) of invRrs
    (:py:meth:`invRrs.utils.data.load_iop_phyto`), interpolated at `wl`.

    :param wl: wavelength (nm), 350 to 800
    :param species: dataset of invRrs, e.g. 'Bricaud1995' or 'Ciotti2002_Sf03'
    :return: numpy array on `wl`
    '''
    wl = np.asarray(wl, dtype=float)
    return _aphy_star(species).interp(wl=wl).values


def iop_model(wl, chl=1., ag440=0.1, bbp550=0.01, S_g=0.015, Y=1., species='Bricaud1995',
              Twater=20, salinity=0):
    r'''
    Total IOPs of the water column from three parameters (Chl-a, absorption of
    CDOM and detritus, particulate backscattering), as in the shallow water
    inversion of Lee et al. (1999):

    .. math::

        a &= a_w + \mathrm{Chl}\, a^*_{phy}(\lambda) + a_{g}(440)\, e^{-S_g(\lambda - 440)} \\
        b_b &= b_{bw} + b_{bp}(550) \left(\frac{550}{\lambda}\right)^Y

    :param wl: wavelength (nm), 350 to 800
    :param chl: Chl-a concentration (mg m-3)
    :param ag440: absorption of CDOM and detritus at 440 nm (m-1)
    :param bbp550: particulate backscattering at 550 nm (m-1)
    :param S_g: spectral slope of the CDOM and detritus absorption (nm-1)
    :param Y: spectral slope of the particulate backscattering
    :param species: phytoplankton absorption dataset (:func:`phyto_absorption`)
    :param Twater: water temperature (deg C)
    :param salinity: salinity (PSU)
    :return: a, bb (xarray.DataArray on `wl`, m-1)
    '''
    wl = np.asarray(wl, dtype=float)
    a_nw = chl * phyto_absorption(wl, species) + ag440 * np.exp(-S_g * (wl - 440))
    bb_p = bbp550 * (550 / wl) ** Y
    return water_iops(wl, a_nw=a_nw, bb_p=bb_p, Twater=Twater, salinity=salinity)


def _stick_breaking(v):
    r'''
    Fractions :math:`f_i \ge 0` with :math:`\sum f_i = 1` from :math:`n - 1`
    values :math:`v_i \in [0, 1]`: :math:`f_i = v_i \prod_{j<i} (1 - v_j)`,
    :math:`f_n = \prod_{j<n} (1 - v_j)`.
    '''
    f = np.empty(len(v) + 1)
    rest = 1.
    for i, vi in enumerate(v):
        f[i] = rest * vi
        rest *= 1. - vi
    f[-1] = rest
    return f


def _stick_breaking_jac(v):
    r'''
    Jacobian :math:`\partial f_i / \partial v_k` of :func:`_stick_breaking`,
    array of shape (n, n - 1); computed with products (no division by
    :math:`1 - v_k`, which can be zero at the bounds).
    '''
    v = np.asarray(v, dtype=float)
    n = len(v)
    J = np.zeros((n + 1, n))
    for k in range(n):
        others = 1. - v
        others[k] = 1.
        cp = np.concatenate([[1.], np.cumprod(others)])  # cp[i] = prod_{j<i, j!=k} (1 - v_j)
        J[k, k] = cp[k]
        J[k + 1:n, k] = -v[k + 1:] * cp[k + 1:n]
        J[n, k] = -cp[n]
    return J


class _BottomMixture:
    '''
    Fitted parameters of a linear mixture of bottom end-members: fractions
    summing to one (stick-breaking, `sum_to_one=True`) or independent
    fractions between 0 and 1.
    '''

    def __init__(self, rho_endmembers, sum_to_one=False):
        self.rho = np.atleast_2d(np.asarray(rho_endmembers, dtype=float))
        self.n_em = self.rho.shape[0]
        self.sum_to_one = sum_to_one
        n = self.n_em - 1 if sum_to_one else self.n_em
        # initial values: equal fractions
        self.x0 = 1. / (self.n_em - np.arange(n)) if sum_to_one else np.full(n, 1. / self.n_em)
        self.lower = np.zeros(n)
        self.upper = np.ones(n)

    def fractions(self, x):
        return _stick_breaking(x) if self.sum_to_one else np.asarray(x)

    def reflectance(self, x):
        return self.fractions(x) @ self.rho

    def fractions_jac(self, x):
        '''Jacobian of the fractions with respect to the parameters, (n_em, n_param).'''
        return _stick_breaking_jac(x) if self.sum_to_one else np.eye(self.n_em)


@functools.lru_cache(maxsize=None)
def _deep_lut(level, model):
    '''
    Look-up table of the invRrs deep water relationship at `level` and the
    trilinear interpolator of its fit error on (sza, vza, azi), same values as
    ``rmse.interp(sza=, vza=, azi=)`` and NaN outside the grid. Shared by all
    the :class:`DeepWater` instances.
    '''
    lut = load_lut(LUT_BB_A_FILE).sel(level=level).squeeze()
    rmse = lut.rmse.sel(model=model).transpose('sza', 'vza', 'azi')
    rmse_interp = RegularGridInterpolator((rmse.sza.values, rmse.vza.values, rmse.azi.values),
                                          rmse.values, bounds_error=False, fill_value=np.nan)
    return lut, rmse_interp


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
        self.lut_coef, self._rmse_interp = _deep_lut(level, self.model)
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
        self.rmse = float(self._rmse_interp([sza, vza, azi])[0])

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
        self.Twater = Twater
        self.salinity = salinity
        self.eta = eta
        self.gamma = gamma
        self.deep = DeepWater(sza=sza, vza=vza, azi=azi, level=level)
        self.level = level
        self._set_angles(sza, vza, azi)

    def set_geometry(self, sza, vza=0., azi=135.):
        '''
        Set the sun and viewing zenith angles and the relative azimuth (deg),
        the refracted angles and the coefficients of the deep water relationship.
        '''
        self.deep.set_coef(sza=sza, vza=vza, azi=azi)
        self._set_angles(sza, vza, azi)

    def _set_angles(self, sza, vza, azi):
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
                         sigma=None, sum_to_one=False):
        r'''
        Retrieve the depth and the fractions of bottom end-members from an
        above-water remote sensing reflectance, the IOPs of the water column
        being known (bounded least squares, :py:func:`scipy.optimize.least_squares`).

        The bottom reflectance is a linear mixture
        :math:`\rho = \sum_i f_i \rho_i` with :math:`f_i \ge 0`. With
        `sum_to_one` (default), :math:`\sum_i f_i = 1`, so that a dark shallow
        bottom cannot mimic a bright deep one and the depth is better
        constrained. Otherwise, each :math:`f_i` is independently between 0
        and 1 (e.g., a single end-member scaled by a brightness factor).

        :param Rrs: above-water remote sensing reflectance (sr-1), array on `wl`
        :param a: total absorption coefficient (m-1), array on `wl`
        :param bb: total backscattering coefficient (m-1), array on `wl`
        :param rho_endmembers: bottom reflectances, array of shape (n_endmembers, n_wl)
        :param depth_init: initial depth (m)
        :param depth_bounds: (min, max) depth (m)
        :param sigma: uncertainty of `Rrs` to weight the residuals (scalar or
            array); the fit error of the deep water relationship
            (`self.deep.rmse`) is a reasonable lower bound
        :param sum_to_one: constrain the bottom fractions to sum to one
        :return: dict with `depth`, `fractions`, `Rrs` (fitted) and the scipy
            `result`
        '''
        from scipy.optimize import least_squares

        Rrs = np.asarray(Rrs, dtype=float)
        a = np.asarray(a, dtype=float)
        bb = np.asarray(bb, dtype=float)
        mix = _BottomMixture(rho_endmembers, sum_to_one)
        sig = 1. if sigma is None else np.asarray(sigma, dtype=float)
        valid = np.isfinite(Rrs) & np.isfinite(a) & np.isfinite(bb) & np.all(np.isfinite(mix.rho), axis=0)

        def model(x):
            return self.Rrs(a, bb, mix.reflectance(x[1:]), x[0])

        # the IOPs are fixed: deep water reflectance and attenuations computed
        # once, on the valid wavelengths
        rrs_dp = self.rrs_deep(a, bb)[valid]
        K_C, K_B = (K[valid] for K in self.attenuation(a, bb))
        rho_pi = mix.rho[:, valid] / np.pi
        Rrs_v = Rrs[valid]
        sig_v = np.broadcast_to(sig, Rrs.shape)[valid]
        eta, gamma = self.eta, self.gamma

        def terms(x):
            T_C, T_B = np.exp(-K_C * x[0]), np.exp(-K_B * x[0])
            bottom = mix.fractions(x[1:]) @ rho_pi
            rrs = rrs_dp * (1 - T_C) + bottom * T_B
            return rrs, T_C, T_B, bottom

        def residual(x):
            rrs = terms(x)[0]
            return (eta * rrs / (1 - gamma * rrs) - Rrs_v) / sig_v

        def jacobian(x):
            # analytic derivatives of rrs2Rrs(rrs(depth, fractions)) / sigma
            rrs, T_C, T_B, bottom = terms(x)
            dRrs_drrs = eta / (1 - gamma * rrs) ** 2 / sig_v
            d_depth = rrs_dp * K_C * T_C - K_B * bottom * T_B
            d_param = (mix.fractions_jac(x[1:]).T @ rho_pi) * T_B  # (n_param, n_wl)
            return dRrs_drrs[:, None] * np.column_stack([d_depth, d_param.T])

        x0 = np.concatenate([[depth_init], mix.x0])
        lower = np.concatenate([[depth_bounds[0]], mix.lower])
        upper = np.concatenate([[depth_bounds[1]], mix.upper])
        result = least_squares(residual, x0, jac=jacobian, bounds=(lower, upper))
        return {'depth': result.x[0], 'fractions': mix.fractions(result.x[1:]), 'Rrs': model(result.x),
                'result': result}

    def fit_iops_depth_bottom(self, Rrs, wl, rho_endmembers, chl_init=1., ag440_init=0.1, bbp550_init=0.01,
                              depth_init=2., chl_bounds=(0.01, 100.), ag440_bounds=(1e-4, 5.),
                              bbp550_bounds=(1e-5, 1.), depth_bounds=(0.01, 30.), S_g=0.015, Y=1.,
                              species='Bricaud1995', sigma=None, sum_to_one=False):
        r'''
        Retrieve the IOPs of the water column, the depth and the fractions of
        bottom end-members from an above-water remote sensing reflectance
        (Lee et al., 1999). The IOPs are those of :func:`iop_model`: Chl-a,
        absorption of CDOM and detritus at 440 nm and particulate
        backscattering at 550 nm (fitted in log10); the spectral slopes `S_g`
        and `Y` are fixed. The bottom is a mixture of end-members as in
        :meth:`fit_depth_bottom`. The temperature and salinity of pure water
        are those of the model.

        Different combinations of IOPs, depth and bottom can give nearly the
        same Rrs, mostly for deep or dark bottoms: check `result.cost` and, if
        needed, restart from other initial values.

        :param Rrs: above-water remote sensing reflectance (sr-1), array on `wl`
        :param wl: wavelength (nm), 350 to 800
        :param rho_endmembers: bottom reflectances, array of shape (n_endmembers, n_wl)
        :param chl_init: initial Chl-a (mg m-3)
        :param ag440_init: initial absorption of CDOM and detritus at 440 nm (m-1)
        :param bbp550_init: initial particulate backscattering at 550 nm (m-1)
        :param depth_init: initial depth (m)
        :param chl_bounds: (min, max) Chl-a (mg m-3)
        :param ag440_bounds: (min, max) absorption of CDOM and detritus at 440 nm (m-1)
        :param bbp550_bounds: (min, max) particulate backscattering at 550 nm (m-1)
        :param depth_bounds: (min, max) depth (m)
        :param S_g: spectral slope of the CDOM and detritus absorption (nm-1)
        :param Y: spectral slope of the particulate backscattering
        :param species: phytoplankton absorption dataset (:func:`phyto_absorption`)
        :param sigma: uncertainty of `Rrs` to weight the residuals (scalar or array)
        :param sum_to_one: constrain the bottom fractions to sum to one
        :return: dict with `chl`, `ag440`, `bbp550`, `depth`, `fractions`, the
            fitted `a`, `bb` and `Rrs`, and the scipy `result`
        '''
        from scipy.optimize import least_squares

        Rrs = np.asarray(Rrs, dtype=float)
        wl = np.asarray(wl, dtype=float)
        mix = _BottomMixture(rho_endmembers, sum_to_one)
        sig = 1. if sigma is None else np.asarray(sigma, dtype=float)
        # spectral shapes, computed once
        aw, bbw = _pure_water(wl, self.Twater, self.salinity)
        aw, bbw = np.asarray(aw, dtype=float), np.asarray(bbw, dtype=float)
        aphy = phyto_absorption(wl, species)
        ag = np.exp(-S_g * (wl - 440))
        bbp = (550 / wl) ** Y
        valid = np.isfinite(Rrs) & np.isfinite(aw) & np.isfinite(aphy) & np.all(np.isfinite(mix.rho), axis=0)

        def iops(x):
            chl, ag440, bbp550 = 10 ** x[:3]
            return aw + chl * aphy + ag440 * ag, bbw + bbp550 * bbp

        def model(x):
            a, bb = iops(x)
            return self.Rrs(a, bb, mix.reflectance(x[4:]), x[3])

        def residual(x):
            res = (model(x) - Rrs) / sig
            return res[valid]

        log = np.log10
        x0 = np.concatenate([log([chl_init, ag440_init, bbp550_init]), [depth_init], mix.x0])
        lower = np.concatenate([log([chl_bounds[0], ag440_bounds[0], bbp550_bounds[0]]), [depth_bounds[0]],
                                mix.lower])
        upper = np.concatenate([log([chl_bounds[1], ag440_bounds[1], bbp550_bounds[1]]), [depth_bounds[1]],
                                mix.upper])
        x0 = np.clip(x0, lower, upper)
        result = least_squares(residual, x0, bounds=(lower, upper), x_scale='jac')
        a, bb = iops(result.x)
        chl, ag440, bbp550 = 10 ** result.x[:3]
        return {'chl': chl, 'ag440': ag440, 'bbp550': bbp550, 'depth': result.x[3],
                'fractions': mix.fractions(result.x[4:]), 'a': a, 'bb': bb, 'Rrs': model(result.x),
                'result': result}
