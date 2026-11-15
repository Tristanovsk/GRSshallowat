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
try:
    # invRrs >= 1.4: forward model in invRrs.forward (invRrs.solver only re-exports it)
    from invRrs.forward import ForwardModel, load_lut, LUT_BB_A_FILE, LUT_ED_FD_FILE
except ModuleNotFoundError as err:  # pragma: no cover
    if err.name != 'invRrs.forward':
        raise
    raise ImportError('shallowat needs invRrs >= 1.4 (module invRrs.forward): '
                      'update it from https://github.com/Tristanovsk/invRrs') from err

#: Coefficients :math:`(D_0, D_1)` of the path elongation factor
#: :math:`D_u^C = D_0 (1 + D_1 u)^{0.5}` of the water column (Lee et al., 1999)
DU_COLUMN = (1.03, 2.4)
#: Coefficients :math:`(D_0, D_1)` of the path elongation factor
#: :math:`D_u^B = D_0 (1 + D_1 u)^{0.5}` of the bottom (Lee et al., 1999)
DU_BOTTOM = (1.04, 5.4)


#: Coefficients :math:`(\eta, \gamma)` of the transfer across the surface of
#: Lee et al. (2002), constant
TRANSFER_LEE2002 = (0.52, 1.7)

#: Coefficients :math:`(\eta, \gamma)` of the transfer across the surface
#: fitted per sun zenith angle (deg) on OSOAA vector radiative transfer
#: computations: :math:`L_w(0^+)/E_d(0^+)` against :math:`L_u(0^-)/E_d(0^-)`
#: for the 1944 simulations of the Ed-normalized invRrs relationships
#: (wavelengths 350-1020 nm, sediments, particle size distributions, refractive
#: indices), viewing angles 0-40° in air and relative azimuths 0-180°; least
#: squares on :math:`\ln R_{rs}`. Relative error of :math:`R_{rs}(0^+)` for
#: viewing angles 0-40°: median -0.3 to +0.2 % and RMS 1.3-1.6 % up to 70°
#: (+0.7 % and 7.7 % at 80°), against -2.2 to +6.4 % and 1.7-6.4 % with
#: :data:`TRANSFER_LEE2002` (+17 % at 80°); +1.5 to +2 % at 50° and +4.5 % at
#: 60° of viewing angle. Built by
#: ``docs/source/tutorials/research/data/fit_transfer_osoaa.py``.
TRANSFER_OSOAA = {
    0.0: (0.5318, 1.580),
    10.0: (0.5320, 1.586),
    20.0: (0.5320, 1.609),
    30.0: (0.5316, 1.645),
    40.0: (0.5301, 1.694),
    50.0: (0.5255, 1.756),
    60.0: (0.5133, 1.839),
    70.0: (0.4847, 1.984),
    80.0: (0.4364, 2.357),
}
_TRANSFER_SZA = np.array(list(TRANSFER_OSOAA))
_TRANSFER_COEF = np.array(list(TRANSFER_OSOAA.values()))


def transfer_coefficients(sza):
    r'''
    Coefficients :math:`(\eta, \gamma)` of the transfer across the surface
    (:func:`rrs2Rrs`) at the sun zenith angle `sza` (deg, 0 to 80), linearly
    interpolated in the table :data:`TRANSFER_OSOAA` fitted on OSOAA radiative
    transfer computations.

    :math:`\eta` decreases and :math:`\gamma` increases with the sun zenith
    angle; the constant values of Lee et al. (2002), 0.52 and 1.7, bias the
    above-water reflectance by about -2 % for :math:`\theta_s \le 50°` and
    by +6 % at 70° (viewing angles 0-40°), against less than 0.3 % with these
    coefficients. They are fitted for viewing angles up to 40°: beyond, the
    above-water reflectance is overestimated by about 2 % at 50° and 4.5 % at
    60° (the transfer decreases with the viewing angle). The dependence on the
    azimuth (< 0.5 %) is not included.

    :param sza: sun zenith angle (deg), scalar or array
    :return: eta, gamma (same shape as `sza`)
    '''
    sza_ = np.asarray(sza, dtype=float)
    if np.any((sza_ < 0) | (sza_ > _TRANSFER_SZA[-1])):
        raise ValueError('sza must be within 0-{:g} deg, got {}'.format(_TRANSFER_SZA[-1], sza))
    eta = np.interp(sza_, _TRANSFER_SZA, _TRANSFER_COEF[:, 0])
    gamma = np.interp(sza_, _TRANSFER_SZA, _TRANSFER_COEF[:, 1])
    if eta.ndim == 0:
        return float(eta), float(gamma)
    return eta, gamma


def _transfer(eta, gamma, sza):
    # coefficients of the transfer: constant (Lee et al., 2002, by default) or from the sun angle
    if sza is None:
        return (TRANSFER_LEE2002[0] if eta is None else eta,
                TRANSFER_LEE2002[1] if gamma is None else gamma)
    if eta is not None or gamma is not None:
        raise ValueError('give either sza (coefficients fitted on OSOAA) or eta and gamma, not both')
    eta, gamma = transfer_coefficients(sza)
    if hasattr(sza, 'dims'):
        # keep the coordinates of the sun angle (broadcast against the reflectance)
        eta, gamma = sza.copy(data=eta), sza.copy(data=gamma)
    return eta, gamma


def Rrs2rrs(Rrs, eta=None, gamma=None, sza=None):
    r'''
    Convert the above-water remote sensing reflectance into the subsurface one
    (Lee et al., 2002):

    .. math:: r_{rs} = \frac{R_{rs}}{\eta + \gamma R_{rs}}

    By default :math:`\eta = 0.52` and :math:`\gamma = 1.7`
    (:data:`TRANSFER_LEE2002`); with `sza`, the coefficients depend on the sun
    zenith angle (:func:`transfer_coefficients`, fitted on OSOAA).

    :param Rrs: above-water remote sensing reflectance (sr-1)
    :param eta: water-to-air transmittance factor (default 0.52)
    :param gamma: internal reflection factor (default 1.7)
    :param sza: sun zenith angle (deg, 0 to 80) of the coefficients fitted on
        OSOAA, instead of `eta` and `gamma`
    :return: subsurface remote sensing reflectance (sr-1)
    '''
    eta, gamma = _transfer(eta, gamma, sza)
    return Rrs / (eta + gamma * Rrs)


def rrs2Rrs(rrs, eta=None, gamma=None, sza=None):
    r'''
    Convert the subsurface remote sensing reflectance into the above-water one,
    inverse of :func:`Rrs2rrs`:

    .. math:: R_{rs} = \frac{\eta\, r_{rs}}{1 - \gamma r_{rs}}

    By default :math:`\eta = 0.52` and :math:`\gamma = 1.7` (Lee et al.,
    2002, :data:`TRANSFER_LEE2002`); with `sza`, the coefficients depend on the
    sun zenith angle (:func:`transfer_coefficients`, fitted on OSOAA, which
    removes the bias of the constant coefficients: -2 % for sza <= 50°, +6 %
    at 70°).

    :param rrs: subsurface remote sensing reflectance (sr-1)
    :param eta: water-to-air transmittance factor (default 0.52)
    :param gamma: internal reflection factor (default 1.7)
    :param sza: sun zenith angle (deg, 0 to 80) of the coefficients fitted on
        OSOAA, instead of `eta` and `gamma`
    :return: above-water remote sensing reflectance (sr-1)
    '''
    eta, gamma = _transfer(eta, gamma, sza)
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


#: Relationships of the optically deep water reflectance available in :class:`DeepWater`:
#: coefficient LUT of invRrs and whether they include the illumination term :math:`(1 + c f_d)`
DEEP_MODELS = {
    'grow_pow': dict(file=LUT_BB_A_FILE, fd=False),
    'poly2_fd': dict(file=LUT_ED_FD_FILE, fd=True),
    'grow_pow_k_fd': dict(file=LUT_ED_FD_FILE, fd=True),
}


@functools.lru_cache(maxsize=None)
def _deep_lut(level, model):
    '''
    Coefficients of the invRrs deep water relationship `model` at `level`
    (with the illumination coefficient `c` for the models normalized by
    :math:`E_d`), as the trilinear interpolator of (coefficients, rmse) on
    (sza, vza, azi), same values as ``lut.interp(sza=, vza=, azi=)`` and NaN
    outside the grid, and the LUT. Shared by all the :class:`DeepWater`
    instances.
    '''
    spec = DEEP_MODELS[model]
    lut = load_lut(spec['file'])
    if 'var' in lut.dims:
        lut = lut.sel(var='bb_a')
    lut = lut.sel(level=level, model=model)
    names = {'grow_pow': ['g1', 'g2', 'g3'], 'poly2_fd': ['g1', 'g2', 'c'],
             'grow_pow_k_fd': ['g1', 'g2', 'g3', 'c']}[model] + ['rmse']
    gs = lut[names].to_array().transpose('sza', 'vza', 'azi', 'variable')
    interp = RegularGridInterpolator((gs.sza.values, gs.vza.values, gs.azi.values), gs.values,
                                     bounds_error=False, fill_value=np.nan)
    return interp, lut


class DeepWater(ForwardModel):
    r'''
    Remote sensing reflectance of optically deep water from the IOP-reflectance
    relationships of invRrs, fitted on OSOAA vector radiative transfer
    computations (polarization, rough sea surface), with coefficients
    interpolated at the observation geometry.

    - ``model='grow_pow'`` (default): saturating power law of
      :math:`x = b_b/a` of the invRrs article,

      .. math::

          R_{rs}^{dp} = \frac{g_1\, x^{g_3}}{g_2 + x^{g_3}};

      its simulations were normalized at the top of the atmosphere
      (:math:`I/(\pi\mu_0)`), so that the reflectance includes the
      atmospheric transmittance of the simulations (0.73 at 350 nm, 0.95 at
      560 nm for :math:`\theta_s = 30°`).
    - ``model='poly2_fd'``: polynomial of :math:`u = b_b/(a+b_b)` fitted on
      the reflectances normalized by the downwelling irradiance
      (:math:`L_u(0^-)/E_d(0^-)`, :math:`L_w(0^+)/E_d(0^+)`), with an
      illumination term,

      .. math::

          R_{rs}^{dp} = (g_1 u + g_2 u^2)\,(1 + c\, f_d);

    - ``model='grow_pow_k_fd'``: same, with the saturating power law of
      :math:`x_k = b_b/(a + k\, a_{sed})` (:math:`k` = 0.136, `a_sed` the
      absorption of the mineral particles, included in `a`, 0 by default):
      for the same total absorption, absorbing minerals lower the reflectance.

    :math:`f_d = 1 - E_{d,dir}/E_d` is the diffuse fraction of the
    downwelling irradiance above the surface: by default the table of invRrs
    for the atmosphere of the simulations (fine aerosol, AOT(550) = 0.1) at
    the sun zenith angle, interpolated in wavelength
    (:meth:`diffuse_fraction`), or the values given with `fd` (e.g. measured).

    It derives from the forward model of invRrs,
    :py:class:`invRrs.forward.ForwardModel` (whose relationships it shares,
    e.g. ``grow_pow``), but only the look-up table of the coefficients is
    loaded: the other attributes (constituent IOPs, sensor bands) are not
    needed.

    :param sza: sun zenith angle (deg), 0 to 80
    :param vza: viewing zenith angle in air (deg), 0 to 62.4; refracted with
        `nw` for ``level=0``, whose coefficients are tabulated against the
        viewing angle in water
    :param azi: relative azimuth angle between sun and viewing directions
        (deg), 0 to 180
    :param level: 1 for above water (0+, default), 0 for just below the surface (0-)
    :param model: 'grow_pow' (default), 'poly2_fd' or 'grow_pow_k_fd'
    :param fd: diffuse fraction of the downwelling irradiance (scalar or
        array on the wavelengths of the IOPs) for the models '\*_fd'; None:
        table of invRrs
    :param nw: water refractive index used to refract `vza` for ``level=0``
    '''
    iop_var = 'bb_a'
    model = 'grow_pow'

    def __init__(self, sza=30., vza=0., azi=135., level=1, model='grow_pow', fd=None, nw=1.34):
        if level not in (0, 1):
            raise ValueError('level must be 0 (0-) or 1 (0+), got {!r}'.format(level))
        if model not in DEEP_MODELS:
            raise ValueError('model must be one of {}, got {!r}'.format(list(DEEP_MODELS), model))
        self.level = level
        self.model = model
        self.iop_var = 'bssa' if model == 'poly2_fd' else 'bb_a'
        self.nw = nw
        self._interp, self.lut_coef = _deep_lut(level, model)
        self.uses_fd = DEEP_MODELS[model]['fd']
        if self.uses_fd:
            self._fd_lut = self.lut_coef.fd
            self.k_sed = float(self.lut_coef.attrs.get('k_sed', 0.)) if model == 'grow_pow_k_fd' else 0.
        self.fd = fd
        self.set_coef(sza=sza, vza=vza, azi=azi)

    def set_coef(self, sza=30., vza=0., azi=135.):
        '''
        Interpolate the coefficients of the relationship (`B`, and `c` for
        the models '\\*_fd') and the root mean square error of the fit
        (`rmse`, sr-1) at the geometry.
        '''
        vza_lut = theta_air2water(vza, self.nw) if self.level == 0 else vza
        out = self._interp([sza, vza_lut, azi])[0]
        if not np.all(np.isfinite(out)):
            raise ValueError('geometry outside the invRrs look-up table: sza={}, vza={}, azi={} '
                             '(sza 0-80, vza 0-62.4, azi 0-180 deg)'.format(sza, vza, azi))
        coef, self.rmse = out[:-1], float(out[-1])
        if self.uses_fd:
            coef, self.c = coef[:-1], float(coef[-1])
        else:
            self.c = 0.
        # numpy coefficients so that the relationships keep the coordinates of their input
        self.B = coef
        self.sza, self.vza, self.azi = sza, vza, azi

    def diffuse_fraction(self, wl):
        r'''
        Diffuse fraction of the downwelling irradiance above the surface
        :math:`f_d` on `wl` (nm): `self.fd` if given, else the table of
        invRrs at the sun zenith angle, interpolated and extrapolated linearly
        in log-log space in wavelength (as
        :py:meth:`invRrs.forward.ForwardModel.diffuse_fraction`).
        '''
        wl = np.atleast_1d(np.asarray(wl, dtype=float))
        if self.fd is not None:
            return np.broadcast_to(np.asarray(self.fd, dtype=float), wl.shape).copy()
        tab = self._fd_lut.interp(sza=self.sza)
        lx, ly = np.log(tab.wl_fd.values), np.log(tab.values)
        lw = np.log(wl)
        out = np.interp(lw, lx, ly)
        lo, hi = lw < lx[0], lw > lx[-1]
        out[lo] = ly[0] + (lw[lo] - lx[0]) * (ly[1] - ly[0]) / (lx[1] - lx[0])
        out[hi] = ly[-1] + (lw[hi] - lx[-1]) * (ly[-1] - ly[-2]) / (lx[-1] - lx[-2])
        return np.exp(out)

    def illumination(self, wl):
        r'''
        Illumination factor :math:`1 + c f_d` of the models '\*_fd' on `wl`
        (nm); 1 for 'grow_pow'.
        '''
        if not self.uses_fd:
            return 1.
        wl = np.atleast_1d(np.asarray(wl, dtype=float))
        # cached for repeated calls on the same wavelengths (e.g. in the fits)
        key = (wl.tobytes(), self.sza, self.c, id(self.fd))
        if getattr(self, '_illum_key', None) != key:
            self._illum = 1 + self.c * self.diffuse_fraction(wl)
            self._illum_key = key
        return self._illum

    def __call__(self, a, bb, wl=None, a_sed=0.):
        '''
        Remote sensing reflectance of optically deep water (sr-1), above water
        for `level=1`, just below the surface for `level=0`.

        :param a: total absorption coefficient (m-1)
        :param bb: total backscattering coefficient (m-1)
        :param wl: wavelengths (nm) of `a` and `bb`, needed by the models
            '\\*_fd' unless `a` or `bb` is an ``xarray.DataArray`` with a `wl`
            coordinate
        :param a_sed: absorption of the mineral particles (m-1), model
            'grow_pow_k_fd' only
        '''
        if self.model == 'grow_pow':
            return self.grow_pow(bb / a)
        if wl is None:
            wl = next((x.wl for x in (a, bb) if hasattr(x, 'coords') and 'wl' in x.coords), None)
            if wl is None:
                raise ValueError("model='{}' needs the wavelengths: give `wl` or IOPs as "
                                 "xarray.DataArray with a `wl` coordinate".format(self.model))
        factor = self.illumination(np.asarray(wl))
        if hasattr(wl, 'dims'):
            # same coordinates as the IOPs; numpy inputs: wavelength along their last axis
            factor = wl.copy(data=np.broadcast_to(factor, wl.shape))
        if self.model == 'poly2_fd':
            u = bb / (a + bb)
            F = self.B[0] * u + self.B[1] * u ** 2
        else:
            x = (bb / (a + self.k_sed * a_sed)) ** self.B[2]
            F = self.B[0] * x / (self.B[1] + x)
        return F * factor


class ShallowWater:
    r'''
    Forward model of the remote sensing reflectance of optically shallow
    waters of Lee et al. (1998, 1999), with the optically deep water
    reflectance of invRrs (:class:`DeepWater`).

    With ``level=1`` (default), the above-water deep water reflectance of
    invRrs is converted into :math:`r_{rs}^{dp}` with :func:`Rrs2rrs`, so that
    :meth:`Rrs` tends exactly to the invRrs reflectance for large depths. With
    ``level=0``, the subsurface relationship of invRrs gives
    :math:`r_{rs}^{dp}` directly (similar relative fit error, but the
    above-water reflectance then inherits the bias of the surface transfer,
    about -2 % for sza <= 50 deg against radiative transfer; keep
    ``level=1`` unless the subsurface reflectance is wanted).

    :param sza: sun zenith angle (deg), 0 to 80
    :param vza: viewing zenith angle (deg), 0 to 62.4
    :param azi: relative azimuth angle between sun and viewing directions (deg)
    :param level: level of the invRrs deep water relationship, 1 (0+) or 0 (0-)
    :param model: relationship of the deep water reflectance of invRrs,
        'grow_pow' (default), 'poly2_fd' or 'grow_pow_k_fd' (see :class:`DeepWater`);
        the models '\*_fd' need the wavelengths: IOPs as ``xarray.DataArray``
        with a `wl` coordinate, or the `wl` argument of the methods
    :param fd: diffuse fraction of the downwelling irradiance for the models
        '\*_fd' (see :class:`DeepWater`); None: table of invRrs
    :param nw: water refractive index used to refract the angles; if None,
        computed at 550 nm from `Twater` and `salinity` with
        :py:meth:`invRrs.data.water_refractive_index.auxdata.WaterRefractiveIndex.n_harmel`
    :param Twater: water temperature (deg C)
    :param salinity: salinity (PSU)
    :param eta: water-to-air transmittance factor (see :func:`rrs2Rrs`);
        default 0.52 with ``transfer='lee2002'``
    :param gamma: internal reflection factor (see :func:`rrs2Rrs`); default
        1.7 with ``transfer='lee2002'``
    :param transfer: coefficients of the transfer across the surface:
        'lee2002' (default), constant `eta` and `gamma`; 'osoaa', fitted on
        OSOAA as a function of the sun zenith angle
        (:func:`transfer_coefficients`), updated by :meth:`set_geometry`

    Example::

        import numpy as np
        import shallowat as sw

        wl = np.arange(400, 801, 5.)
        a, bb = sw.water_iops(wl, a_nw=0.1 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
        rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')
        Rrs = sw.ShallowWater(sza=30, vza=10, azi=135).Rrs(a, bb, rho, depth=2)
    '''

    def __init__(self, sza=30., vza=0., azi=135., level=1, nw=None, Twater=20, salinity=35,
                 eta=None, gamma=None, model='grow_pow', fd=None, transfer='lee2002'):
        if nw is None:
            nw = float(WaterRefractiveIndex().n_harmel(np.array([550.]), temp_C=Twater,
                                                       salinity=salinity)[0])
        self.nw = nw
        self.Twater = Twater
        self.salinity = salinity
        if transfer not in ('lee2002', 'osoaa'):
            raise ValueError("transfer must be 'lee2002' or 'osoaa', got {!r}".format(transfer))
        if transfer == 'osoaa' and (eta is not None or gamma is not None):
            raise ValueError("eta and gamma are set by the sun angle with transfer='osoaa'")
        self.transfer = transfer
        self.eta = TRANSFER_LEE2002[0] if eta is None else eta
        self.gamma = TRANSFER_LEE2002[1] if gamma is None else gamma
        self.deep = DeepWater(sza=sza, vza=vza, azi=azi, level=level, model=model, fd=fd, nw=nw)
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
        if self.transfer == 'osoaa':
            self.eta, self.gamma = transfer_coefficients(sza)
        self.sza_w = theta_air2water(sza, self.nw)
        self.vza_w = theta_air2water(vza, self.nw)
        self.mu_s = np.cos(np.radians(self.sza_w))
        self.mu_v = np.cos(np.radians(self.vza_w))

    def rrs_deep(self, a, bb, wl=None):
        r'''
        Subsurface remote sensing reflectance of optically deep water
        :math:`r_{rs}^{dp}` (sr-1).

        :param a: total absorption coefficient (m-1)
        :param bb: total backscattering coefficient (m-1)
        :param wl: wavelengths (nm), for the deep water models '\*_fd' only
            (see :class:`DeepWater`)
        '''
        if self.level == 1:
            return Rrs2rrs(self.deep(a, bb, wl=wl), self.eta, self.gamma)
        return self.deep(a, bb, wl=wl)

    def Rrs_deep(self, a, bb, wl=None):
        '''
        Above-water remote sensing reflectance of optically deep water (sr-1).
        '''
        if self.level == 1:
            return self.deep(a, bb, wl=wl)
        return rrs2Rrs(self.deep(a, bb, wl=wl), self.eta, self.gamma)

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

    def rrs_components(self, a, bb, rho, depth, wl=None):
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
        :param wl: wavelengths (nm), for the deep water models '\*_fd' only
        :return: rrs_column, rrs_bottom
        '''
        K_C, K_B = self.attenuation(a, bb)
        rrs_column = self.rrs_deep(a, bb, wl=wl) * (1 - np.exp(-K_C * depth))
        rrs_bottom = rho / np.pi * np.exp(-K_B * depth)
        return rrs_column, rrs_bottom

    def rrs(self, a, bb, rho, depth, wl=None):
        '''
        Subsurface remote sensing reflectance (sr-1); see :meth:`rrs_components`.
        '''
        rrs_column, rrs_bottom = self.rrs_components(a, bb, rho, depth, wl=wl)
        return rrs_column + rrs_bottom

    def Rrs(self, a, bb, rho, depth, wl=None):
        '''
        Above-water remote sensing reflectance (sr-1); see :meth:`rrs_components`.
        '''
        return rrs2Rrs(self.rrs(a, bb, rho, depth, wl=wl), self.eta, self.gamma)

    def bottom_contribution(self, a, bb, rho, depth, wl=None):
        '''
        Fraction of the subsurface remote sensing reflectance coming from the
        bottom (0 to 1).
        '''
        rrs_column, rrs_bottom = self.rrs_components(a, bb, rho, depth, wl=wl)
        return rrs_bottom / (rrs_column + rrs_bottom)

    def fit_depth_bottom(self, Rrs, a, bb, rho_endmembers, depth_init=2., depth_bounds=(0.01, 30.),
                         sigma=None, sum_to_one=False, wl=None):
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
        :param wl: wavelengths (nm) of the spectra, for the deep water models
            '\*_fd' only (unless `a` or `bb` has a `wl` coordinate)
        :return: dict with `depth`, `fractions`, `Rrs` (fitted) and the scipy
            `result`
        '''
        from scipy.optimize import least_squares

        if wl is None and self.deep.uses_fd:
            wl = next((x.wl for x in (a, bb) if hasattr(x, 'coords') and 'wl' in x.coords), None)
        wl = None if wl is None else np.asarray(wl, dtype=float)
        Rrs = np.asarray(Rrs, dtype=float)
        a = np.asarray(a, dtype=float)
        bb = np.asarray(bb, dtype=float)
        mix = _BottomMixture(rho_endmembers, sum_to_one)
        sig = 1. if sigma is None else np.asarray(sigma, dtype=float)
        valid = np.isfinite(Rrs) & np.isfinite(a) & np.isfinite(bb) & np.all(np.isfinite(mix.rho), axis=0)

        def model(x):
            return self.Rrs(a, bb, mix.reflectance(x[1:]), x[0], wl=wl)

        # the IOPs are fixed: deep water reflectance and attenuations computed
        # once, on the valid wavelengths
        rrs_dp = self.rrs_deep(a, bb, wl=wl)[valid]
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
            return self.Rrs(a, bb, mix.reflectance(x[4:]), x[3], wl=wl)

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
