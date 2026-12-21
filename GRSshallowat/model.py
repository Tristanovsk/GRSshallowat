r'''
Semi-analytical model of the remote sensing reflectance of optically shallow
waters (Lee et al., 1998, 1999), with the optically deep water reflectance of
invRrs.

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

from . import osoaa2026
from . import _kernels

from invRrs.data.auxdata import iopw
from invRrs.data.water_refractive_index.auxdata import WaterRefractiveIndex
try:
    # invRrs >= 1.4: forward model in invRrs.forward (invRrs.solver only re-exports it)
    from invRrs.forward import ForwardModel, load_lut, LUT_BB_A_FILE, LUT_ED_FD_FILE
except ModuleNotFoundError as err:  # pragma: no cover
    if err.name != 'invRrs.forward':
        raise
    raise ImportError('GRSshallowat needs invRrs >= 1.4 (module invRrs.forward): '
                      'update invRrs') from err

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
#: fitted per sun zenith angle (rows, `TRANSFER_OSOAA_SZA`, deg) and viewing
#: zenith angle in air (columns, `TRANSFER_OSOAA_VZA`, deg) on OSOAA vector
#: radiative transfer computations: :math:`L_w(0^+)/E_d(0^+)` against
#: :math:`L_u(0^-)/E_d(0^-)` for the same viewing direction, for the 1944
#: simulations of the Ed-normalized invRrs relationships (wavelengths
#: 350-1020 nm, sediments, particle size distributions, refractive indices)
#: and relative azimuths 0-180° (dependence < 0.5 %); least squares on
#: :math:`\ln R_{rs}`. With the bilinear interpolation of the table, the
#: relative error of :math:`R_{rs}(0^+)` has a median of -0.3 to +0.2 % and an
#: RMS of 1.2-1.7 % up to sza 70° and vza 60° (+1 % and 7.7 % at sza 80°),
#: against -2.3 to +8.4 % and 1.7-8.6 % with :data:`TRANSFER_LEE2002` (+17 to
#: +19 % at sza 80°). Built by
#: ``docs/source/tutorials/research/data/fit_transfer_osoaa.py``.
TRANSFER_OSOAA_SZA = np.array([0., 10., 20., 30., 40., 50., 60., 70., 80.])
#: Viewing zenith angles in air (deg) of the columns of :data:`TRANSFER_OSOAA_ETA` and
#: :data:`TRANSFER_OSOAA_GAMMA`
TRANSFER_OSOAA_VZA = np.array([0., 10., 20., 30., 40., 45., 50., 55., 60.])
#: :math:`\eta` fitted on OSOAA, (sun zenith angle, viewing zenith angle) on
#: (:data:`TRANSFER_OSOAA_SZA`, :data:`TRANSFER_OSOAA_VZA`)
TRANSFER_OSOAA_ETA = np.array([
    [0.5328, 0.5324, 0.5325, 0.5318, 0.5293, 0.5268, 0.5227, 0.5165, 0.5070],  # sza 0
    [0.5330, 0.5328, 0.5326, 0.5319, 0.5294, 0.5269, 0.5229, 0.5168, 0.5074],  # sza 10
    [0.5334, 0.5328, 0.5326, 0.5318, 0.5294, 0.5269, 0.5230, 0.5170, 0.5077],  # sza 20
    [0.5330, 0.5325, 0.5322, 0.5314, 0.5289, 0.5265, 0.5228, 0.5169, 0.5079],  # sza 30
    [0.5315, 0.5309, 0.5307, 0.5298, 0.5274, 0.5251, 0.5214, 0.5158, 0.5072],  # sza 40
    [0.5268, 0.5262, 0.5260, 0.5252, 0.5228, 0.5207, 0.5172, 0.5119, 0.5038],  # sza 50
    [0.5145, 0.5140, 0.5138, 0.5130, 0.5108, 0.5088, 0.5056, 0.5007, 0.4932],  # sza 60
    [0.4859, 0.4853, 0.4851, 0.4843, 0.4824, 0.4806, 0.4777, 0.4733, 0.4665],  # sza 70
    [0.4375, 0.4370, 0.4368, 0.4361, 0.4343, 0.4327, 0.4302, 0.4264, 0.4205],  # sza 80
])
#: :math:`\gamma` fitted on OSOAA, (sun zenith angle, viewing zenith angle) on
#: (:data:`TRANSFER_OSOAA_SZA`, :data:`TRANSFER_OSOAA_VZA`)
TRANSFER_OSOAA_GAMMA = np.array([
    [1.574, 1.592, 1.588, 1.578, 1.570, 1.569, 1.574, 1.586, 1.611],  # sza 0
    [1.592, 1.597, 1.592, 1.582, 1.572, 1.571, 1.575, 1.586, 1.608],  # sza 10
    [1.622, 1.625, 1.614, 1.601, 1.589, 1.586, 1.587, 1.595, 1.614],  # sza 20
    [1.665, 1.668, 1.653, 1.633, 1.616, 1.610, 1.607, 1.611, 1.625],  # sza 30
    [1.722, 1.724, 1.706, 1.680, 1.653, 1.642, 1.636, 1.634, 1.640],  # sza 40
    [1.793, 1.793, 1.771, 1.740, 1.705, 1.688, 1.673, 1.664, 1.662],  # sza 50
    [1.883, 1.882, 1.857, 1.819, 1.776, 1.753, 1.732, 1.714, 1.702],  # sza 60
    [2.038, 2.035, 2.006, 1.963, 1.910, 1.882, 1.854, 1.829, 1.808],  # sza 70
    [2.422, 2.417, 2.383, 2.331, 2.266, 2.230, 2.195, 2.162, 2.132],  # sza 80
])
_TRANSFER_INTERP = RegularGridInterpolator((TRANSFER_OSOAA_SZA, TRANSFER_OSOAA_VZA),
                                           np.stack([TRANSFER_OSOAA_ETA, TRANSFER_OSOAA_GAMMA], -1))


def transfer_coefficients(sza, vza):
    r'''
    Coefficients :math:`(\eta, \gamma)` of the transfer across the surface
    (:func:`rrs2Rrs`) at the sun zenith angle `sza` (deg, 0 to 80) and the
    viewing zenith angle in air `vza` (deg, 0 to 60), bilinear interpolation
    of the table fitted on OSOAA radiative transfer computations
    (:data:`TRANSFER_OSOAA_ETA`, :data:`TRANSFER_OSOAA_GAMMA`).

    :math:`\eta` decreases with both angles (from 0.533 at nadir to 0.42 at
    sza 80° and vza 60°) and :math:`\gamma` increases with the sun zenith
    angle (1.57 to 2.42); the constant values of Lee et al. (2002), 0.52 and
    1.7, bias the above-water reflectance by about -2 % for
    :math:`\theta_s \le 50°` and +6 to +8 % at 70° (+17 % at 80°), against
    less than 0.3 % (1 % at 80°) with these coefficients.

    :param sza: sun zenith angle (deg), scalar or array
    :param vza: viewing zenith angle in air (deg), scalar or array
        broadcast against `sza`
    :return: eta, gamma (shape of `sza` and `vza` broadcast)
    '''
    sza_, vza_ = np.broadcast_arrays(np.asarray(sza, dtype=float), np.asarray(vza, dtype=float))
    for name, x, grid in (('sza', sza_, TRANSFER_OSOAA_SZA), ('vza', vza_, TRANSFER_OSOAA_VZA)):
        if np.any((x < grid[0]) | (x > grid[-1])):
            raise ValueError('{} must be within {:g}-{:g} deg for the transfer fitted on OSOAA, got {}'.format(
                name, grid[0], grid[-1], sza if name == 'sza' else vza))
    out = _TRANSFER_INTERP(np.stack([sza_, vza_], -1).reshape(-1, 2)).reshape(sza_.shape + (2,))
    eta, gamma = out[..., 0], out[..., 1]
    if eta.ndim == 0:
        return float(eta), float(gamma)
    return eta, gamma


def _transfer(eta, gamma, sza, vza):
    # coefficients of the transfer: constant (Lee et al., 2002, by default) or from the geometry
    if sza is None and vza is None:
        return (TRANSFER_LEE2002[0] if eta is None else eta,
                TRANSFER_LEE2002[1] if gamma is None else gamma)
    if sza is None or vza is None:
        raise ValueError('the transfer fitted on OSOAA needs both sza and vza')
    if eta is not None or gamma is not None:
        raise ValueError('give either sza and vza (coefficients fitted on OSOAA) or eta and gamma, not both')
    if hasattr(sza, 'dims') or hasattr(vza, 'dims'):
        # keep the coordinates of the angles (broadcast against the reflectance)
        import xarray as xr
        s, v = xr.broadcast(xr.DataArray(sza) if not hasattr(sza, 'dims') else sza,
                            xr.DataArray(vza) if not hasattr(vza, 'dims') else vza)
        eta, gamma = transfer_coefficients(s.values, v.values)
        return s.copy(data=np.asarray(eta)), s.copy(data=np.asarray(gamma))
    return transfer_coefficients(sza, vza)


def Rrs2rrs(Rrs, eta=None, gamma=None, sza=None, vza=None):
    r'''
    Convert the above-water remote sensing reflectance into the subsurface one
    (Lee et al., 2002):

    .. math:: r_{rs} = \frac{R_{rs}}{\eta + \gamma R_{rs}}

    By default :math:`\eta = 0.52` and :math:`\gamma = 1.7`
    (:data:`TRANSFER_LEE2002`); with `sza` and `vza`, the coefficients depend
    on the geometry (:func:`transfer_coefficients`, fitted on OSOAA).

    :param Rrs: above-water remote sensing reflectance (sr-1)
    :param eta: water-to-air transmittance factor (default 0.52)
    :param gamma: internal reflection factor (default 1.7)
    :param sza: sun zenith angle (deg, 0 to 80) of the coefficients fitted on
        OSOAA, instead of `eta` and `gamma`
    :param vza: viewing zenith angle in air (deg, 0 to 60) of the coefficients
        fitted on OSOAA, with `sza`
    :return: subsurface remote sensing reflectance (sr-1)
    '''
    eta, gamma = _transfer(eta, gamma, sza, vza)
    return Rrs / (eta + gamma * Rrs)


def rrs2Rrs(rrs, eta=None, gamma=None, sza=None, vza=None):
    r'''
    Convert the subsurface remote sensing reflectance into the above-water one,
    inverse of :func:`Rrs2rrs`:

    .. math:: R_{rs} = \frac{\eta\, r_{rs}}{1 - \gamma r_{rs}}

    By default :math:`\eta = 0.52` and :math:`\gamma = 1.7` (Lee et al.,
    2002, :data:`TRANSFER_LEE2002`); with `sza` and `vza`, the coefficients
    depend on the geometry (:func:`transfer_coefficients`, fitted on OSOAA,
    which removes the bias of the constant coefficients: -2 % for
    sza <= 50°, +6 to +8 % at 70°), as by default in :class:`ShallowWater`.

    :param rrs: subsurface remote sensing reflectance (sr-1)
    :param eta: water-to-air transmittance factor (default 0.52)
    :param gamma: internal reflection factor (default 1.7)
    :param sza: sun zenith angle (deg, 0 to 80) of the coefficients fitted on
        OSOAA, instead of `eta` and `gamma`
    :param vza: viewing zenith angle in air (deg, 0 to 60) of the coefficients
        fitted on OSOAA, with `sza`
    :return: above-water remote sensing reflectance (sr-1)
    '''
    eta, gamma = _transfer(eta, gamma, sza, vza)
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


def _aphy_star_interp(species, wl):
    # a*_phy of invRrs on `wl`; the tables end at 800 nm, where they are negligible (< 1e-18 m2 mg-1): zero above
    # (NaN below their first wavelength)
    aphy = _aphy_star(species)
    wl = np.asarray(wl, dtype=float)
    return np.where(wl > float(aphy.wl[-1]), 0., aphy.interp(wl=wl).values)


def _b98_coefficients(wl):
    # A_phi, E_phi of Bricaud et al. (1998) on `wl`; outside 400-700 nm, shape of Bricaud1995 scaled to the
    # B98 value at the edge, with the exponent of the edge (as invRrs.forward.ForwardModel.set_phyto_absorption)
    from invRrs.forward import bricaud1998_aphy_coef
    w98, A98, E98 = bricaud1998_aphy_coef()
    A, E = np.interp(wl, w98, A98), np.interp(wl, w98, E98)
    pkg = _aphy_star_interp('Bricaud1995', wl)
    for edge, out in ((0, wl < w98[0]), (-1, wl > w98[-1])):
        if out.any():
            ref = float(_aphy_star('Bricaud1995').interp(wl=w98[edge]))
            A[out] = A98[edge] * pkg[out] / ref
            E[out] = E98[edge]
    return A, E


def phyto_absorption(wl, species='Bricaud1995', chl=1.):
    r'''
    Chl-a specific absorption coefficient of phytoplankton
    :math:`a^*_{phy}(\lambda)` (m2 mg-1), interpolated at `wl`:

    - a dataset of invRrs (:py:meth:`invRrs.utils.data.load_iop_phyto`),
      e.g. 'Bricaud1995' (default) or 'Ciotti2002_Sf03', independent of Chl;
      Bricaud1995 (mean of samples of Chl 18-41 mg m-3) underestimates the
      absorption of oligotrophic phytoplankton up to an order of magnitude
      (package effect);
    - 'B98': Bricaud et al. (1998), :math:`a_{phy} = A_\phi(\lambda)\,
      \mathrm{Chl}^{E_\phi(\lambda)}`, i.e. :math:`a^*_{phy} = A_\phi\,
      \mathrm{Chl}^{E_\phi - 1}` at the concentration `chl`
      (:math:`a^*_{phy}(440)` = 0.038 m2 mg-1 at Chl = 1, 0.013 at Chl =
      17), coefficients of :py:func:`invRrs.forward.bricaud1998_aphy_coef`
      (400-700 nm; outside, the shape of Bricaud1995 scaled at the edge).

    :param wl: wavelength (nm), from 350; zero above 800 nm (end of the datasets, where it is negligible)
    :param species: dataset of invRrs or 'B98'
    :param chl: Chl-a concentration (mg m-3) of the 'B98' law
    :return: numpy array on `wl`
    '''
    wl = np.asarray(wl, dtype=float)
    if species == 'B98':
        A, E = _b98_coefficients(wl)
        return A * max(float(chl), 1e-6) ** (E - 1)
    return _aphy_star_interp(species, wl)


def iop_model(wl, chl=1., ag440=0.1, bbp550=0.01, S_g=0.015, Y=1., species='Bricaud1995',
              Twater=20, salinity=0):
    r'''
    Total IOPs of the water column from three parameters (Chl-a, absorption of
    CDOM and detritus, particulate backscattering), as in the shallow water
    inversion of Lee et al. (1999):

    .. math::

        a &= a_w + \mathrm{Chl}\, a^*_{phy}(\lambda) + a_{g}(440)\, e^{-S_g(\lambda - 440)} \\
        b_b &= b_{bw} + b_{bp}(550) \left(\frac{550}{\lambda}\right)^Y

    :param wl: wavelength (nm), 350 to 900
    :param chl: Chl-a concentration (mg m-3)
    :param ag440: absorption of CDOM and detritus at 440 nm (m-1)
    :param bbp550: particulate backscattering at 550 nm (m-1)
    :param S_g: spectral slope of the CDOM and detritus absorption (nm-1)
    :param Y: spectral slope of the particulate backscattering
    :param species: phytoplankton absorption dataset (:func:`phyto_absorption`;
        'B98': Chl-dependent law of Bricaud et al., 1998)
    :param Twater: water temperature (deg C)
    :param salinity: salinity (PSU)
    :return: a, bb (xarray.DataArray on `wl`, m-1)
    '''
    wl = np.asarray(wl, dtype=float)
    a_nw = chl * phyto_absorption(wl, species, chl=chl) + ag440 * np.exp(-S_g * (wl - 440))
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
    r'''
    Fitted parameters of a linear mixture of bottom end-members: independent
    fractions between 0 and 1 (default, `mode` 0), fractions summing to one
    (stick-breaking, `sum_to_one=True`, `mode` 1), or an albedo
    :math:`a` within `albedo_bounds` times a composition summing to one
    (`mode` 2): :math:`f_i = a c_i`, :math:`\sum c_i = 1`, so that
    :math:`\sum f_i = a`, with the parameters :math:`(a, v_1, \ldots,
    v_{n-1})` (as many as the independent fractions). `albedo_bounds` (0, 1)
    bounds the bottom between black and the brightest end-member, (1, 1)
    is `sum_to_one`.
    '''

    def __init__(self, rho_endmembers, sum_to_one=False, albedo_bounds=None):
        self.rho = np.atleast_2d(np.asarray(rho_endmembers, dtype=float))
        self.n_em = self.rho.shape[0]
        if albedo_bounds is not None:
            if sum_to_one:
                raise ValueError('sum_to_one and albedo_bounds are exclusive (albedo_bounds (1, 1) is sum_to_one)')
            lo, hi = (float(b) for b in albedo_bounds)
            if not 0. <= lo <= hi:
                raise ValueError('albedo_bounds: 0 <= min <= max expected, got {!r}'.format(albedo_bounds))
            self.albedo_bounds = (lo, hi)
        else:
            self.albedo_bounds = None
        self.sum_to_one = bool(sum_to_one)
        self.mode = 2 if self.albedo_bounds is not None else int(self.sum_to_one)
        # initial values: equal fractions (summing to one, or of albedo 1 within the bounds)
        stick0 = 1. / (self.n_em - np.arange(self.n_em - 1))
        if self.mode == 0:
            self.x0 = np.full(self.n_em, 1. / self.n_em)
            self.lower, self.upper = np.zeros(self.n_em), np.ones(self.n_em)
        elif self.mode == 1:
            self.x0 = stick0
            self.lower, self.upper = np.zeros(self.n_em - 1), np.ones(self.n_em - 1)
        else:
            lo, hi = self.albedo_bounds
            a0 = lo if hi == lo else float(np.clip(1., lo + 0.1 * (hi - lo), hi - 0.1 * (hi - lo)))
            self.x0 = np.r_[a0, stick0]
            self.lower, self.upper = np.r_[lo, np.zeros(self.n_em - 1)], np.r_[hi, np.ones(self.n_em - 1)]

    def fractions(self, x):
        x = np.asarray(x, dtype=float)
        if self.mode == 0:
            return x
        if self.mode == 1:
            return _stick_breaking(x)
        return x[0] * _stick_breaking(x[1:])

    def reflectance(self, x):
        return self.fractions(x) @ self.rho

    def fractions_jac(self, x):
        '''Jacobian of the fractions with respect to the parameters, (n_em, n_param).'''
        x = np.asarray(x, dtype=float)
        if self.mode == 0:
            return np.eye(self.n_em)
        if self.mode == 1:
            return _stick_breaking_jac(x)
        return np.c_[_stick_breaking(x[1:]), x[0] * _stick_breaking_jac(x[1:])]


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

    - ``model='grow_pow'``: saturating power law of
      :math:`x = b_b/a` of the invRrs article,

      .. math::

          R_{rs}^{dp} = \frac{g_1\, x^{g_3}}{g_2 + x^{g_3}};

      its simulations were normalized at the top of the atmosphere
      (:math:`I/(\pi\mu_0)`), so that the reflectance includes the
      atmospheric transmittance of the simulations (0.73 at 350 nm, 0.95 at
      560 nm for :math:`\theta_s = 30°`), hence a spectral bias of about
      -12 % at 350 nm to +7 % in the red (invRrs 1.4.0); kept for
      reproducibility of results obtained before GRSshallowat 0.6.
    - ``model='poly2_fd'`` (default): polynomial of :math:`u = b_b/(a+b_b)` fitted on
      the reflectances normalized by the downwelling irradiance
      (:math:`L_u(0^-)/E_d(0^-)`, :math:`L_w(0^+)/E_d(0^+)`), with an
      illumination term,

      .. math::

          R_{rs}^{dp} = (g_1 u + g_2 u^2)\,(1 + c\, f_d);

    - ``model='grow_pow_k_fd'``: same, with the saturating power law of
      :math:`x_k = b_b/(a + k\, a_{sed})` (:math:`k` = 0.145 in the current invRrs table, `a_sed` the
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
    :param model: 'poly2_fd' (default), 'grow_pow' or 'grow_pow_k_fd'
    :param fd: diffuse fraction of the downwelling irradiance (scalar or
        array on the wavelengths of the IOPs) for the models '\*_fd'; None:
        table of invRrs
    :param nw: water refractive index used to refract `vza` for ``level=0``
    '''
    iop_var = 'bssa'
    model = 'poly2_fd'

    def __init__(self, sza=30., vza=0., azi=135., level=1, model='poly2_fd', fd=None, nw=1.34):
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
        (`rmse`, sr-1; `rmse_rel`, rmse of :math:`\\ln R_{rs}`, about 0.07,
        models '\\*_fd' only, NaN for 'grow_pow') at the geometry.
        '''
        vza_lut = theta_air2water(vza, self.nw) if self.level == 0 else vza
        out = self._interp([sza, vza_lut, azi])[0]
        if not np.all(np.isfinite(out)):
            raise ValueError('geometry outside the invRrs look-up table: sza={}, vza={}, azi={} '
                             '(sza 0-80, vza 0-62.4, azi 0-180 deg)'.format(sza, vza, azi))
        coef, self.rmse = out[:-1], float(out[-1])
        self._vza_lut = vza_lut
        if self.uses_fd:
            coef, self.c = coef[:-1], float(coef[-1])
        else:
            self.c = 0.
        # numpy coefficients so that the relationships keep the coordinates of their input
        self.B = coef
        self.sza, self.vza, self.azi = sza, vza, azi

    @property
    def rmse_rel(self):
        '''
        Relative error of the relationship at the geometry (rmse of
        :math:`\\ln R_{rs}`, about 0.07), tabulated for the models '\\*_fd'
        only; NaN for 'grow_pow'.
        '''
        if 'rmse_ln' not in self.lut_coef:
            return np.nan
        return float(self.lut_coef.rmse_ln.interp(sza=self.sza, vza=self._vza_lut, azi=self.azi))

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
    :math:`r_{rs}^{dp}` directly (similar relative fit error; keep
    ``level=1`` unless the subsurface reflectance is wanted). The transfer
    across the surface depends on the sun and viewing angles by default
    (`transfer`).

    :param sza: sun zenith angle (deg), 0 to 80
    :param vza: viewing zenith angle (deg), 0 to 62.4
    :param azi: relative azimuth angle between sun and viewing directions (deg)
    :param level: level of the invRrs deep water relationship, 1 (0+) or 0 (0-)
    :param model: relationship of the deep water reflectance of invRrs,
        'poly2_fd' (default), 'grow_pow' or 'grow_pow_k_fd' (see :class:`DeepWater`);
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
        constant transfer if given (default 0.52 with ``transfer='lee2002'``)
    :param gamma: internal reflection factor (see :func:`rrs2Rrs`); constant
        transfer if given (default 1.7 with ``transfer='lee2002'``)
    :param transfer: coefficients of the transfer across the surface:
        'osoaa', fitted on OSOAA as a function of the sun and viewing zenith
        angles (:func:`transfer_coefficients`, sza 0-80°, vza 0-60°; for vza
        60-62.4° the coefficients at 60° are used), updated by
        :meth:`set_geometry`; 'osoaa_eued', the same written on the
        irradiance reflectance over a bottom (:data:`GRSshallowat.osoaa2026.TRANSFER_EUED`:
        the bottom term is reflected back by the surface as a diffuse flux,
        within 1.7 % of OSOAA over bright bottoms against up to 8 % for
        'osoaa'); 'lee2002', constant `eta` and `gamma` (Lee et al., 2002);
        None (default): 'osoaa', or 'lee2002' if `eta` or `gamma` is given
    :param shallow: form of the column and bottom terms: 'lee1999' (default,
        Lee et al., 1999) or 'osoaa2026' (fitted on OSOAA,
        :mod:`GRSshallowat.osoaa2026`; needs the wavelengths, and the
        relative azimuth for the single scattering of the column)
    :param minnaert_k: Minnaert parameter of the bottom for ``shallow='osoaa2026'``
        (1: Lambertian; :func:`GRSshallowat.osoaa2026.minnaert_factor`)
    :param sed_share: share of the mineral particles in the particulate
        backscattering for ``shallow='osoaa2026'`` (0: phytoplankton only, 1:
        mineral only; default 'chl', below): sets
        the scattering coefficient and the single scattering of the column
        from :math:`b_{bp}`. It matters for dark bottoms and thin columns
        (the column term), little over bright bottoms. On the OSOAA runs of
        the fit (RMS error of :math:`r_{rs}` without bottom / albedo 0.25):
        0.85 for waters with mineral particles 3.1 / 1.7 % (2.7 / 1.6 % with
        the share of each water), 0 for phytoplankton only 1.9 / 2.0 %; 0.85
        in waters without mineral particles 45 / 3.5 %: set 0 for clear waters.
        'chl' (default, None): tied to Chl-a, the phytoplankton part of
        :math:`b_{bp}(550)` being that of the OSOAA waters of the fit,
        :func:`GRSshallowat.osoaa2026.share_from_chl`, so that no share has to
        be chosen (ACTIUM: 0-0.4 in clear water, 0.7-1 in turbid water); the
        methods that take `a`, `bb` then need `chl`, or set a number
        (e.g. :data:`GRSshallowat.osoaa2026.SED_SHARE`, 0.85)

    Example::

        import numpy as np
        import GRSshallowat as sw

        wl = np.arange(400, 801, 5.)
        a, bb = sw.water_iops(wl, a_nw=0.1 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
        rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')
        Rrs = sw.ShallowWater(sza=30, vza=10, azi=135).Rrs(a, bb, rho, depth=2)
    '''

    def __init__(self, sza=30., vza=0., azi=135., level=1, nw=None, Twater=20, salinity=35,
                 eta=None, gamma=None, model='poly2_fd', fd=None, transfer=None, shallow='lee1999',
                 minnaert_k=1., sed_share=None):
        if nw is None:
            nw = float(WaterRefractiveIndex().n_harmel(np.array([550.]), temp_C=Twater,
                                                       salinity=salinity)[0])
        self.nw = nw
        self.Twater = Twater
        self.salinity = salinity
        if transfer is None:
            transfer = 'osoaa' if eta is None and gamma is None else 'lee2002'
        if transfer not in ('lee2002', 'osoaa', 'osoaa_eued'):
            raise ValueError("transfer must be 'lee2002', 'osoaa' or 'osoaa_eued', got {!r}".format(transfer))
        if transfer != 'lee2002' and (eta is not None or gamma is not None):
            raise ValueError("eta and gamma are set by the geometry with transfer={!r}".format(transfer))
        if shallow not in ('lee1999', 'osoaa2026'):
            raise ValueError("shallow must be 'lee1999' or 'osoaa2026', got {!r}".format(shallow))
        if minnaert_k != 1 and shallow != 'osoaa2026':
            raise ValueError("a Minnaert bottom (minnaert_k) needs shallow='osoaa2026'")
        self.transfer = transfer
        self.shallow = shallow
        self.minnaert_k = float(minnaert_k)
        if sed_share is None:
            sed_share = 'chl'
        if isinstance(sed_share, str):
            if sed_share != 'chl':
                raise ValueError("sed_share must be within 0-1 or 'chl', got {!r}".format(sed_share))
            self.sed_share = sed_share
        else:
            self.sed_share = float(sed_share)
            if not 0 <= self.sed_share <= 1:
                raise ValueError("sed_share must be within 0-1 or 'chl', got {}".format(sed_share))
        #: factor c of eta and reflectance rho_u of the surface for the upwelling diffuse light (transfer)
        self.transfer_c, self.rho_u = osoaa2026.TRANSFER_EUED if transfer == 'osoaa_eued' else (1., 0.)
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
        if self.transfer != 'lee2002':
            # table up to vza 60 deg, the invRrs look-up table up to 62.4 deg
            self.eta, self.gamma = transfer_coefficients(sza, np.minimum(vza, TRANSFER_OSOAA_VZA[-1]))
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
            return Rrs2rrs(self.deep(a, bb, wl=wl), self.transfer_c * self.eta, self.gamma)
        return self.deep(a, bb, wl=wl)

    def Rrs_deep(self, a, bb, wl=None):
        '''
        Above-water remote sensing reflectance of optically deep water (sr-1).
        '''
        if self.level == 1:
            return self.deep(a, bb, wl=wl)
        return rrs2Rrs(self.deep(a, bb, wl=wl), self.transfer_c * self.eta, self.gamma)

    def attenuation(self, a, bb):
        r'''
        Attenuation coefficients (m-1) of the upwelling signal from the water
        column :math:`K_C` and from the bottom :math:`K_B`, such that the
        two-way transmittances are :math:`e^{-K_C H}` and :math:`e^{-K_B H}`:

        .. math::

            K_{C,B} = \kappa \left(\frac{1}{\cos\theta_w} + \frac{D_u^{C,B}}{\cos\theta_v}\right)

        :return: K_C, K_B
        '''
        if self.shallow != 'lee1999':
            raise ValueError("attenuation: the form {!r} has no K_C, K_B (see rrs_components)".format(self.shallow))
        kappa = a + bb
        u = bb / kappa
        K_C = kappa * (1 / self.mu_s + Du(u, DU_COLUMN) / self.mu_v)
        K_B = kappa * (1 / self.mu_s + Du(u, DU_BOTTOM) / self.mu_v)
        return K_C, K_B

    def rrs_components(self, a, bb, rho, depth, wl=None, chl=None):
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
            (and for ``shallow='osoaa2026'``)
        :param chl: Chl-a (mg m-3), for ``sed_share='chl'`` only
        :return: rrs_column, rrs_bottom
        '''
        if self.shallow == 'osoaa2026':
            wl = self._wavelengths(a, bb, wl)
            b, s_ss, f0 = self.scattering(a, bb, wl, chl=chl)
            rinf = self.rrs_deep(a, bb, wl=wl)
            col, Td, Tu = osoaa2026.f4_terms(a, bb, b, s_ss, rinf, depth, f0, self.mu_s, self.mu_v)
            M = osoaa2026.minnaert_factor(self.minnaert_k, b, depth, f0, self.mu_s, self.mu_v)
            return col, rho / np.pi * M * Td * Tu
        K_C, K_B = self.attenuation(a, bb)
        rrs_column = self.rrs_deep(a, bb, wl=wl) * (1 - np.exp(-K_C * depth))
        rrs_bottom = rho / np.pi * np.exp(-K_B * depth)
        return rrs_column, rrs_bottom

    @staticmethod
    def _wavelengths(a, bb, wl):
        if wl is None:
            wl = next((x.wl for x in (a, bb) if hasattr(x, 'coords') and 'wl' in x.coords), None)
        if wl is None:
            raise ValueError("shallow='osoaa2026' needs the wavelengths: IOPs with a wl coordinate or wl")
        return np.asarray(wl, dtype=float)

    def diffuse_fraction_below(self, wl):
        r'''
        Diffuse fraction of the downwelling irradiance just below the surface
        :math:`f_0` on `wl` (nm), from that above of :meth:`DeepWater.diffuse_fraction`
        (:func:`GRSshallowat.osoaa2026.f0_below`).
        '''
        return osoaa2026.f0_below(self.deep.diffuse_fraction(wl), self.sza, self.nw)

    def ss_coefficients(self, wl, share=None):
        r'''
        Single-scattering slope per unit :math:`b_w` and per unit
        :math:`b_{bp}` (sr-1) on `wl` at the geometry, and :math:`f_0`
        (:func:`GRSshallowat.osoaa2026.ss_slope_coefficients`); :math:`s_p` is
        linear in the share of the mineral particles, mixed from its values
        at shares 0 and 1.

        :param share: share of the mineral particles (scalar or broadcasting
            against `wl`; `sed_share` if None, which must then be a number)
        :return: s_w, s_p, f0
        '''
        wl = np.atleast_1d(np.asarray(wl, dtype=float))
        key = (wl.tobytes(), self.sza, self.vza, self.azi, id(self.deep.fd))
        if getattr(self, '_ss_key', None) != key:
            f0 = self.diffuse_fraction_below(wl)
            s_w, s_phy = osoaa2026.ss_slope_coefficients(self.mu_s, self.mu_v, self.azi, f0, wl, self.nw, share=0.)
            s_sed = osoaa2026.ss_slope_coefficients(self.mu_s, self.mu_v, self.azi, f0, wl, self.nw, share=1.)[1]
            self._ss = (s_w, s_phy, s_sed, f0)
            self._ss_key = key
        s_w, s_phy, s_sed, f0 = self._ss
        share = self._fixed_share() if share is None else share
        return s_w, s_phy + share * (s_sed - s_phy), f0

    def _fixed_share(self):
        if self.sed_share == 'chl':
            raise ValueError("sed_share='chl' (the default) needs chl, or set sed_share to a number")
        return self.sed_share

    def particle_share(self, bb, wl, chl=None, bbw=None):
        r'''
        Share of the mineral particles in :math:`b_{bp}`: `sed_share`, or with
        ``sed_share='chl'`` :func:`GRSshallowat.osoaa2026.share_from_chl`, with
        :math:`b_{bp}(550)` interpolated (log-log) from :math:`b_b - b_{bw}`
        on `wl` (last axis), shape (..., 1).
        '''
        if self.sed_share != 'chl':
            return self.sed_share
        if chl is None:
            raise ValueError("sed_share='chl' (the default) needs chl, or set sed_share to a number")
        wl = np.atleast_1d(np.asarray(wl, dtype=float))
        bbw = self.pure_water_bb(wl) if bbw is None else bbw
        bbp = np.asarray(bb, dtype=float) - bbw
        if wl.size == 1:
            bbp550 = bbp[..., 0]
        else:
            i = int(np.clip(np.searchsorted(wl, 550.), 1, wl.size - 1))
            w = np.log(550. / wl[i - 1]) / np.log(wl[i] / wl[i - 1])
            bbp550 = np.exp((1 - w) * np.log(bbp[..., i - 1]) + w * np.log(bbp[..., i]))
        return np.asarray(osoaa2026.share_from_chl(chl, bbp550))[..., None]

    def pure_water_bb(self, wl):
        '''
        Backscattering coefficient of pure (sea)water (m-1) on `wl` (nm), read-only.

        Kept per wavelength grid, temperature and salinity: the form 'osoaa2026' needs it at each call of
        :meth:`rrs_components`, and the interpolation of the tables of :py:class:`invRrs.data.auxdata.iopw` costs
        about 200 times the rest of the model.
        '''
        wl = np.asarray(wl, dtype=float)
        key = (wl.shape, wl.tobytes(), self.Twater, self.salinity)
        cache = self.__dict__.setdefault('_bbw_cache', {})
        if key not in cache:
            if len(cache) >= 32:
                cache.clear()
            bbw = np.array(_pure_water(wl, self.Twater, self.salinity)[1], dtype=float)
            bbw.flags.writeable = False
            cache[key] = bbw
        return cache[key]

    def scattering(self, a, bb, wl, bbw=None, chl=None):
        r'''
        Scattering coefficient :math:`b` (m-1), single-scattering slope of the
        column :math:`s_{ss}` (sr-1 m-1) and :math:`f_0` of the form
        'osoaa2026' from the backscattering (:mod:`GRSshallowat.osoaa2026`):
        :math:`b = 2 b_{bw} + b_{bp}\, b_p/b_{bp}` and
        :math:`s_{ss} = 2 b_{bw} s_w + b_{bp} s_p`, with
        :math:`b_{bp} = b_b - b_{bw}`.

        :param bbw: backscattering of pure water on `wl` (:meth:`pure_water_bb` if None)
        :param chl: Chl-a (mg m-3), for ``sed_share='chl'`` (:meth:`particle_share`)
        :return: b, s_ss, f0
        '''
        wl = np.asarray(wl, dtype=float)
        bbw = self.pure_water_bb(wl) if bbw is None else bbw
        bbp = np.asarray(bb, dtype=float) - bbw
        share = self.particle_share(bb, wl, chl=chl, bbw=bbw)
        s_w, s_p, f0 = self.ss_coefficients(wl, share)
        b = 2 * bbw + bbp * osoaa2026.particle_b_per_bbp(wl, share)
        return b, 2 * bbw * s_w + bbp * s_p, f0

    def kernel_shape(self, i_chl=0, i_bbp=2):
        '''
        Array `shape` of the compiled kernel (:mod:`GRSshallowat._kernels`):
        form, coefficients and transfer; `i_chl`, `i_bbp`: indices of Chl-a
        and of :math:`b_{bp}(550)` in the concentrations (``sed_share='chl'``).
        '''
        if self.shallow == 'osoaa2026':
            phy = osoaa2026.PHY_BBP550 if self.sed_share == 'chl' else (0., 0.)
            return _kernels.f4_shape(osoaa2026.F4_COEF, self.minnaert_k, osoaa2026.MINNAERT_ETA,
                                     self.transfer_c, self.rho_u, phy, i_chl, i_bbp)
        return _kernels.lee_shape(DU_COLUMN, DU_BOTTOM, self.transfer_c, self.rho_u)

    def kernel_ext(self, wl, Bs, bbw, i_bbp=2):
        r'''
        Array `ext` of the compiled kernel on `wl`: for 'osoaa2026', the rows
        :math:`b_w`, the specific scattering of the components (from their
        specific backscattering `Bs`, (n_iop, n_wl)), :math:`b_w s_w`, their
        specific single-scattering slopes, :math:`f_0` and the terms of the
        phytoplankton backscattering (``sed_share='chl'``: the components at
        share 1, and the difference share 0 - share 1 for the row `i_bbp` of
        `Bs`; zero otherwise); (0, n_wl) for 'lee1999'.
        '''
        wl = np.asarray(wl, dtype=float)
        if self.shallow != 'osoaa2026':
            return np.zeros((0, wl.size))
        tied = self.sed_share == 'chl'
        share = 1. if tied else self.sed_share
        s_w, s_p, f0 = self.ss_coefficients(wl, share)
        bw = 2 * np.asarray(bbw, dtype=float)
        Bs = np.atleast_2d(Bs)
        beta = osoaa2026.particle_b_per_bbp(wl, share)
        if tied:
            dB = Bs[i_bbp] * (osoaa2026.particle_b_per_bbp(wl, 0.) - beta)
            dS = Bs[i_bbp] * (self.ss_coefficients(wl, 0.)[1] - s_p)
        else:
            dB = dS = np.zeros(wl.size)
        return np.ascontiguousarray(np.vstack([bw, Bs * beta, bw * s_w, Bs * s_p, f0, dB, dS]))

    def rrs(self, a, bb, rho, depth, wl=None, chl=None):
        '''
        Subsurface remote sensing reflectance (sr-1); see :meth:`rrs_components`.
        '''
        rrs_column, rrs_bottom = self.rrs_components(a, bb, rho, depth, wl=wl, chl=chl)
        return rrs_column + rrs_bottom

    def Rrs(self, a, bb, rho, depth, wl=None, chl=None):
        r'''
        Above-water remote sensing reflectance (sr-1); see :meth:`rrs_components`.
        With ``transfer='osoaa_eued'``,
        :math:`R_{rs} = c\,\eta\, r_{rs}/(1 - \gamma r_{rs}^C - \pi \rho_u r_{rs}^B)`.
        '''
        col, bot = self.rrs_components(a, bb, rho, depth, wl=wl, chl=chl)
        gB = self.gamma if self.rho_u <= 0 else np.pi * self.rho_u
        return self.transfer_c * self.eta * (col + bot) / (1 - self.gamma * col - gB * bot)

    def bottom_contribution(self, a, bb, rho, depth, wl=None, chl=None):
        '''
        Fraction of the subsurface remote sensing reflectance coming from the
        bottom (0 to 1).
        '''
        rrs_column, rrs_bottom = self.rrs_components(a, bb, rho, depth, wl=wl, chl=chl)
        return rrs_bottom / (rrs_column + rrs_bottom)

    def fit_depth_bottom(self, Rrs, a, bb, rho_endmembers, depth_init=2., depth_bounds=(0.01, 30.),
                         sigma=None, sum_to_one=False, wl=None, chl=None):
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
        :param chl: Chl-a (mg m-3), for ``sed_share='chl'`` only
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
            return self.Rrs(a, bb, mix.reflectance(x[1:]), x[0], wl=wl, chl=chl)

        x0 = np.concatenate([[depth_init], mix.x0])
        lower = np.concatenate([[depth_bounds[0]], mix.lower])
        upper = np.concatenate([[depth_bounds[1]], mix.upper])
        if self.shallow != 'lee1999' or self.rho_u > 0:
            # other forms and transfers: numerical Jacobian
            sig_b = np.broadcast_to(sig, Rrs.shape)[valid]
            result = least_squares(lambda x: (model(x)[valid] - Rrs[valid]) / sig_b, x0, bounds=(lower, upper))
            return {'depth': result.x[0], 'fractions': mix.fractions(result.x[1:]), 'Rrs': model(result.x),
                    'result': result}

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
        :param wl: wavelength (nm), 350 to 900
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
        :param species: phytoplankton absorption dataset (:func:`phyto_absorption`);
            'B98': Chl-dependent law of Bricaud et al. (1998), exact in the fit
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
        if species == 'B98':
            A98, E98 = _b98_coefficients(wl)
        ag = np.exp(-S_g * (wl - 440))
        bbp = (550 / wl) ** Y
        valid = np.isfinite(Rrs) & np.isfinite(aw) & np.isfinite(aphy) & np.all(np.isfinite(mix.rho), axis=0)

        def iops(x):
            chl, ag440, bbp550 = 10 ** x[:3]
            a_phy = A98 * chl ** E98 if species == 'B98' else chl * aphy
            return aw + a_phy + ag440 * ag, bbw + bbp550 * bbp

        def model(x):
            a, bb = iops(x)
            return self.Rrs(a, bb, mix.reflectance(x[4:]), x[3], wl=wl, chl=10 ** x[0])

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
