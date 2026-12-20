r'''
Shallow-water equation fitted on OSOAA vector radiative transfer (form F4,
``shallow='osoaa2026'`` of :class:`GRSshallowat.model.ShallowWater` and of the
image inversions), an alternative to the column and bottom terms of Lee et al.
(1999).

The subsurface remote sensing reflectance of a homogeneous column of depth
:math:`H` over a bottom of irradiance reflectance :math:`\rho`:

.. math::

    r_{rs} = r_\infty\left[1 - \bigl(1 + (K - S_0) H\bigr) e^{-K H}\right]
           + \frac{\rho}{\pi}\, M\, T_d(H)\, T_u(H)

- column: :math:`r_\infty` the deep reflectance (invRrs), :math:`S_0 = s_{ss}/r_\infty`
  with :math:`s_{ss}` the single-scattering slope :math:`dr_{rs}/dH` at
  :math:`H = 0` (:func:`ss_slope_coefficients`), and
  :math:`K = (1 - f_0) K_d(\mu_w) + f_0 K_d(\mu_d) + D_C (\kappa + c_1 b_b)/\mu_v`,
  :math:`K_d(\mu) = \sqrt{a^2 + (g_1 \mu + g_0) a b}/\mu`, :math:`K \geq S_0`;
- bottom: :math:`T_d = (1 - f_0) e^{-K' H g/\mu_w} + f_0 e^{-K' H g/\mu_{dd}}`,
  :math:`K' = a + c_k b_b`, :math:`g = 1 + \beta_d (b H)^e`,
  :math:`T_u = e^{-\kappa H (1 + \beta_B b H)/\mu_v}` (:math:`bH` held at :func:`bh_max`);
- :math:`M` the factor of a Minnaert bottom :math:`f = \rho_0 (\mu_i\mu_r)^{k-1}/\pi`
  of the same albedo (1 for a Lambertian bottom, :func:`minnaert_factor`).

:math:`\mu_w`, :math:`\mu_v` are the cosines of the refracted sun and viewing
directions, :math:`f_0` the diffuse fraction of :math:`E_d(0^-)`
(:func:`f0_below`), :math:`\kappa = a + b_b` and :math:`b` the scattering
coefficient.

**Scattering from the backscattering.** GRSshallowat models :math:`a` and
:math:`b_b`; the particles are those of the fit, a share :math:`s` of
:math:`b_{bp}` from mineral particles and the rest from phytoplankton (`sed_share`
of :class:`~GRSshallowat.model.ShallowWater`, default tied to Chl-a, below), with the backscattering ratios :math:`\tilde B_g(\lambda)` and
the volume scattering functions per unit :math:`b_{bp}`,
:math:`\chi_g(\psi, \lambda) = \tilde p_g(\psi)/\tilde B_g` (sr-1), of the
OSOAA Mie computations (``data/osoaa2026_chi.npz``):

.. math::

    b_p = b_{bp} \left[\frac{1 - s}{\tilde B_{phy}} + \frac{s}{\tilde B_{sed}}\right], \quad
    \beta_p(\psi) = b_{bp} \left[(1 - s)\, \chi_{phy}(\psi) + s\, \chi_{sed}^w(\psi)\right]

with :math:`\chi_{sed}^w` the mineral curve held at its 170° value beyond 170°
plus the share :data:`W_GLORY` of its glory (the backscattering peak of
spheres; :math:`w < 1` stands for non-spherical grains). Water: Morel VSF,
:math:`b_w = 2 b_{bw}`.

**Share tied to Chl-a** (``sed_share='chl'``): the phytoplankton part of
:math:`b_{bp}(550)` is that of the OSOAA phytoplankton of the fit,
:math:`b_{bp}^{phy}(550) = p_0\, \mathrm{Chl}^{p_1}` (:data:`PHY_BBP550`, exact
on those waters), at most :math:`b_{bp}(550)`, and the rest is mineral:
:math:`s = 1 - \min(b_{bp}^{phy}/b_{bp}, 1)` (:func:`share_from_chl`).
Both parts then take the spectral shape of :math:`b_{bp}` of the model, and
:math:`b_p` and :math:`\beta_p` are linear in :math:`b_{bp}` and
:math:`b_{bp}^{phy}`:
:math:`b_p = b_{bp}/\tilde B_{sed} + b_{bp}^{phy} (1/\tilde B_{phy} - 1/\tilde B_{sed})`.

**Coefficients** (:data:`F4_COEF`): fitted on the OSOAA runs of the ACTIUM
case study (Amvrakikos Gulf): phytoplankton (Chl 0.2-10 mg m-3), CDOM
(:math:`a_g(440)` 0-0.5 m-1), mineral particles (0-10 g m-3), depths
0.25-20 m, Lambertian bottoms of albedo 0, 0.25 and 0.6, 412-880 nm, sun
0-60°, views 0-40°, all azimuths; with :math:`b` and :math:`S_0` computed as
here with the share of each OSOAA water (they do not depend on an
assumed share), and the depth of the OSOAA bottom corrected (+1 cm, fencepost of the
OSOAA ocean profile). Fit and scripts: ``OSOAA_profile`` branch
``research/shallow-water``, ``docs/source/dev/shallow_water/s20_chi_code.py``
(:data:`PROVENANCE`).

**Transfer across the surface** (:data:`TRANSFER_EUED`, ``transfer='osoaa_eued'`` of
:class:`~GRSshallowat.model.ShallowWater`): written on the irradiance reflectance,
:math:`R_{rs} = c\,\eta\, r_{rs}/(1 - \rho_u E_u/E_d(0^-))`, with
:math:`E_u/E_d(0^-) = (\gamma/\rho_u)\, r_{rs}^C + \pi\, r_{rs}^B` (the deep-water
:math:`\gamma` of :func:`~GRSshallowat.model.transfer_coefficients` for the column).
'''
import functools
import importlib.resources

import numpy as np

#: names of the coefficients of :data:`F4_COEF`
F4_NAMES = ('g1', 'g0', 'mu_d', 'D_C', 'c1', 'beta_B', 'beta_d', 'mu_dd', 'c_k', 'e')
#: coefficients of the form (see the module docstring)
F4_COEF = np.array([-0.4373, 0.4077, 0.5232, 1.3479, 9.1103, -0.0366, 0.0865, 0.8843, 4.7446, 0.9165])
#: share of the glory of the mineral particles in :math:`S_0`
W_GLORY = 0.4116
#: fixed share of the mineral particles in :math:`b_{bp}` of the functions of this module (`share` None; the
#: default `sed_share` of :class:`~GRSshallowat.model.ShallowWater` is 'chl'): median of the OSOAA waters of
#: the fit with mineral particles
SED_SHARE = 0.85
#: :math:`(p_0, p_1)` of the phytoplankton backscattering of the OSOAA waters of the fit,
#: :math:`b_{bp}^{phy}(550) = p_0\, \mathrm{Chl}^{p_1}` (m-1, Chl in mg m-3; from their 560 nm value
#: and spectral slope +0.347, residual < 2e-5 relative; Chl 0.2-10)
PHY_BBP550 = (0.001645, 0.620)
#: where the coefficients come from
PROVENANCE = ('OSOAA_profile research/shallow-water, docs/source/dev/shallow_water/s20_chi_code.py (fit with the '
              'share of each water), s1_f4_code_oracle.npy; chi tables s20_chi.npz; 2026-12-18')
#: Minnaert factor coefficients :math:`(\eta_d, \eta_u)` of the direct shares (fitted on OSOAA Minnaert bottoms
#: k = 0.7 and 1.4, ``s16_refit_all.py``)
MINNAERT_ETA = (0.153, 0.063)
#: :math:`(c, \rho_u)` of the transfer written on :math:`E_u/E_d(0^-)` (``s10_transfer_0p.py``)
TRANSFER_EUED = (0.990, 0.468)
#: reflectance of a flat water surface for a uniform sky (its diffuse transmittance is 1 minus this)
RHO_SKY = 0.066

# integration grid of the sky inside Snell's cone (isotropic radiance in air, refracted)
_NT, _NP = 30, 48


@functools.lru_cache(maxsize=None)
def chi_tables():
    '''
    Volume scattering functions per unit backscattering of the particles of
    the fit (dict: `psi` (deg), `chi_phy`, `chi_sed` (sr-1, at 550 nm), `cap`
    (deg), the exponents `nu_phy`, `nu_sed` of :math:`\\chi` and `m_phy`,
    `m_sed` of :math:`\\tilde B` in :math:`\\lambda/550`, and `B550_phy`,
    `B550_sed`).
    '''
    with importlib.resources.files('GRSshallowat.data').joinpath('osoaa2026_chi.npz').open('rb') as f:
        z = np.load(f)
        return {k: (z[k] if z[k].ndim else float(z[k])) for k in z.files}


def phy_bbp550(chl):
    r'''phytoplankton backscattering at 550 nm (m-1) of the OSOAA waters of the fit, :data:`PHY_BBP550`'''
    return PHY_BBP550[0] * np.asarray(chl, dtype=float) ** PHY_BBP550[1]


def share_from_chl(chl, bbp550):
    r'''
    Share of the mineral particles in :math:`b_{bp}(550)` from Chl-a (mg m-3):
    :math:`1 - \min(b_{bp}^{phy}(550)/b_{bp}(550), 1)` (:func:`phy_bbp550`).
    '''
    bbp550 = np.asarray(bbp550, dtype=float)
    return 1 - np.minimum(phy_bbp550(chl), bbp550) / bbp550


def particle_b_per_bbp(wl, share=None):
    r'''
    Particle scattering per unit backscattering :math:`b_p/b_{bp}` on `wl`
    (nm), for the share `share` of mineral particles (:data:`SED_SHARE` if None).
    '''
    t = chi_tables()
    s = SED_SHARE if share is None else share
    lw = np.log(np.asarray(wl, dtype=float) / 550.)
    Bp = t['B550_phy'] * np.exp(t['m_phy'] * lw)
    Bs = t['B550_sed'] * np.exp(t['m_sed'] * lw)
    return (1 - s) / Bp + s / Bs


def particle_vsf_per_bbp(psi_deg, w=None, share=None):
    r'''
    Shapes at 550 nm of the particle VSF per unit backscattering (sr-1) at the
    scattering angles `psi_deg`: phytoplankton and mineral (glory share `w`,
    :data:`W_GLORY` if None) parts, weighted by the share; their wavelength
    factors are applied by :func:`ss_slope_coefficients`.
    '''
    t = chi_tables()
    s = SED_SHARE if share is None else share
    w = W_GLORY if w is None else w
    psi = np.asarray(psi_deg, dtype=float)
    phy = np.interp(psi, t['psi'], t['chi_phy'])
    sed = np.interp(psi, t['psi'], t['chi_sed'])
    cap = np.interp(t['cap'], t['psi'], t['chi_sed'])
    sed = np.where(psi > t['cap'], cap + w * (sed - cap), sed)
    return (1 - s) * phy, s * sed


def water_phase(psi_deg):
    '''Morel volume scattering function of pure water per unit scattering coefficient (sr-1)'''
    return 0.06225 * (1 + 0.835 * np.cos(np.radians(psi_deg)) ** 2)


def _fresnel(theta_deg, nw):
    ti = np.radians(np.asarray(theta_deg, dtype=float))
    tt = np.arcsin(np.sin(ti) / nw)
    with np.errstate(invalid='ignore', divide='ignore'):
        rs = (np.sin(ti - tt) / np.sin(ti + tt)) ** 2
        rp = (np.tan(ti - tt) / np.tan(ti + tt)) ** 2
    return np.where(ti < 1e-6, ((nw - 1) / (nw + 1)) ** 2, (rs + rp) / 2)


def f0_below(fd, sza, nw=1.34):
    r'''
    Diffuse fraction of the downwelling irradiance just below the surface
    :math:`f_0` from that above, `fd`: the direct beam transmitted by the
    Fresnel coefficient at `sza` (deg), the sky by :math:`1 - \rho_{sky}`
    (:data:`RHO_SKY`); within 0.004 of OSOAA (aerosol optical thickness 0.1,
    sun 0-70°).
    '''
    fd = np.asarray(fd, dtype=float)
    td = 1 - RHO_SKY
    ts = 1 - _fresnel(sza, nw)
    return fd * td / ((1 - fd) * ts + fd * td)


def ss_slope_coefficients(mu_w, mu_v, azi, f0, wl, nw=1.34, w=None, share=None):
    r'''
    Single-scattering slope of the column, :math:`s_{ss} = b_w\, s_w + b_{bp}\, s_p`
    (sr-1 per unit of :math:`b_w` and of :math:`b_{bp}`), for the direct sun
    (fraction :math:`1 - f_0` of :math:`E_d(0^-)`, along the refracted sun
    direction) and an isotropic sky (fraction :math:`f_0`, inside Snell's
    cone):

    .. math::

        s = (1 - f_0)\frac{\tilde\beta(\psi)}{\mu_w \mu_v}
            + \frac{f_0}{\mu_v} \frac{\int_{cone} \tilde\beta(\psi')\, d\Omega}{\int_{cone} \cos\theta\, d\Omega}

    with :math:`\tilde\beta` the VSF of water per unit :math:`b_w` (Morel) or
    of the particles per unit :math:`b_{bp}` (:func:`particle_vsf_per_bbp`).

    :param mu_w, mu_v: cosines of the refracted sun and viewing zenith angles
    :param azi: relative azimuth (deg, invRrs convention: 180° in the backscattering direction)
    :param f0: diffuse fraction of :math:`E_d(0^-)` on `wl`
    :param wl: wavelengths (nm)
    :return: s_w, s_p (on `wl`)
    '''
    t = chi_tables()
    wl = np.asarray(wl, dtype=float)
    f0 = np.broadcast_to(np.asarray(f0, dtype=float), wl.shape)
    tw, tv, dphi = np.arccos(mu_w), np.arccos(mu_v), np.radians(azi)
    cpsi = -mu_w * mu_v + np.sin(tw) * np.sin(tv) * np.cos(dphi)
    psi = np.degrees(np.arccos(np.clip(cpsi, -1, 1)))
    tc = np.arcsin(1 / nw)
    tt = (np.arange(_NT) + 0.5) * tc / _NT
    pp = (np.arange(_NP) + 0.5) * 2 * np.pi / _NP
    TT, PP = np.meshgrid(tt, pp, indexing='ij')
    dom = np.sin(TT) * (tc / _NT) * (2 * np.pi / _NP)
    ed = np.sum(np.cos(TT) * dom)
    cps = -np.cos(TT) * mu_v + np.sin(TT) * np.sin(tv) * np.cos(PP - dphi)
    ps = np.degrees(np.arccos(np.clip(cps, -1, 1)))
    iw = np.sum(water_phase(ps) * dom) / ed / mu_v
    cp, cs = particle_vsf_per_bbp(ps, w, share)
    ip, is_ = np.sum(cp * dom) / ed / mu_v, np.sum(cs * dom) / ed / mu_v
    dp, ds = particle_vsf_per_bbp(psi, w, share)
    lw = np.log(wl / 550.)
    fp, fs = np.exp(t['nu_phy'] * lw), np.exp(t['nu_sed'] * lw)
    s_w = (1 - f0) * water_phase(psi) / (mu_w * mu_v) + f0 * iw
    s_p = fp * ((1 - f0) * dp / (mu_w * mu_v) + f0 * ip) + fs * ((1 - f0) * ds / (mu_w * mu_v) + f0 * is_)
    return s_w, s_p


def minnaert_factor(k, b, depth, f0, mu_w, mu_v, eta=MINNAERT_ETA):
    r'''
    Factor :math:`M` of the bottom term for a Minnaert bottom of parameter `k`
    and the same bihemispherical albedo as the Lambertian one, from the direct
    shares of the light reaching and leaving the bottom:

    .. math::

        M = \frac{(k+1)^2}{4}\Bigl[p_d \mu_w^{k-1} + (1 - p_d)\tfrac{2}{k+1}\Bigr]
            \Bigl[p_u \mu_v^{k-1} + (1 - p_u)\tfrac{2}{k+1}\Bigr],

    :math:`p_d = (1 - f_0) e^{-\eta_d b H/\mu_w}`, :math:`p_u = e^{-\eta_u b H/\mu_v}`;
    1 for k = 1.
    '''
    bH = np.asarray(b, dtype=float) * depth
    if k == 1:
        return np.ones_like(bH)
    pd = (1 - f0) * np.exp(-eta[0] * bH / mu_w)
    pu = np.exp(-eta[1] * bH / mu_v)
    dif = 2 / (k + 1)
    return (k + 1) ** 2 / 4 * (pd * mu_w ** (k - 1) + (1 - pd) * dif) * (pu * mu_v ** (k - 1) + (1 - pu) * dif)


def bh_max(beta_B):
    r'''
    Optical depth :math:`bH` beyond which it is held in :math:`T_u`: for
    :math:`\beta_B < 0`, :math:`H (1 + \beta_B b H)` is largest at
    :math:`bH = 1/(2|\beta_B|)` (about 10, where the bottom term is already
    below :math:`e^{-10}` of its value at the surface) and would then decrease
    (:math:`T_u` growing with the depth); infinite for :math:`\beta_B \geq 0`.
    '''
    return np.inf if beta_B >= 0 else 0.5 / -beta_B


def f4_terms(a, bb, b, s_ss, rinf, depth, f0, mu_w, mu_v, coef=None):
    r'''
    Column term and bottom transmittances of the form (see the module
    docstring): the column reflectance :math:`r_{rs}^C`, :math:`T_d` and
    :math:`T_u`, so that :math:`r_{rs} = r_{rs}^C + \rho/\pi\, M T_d T_u`.

    :param a, bb, b: absorption, backscattering and scattering coefficients (m-1)
    :param s_ss: single-scattering slope :math:`dr_{rs}/dH` at 0 (sr-1 m-1)
    :param rinf: deep reflectance below the surface (sr-1)
    :param depth: depth (m)
    :param f0: diffuse fraction of :math:`E_d(0^-)`
    :param mu_w, mu_v: cosines of the refracted sun and viewing angles
    :param coef: coefficients (:data:`F4_COEF` if None)
    '''
    g1, g0, mu_d, D_C, c1, beta_B, beta_d, mu_dd, c_k, e = F4_COEF if coef is None else coef
    kap = a + bb
    kd = lambda m: np.sqrt(np.maximum(a ** 2 + (g1 * m + g0) * a * b, 1e-12)) / m  # noqa: E731
    K = (1 - f0) * kd(mu_w) + f0 * kd(mu_d) + D_C * (kap + c1 * bb) / mu_v
    K = np.maximum(K, s_ss / rinf)
    col = rinf - (rinf + (rinf * K - s_ss) * depth) * np.exp(-K * depth)
    g = 1 + beta_d * (b * depth) ** e
    Kp = a + c_k * bb
    Td = (1 - f0) * np.exp(-Kp * depth * g / mu_w) + f0 * np.exp(-Kp * depth * g / mu_dd)
    Tu = np.exp(-kap * depth * (1 + beta_B * np.minimum(b * depth, bh_max(beta_B))) / mu_v)
    return col, Td, Tu
