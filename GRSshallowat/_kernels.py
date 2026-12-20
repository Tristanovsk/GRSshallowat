r'''
Band-free kernel of the shallow water model of :class:`GRSshallowat.image.PixelInversion`
on its fine wavelength grid, with the exact Jacobian with respect to the fitted
parameters.

The IOPs are linear in the concentrations :math:`C_i` (fitted in log10):

.. math::

    a = a_w + \sum_i C_i A_i(\lambda), \quad b_b = b_{bw} + \sum_i C_i B_i(\lambda)

and, for the form :data:`F4` (:mod:`GRSshallowat.osoaa2026`), the scattering
coefficient and the single-scattering slope of the column (sr-1 m-1) too:

.. math::

    b = b_w + \sum_i C_i B^t_i(\lambda), \quad s_{ss} = s_w + \sum_i C_i S_i(\lambda)

The reflectance is that of :class:`GRSshallowat.model.ShallowWater`
(:meth:`~GRSshallowat.model.ShallowWater.Rrs`, or
:meth:`~GRSshallowat.model.ShallowWater.Rrs_deep` for optically deep water), with
the deep water relationship ``GROW_POW`` (models 'grow_pow' and
'grow_pow_k_fd' without sediment absorption) or ``POLY2`` (model 'poly2_fd')
multiplied by the illumination factor :math:`1 + c f_d` (1 for 'grow_pow').

**Shape** of the shallow water terms, the array `shape` (:data:`SHAPE_LEN`
values, built by :meth:`GRSshallowat.model.ShallowWater.kernel_shape`):

- ``shape[0]`` the form, :data:`LEE` (Lee et al., 1999) or :data:`F4`;
- ``shape[1:11]`` its coefficients: :math:`(D_0^C, D_1^C, D_0^B, D_1^B)` for
  :data:`LEE`, the 10 of :data:`GRSshallowat.osoaa2026.F4_NAMES` for :data:`F4`;
- ``shape[11:14]`` the Minnaert parameter of the bottom :math:`k` and
  :math:`(\eta_d, \eta_u)` (form :data:`F4`; :math:`k = 1`: Lambertian);
- ``shape[14]`` the factor :math:`c` of :math:`\eta` and ``shape[15]`` the
  reflectance of the surface for the upwelling diffuse light :math:`\rho_u`
  (0: none) of the transfer across the surface;
- ``shape[16:20]`` the share of the mineral particles tied to Chl-a (form
  :data:`F4`): :math:`(p_0, p_1)` of the phytoplankton backscattering
  :math:`q = \min(p_0 C_{chl}^{p_1}, C_{bbp})` (:math:`p_0 = 0`: fixed share)
  and the indices of :math:`C_{chl}` and :math:`C_{bbp}` in `conc`

.. math::

    R_{rs} = \frac{c\,\eta\, r_{rs}}{1 - \gamma\, r_{rs}^C - g_B\, r_{rs}^B},
    \quad g_B = \gamma \text{ if } \rho_u = 0, \text{ else } \pi \rho_u

(:math:`c = 1`, :math:`\rho_u = 0`: the transfer of Lee et al., 2002 with
:math:`\eta, \gamma`). The deep water reflectance below the surface is
:math:`r_{rs}^{dp} = F/(c\eta + \gamma F)` at level 1, so that :math:`R_{rs}`
tends to :math:`F` for large depths.

`ext` (rows, n_wl) holds the inputs of the form :data:`F4` per wavelength:
:math:`b_w`, the :math:`B^t_i` (n_iop rows), :math:`s_w`, the :math:`S_i`
(n_iop rows), the diffuse fraction of :math:`E_d(0^-)` :math:`f_0` and the
terms of the phytoplankton backscattering :math:`\Delta B^t`, :math:`\Delta S`
(zero for a fixed share): :math:`b = b_w + \sum_i C_i B^t_i + q\, \Delta B^t`,
:math:`s = s_w + \sum_i C_i S_i + q\, \Delta S`; 0 rows for :data:`LEE`.

numba is optional (``pip install GRSshallowat[fast]``): without it, ``HAS_NUMBA``
is False and :func:`shallow_rrs_np` (vectorized numpy, same results) is used.
'''
import numpy as np

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:  # pragma: no cover
    HAS_NUMBA = False

#: :math:`F = g_1 x^{g_3} / (g_2 + x^{g_3})`, :math:`x = b_b/a`
GROW_POW = 0
#: :math:`F = g_1 u + g_2 u^2`, :math:`u = b_b/(a + b_b)`
POLY2 = 1

#: form of Lee et al. (1999) (``shape[0]``)
LEE = 0
#: form F4 fitted on OSOAA (``shape[0]``, :mod:`GRSshallowat.osoaa2026`)
F4 = 1
#: length of the array `shape`
SHAPE_LEN = 20
#: index of the Minnaert parameter, of the factor c and of rho_u in `shape`
SH_MINN, SH_C, SH_RHO = 11, 14, 15
#: index of (p0, p1, index of Chl-a, index of bbp) of the share tied to Chl-a in `shape`
SH_PHY = 16
#: number of rows of `ext` of the form F4 besides the 2 n_iop rows of the components
EXT_EXTRA = 5

LN10 = np.log(10.)

#: options of the compiled kernels: no exception on a division by zero (``error_model='numpy'``: inf / nan,
#: caught by the finiteness checks of the solvers) and the fast-math flags that keep inf and nan
#: (contraction, reassociation, reciprocal, approximate functions, no signed zeros): 1.2-1.3 times faster,
#: results within 1e-15 relative
JIT = dict(cache=True, nogil=True, error_model='numpy', fastmath={'nsz', 'arcp', 'contract', 'afn', 'reassoc'})


def lee_shape(du_c, du_b, c=1., rho_u=0.):
    '''array `shape` of the form :data:`LEE` with the coefficients of the path elongation factors'''
    s = np.zeros(SHAPE_LEN)
    s[0] = LEE
    s[1:5] = (du_c[0], du_c[1], du_b[0], du_b[1])
    s[SH_MINN] = 1.
    s[SH_C], s[SH_RHO] = c, rho_u
    return s


def f4_shape(coef, minnaert_k=1., minnaert_eta=(0.153, 0.063), c=1., rho_u=0., phy=(0., 0.), i_chl=0, i_bbp=2):
    '''array `shape` of the form :data:`F4`; `phy` (p0, p1) of the share tied to Chl-a, (0, 0): fixed share'''
    s = np.zeros(SHAPE_LEN)
    s[0] = F4
    s[1:11] = coef
    s[SH_MINN] = minnaert_k
    s[12:14] = minnaert_eta
    s[SH_C], s[SH_RHO] = c, rho_u
    s[SH_PHY:SH_PHY + 4] = (phy[0], phy[1], i_chl, i_bbp)
    return s


def _phy_q(conc, shape):
    # phytoplankton backscattering q = min(p0 C_chl^p1, C_bbp) and whether it is held at C_bbp
    p0 = shape[SH_PHY]
    if p0 <= 0:
        return 0., False
    c_chl, c_bbp = conc[int(shape[SH_PHY + 2])], conc[int(shape[SH_PHY + 3])]
    q = p0 * c_chl ** shape[SH_PHY + 1]
    if q >= c_bbp:
        return c_bbp, True
    return q, False


def _bh_max(beta_B):
    # optical depth held in T_u (osoaa2026.bh_max)
    return np.inf if beta_B >= 0 else 0.5 / -beta_B


def _f4_np(a, bb, b, s, rinf, depth, f0, mu_w, mu_v, shape, jac):
    # column term, bottom factor M Td Tu and their derivatives (a, bb, b, s, rinf, depth), vectorized
    g1, g0, mu_d, D_C, c1, beta_B, beta_d, mu_dd, c_k, e = shape[1:11]
    kap = a + bb
    Gw, Gd = g1 * mu_w + g0, g1 * mu_d + g0
    Qw, Qd = np.maximum(a * a + Gw * a * b, 1e-12), np.maximum(a * a + Gd * a * b, 1e-12)
    Sw, Sd = np.sqrt(Qw), np.sqrt(Qd)
    Kr = (1 - f0) * Sw / mu_w + f0 * Sd / mu_d + D_C * (kap + c1 * bb) / mu_v
    S0 = s / rinf
    clamp = Kr < S0
    K = np.where(clamp, S0, Kr)
    H = depth
    E = np.exp(-K * H)
    X = rinf * K - s
    col = rinf - (rinf + X * H) * E
    bH = b * H
    pe = bH ** e if H > 0 else np.zeros_like(b)
    g = 1 + beta_d * pe
    Kp = a + c_k * bb
    Y = Kp * H * g
    Ew, Ed = np.exp(-Y / mu_w), np.exp(-Y / mu_dd)
    Td = (1 - f0) * Ew + f0 * Ed
    # bH held at its value at the turning point of H (1 + beta_B bH) for beta_B < 0 (osoaa2026.bh_max)
    bh_hold = bH > _bh_max(beta_B)
    bHu = np.where(bh_hold, _bh_max(beta_B), bH)
    Z = kap * H * (1 + beta_B * bHu)
    Tu = np.exp(-Z / mu_v)
    k = shape[SH_MINN]
    if k != 1.:
        eta_d, eta_u = shape[12], shape[13]
        dif = 2 / (k + 1)
        pd = (1 - f0) * np.exp(-eta_d * bH / mu_w)
        pu = np.exp(-eta_u * bH / mu_v)
        mw, mv = mu_w ** (k - 1) - dif, mu_v ** (k - 1) - dif
        P, U = dif + pd * mw, dif + pu * mv
        C = (k + 1) ** 2 / 4
        Mn = C * P * U
    else:
        Mn = np.ones_like(a)
    fb = Mn * Td * Tu
    if not jac:
        return col, fb, None
    # column: d col / d (rinf, K, s, H) holding the others; d K / d (a, bb, b) (0 where clamped: X = 0 there)
    c_r = 1 - (1 + K * H) * E
    c_K = H * H * E * X
    c_s = H * E
    c_H = E * (s + X * H * K)
    dKa = np.where(clamp, 0., (1 - f0) * (2 * a + Gw * b) / (2 * Sw * mu_w) + f0 * (2 * a + Gd * b) / (2 * Sd * mu_d)
                   + D_C / mu_v)
    dKbb = np.where(clamp, 0., D_C * (1 + c1) / mu_v)
    dKb = np.where(clamp, 0., (1 - f0) * Gw * a / (2 * Sw * mu_w) + f0 * Gd * a / (2 * Sd * mu_d))
    # bottom: through Y (Td), Z (Tu) and bH (g, M)
    dTd_dY = -(1 - f0) * Ew / mu_w - f0 * Ed / mu_dd
    dpe = e * pe / np.where(b > 0, b, 1.)  # d (bH)^e / d b
    dY_da, dY_dbb = H * g, c_k * H * g
    dY_db = Kp * H * beta_d * dpe
    dY_dH = Kp * (g + beta_d * e * pe)
    dTu_dZ = -Tu / mu_v
    dZ_dk = H * (1 + beta_B * bHu)
    dZ_db = np.where(bh_hold, 0., kap * beta_B * H * H)
    dZ_dH = np.where(bh_hold, kap * (1 + beta_B * bHu), kap * (1 + 2 * beta_B * bH))
    if k != 1.:
        dM_dbH = C * (pd * mw * (-eta_d / mu_w) * U + P * pu * mv * (-eta_u / mu_v))
    else:
        dM_dbH = np.zeros_like(a)
    MTu, MTd = Mn * Tu, Mn * Td
    f_a = MTu * dTd_dY * dY_da + MTd * dTu_dZ * dZ_dk
    f_bb = MTu * dTd_dY * dY_dbb + MTd * dTu_dZ * dZ_dk
    f_b = MTu * dTd_dY * dY_db + MTd * dTu_dZ * dZ_db + dM_dbH * H * Td * Tu
    f_H = MTu * dTd_dY * dY_dH + MTd * dTu_dZ * dZ_dH + dM_dbH * b * Td * Tu
    return col, fb, (c_r, c_K * dKa, c_K * dKbb, c_K * dKb, c_s, c_H, f_a, f_bb, f_b, f_H)


def shallow_rrs_np(conc, depth, deep, rhob, drhob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                   mu_s, mu_v, shape, ext, jac):
    r'''
    Above-water remote sensing reflectance on the fine grid and its Jacobian.

    :param conc: concentrations :math:`C_i` (n_iop)
    :param depth: depth (m), ignored if `deep`
    :param deep: optically deep water (no bottom)
    :param rhob: bottom reflectance divided by pi (n_wl)
    :param drhob: its derivatives with respect to the bottom parameters (n_bottom, n_wl)
    :param aw, bbw: absorption and backscattering of pure water (n_wl)
    :param A, Bs: specific absorption and backscattering of the components (n_iop, n_wl)
    :param relation: :data:`GROW_POW` or :data:`POLY2`
    :param B: coefficients of the relationship
    :param illum: illumination factor (n_wl)
    :param level: level of the deep water relationship, 1 (0+) or 0 (0-)
    :param eta, gamma: coefficients of the transfer across the surface
    :param mu_s, mu_v: cosines of the refracted sun and viewing zenith angles
    :param shape: form and coefficients of the shallow water terms and of the transfer (see the module)
    :param ext: inputs of the form :data:`F4` per wavelength (see the module), (0, n_wl) for :data:`LEE`
    :param jac: compute the Jacobian
    :return: Rrs (n_wl), Jacobian (n_wl, n_param) with respect to (log10
        conc, depth, bottom parameters), or (log10 conc) if `deep`; shape
        (n_wl, 0) if not `jac`
    '''
    a = aw + conc @ A
    bb = bbw + conc @ Bs
    if relation == POLY2:
        kap = a + bb
        u = bb / kap
        F = (B[0] * u + B[1] * u * u) * illum
        dF_du = (B[0] + 2 * B[1] * u) * illum
        dF_da, dF_db = dF_du * (-bb / kap ** 2), dF_du * (a / kap ** 2)
    else:
        X = (bb / a) ** B[2]
        F = B[0] * X / (B[1] + X) * illum
        dF_dX = B[0] * B[1] / (B[1] + X) ** 2 * illum
        dF_da, dF_db = dF_dX * (-B[2] * X / a), dF_dX * (B[2] * X / bb)
    n = aw.shape[0]
    n_iop = conc.shape[0]
    Et = eta * shape[SH_C]
    gB = gamma if shape[SH_RHO] <= 0 else np.pi * shape[SH_RHO]
    if deep:
        if level == 1:
            R, dR_dF = F, np.ones(n)
        else:
            q = 1 - gamma * F
            R, dR_dF = Et * F / q, Et / q ** 2
        if not jac:
            return R, np.zeros((n, 0))
        dR_da, dR_db = dR_dF * dF_da, dR_dF * dF_db
        J = (dR_da[:, None] * A.T + dR_db[:, None] * Bs.T) * (conc * LN10)
        return R, J
    if level == 1:
        den = Et + gamma * F
        rdp, drdp_dF = F / den, Et / den ** 2
    else:
        rdp, drdp_dF = F, np.ones(n)
    drdp_da, drdp_db = drdp_dF * dF_da, drdp_dF * dF_db
    if shape[0] == F4:
        Bt, S = ext[1:1 + n_iop], ext[2 + n_iop:2 + 2 * n_iop]
        qp, held = _phy_q(conc, shape)
        dBt, dS = ext[3 + 2 * n_iop], ext[4 + 2 * n_iop]
        b = ext[0] + conc @ Bt + qp * dBt
        s = ext[1 + n_iop] + conc @ S + qp * dS
        f0 = ext[2 + 2 * n_iop]
        col, fb, d = _f4_np(a, bb, b, s, rdp, depth, f0, mu_s, mu_v, shape, jac)
        bot = rhob * fb
        if jac:
            c_r, c_a, c_bb, c_b, c_s, c_H, f_a, f_bb, f_b, f_H = d
            dcol_da, dcol_db = c_r * drdp_da + c_a, c_r * drdp_db + c_bb
            dbot_da, dbot_db = rhob * f_a, rhob * f_bb
            dcol_dbt, dbot_dbt, dcol_ds = c_b, rhob * f_b, c_s
            dcol_dH, dbot_dH = c_H, rhob * f_H
    else:
        kap = a + bb
        u = bb / kap
        sC, sB = np.sqrt(1 + shape[2] * u), np.sqrt(1 + shape[4] * u)
        gC_, gB_ = 1 / mu_s + shape[1] * sC / mu_v, 1 / mu_s + shape[3] * sB / mu_v
        K_C, K_B = kap * gC_, kap * gB_
        T_C, fb = np.exp(-K_C * depth), np.exp(-K_B * depth)
        col = rdp * (1 - T_C)
        bot = rhob * fb
        if jac:
            hC = kap * shape[1] * shape[2] / (2 * sC) / mu_v
            hB = kap * shape[3] * shape[4] / (2 * sB) / mu_v
            du_da, du_db = -bb / kap ** 2, a / kap ** 2
            cc, bt = rdp * depth * T_C, rhob * depth * fb
            dcol_da = drdp_da * (1 - T_C) + cc * (gC_ + hC * du_da)
            dcol_db = drdp_db * (1 - T_C) + cc * (gC_ + hC * du_db)
            dbot_da, dbot_db = -bt * (gB_ + hB * du_da), -bt * (gB_ + hB * du_db)
            dcol_dH, dbot_dH = rdp * K_C * T_C, -rhob * K_B * fb
    rrs = col + bot
    q = 1 - gamma * col - gB * bot
    R = Et * rrs / q
    if not jac:
        return R, np.zeros((n, 0))
    dRc, dRb = Et * (q + gamma * rrs) / q ** 2, Et * (q + gB * rrs) / q ** 2
    J = np.empty((n, n_iop + 1 + drhob.shape[0]))
    G = (dRc * dcol_da + dRb * dbot_da)[:, None] * A.T + (dRc * dcol_db + dRb * dbot_db)[:, None] * Bs.T
    if shape[0] == F4:
        gt, gs = dRc * dcol_dbt + dRb * dbot_dbt, dRc * dcol_ds
        G = G + gt[:, None] * Bt.T + gs[:, None] * S.T
    J[:, :n_iop] = G * (conc * LN10)
    if shape[0] == F4 and shape[SH_PHY] > 0:
        # d q / d log10 C: p1 q for Chl-a, or C_bbp when q is held at it
        i = int(shape[SH_PHY + 3]) if held else int(shape[SH_PHY + 2])
        J[:, i] += (gt * dBt + gs * dS) * ((qp if held else shape[SH_PHY + 1] * qp) * LN10)
    J[:, n_iop] = dRc * dcol_dH + dRb * dbot_dH
    J[:, n_iop + 1:] = (dRb * fb)[:, None] * drhob.T
    return R, J


def _shallow_rrs_loop(conc, depth, deep, rhob, drhob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                      mu_s, mu_v, shape, ext, jac):
    # same as shallow_rrs_np, one wavelength at a time (compiled with numba)
    n = aw.shape[0]
    n_iop = conc.shape[0]
    n_bot = drhob.shape[0]
    n_par = 0
    if jac:
        n_par = n_iop if deep else n_iop + 1 + n_bot
    R = np.empty(n)
    J = np.zeros((n, n_par))
    Et = eta * shape[SH_C]
    gB = gamma if shape[SH_RHO] <= 0 else np.pi * shape[SH_RHO]
    f4 = shape[0] == F4
    g1, g0, mu_d, D_C, c1, beta_B, beta_d, mu_dd, c_k, e = (shape[1], shape[2], shape[3], shape[4], shape[5],
                                                            shape[6], shape[7], shape[8], shape[9], shape[10])
    km = shape[SH_MINN]
    eta_d, eta_u = shape[12], shape[13]
    bhm = _bh_max(beta_B)
    H = depth
    qp = 0.
    held = False
    i_q = 0
    dq = 0.
    if f4:
        qp, held = _phy_q(conc, shape)
        if shape[SH_PHY] > 0:
            i_q = int(shape[SH_PHY + 3]) if held else int(shape[SH_PHY + 2])
            dq = (qp if held else shape[SH_PHY + 1] * qp) * LN10
    for k in range(n):
        a = aw[k]
        bb = bbw[k]
        for i in range(n_iop):
            a += conc[i] * A[i, k]
            bb += conc[i] * Bs[i, k]
        if relation == POLY2:
            kap = a + bb
            u = bb / kap
            F = (B[0] * u + B[1] * u * u) * illum[k]
            dF_du = (B[0] + 2 * B[1] * u) * illum[k]
            dF_da = dF_du * (-bb / kap ** 2)
            dF_db = dF_du * (a / kap ** 2)
        else:
            X = (bb / a) ** B[2]
            F = B[0] * X / (B[1] + X) * illum[k]
            dF_dX = B[0] * B[1] / (B[1] + X) ** 2 * illum[k]
            dF_da = dF_dX * (-B[2] * X / a)
            dF_db = dF_dX * (B[2] * X / bb)
        if deep:
            if level == 1:
                R[k] = F
                dR_dF = 1.
            else:
                q = 1 - gamma * F
                R[k] = Et * F / q
                dR_dF = Et / q ** 2
            if jac:
                for i in range(n_iop):
                    J[k, i] = dR_dF * (dF_da * A[i, k] + dF_db * Bs[i, k]) * conc[i] * LN10
            continue
        if level == 1:
            den = Et + gamma * F
            rdp = F / den
            drdp_dF = Et / den ** 2
        else:
            rdp = F
            drdp_dF = 1.
        kap = a + bb
        dcol_dbt = 0.
        dbot_dbt = 0.
        dcol_ds = 0.
        if f4:
            b = ext[0, k]
            s = ext[1 + n_iop, k]
            for i in range(n_iop):
                b += conc[i] * ext[1 + i, k]
                s += conc[i] * ext[2 + n_iop + i, k]
            b += qp * ext[3 + 2 * n_iop, k]
            s += qp * ext[4 + 2 * n_iop, k]
            f0 = ext[2 + 2 * n_iop, k]
            Gw = g1 * mu_s + g0
            Gd = g1 * mu_d + g0
            Sw = np.sqrt(max(a * a + Gw * a * b, 1e-12))
            Sd = np.sqrt(max(a * a + Gd * a * b, 1e-12))
            Kr = (1 - f0) * Sw / mu_s + f0 * Sd / mu_d + D_C * (kap + c1 * bb) / mu_v
            S0 = s / rdp
            clamp = Kr < S0
            K = S0 if clamp else Kr
            E = np.exp(-K * H)
            Xc = rdp * K - s
            col = rdp - (rdp + Xc * H) * E
            bH = b * H
            pe = bH ** e if H > 0 else 0.
            g = 1 + beta_d * pe
            Kp = a + c_k * bb
            Y = Kp * H * g
            Ew = np.exp(-Y / mu_s)
            Ed = np.exp(-Y / mu_dd)
            Td = (1 - f0) * Ew + f0 * Ed
            bHu = bH
            hold = bH > bhm
            if hold:
                bHu = bhm
            Tu = np.exp(-kap * H * (1 + beta_B * bHu) / mu_v)
            Mn = 1.
            dM = 0.
            if km != 1.:
                dif = 2 / (km + 1)
                pd = (1 - f0) * np.exp(-eta_d * bH / mu_s)
                pu = np.exp(-eta_u * bH / mu_v)
                mw = mu_s ** (km - 1) - dif
                mv = mu_v ** (km - 1) - dif
                P = dif + pd * mw
                U = dif + pu * mv
                C = (km + 1) ** 2 / 4
                Mn = C * P * U
                dM = C * (pd * mw * (-eta_d / mu_s) * U + P * pu * mv * (-eta_u / mu_v))
            fb = Mn * Td * Tu
            bot = rhob[k] * fb
            if jac:
                c_r = 1 - (1 + K * H) * E
                c_K = H * H * E * Xc
                if clamp:
                    dKa = 0.
                    dKbb = 0.
                    dKb = 0.
                else:
                    dKa = ((1 - f0) * (2 * a + Gw * b) / (2 * Sw * mu_s) + f0 * (2 * a + Gd * b) / (2 * Sd * mu_d)
                           + D_C / mu_v)
                    dKbb = D_C * (1 + c1) / mu_v
                    dKb = (1 - f0) * Gw * a / (2 * Sw * mu_s) + f0 * Gd * a / (2 * Sd * mu_d)
                dcol_da = c_r * drdp_dF * dF_da + c_K * dKa
                dcol_db = c_r * drdp_dF * dF_db + c_K * dKbb
                dcol_dbt = c_K * dKb
                dcol_ds = H * E
                dcol_dH = E * (s + Xc * H * K)
                dTd_dY = -(1 - f0) * Ew / mu_s - f0 * Ed / mu_dd
                dpe = e * pe / b if b > 0 else 0.
                dTu_dZ = -Tu / mu_v
                dZ_dk = H * (1 + beta_B * bHu)
                dZ_db = 0. if hold else kap * beta_B * H * H
                dZ_dH = kap * (1 + beta_B * bHu) if hold else kap * (1 + 2 * beta_B * bH)
                MTu = Mn * Tu
                MTd = Mn * Td
                rb = rhob[k]
                dbot_da = rb * (MTu * dTd_dY * H * g + MTd * dTu_dZ * dZ_dk)
                dbot_db = rb * (MTu * dTd_dY * c_k * H * g + MTd * dTu_dZ * dZ_dk)
                dbot_dbt = rb * (MTu * dTd_dY * Kp * H * beta_d * dpe + MTd * dTu_dZ * dZ_db + dM * H * Td * Tu)
                dbot_dH = rb * (MTu * dTd_dY * Kp * (g + beta_d * e * pe) + MTd * dTu_dZ * dZ_dH + dM * b * Td * Tu)
        else:
            u = bb / kap
            sC = np.sqrt(1 + shape[2] * u)
            sB = np.sqrt(1 + shape[4] * u)
            gC_ = 1 / mu_s + shape[1] * sC / mu_v
            gB_ = 1 / mu_s + shape[3] * sB / mu_v
            K_C = kap * gC_
            K_B = kap * gB_
            T_C = np.exp(-K_C * H)
            fb = np.exp(-K_B * H)
            col = rdp * (1 - T_C)
            bot = rhob[k] * fb
            if jac:
                hC = kap * shape[1] * shape[2] / (2 * sC) / mu_v
                hB = kap * shape[3] * shape[4] / (2 * sB) / mu_v
                du_da = -bb / kap ** 2
                du_db = a / kap ** 2
                cc = rdp * H * T_C
                bt = rhob[k] * H * fb
                dcol_da = drdp_dF * dF_da * (1 - T_C) + cc * (gC_ + hC * du_da)
                dcol_db = drdp_dF * dF_db * (1 - T_C) + cc * (gC_ + hC * du_db)
                dbot_da = -bt * (gB_ + hB * du_da)
                dbot_db = -bt * (gB_ + hB * du_db)
                dcol_dH = rdp * K_C * T_C
                dbot_dH = -rhob[k] * K_B * fb
        rrs = col + bot
        q = 1 - gamma * col - gB * bot
        R[k] = Et * rrs / q
        if not jac:
            continue
        dRc = Et * (q + gamma * rrs) / q ** 2
        dRb = Et * (q + gB * rrs) / q ** 2
        ga = dRc * dcol_da + dRb * dbot_da
        gb = dRc * dcol_db + dRb * dbot_db
        gt = dRc * dcol_dbt + dRb * dbot_dbt
        gs = dRc * dcol_ds
        for i in range(n_iop):
            v = ga * A[i, k] + gb * Bs[i, k]
            if f4:
                v += gt * ext[1 + i, k] + gs * ext[2 + n_iop + i, k]
            J[k, i] = v * conc[i] * LN10
        if f4 and dq != 0.:
            J[k, i_q] += (gt * ext[3 + 2 * n_iop, k] + gs * ext[4 + 2 * n_iop, k]) * dq
        J[k, n_iop] = dRc * dcol_dH + dRb * dbot_dH
        for j in range(n_bot):
            J[k, n_iop + 1 + j] = dRb * drhob[j, k] * fb
    return R, J


def column_bottom_np(conc, depth, rhob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma, mu_s, mu_v,
                     shape, ext):
    r'''
    Subsurface reflectance of the column :math:`r_{rs}^C` and of the bottom
    :math:`r_{rs}^B` (sr-1) on the fine grid, same arguments as
    :func:`shallow_rrs_np`.
    '''
    a = aw + conc @ A
    bb = bbw + conc @ Bs
    if relation == POLY2:
        u = bb / (a + bb)
        F = (B[0] * u + B[1] * u * u) * illum
    else:
        X = (bb / a) ** B[2]
        F = B[0] * X / (B[1] + X) * illum
    Et = eta * shape[SH_C]
    rdp = F / (Et + gamma * F) if level == 1 else F
    if shape[0] == F4:
        n_iop = conc.shape[0]
        qp = _phy_q(conc, shape)[0]
        b = ext[0] + conc @ ext[1:1 + n_iop] + qp * ext[3 + 2 * n_iop]
        s = ext[1 + n_iop] + conc @ ext[2 + n_iop:2 + 2 * n_iop] + qp * ext[4 + 2 * n_iop]
        col, fb, _ = _f4_np(a, bb, b, s, rdp, depth, ext[2 + 2 * n_iop], mu_s, mu_v, shape, False)
        return col, rhob * fb
    kap = a + bb
    u = bb / kap
    K_C = kap * (1 / mu_s + shape[1] * np.sqrt(1 + shape[2] * u) / mu_v)
    K_B = kap * (1 / mu_s + shape[3] * np.sqrt(1 + shape[4] * u) / mu_v)
    return rdp * (1 - np.exp(-K_C * depth)), rhob * np.exp(-K_B * depth)


if HAS_NUMBA:
    _bh_max = njit(**JIT)(_bh_max)
    _phy_q = njit(**JIT)(_phy_q)
    shallow_rrs_nb = njit(**JIT)(_shallow_rrs_loop)
else:  # pragma: no cover
    shallow_rrs_nb = None
