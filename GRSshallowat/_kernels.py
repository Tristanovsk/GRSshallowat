r'''
Band-free kernel of the shallow water model of :class:`GRSshallowat.image.PixelInversion`
on its fine wavelength grid, with the exact Jacobian with respect to the fitted
parameters.

The IOPs are linear in the concentrations :math:`C_i` (fitted in log10):

.. math::

    a = a_w + \sum_i C_i A_i(\lambda), \quad b_b = b_{bw} + \sum_i C_i B_i(\lambda)

and the reflectance is that of :class:`GRSshallowat.model.ShallowWater`
(:meth:`~GRSshallowat.model.ShallowWater.Rrs`, or
:meth:`~GRSshallowat.model.ShallowWater.Rrs_deep` for optically deep water), with
the deep water relationship ``GROW_POW`` (models 'grow_pow' and
'grow_pow_k_fd' without sediment absorption) or ``POLY2`` (model 'poly2_fd')
multiplied by the illumination factor :math:`1 + c f_d` (1 for 'grow_pow').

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

LN10 = np.log(10.)

#: options of the compiled kernels: no exception on a division by zero (``error_model='numpy'``: inf / nan,
#: caught by the finiteness checks of the solvers) and the fast-math flags that keep inf and nan
#: (contraction, reassociation, reciprocal, approximate functions, no signed zeros): 1.2-1.3 times faster,
#: results within 1e-15 relative
JIT = dict(cache=True, nogil=True, error_model='numpy', fastmath={'nsz', 'arcp', 'contract', 'afn', 'reassoc'})


def shallow_rrs_np(conc, depth, deep, rhob, drhob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                   mu_s, mu_v, du_c, du_b, jac):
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
    :param du_c, du_b: coefficients of the path elongation factors (column, bottom)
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
    if deep:
        if level == 1:
            R, dR_dF = F, np.ones(n)
        else:
            q = 1 - gamma * F
            R, dR_dF = eta * F / q, eta / q ** 2
        if not jac:
            return R, np.zeros((n, 0))
        dR_da, dR_db = dR_dF * dF_da, dR_dF * dF_db
        J = (dR_da[:, None] * A.T + dR_db[:, None] * Bs.T) * (conc * LN10)
        return R, J
    if level == 1:
        den = eta + gamma * F
        rdp, drdp_dF = F / den, eta / den ** 2
    else:
        rdp, drdp_dF = F, np.ones(n)
    kap = a + bb
    u = bb / kap
    sC, sB = np.sqrt(1 + du_c[1] * u), np.sqrt(1 + du_b[1] * u)
    gC, gB = 1 / mu_s + du_c[0] * sC / mu_v, 1 / mu_s + du_b[0] * sB / mu_v
    K_C, K_B = kap * gC, kap * gB
    T_C, T_B = np.exp(-K_C * depth), np.exp(-K_B * depth)
    rrs = rdp * (1 - T_C) + rhob * T_B
    q = 1 - gamma * rrs
    R = eta * rrs / q
    if not jac:
        return R, np.zeros((n, 0))
    dR = eta / q ** 2
    # derivatives of K with respect to a and bb, through kappa and u
    hC = kap * du_c[0] * du_c[1] / (2 * sC) / mu_v
    hB = kap * du_b[0] * du_b[1] / (2 * sB) / mu_v
    du_da, du_db = -bb / kap ** 2, a / kap ** 2
    col, bot = rdp * depth * T_C, rhob * depth * T_B
    drrs_da = drdp_dF * dF_da * (1 - T_C) + col * (gC + hC * du_da) - bot * (gB + hB * du_da)
    drrs_db = drdp_dF * dF_db * (1 - T_C) + col * (gC + hC * du_db) - bot * (gB + hB * du_db)
    J = np.empty((n, n_iop + 1 + drhob.shape[0]))
    J[:, :n_iop] = ((dR * drrs_da)[:, None] * A.T + (dR * drrs_db)[:, None] * Bs.T) * (conc * LN10)
    J[:, n_iop] = dR * (rdp * K_C * T_C - rhob * K_B * T_B)
    J[:, n_iop + 1:] = (dR * T_B)[:, None] * drhob.T
    return R, J


def _shallow_rrs_loop(conc, depth, deep, rhob, drhob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                      mu_s, mu_v, du_c, du_b, jac):
    # same as shallow_rrs_np, one wavelength at a time (compiled with numba)
    n = aw.shape[0]
    n_iop = conc.shape[0]
    n_bot = drhob.shape[0]
    n_par = 0
    if jac:
        n_par = n_iop if deep else n_iop + 1 + n_bot
    R = np.empty(n)
    J = np.zeros((n, n_par))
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
                R[k] = eta * F / q
                dR_dF = eta / q ** 2
            if jac:
                for i in range(n_iop):
                    J[k, i] = dR_dF * (dF_da * A[i, k] + dF_db * Bs[i, k]) * conc[i] * LN10
            continue
        if level == 1:
            den = eta + gamma * F
            rdp = F / den
            drdp_dF = eta / den ** 2
        else:
            rdp = F
            drdp_dF = 1.
        kap = a + bb
        u = bb / kap
        sC = np.sqrt(1 + du_c[1] * u)
        sB = np.sqrt(1 + du_b[1] * u)
        gC = 1 / mu_s + du_c[0] * sC / mu_v
        gB = 1 / mu_s + du_b[0] * sB / mu_v
        K_C = kap * gC
        K_B = kap * gB
        T_C = np.exp(-K_C * depth)
        T_B = np.exp(-K_B * depth)
        rrs = rdp * (1 - T_C) + rhob[k] * T_B
        q = 1 - gamma * rrs
        R[k] = eta * rrs / q
        if not jac:
            continue
        dR = eta / q ** 2
        hC = kap * du_c[0] * du_c[1] / (2 * sC) / mu_v
        hB = kap * du_b[0] * du_b[1] / (2 * sB) / mu_v
        du_da = -bb / kap ** 2
        du_db = a / kap ** 2
        col = rdp * depth * T_C
        bot = rhob[k] * depth * T_B
        drrs_da = drdp_dF * dF_da * (1 - T_C) + col * (gC + hC * du_da) - bot * (gB + hB * du_da)
        drrs_db = drdp_dF * dF_db * (1 - T_C) + col * (gC + hC * du_db) - bot * (gB + hB * du_db)
        for i in range(n_iop):
            J[k, i] = dR * (drrs_da * A[i, k] + drrs_db * Bs[i, k]) * conc[i] * LN10
        J[k, n_iop] = dR * (rdp * K_C * T_C - rhob[k] * K_B * T_B)
        for j in range(n_bot):
            J[k, n_iop + 1 + j] = dR * drhob[j, k] * T_B
    return R, J


if HAS_NUMBA:
    shallow_rrs_nb = njit(**JIT)(_shallow_rrs_loop)
else:  # pragma: no cover
    shallow_rrs_nb = None
