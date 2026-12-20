r'''
Compiled (numba) joint fit of several dates of a pixel,
:class:`GRSshallowat.image.MultiDateInversion`.

The depth and the bottom are common to all the dates, the IOPs are fitted per
date:

.. math::

    x = (H_0, v_1, \ldots, v_{n_b}, \log_{10} C_{1,1}, \ldots, \log_{10} C_{k,1},
         \ldots, \log_{10} C_{k,D})

with the depth of date :math:`d` :math:`H_0 + \eta_d` (tide, given), the
bottom parameters :math:`v` (fractions; stick-breaking with ``mix_mode``
1, ``sum_to_one``; albedo and stick-breaking with ``mix_mode`` 2,
``albedo_bounds``) and the :math:`k` concentrations of each of the :math:`D`
dates. Each date has its own bands, fine wavelength grid, geometry
(relationship coefficients, transfer across the surface, refracted angles)
and uncertainties: their arrays are concatenated along the wavelengths (fine
grid) and the bands, with the index ranges ``h0[d]:h0[d+1]`` and
``b0[d]:b0[d+1]``.

Same Levenberg-Marquardt as :mod:`GRSshallowat._lm` (with one date, same
solution), with fixed parameters (``lower == upper``): the IOPs of the dates
with too few valid bands for a pixel are fixed and not reported. The
optically deep fit has the IOPs of all the dates and no bottom; the bottom is
kept if it lowers the joint chi-square by more than the Akaike penalty of its
``1 + n_b`` parameters (plus `deep_margin`), as for one date, and, with
`date_test`, if it lowers the chi-square of each date by more than this
penalty (residuals of the date in the joint fits with and without bottom, same
scaling by the reduced chi-square): a bottom seen in the sum of the dates but
not on each of them (e.g. a model error common to the dates) gives an
optically deep pixel.

**Correlated errors** (`Wp`): whitening of the bands as in
:mod:`GRSshallowat._lm`, block-diagonal over the dates (the errors of two
dates are independent); `chi2_date` and the gain of each date are computed on
the whitened residuals of the date.

**Offset** (`n_off` = 1): one spectrally flat offset per date, after the
concentrations of the date (block of :math:`k + 1` parameters per date), with
the Gaussian prior of the date (`off0`, `offw`, one residual per date), as in
:mod:`GRSshallowat._lm`.
'''
import numpy as np

from ._kernels import HAS_NUMBA, JIT
from . import _lm
from ._lm import FTOL, GTOL, XTOL

#: Columns of the output of :func:`fit_batch` before the per-date columns
FIXED_COLUMNS = ('depth', 'depth_sd', 'chi2', 'chi2_deep', 'optically_deep', 'nfev', 'status', 'n_dates')
#: Per-date columns after FIXED_COLUMNS (D each), before the IOPs
DATE_COLUMNS = ('chi2_date', 'bottom_share', 'chi2_gain_date', 'offset', 'offset_sd')


def _evaluate(x, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide, active, n_off, off0,
              offw, Wp):
    # residuals of all the dates (bands concatenated, then the priors of the offsets if n_off) and their
    # Jacobian with respect to x
    aw, bbw, A, Bs, rho_pi, illum, B, shape, ext = model
    relation, level, eta, gamma, mu_s, mu_v = scal
    D = h0.shape[0] - 1
    nb = Rs.shape[0]
    p = x.shape[0]
    kb = k + n_off
    ns = 0 if deep else 1 + (n_em - 1 if mix_mode == 1 else n_em)
    r = np.zeros(nb + n_off * D)
    J = np.zeros((nb + n_off * D, p))
    n_hr = aw.shape[0]
    if deep:
        rhob = np.zeros(n_hr)
        drhob = np.zeros((0, n_hr))
    else:
        v = x[1:ns]
        rhob = _lm._fractions(v, mix_mode, n_em) @ rho_pi
        drhob = np.ascontiguousarray(_lm._fractions_jac(v, mix_mode, n_em).T) @ rho_pi
    conc = np.empty(k)
    for d in range(D):
        if not active[d]:
            continue
        a, b = h0[d], h0[d + 1]
        for i in range(k):
            conc[i] = 10. ** x[ns + d * kb + i]
        delta = x[ns + d * kb + k] if n_off else 0.
        depth = 0. if deep else x[0] + tide[d]
        R, Jhr = _lm._rrs(conc, depth, deep, np.ascontiguousarray(rhob[a:b]),
                          np.ascontiguousarray(drhob[:, a:b]), aw[a:b], bbw[a:b],
                          np.ascontiguousarray(A[:, a:b]), np.ascontiguousarray(Bs[:, a:b]), relation, B[d],
                          illum[a:b], level, eta[d], gamma[d], mu_s[d], mu_v[d], shape,
                          np.ascontiguousarray(ext[:, a:b]), True)
        # columns of the kernel: concentrations (k), [depth, bottom parameters]
        for bb in range(b0[d], b0[d + 1]):
            if w[bb] == 0.:
                continue
            s = 0.
            for q in range(lo[bb], hi[bb]):
                m = M[bb, q]
                qq = q - a
                s += m * R[qq]
                for i in range(k):
                    J[bb, ns + d * kb + i] += m * Jhr[qq, i]
                if not deep:
                    J[bb, 0] += m * Jhr[qq, k]
                    for j in range(ns - 1):
                        J[bb, 1 + j] += m * Jhr[qq, k + 1 + j]
            r[bb] = (s + delta) * w[bb] - Rs[bb]
            for j in range(p):
                J[bb, j] *= w[bb]
            if n_off:
                J[bb, ns + d * kb + k] = w[bb]
        if n_off:
            r[nb + d] = (delta - off0[d]) * offw[d]
            J[nb + d, ns + d * kb + k] = offw[d]
    if Wp.shape[0] > 0:
        # whitening of the bands (block diagonal over the dates b0: their errors are independent)
        _lm._whiten(Wp, r, J, b0)
    return r, J


def _lm_multi(x0, lower, upper, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide, active,
              n_off, off0, offw, Wp):
    # _lm._lm with the evaluation of all the dates; parameters with lower == upper are fixed
    p = x0.shape[0]
    fixed = lower == upper
    max_nfev = 100 * max(p - int(fixed.sum()), 1)
    x = np.minimum(np.maximum(x0, lower), upper)
    r, J = _evaluate(x, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide, active, n_off, off0,
                     offw, Wp)
    nfev = 1
    if not np.all(np.isfinite(r)) or not np.all(np.isfinite(J)):
        return x, np.inf, J, nfev, -2
    cost = 0.5 * np.dot(r, r)
    d = np.zeros(p)
    lam = 1e-3
    nu = 2.
    status = 0
    while nfev < max_nfev:
        g = J.T @ r
        H = J.T @ J
        for j in range(p):
            d[j] = max(d[j], np.sqrt(H[j, j]))
        free = np.ones(p, dtype=np.bool_)
        for j in range(p):
            if fixed[j] or (x[j] <= lower[j] and g[j] > 0) or (x[j] >= upper[j] and g[j] < 0):
                free[j] = False
        rn = np.sqrt(2 * cost)
        gmax = 0.
        for j in range(p):
            if free[j] and d[j] > 0 and rn > 0:
                gmax = max(gmax, abs(g[j]) / (d[j] * rn))
        if gmax <= GTOL:
            status = 1
            break
        idx = np.flatnonzero(free)
        nf = idx.shape[0]
        Af = np.empty((nf, nf))
        gf = np.empty(nf)
        dmax = d.max()
        for a in range(nf):
            gf[a] = -g[idx[a]]
            for b in range(nf):
                Af[a, b] = H[idx[a], idx[b]]
            Af[a, a] += lam * max(d[idx[a]], 1e-12 * dmax) ** 2
        s = np.zeros(p)
        try:
            sf = np.linalg.solve(Af, gf)
        except Exception:  # noqa: B902 (numba: no exception class)
            lam *= nu
            nu *= 2.
            continue
        for a in range(nf):
            s[idx[a]] = sf[a]
        x_new = np.minimum(np.maximum(x + s, lower), upper)
        s = x_new - x
        snorm = np.sqrt(np.dot(s, s))
        if snorm <= XTOL * (XTOL + np.sqrt(np.dot(x, x))):
            status = 3
            break
        r_new, J_new = _evaluate(x_new, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide,
                                 active, n_off, off0, offw, Wp)
        nfev += 1
        cost_new = 0.5 * np.dot(r_new, r_new)
        if not np.isfinite(cost_new) or not np.all(np.isfinite(J_new)):
            cost_new = np.inf
        pred = -(np.dot(g, s) + 0.5 * np.dot(s, H @ s))
        actual = cost - cost_new
        rho = actual / pred if pred > 0 else -1.
        if rho > 0:
            ftol_reached = actual < FTOL * cost and rho > 0.25
            x, r, J, cost = x_new, r_new, J_new, cost_new
            lam *= max(1. / 3., 1. - (2. * rho - 1.) ** 3)
            nu = 2.
            if ftol_reached:
                status = 2
                break
        else:
            lam *= nu
            nu *= 2.
    return x, cost, J, nfev, status


def _sd_free(J, free):
    # standard deviations from (J^T J)^-1 restricted to the free parameters (NaN for the fixed ones)
    idx = np.flatnonzero(free)
    Jf = np.ascontiguousarray(J[:, idx])
    sdf = _lm._sd(Jf)
    sd = np.full(J.shape[1], np.nan)
    for a in range(idx.shape[0]):
        sd[idx[a]] = sdf[a]
    return sd


def _fit_pixel(Rs, w, n_valid_date, x0, starts, lower, upper, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0,
               tide, deep_test, deep_margin, date_test, i560, n_off, off0, offw, Wp, out):
    # out: FIXED_COLUMNS, then per date (DATE_COLUMNS) chi2 (D), bottom_share (D), chi2 gain of the bottom (D),
    # offset (D), offset_sd (D), then IOPs (D k), log10_sd (D k), fractions (n_em), x (p)
    D = h0.shape[0] - 1
    p = x0.shape[0]
    kb = k + n_off
    ns = p - D * kb
    nfix = 8
    active = n_valid_date > kb
    n_act = int(active.sum())
    lower = lower.copy()
    upper = upper.copy()
    x0 = x0.copy()
    offw = offw.copy()
    for d in range(D):
        if not active[d]:
            offw[d] = 0.
            for i in range(kb):
                lower[ns + d * kb + i] = upper[ns + d * kb + i] = x0[ns + d * kb + i]
        elif n_off and not np.isfinite(off0[d] * offw[d]):
            out[6] = -3.
            out[5] = 0.
            return
    n_valid = 0
    for d in range(D):
        if active[d]:
            n_valid += n_valid_date[d]
            if n_off and offw[d] > 0:
                n_valid += 1  # the prior of the offset
    p_free = ns + n_act * kb
    out[7] = n_act
    if n_act == 0 or n_valid <= p_free:
        out[6] = -1.
        out[5] = 0.
        return
    best_x = x0.copy()
    best_cost = np.inf
    best_J = np.zeros((1, p))
    best_status = -2
    nfev = 0
    for d0 in starts:
        xs = x0.copy()
        xs[0] = d0
        xr, cost, J, n, st = _lm_multi(xs, lower, upper, False, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k,
                                       h0, b0, tide, active, n_off, off0, offw, Wp)
        nfev += n
        if st >= 0 and cost < best_cost:
            best_x, best_cost, best_J, best_status = xr, cost, J, st
    if best_status < 0:
        out[5] = nfev
        out[6] = -2.
        return
    chi2 = 2 * best_cost / max(n_valid - p_free, 1)
    chi2_deep = np.nan
    is_deep = False
    lo_d = lower[ns:].copy()
    up_d = upper[ns:].copy()
    c_gain = nfix + 2 * D
    if deep_test:
        xd, cost_d, Jd, n, st_d = _lm_multi(best_x[ns:].copy(), lo_d, up_d, True, Rs, w, M, lo, hi, model, scal,
                                            mix_mode, n_em, k, h0, b0, tide, active, n_off, off0, offw, Wp)
        nfev += n
        if st_d >= 0:
            chi2_deep = 2 * cost_d / max(n_valid - n_act * kb, 1)
            is_deep = 2 * (cost_d - best_cost) / max(chi2, 1.) < 2 * ns + deep_margin
            # chi-square gain of the bottom on each date
            r_sh, _ = _evaluate(best_x, False, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide,
                                active, n_off, off0, offw, Wp)
            r_dp, _ = _evaluate(xd, True, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide, active,
                                n_off, off0, offw, Wp)
            for d in range(D):
                if not active[d]:
                    continue
                g = 0.
                for bb in range(b0[d], b0[d + 1]):
                    g += r_dp[bb] * r_dp[bb] - r_sh[bb] * r_sh[bb]
                g /= max(chi2, 1.)
                out[c_gain + d] = g
                if date_test and n_act > 1 and g < 2 * ns:
                    is_deep = True
    out[2] = chi2
    out[3] = chi2_deep
    out[4] = 1. if is_deep else 0.
    out[5] = nfev
    if is_deep:
        x = np.empty(p)
        x[:ns] = np.nan
        x[ns:] = xd
        sd_iop = _sd_free(Jd, lo_d != up_d)
        r, _ = _evaluate(xd, True, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide, active, n_off,
                         off0, offw, Wp)
        out[0] = np.nan
        out[1] = np.nan
        out[6] = st_d
    else:
        x = best_x
        sd = _sd_free(best_J, lower != upper)
        sd_iop = sd[ns:]
        r, _ = _evaluate(x, False, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0, tide, active, n_off,
                         off0, offw, Wp)
        out[0] = x[0]
        out[1] = sd[0]
        out[6] = best_status
    c_chi2 = nfix
    c_share = nfix + D
    c_off = nfix + 3 * D
    c_iop = nfix + 5 * D
    c_sd = c_iop + D * k
    c_f = c_sd + D * k
    c_x = c_f + n_em
    aw, bbw, A, Bs, rho_pi, illum, B, shape, ext = model
    relation, level, eta, gamma, mu_s, mu_v = scal
    for d in range(D):
        if not active[d]:
            continue
        s2 = 0.
        for bb in range(b0[d], b0[d + 1]):
            s2 += r[bb] * r[bb]
        out[c_chi2 + d] = s2 / n_valid_date[d]
        for i in range(k):
            out[c_iop + d * k + i] = 10. ** x[ns + d * kb + i]
            out[c_sd + d * k + i] = sd_iop[d * kb + i]
        if n_off:
            out[c_off + d] = x[ns + d * kb + k]
            out[c_off + D + d] = sd_iop[d * kb + k]
        if is_deep:
            out[c_share + d] = 0.
        else:
            a, b = h0[d], h0[d + 1]
            xd1 = np.empty(k + ns)
            xd1[:k] = x[ns + d * kb:ns + d * kb + k]
            xd1[k] = x[0] + tide[d]
            xd1[k + 1:] = x[1:ns]
            model_d = (aw[a:b], bbw[a:b], np.ascontiguousarray(A[:, a:b]), np.ascontiguousarray(Bs[:, a:b]),
                       np.ascontiguousarray(rho_pi[:, a:b]), illum[a:b], B[d], shape,
                       np.ascontiguousarray(ext[:, a:b]))
            scal_d = (relation, level, eta[d], gamma[d], mu_s[d], mu_v[d])
            col, bot = _lm._column_bottom(xd1, model_d, scal_d, mix_mode, n_em, k, k)
            bi = b0[d] + i560[d]
            share = 0.
            for q in range(lo[bi], hi[bi]):
                share += M[bi, q] * bot[q - a] / (col[q - a] + bot[q - a])
            out[c_share + d] = share
    if not is_deep:
        f = _lm._fractions(x[1:ns], mix_mode, n_em)
        for i in range(n_em):
            out[c_f + i] = f[i]
    for j in range(p):
        out[c_x + j] = x[j]


def _fit_batch(Rs, w, n_valid_date, x0, starts, lower, upper, M, lo, hi, model, scal, mix_mode, n_em, k, h0, b0,
               tide, deep_test, deep_margin, date_test, i560, n_off, off0, offw, W, widx):
    # off0, offw (n_pixel, D): priors of the offsets of the dates (n_off = 1); whitening matrices W (n_pattern,
    # n_band, n_band), block-diagonal over the dates, or (1, 0, 0) for none, and the matrix of each pixel widx
    npix = Rs.shape[0]
    D = h0.shape[0] - 1
    out = np.full((npix, 8 + 5 * D + 2 * D * k + n_em + x0.shape[0]), np.nan)
    for i in prange(npix):
        _fit_pixel(Rs[i], w[i], n_valid_date[i], x0, starts, lower, upper, M, lo, hi, model, scal, mix_mode, n_em,
                   k, h0, b0, tide, deep_test, deep_margin, date_test, i560, n_off, off0[i], offw[i], W[widx[i]],
                   out[i])
    return out


if HAS_NUMBA:
    from numba import njit, prange

    _evaluate = njit(**JIT)(_evaluate)
    _lm_multi = njit(**JIT)(_lm_multi)
    _sd_free = njit(cache=True)(_sd_free)
    _fit_pixel = njit(**JIT)(_fit_pixel)
    fit_batch = njit(**JIT)(_fit_batch)
else:  # pragma: no cover
    prange = range
    fit_batch = None
