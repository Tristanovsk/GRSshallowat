r'''
Compiled (numba) fit of :class:`GRSshallowat.image.PixelInversion`, ``solver='lm'``.

The whole retrieval of a pixel runs in numba: band-integrated model and
exact Jacobian (:mod:`GRSshallowat._kernels`), bounded Levenberg-Marquardt fit
from each initial depth, fit without bottom (optically deep water), Akaike
test, uncertainties from :math:`(J^T J)^{-1}` and share of the bottom at
560 nm, as :meth:`~GRSshallowat.image.PixelInversion.fit` with scipy.

**Solver.** Levenberg-Marquardt with the gain-ratio update of the damping of
Nielsen (1999) and the scaling of Marquardt (:math:`D = \mathrm{diag}(J^T
J)`, kept at its maximum over the iterations as in MINPACK, the counterpart
of ``x_scale='jac'`` of scipy). Bounds: the parameters at a bound whose
gradient points outwards are fixed for the step (active set), the step is
projected on the bounds and its predicted reduction computed for the
projected step. Stops as :py:func:`scipy.optimize.least_squares` (status
1: `gtol` on the cosine between the residuals and the columns of the free
parameters of the Jacobian, as MINPACK; 2: `ftol` on the relative reduction
of the cost; 3: `xtol` on the step; 0: `max_nfev`) with the same
tolerances (1e-8) and maximum number of evaluations (100 per parameter).

It differs from the trust region reflective algorithm of scipy, so that the
solutions are the same within the tolerances where the fit is well posed but
can differ where the cost has several close minima.

**Offset** (`n_off` = 1): a spectrally flat term :math:`\delta` (sr-1)
added to the band-integrated :math:`R_{rs}`, after the IOPs in the parameters
(water column: also in the fit without bottom), for the residual of the
atmospheric and glint corrections; with a Gaussian prior
:math:`(\delta - \delta_0) / \sigma_\delta` as one more residual (`off0`,
`offw` = :math:`1 / \sigma_\delta`, 0: no prior), which then counts as an
observation in the degrees of freedom.

**Fixed parameters** (`fixed`, e.g. the IOPs fixed of
:class:`~GRSshallowat.image.PixelInversion`): never in the active set, they
keep their value of the start; they do not count in the degrees of freedom.
Their standard deviation (`sfix`, 0 if exact) is propagated to first order
into the covariance of the free parameters (:func:`_sd_free`).

**Correlated errors** (`Wp`, (n_band, n_band), or (0, 0) for none): the
residuals of the bands, already divided by :math:`\sigma`, and their
Jacobian are multiplied by the whitening matrix :math:`W = L^{-1}` of the
correlation :math:`R = L L^T` of the errors of the valid bands (zero rows and
columns for the missing bands), so that the cost is the generalized
:math:`r^T C^{-1} r` with :math:`C = D R D`, :math:`D = \mathrm{diag}(\sigma)`,
and the covariance of the parameters :math:`(J^T C^{-1} J)^{-1}`. The prior of
the offset is not whitened.

**Correlated residuals** (`tau`): integrated autocorrelation time of the
weighted residuals of the retained fit along the bands (prior of the offset
left out), :func:`autocorr_time`, as
``invRrs.inverse.residual_autocorr_time``. The standard deviations are not
scaled here (see `sd_scale` of :class:`~GRSshallowat.image.PixelInversion`).
'''
import numpy as np

from ._kernels import HAS_NUMBA, JIT, SH_C, SH_RHO, shallow_rrs_nb, _shallow_rrs_loop

#: Columns of the output of :func:`fit_batch` before the IOPs, fractions and parameters
FIXED_COLUMNS = ('depth', 'depth_sd', 'chi2', 'chi2_deep', 'optically_deep', 'bottom_share', 'nfev', 'status',
                 'offset', 'offset_sd', 'tau')

FTOL = XTOL = GTOL = 1e-8


def autocorr_time(r):
    r'''
    Integrated autocorrelation time of residuals along the wavelength,
    :math:`\tau = 1 + 2 \sum_{k=1}^{M} \rho_k`, with the automatic window of
    Sokal (1997): the smallest lag :math:`M \ge 5\,\tau(M)`. Same estimate
    as ``invRrs.inverse.residual_autocorr_time`` (direct sums instead of the
    FFT: the spectra have at most a few hundred bands). The :math:`n`
    residuals of a fit carry the information of about :math:`n / \tau`
    independent ones, so that :math:`(J^T J)^{-1}` underestimates the
    variances by about :math:`\tau`.

    :param r: residuals (n,), in the order of the wavelengths
    :return: :math:`\tau` in [1, n]; 1 for fewer than 3 residuals
    '''
    n = r.shape[0]
    if n < 3:
        return 1.
    m = 0.
    for i in range(n):
        m += r[i]
    m /= n
    c0 = 0.
    for i in range(n):
        c0 += (r[i] - m) ** 2
    if not c0 > 0:
        return 1.
    tau = 1.
    for k in range(1, n):
        s = 0.
        for i in range(n - k):
            s += (r[i] - m) * (r[i + k] - m)
        tau += 2 * s / c0
        if k >= 5 * tau:
            break
    return min(max(tau, 1.), float(n))


def _whiten(Wp, r, J, blk):
    # r[:nb] <- Wp r[:nb], J[:nb] <- Wp J[:nb] in place, Wp block diagonal (blocks blk[d]:blk[d+1], the dates):
    # one dense product per block (BLAS), the blocks between dates are zero and skipped
    for d in range(blk.shape[0] - 1):
        s, e = blk[d], blk[d + 1]
        if e > s:
            Wb = np.ascontiguousarray(Wp[s:e, s:e])
            r[s:e] = Wb @ np.ascontiguousarray(r[s:e])
            J[s:e] = Wb @ np.ascontiguousarray(J[s:e])


def _band_residuals(r, w):
    # residuals of the valid bands (w > 0), in the order of the bands (prior of the offset left out)
    nb = w.shape[0]
    n = 0
    for b in range(nb):
        if w[b] > 0:
            n += 1
    out = np.empty(n)
    j = 0
    for b in range(nb):
        if w[b] > 0:
            out[j] = r[b]
            j += 1
    return out


def _fractions(v, mix_mode, n_em):
    # bottom fractions from the parameters v: mix_mode 0 independent fractions (v = f), 1 summing to one
    # (stick-breaking, n_em - 1 values), 2 albedo times a composition summing to one (v = a, stick-breaking)
    f = np.empty(n_em)
    if mix_mode == 0:
        for i in range(n_em):
            f[i] = v[i]
        return f
    o = 1 if mix_mode == 2 else 0
    rest = 1.
    for i in range(n_em - 1):
        f[i] = rest * v[o + i]
        rest *= 1. - v[o + i]
    f[n_em - 1] = rest
    if mix_mode == 2:
        for i in range(n_em):
            f[i] *= v[0]
    return f


def _fractions_jac(v, mix_mode, n_em):
    # (n_em, n_param), as GRSshallowat.model._BottomMixture.fractions_jac
    if mix_mode == 0:
        return np.eye(n_em)
    o = 1 if mix_mode == 2 else 0
    n = n_em - 1
    J = np.zeros((n_em, n + o))
    for k in range(n):
        cp = 1.  # prod_{j<i, j!=k} (1 - v_j)
        for i in range(n_em):
            if i < n:
                if i == k:
                    J[i, o + k] = cp
                elif i > k:
                    J[i, o + k] = -v[o + i] * cp
                if i != k:
                    cp *= 1. - v[o + i]
            else:
                J[i, o + k] = -cp
    if mix_mode == 2:
        # d f / d a: the composition; d f / d v: a times the stick-breaking Jacobian
        rest = 1.
        for i in range(n):
            J[i, 0] = rest * v[o + i]
            rest *= 1. - v[o + i]
        J[n, 0] = rest
        for i in range(n_em):
            for c in range(1, n + 1):
                J[i, c] *= v[0]
    return J


def _evaluate(x, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, n_off, off0, offw, Wp):
    # residuals (M Rrs + offset) w - Rs on the bands (0 for the missing bands, w = 0), whitened by Wp if not
    # empty, then the residual of the prior of the offset if n_off, and their Jacobian; x = IOPs (k), [offset],
    # [depth, bottom parameters]
    aw, bbw, A, Bs, rho_pi, illum, B, shape, ext = model
    kw = k + n_off
    relation, level, eta, gamma, mu_s, mu_v = scal
    n_hr = aw.shape[0]
    conc = np.empty(k)
    for i in range(k):
        conc[i] = 10. ** x[i]
    if deep:
        rhob = np.zeros(n_hr)
        drhob = np.zeros((0, n_hr))
        depth = 0.
    else:
        depth = x[kw]
        f = _fractions(x[kw + 1:], mix_mode, n_em)
        Jf = _fractions_jac(x[kw + 1:], mix_mode, n_em)
        rhob = f @ rho_pi
        drhob = np.ascontiguousarray(Jf.T) @ rho_pi
    R, Jhr = _rrs(conc, depth, deep, rhob, drhob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                  mu_s, mu_v, shape, ext, True)
    nb = Rs.shape[0]
    ph = Jhr.shape[1]
    p = ph + n_off
    delta = x[k] if n_off else 0.
    r = np.zeros(nb + n_off)
    J = np.zeros((nb + n_off, p))
    for b in range(nb):
        if w[b] == 0.:
            continue
        s = 0.
        for q in range(lo[b], hi[b]):
            s += M[b, q] * R[q]
            for j in range(ph):
                J[b, j if j < k else j + n_off] += M[b, q] * Jhr[q, j]
        r[b] = (s + delta) * w[b] - Rs[b]
        for j in range(p):
            J[b, j] *= w[b]
        if n_off:
            J[b, k] = w[b]
    if Wp.shape[0] > 0:
        blk = np.empty(2, dtype=np.int64)
        blk[0], blk[1] = 0, nb
        _whiten(Wp, r, J, blk)
    if n_off:
        r[nb] = (delta - off0) * offw
        J[nb, k] = offw
    return r, J


def _lm(x0, lower, upper, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, fixed, n_off, off0, offw, Wp):
    # bounded Levenberg-Marquardt: x, cost, J at x, nfev, status (-2: not finite at the start);
    # the parameters `fixed` keep their value of x0
    p = x0.shape[0]
    n_free = 0
    for j in range(p):
        if not fixed[j]:
            n_free += 1
    max_nfev = 100 * max(n_free, 1)
    x = np.minimum(np.maximum(x0, lower), upper)
    r, J = _evaluate(x, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, n_off, off0, offw, Wp)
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
        # active set: at a bound with the gradient pointing outwards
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
        if nf == 0:
            status = 1
            break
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
        r_new, J_new = _evaluate(x_new, deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, n_off, off0,
                                 offw, Wp)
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


def _column_bottom(x, model, scal, mix_mode, n_em, k, kw):
    # subsurface reflectance of the column and of the bottom on the fine grid (PixelInversion.components);
    # depth at x[kw] (kw = k, or k + 1 with the offset): from the kernel without bottom (inverse of the transfer
    # gives the column) and with rho/pi = 1 (the bottom factor), for any form of the terms and of the transfer
    aw, bbw, A, Bs, rho_pi, illum, B, shape, ext = model
    relation, level, eta, gamma, mu_s, mu_v = scal
    n = aw.shape[0]
    f = _fractions(x[kw + 1:], mix_mode, n_em)
    rhob = f @ rho_pi
    depth = x[kw]
    conc = np.empty(k)
    for i in range(k):
        conc[i] = 10. ** x[i]
    nob = np.zeros((0, n))
    R0, _ = _rrs(conc, depth, False, np.zeros(n), nob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                 mu_s, mu_v, shape, ext, False)
    R1, _ = _rrs(conc, depth, False, np.ones(n), nob, aw, bbw, A, Bs, relation, B, illum, level, eta, gamma,
                 mu_s, mu_v, shape, ext, False)
    Et = eta * shape[SH_C]
    gB = gamma if shape[SH_RHO] <= 0 else np.pi * shape[SH_RHO]
    col = R0 / (Et + gamma * R0)
    fb = (R1 * (1 - gamma * col) - Et * col) / (Et + gB * R1)
    return col, rhob * fb


def _sd(J):
    # standard deviations of the parameters from (J^T J)^-1
    C = np.linalg.pinv(J.T @ J)
    sd = np.empty(C.shape[0])
    for j in range(C.shape[0]):
        sd[j] = np.sqrt(max(C[j, j], 0.))
    return sd


def _sd_free(J, fixed, sfix):
    # standard deviations of the parameters, J (n_band, p) with the columns of all the parameters: for the
    # free ones from C = (Jf^T Jf)^-1 + S diag(sfix^2) S^T, S = -(Jf^T Jf)^-1 Jf^T Jt (first-order
    # propagation of the uncertainty sfix of the fixed parameters t); sfix for the fixed ones
    p = J.shape[1]
    sd = np.zeros(p)
    free = np.flatnonzero(~fixed[:p])
    fix = np.flatnonzero(fixed[:p])
    for a in range(fix.shape[0]):
        sd[fix[a]] = sfix[fix[a]]
    nf = free.shape[0]
    if nf == 0:
        return sd
    Jf = np.ascontiguousarray(J[:, free])
    A = np.linalg.pinv(Jf.T @ Jf)
    C = A.copy()
    if fix.shape[0] > 0:
        Jt = np.ascontiguousarray(J[:, fix])
        S = -(A @ Jf.T) @ Jt
        for b in range(fix.shape[0]):
            v = sfix[fix[b]] ** 2
            if v > 0:
                for i in range(nf):
                    for j in range(nf):
                        C[i, j] += S[i, b] * S[j, b] * v
    for a in range(nf):
        sd[free[a]] = np.sqrt(max(C[a, a], 0.))
    return sd


def _fit_pixel(Rs, w, n_valid, x0, starts, lower, upper, M, lo, hi, model, scal, mix_mode, n_em, k, n_off,
               off0, offw, deep_test, deep_margin, i560, fixed, xfix, sfix, Wp, out):
    # one pixel; out: FIXED_COLUMNS, IOPs (k), log10_sd (k), fractions (n_em), x (n_param);
    # fixed parameters at their values of xfix (status -3 if one is not finite), standard deviations sfix;
    # offset (n_off = 1) after the IOPs, prior off0 with weight offw (0: none)
    p = x0.shape[0]
    nfix = 11
    kw = k + n_off
    x0 = x0.copy()
    p_free, k_free = p, kw
    for j in range(p):
        if fixed[j]:
            if not np.isfinite(xfix[j]):
                out[7] = -3.
                out[6] = 0.
                return
            x0[j] = xfix[j]
            p_free -= 1
            if j < kw:
                k_free -= 1
    if n_off and not np.isfinite(off0 * offw):
        out[7] = -3.
        out[6] = 0.
        return
    if n_off and offw > 0:
        n_valid = n_valid + 1  # the prior of the offset
    if n_valid <= p_free:
        out[7] = -1.
        out[6] = 0.
        return
    best_x = x0.copy()
    best_cost = np.inf
    best_J = np.zeros((1, p))
    best_status = -2
    nfev = 0
    for d0 in starts:
        xs = x0.copy()
        xs[kw] = d0
        xr, cost, J, n, st = _lm(xs, lower, upper, False, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k,
                                 fixed, n_off, off0, offw, Wp)
        nfev += n
        if st >= 0 and cost < best_cost:
            best_x, best_cost, best_J, best_status = xr, cost, J, st
    if best_status < 0:
        out[6] = nfev
        out[7] = -2.
        return
    chi2 = 2 * best_cost / max(n_valid - p_free, 1)
    chi2_deep = np.nan
    is_deep = False
    if deep_test:
        xd, cost_d, Jd, n, st_d = _lm(best_x[:kw].copy(), lower[:kw].copy(), upper[:kw].copy(), True, Rs, w, M,
                                      lo, hi, model, scal, mix_mode, n_em, k, fixed[:kw].copy(), n_off, off0, offw,
                                      Wp)
        nfev += n
        if st_d >= 0:
            chi2_deep = 2 * cost_d / max(n_valid - k_free, 1)
            is_deep = 2 * (cost_d - best_cost) / max(chi2, 1.) < 2 * (p - kw) + deep_margin
    out[2] = chi2
    out[3] = chi2_deep
    out[4] = 1. if is_deep else 0.
    out[6] = nfev
    if is_deep:
        sd = _sd_free(Jd, fixed, sfix)
        x = xd
        out[0] = np.nan
        out[1] = np.nan
        out[5] = 0.
        out[7] = st_d
        for i in range(n_em):
            out[nfix + 2 * k + i] = np.nan
    else:
        sd = _sd_free(best_J, fixed, sfix)
        x = best_x
        out[0] = x[kw]
        out[1] = sd[kw]
        out[7] = best_status
        f = _fractions(x[kw + 1:], mix_mode, n_em)
        for i in range(n_em):
            out[nfix + 2 * k + i] = f[i]
        col, bot = _column_bottom(x, model, scal, mix_mode, n_em, k, kw)
        share = 0.
        for q in range(lo[i560], hi[i560]):
            share += M[i560, q] * bot[q] / (col[q] + bot[q])
        out[5] = share
    if n_off:
        out[8] = x[k]
        out[9] = sd[k]
    # residuals of the retained fit (with or without bottom): correlation along the bands
    r, _ = _evaluate(x, is_deep, Rs, w, M, lo, hi, model, scal, mix_mode, n_em, k, n_off, off0, offw, Wp)
    out[10] = autocorr_time(_band_residuals(r, w))
    for i in range(k):
        out[nfix + i] = 10. ** x[i]
        out[nfix + k + i] = sd[i]
    for j in range(x.shape[0]):
        out[nfix + 2 * k + n_em + j] = x[j]


def _fit_batch(Rs, w, n_valid, x0, starts, lower, upper, M, lo, hi, model, scal, mix_mode, n_em, k, n_off,
               off0, offw, deep_test, deep_margin, i560, fixed, xfix, sfix, W, widx):
    # fixed (n_param): parameters held at their value of xfix (n_pixel, n_param), standard deviation sfix
    # (n_pixel, n_param, 0: exact) propagated into the uncertainties of the free parameters; offset (n_off = 1)
    # with the prior off0 and weight offw (n_pixel); whitening matrices W (n_pattern, n_band, n_band), or
    # (1, 0, 0) for none, and the matrix of each pixel widx (n_pixel)
    npix = Rs.shape[0]
    out = np.full((npix, 11 + 2 * k + n_em + x0.shape[0]), np.nan)
    for i in prange(npix):
        _fit_pixel(Rs[i], w[i], n_valid[i], x0, starts, lower, upper, M, lo, hi, model, scal, mix_mode, n_em,
                   k, n_off, off0[i], offw[i], deep_test, deep_margin, i560, fixed, xfix[i], sfix[i], W[widx[i]],
                   out[i])
    return out


if HAS_NUMBA:
    from numba import njit, prange

    _rrs = shallow_rrs_nb
    _fractions = njit(**JIT)(_fractions)
    _fractions_jac = njit(**JIT)(_fractions_jac)
    _evaluate = njit(**JIT)(_evaluate)
    _lm = njit(**JIT)(_lm)
    _column_bottom = njit(**JIT)(_column_bottom)
    _sd = njit(cache=True)(_sd)
    autocorr_time_numpy = autocorr_time
    autocorr_time = njit(cache=True)(autocorr_time)
    _band_residuals = njit(cache=True)(_band_residuals)
    _whiten = njit(**JIT)(_whiten)
    sd_free_numpy = _sd_free
    _sd_free = njit(cache=True)(_sd_free)
    _fit_pixel = njit(**JIT)(_fit_pixel)
    #: fit of the pixels in one thread (e.g. in the processes of invert_image)
    fit_batch = njit(**JIT)(_fit_batch)
    #: fit of the pixels in parallel threads (numba.prange)
    fit_batch_parallel = njit(parallel=True, **JIT)(_fit_batch)
else:  # pragma: no cover
    prange = range
    sd_free_numpy = _sd_free
    autocorr_time_numpy = autocorr_time
    _rrs = _shallow_rrs_loop
    fit_batch = fit_batch_parallel = None
