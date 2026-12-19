import numpy as np
import pytest
import xarray as xr

import GRSshallowat as sw
from GRSshallowat import _kernels
from GRSshallowat.image import Bands, PixelInversion, invert_image, relative_azimuth, _bilinear_corners

CENTER = np.arange(420., 751., 8.)
FWHM = np.full(CENTER.shape, 7.)
NAMES = ['Average White Sand', 'Average Zostera muelleri']


@pytest.fixture(scope='module')
def endmembers():
    return sw.load_bottom().reflectance.sel(name=NAMES)


@pytest.fixture(scope='module')
def inversion(endmembers):
    return PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134.)


def test_bands():
    b = Bands(CENTER, FWHM)
    np.testing.assert_allclose(b.matrix.sum(axis=1), 1.)
    # flat and linear spectra are unchanged (symmetric responses)
    np.testing.assert_allclose(b.integrate(np.ones_like(b.wl_hr)), 1.)
    np.testing.assert_allclose(b.integrate(b.wl_hr), CENTER, atol=1e-6)
    # Gaussian of the right width: response at centre +- FWHM/2 is half the maximum
    i = 10
    w = b.matrix[i]
    half = np.interp(CENTER[i] + FWHM[i] / 2, b.wl_hr, w)
    assert half / w.max() == pytest.approx(0.5, rel=0.02)
    assert len(b.sel([500., 700.])) == 2


def test_geometry():
    # sun and sensor at the same azimuth: backscattering, 180 deg in the convention of invRrs
    assert relative_azimuth(144., 144.) == pytest.approx(180.)
    assert relative_azimuth(144., 98.) == pytest.approx(134.)
    assert relative_azimuth(98., 144.) == pytest.approx(134.)
    corners = dict(upper_left=0., upper_right=1., lower_left=2., lower_right=3.)
    g = _bilinear_corners(corners, 3, 5)
    assert (g[0, 0], g[0, -1], g[-1, 0], g[-1, -1]) == (0., 1., 2., 3.)
    assert g[1, 2] == pytest.approx(1.5)


def test_forward_band_integration(inversion):
    # same as the model of ShallowWater on the fine grid, band-integrated
    x = np.r_[np.log10([2., 0.2, 0.03]), 2., 0.6, 0.4]
    m = inversion.model
    hr = inversion.bands.wl_hr
    a, bb = sw.iop_model(hr, chl=2., ag440=0.2, bbp550=0.03, salinity=m.salinity, Twater=m.Twater)
    rho = 0.6 * inversion.mix.rho[0] + 0.4 * inversion.mix.rho[1]
    ref = inversion.bands.integrate(m.Rrs(np.asarray(a), np.asarray(bb), rho, 2., wl=hr))
    np.testing.assert_allclose(inversion.forward(x), ref, rtol=1e-10)


@pytest.mark.parametrize('depth', [1., 3.])
def test_pixel_inversion(inversion, depth):
    x = np.r_[np.log10([2., 0.2, 0.03]), depth, 0.6, 0.4]
    R = inversion.forward(x)
    res = inversion.fit(R)
    assert res['depth'] == pytest.approx(depth, rel=1e-3)
    assert res['chl'] == pytest.approx(2., rel=1e-2)
    np.testing.assert_allclose(res['fractions'], [0.6, 0.4], atol=5e-3)
    assert 0 < res['depth_sd'] < depth and 0 < res['bottom_share'] < 1
    # missing bands are skipped; too few bands: no fit
    R[:5] = np.nan
    assert inversion.fit(R)['depth'] == pytest.approx(depth, rel=1e-3)
    R[:-3] = np.nan
    assert inversion.fit(R)['status'] == -1


def test_invert_image(inversion, endmembers):
    depth = np.array([[1., 2.], [3., np.nan]])
    R = np.full((2, 2, len(CENTER)), np.nan)
    for (i, j), d in np.ndenumerate(depth):
        if np.isfinite(d):
            R[i, j] = inversion.forward(np.r_[np.log10([2., 0.2, 0.03]), d, 0.6, 0.4])
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'sza': 20., 'vza': (('y', 'x'), np.full((2, 2), 28.)),
                     'azi': 134.},
                    coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [1., 0.], 'x': [0., 1.]})
    out = invert_image(ds, endmembers, n_jobs=1)
    np.testing.assert_allclose(out.depth.values, depth, rtol=1e-3)
    assert out.fraction.dims == ('endmember', 'y', 'x')
    assert list(out.endmember.values) == NAMES
    assert np.isnan(out.chl.values[1, 1]) and np.isnan(out.status.values[1, 1])


def test_pixel_inversion_nap(endmembers):
    # non-algal particles as a fourth IOP parameter, shallow and optically deep water
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134., nap=True)
    assert inv.n_iop == 4 and inv.i_depth == 4
    x = np.r_[np.log10([1., 0.2, 0.03, 0.3]), 2., 0.6, 0.4]
    res = inv.fit(inv.forward(x))
    assert res['depth'] == pytest.approx(2., rel=1e-3)
    assert res['anap440'] == pytest.approx(0.3, rel=2e-2)
    assert res['log10_sd'].shape == (4,)
    res = inv.fit(inv.forward(np.r_[x[:4], np.inf, 0., 0.]))
    assert res['optically_deep'] == 1 and np.isnan(res['depth'])
    assert res['anap440'] == pytest.approx(0.3, rel=2e-2)


OPTIONS = [dict(), dict(level=0), dict(model='poly2_fd'), dict(model='grow_pow_k_fd', level=0),
           dict(sum_to_one=True), dict(albedo_bounds=(0.1, 1.5)), dict(nap=True), dict(transfer='lee2002'),
           dict(transfer='osoaa_eued'), dict(shallow='osoaa2026', sed_share=0.85), dict(shallow='osoaa2026', transfer='osoaa_eued'),
           dict(shallow='osoaa2026', minnaert_k=0.7, level=0, nap=True),
           dict(shallow='osoaa2026', minnaert_k=1.4, model='grow_pow_k_fd', level=0),
           dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share='chl'),
           dict(shallow='osoaa2026', sed_share='chl', nap=True, level=0)]


def _x(inv, deep=False):
    x = np.r_[np.log10([2., 0.2, 0.03]), np.log10([0.3]) if inv.nap else [], 2.5, 0.6, 0.4][:inv.n_param]
    return x[:inv.n_iop] if deep else x


@pytest.mark.parametrize('deep', [False, True])
@pytest.mark.parametrize('options', OPTIONS)
def test_evaluate_jacobian(endmembers, options, deep):
    # analytic Jacobian of the fine-grid model against central differences, numpy and numba
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=40., vza=20., azi=100., **options)
    x = _x(inv, deep)
    R, J = inv.evaluate(x, jac=True)
    h = 1e-6
    J_fd = np.column_stack([(inv.evaluate(x + e)[0] - inv.evaluate(x - e)[0]) / (2 * h)
                            for e in np.eye(len(x)) * h])
    assert J.shape == (len(inv.bands.wl_hr), len(x))
    np.testing.assert_allclose(J, J_fd, rtol=1e-5, atol=1e-7 * np.abs(J_fd).max())
    if _kernels.HAS_NUMBA:
        for use_numba in (False, True):
            inv.use_numba = use_numba
            R2, J2 = inv.evaluate(x, jac=True)
            np.testing.assert_allclose(R2, R, rtol=1e-12)
            np.testing.assert_allclose(J2, J, rtol=1e-10, atol=1e-14)


@pytest.mark.parametrize('options', OPTIONS)
def test_evaluate_matches_shallow_water(endmembers, options):
    # the kernel is the model of ShallowWater (Rrs, Rrs_deep) on the fine grid
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=40., vza=20., azi=100., **options)
    m, hr = inv.model, inv.bands.wl_hr
    x = _x(inv)
    a, bb = inv.iops(x)
    rho = inv.mix.reflectance(x[inv.i_depth + 1:])
    np.testing.assert_allclose(inv.evaluate(x)[0], m.Rrs(a, bb, rho, x[inv.i_depth], wl=hr, chl=10 ** x[0]),
                               rtol=1e-12)
    np.testing.assert_allclose(inv.evaluate(np.r_[x[:inv.n_iop], np.inf])[0], m.Rrs_deep(a, bb, wl=hr),
                               rtol=1e-12)


@pytest.mark.parametrize('options', [dict(), dict(sum_to_one=True), dict(albedo_bounds=(0.1, 1.5)), dict(nap=True),
                                     dict(model='poly2_fd')])
def test_fit_analytic_jacobian(endmembers, options):
    # same solution as with the finite differences of scipy, with fewer model evaluations
    fits = {}
    for jac in ('analytic', '2-point'):
        inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134., jac=jac, **options)
        R = inv.forward(_x(inv)) * (1 + 0.01 * np.sin(np.arange(len(CENTER))))
        fits[jac] = inv.fit(R)
    a, f = fits['analytic'], fits['2-point']
    for k in ('depth', 'chl', 'ag440', 'bbp550', 'depth_sd', 'chi2', 'chi2_deep'):
        assert a[k] == pytest.approx(f[k], rel=1e-4), k
    np.testing.assert_allclose(a['fractions'], f['fractions'], atol=1e-4)
    assert a['optically_deep'] == f['optically_deep']


def test_jac_option_errors(endmembers):
    with pytest.raises(ValueError, match='jac'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, jac='3-point')


def test_invert_image_parallel(inversion, endmembers):
    # chunks of one pixel, more than the pending limit of 2 processes; Rrs stored (wl, y, x) as the L2A
    rng = np.random.default_rng(1)
    depth = rng.uniform(0.5, 4., (3, 4))
    depth[0, 1] = np.nan
    R = np.full((3, 4, len(CENTER)), np.nan)
    for (i, j), d in np.ndenumerate(depth):
        if np.isfinite(d):
            R[i, j] = inversion.forward(np.r_[np.log10([2., 0.2, 0.03]), d, 0.6, 0.4])
    ds = xr.Dataset({'Rrs': (('wl', 'y', 'x'), np.moveaxis(R, -1, 0)), 'sza': 20., 'vza': 28., 'azi': 134.},
                    coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [2., 1., 0.], 'x': [0., 1., 2., 3.]})
    serial = invert_image(ds, endmembers, n_jobs=1, chunk_size=1)
    parallel = invert_image(ds, endmembers, n_jobs=2, chunk_size=1)
    assert serial.depth.dtype == np.float32
    np.testing.assert_allclose(serial.depth.values, depth, rtol=1e-3)
    for v in serial.data_vars:
        np.testing.assert_array_equal(parallel[v].values, serial[v].values, err_msg=v)
    assert invert_image(ds, endmembers, n_jobs=1, dtype=np.float64).depth.dtype == np.float64


needs_numba = pytest.mark.skipif(not _kernels.HAS_NUMBA, reason='numba not installed')


@needs_numba
@pytest.mark.parametrize('n_em', [2, 3, 4])
def test_lm_fractions_jac(n_em):
    from GRSshallowat import _lm
    from GRSshallowat.model import _stick_breaking, _stick_breaking_jac
    v = np.linspace(0.2, 0.7, n_em - 1)
    np.testing.assert_allclose(_lm._fractions(v, True, n_em), _stick_breaking(v))
    np.testing.assert_allclose(_lm._fractions_jac(v, True, n_em), _stick_breaking_jac(v))


@needs_numba
@pytest.mark.parametrize('options', [dict(), dict(sum_to_one=True), dict(albedo_bounds=(0.1, 1.5)), dict(nap=True),
                                     dict(model='poly2_fd'), dict(level=0), dict(shallow='osoaa2026', sed_share=0.85),
                                     dict(shallow='osoaa2026', transfer='osoaa_eued', minnaert_k=0.7),
                                     dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share='chl')])
def test_fit_lm_matches_scipy(endmembers, options):
    # compiled Levenberg-Marquardt: same solution as scipy, shallow and optically deep water
    inv = {s: PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134., solver=s, **options)
           for s in ('scipy', 'lm')}
    x = _x(inv['lm'])
    noise = 1 + 0.01 * np.sin(np.arange(len(CENTER)))
    spectra = [inv['lm'].forward(x) * noise, inv['lm'].forward(np.r_[x[:inv['lm'].n_iop], np.inf]) * noise]
    for R in spectra:
        a, s = inv['lm'].fit(R), inv['scipy'].fit(R)
        assert a['optically_deep'] == s['optically_deep'] and a['status'] > 0
        for k in ('chl', 'ag440', 'bbp550', 'chi2', 'chi2_deep', 'bottom_share') + (('anap440',) if inv['lm'].nap else ()):
            assert a[k] == pytest.approx(s[k], rel=1e-3, abs=1e-6), k
        np.testing.assert_allclose(a['log10_sd'], s['log10_sd'], rtol=1e-2)
        np.testing.assert_allclose(a['Rrs'], s['Rrs'], rtol=1e-4)
        if not a['optically_deep']:
            assert a['depth'] == pytest.approx(s['depth'], rel=1e-4)
            assert a['depth_sd'] == pytest.approx(s['depth_sd'], rel=1e-2)
            np.testing.assert_allclose(a['fractions'], s['fractions'], atol=1e-3)
        else:
            assert np.isnan(a['depth']) and np.all(np.isnan(a['fractions']))
    # too few bands, batch of pixels (serial and threads) as one at a time
    R = spectra[0].copy()
    R[:-3] = np.nan
    assert inv['lm'].fit(R)['status'] == -1
    batch = np.array(spectra + [R])
    for parallel in (False, True):
        many = inv['lm'].fit_many(batch, parallel=parallel)
        for i, r in enumerate(batch):
            one = inv['lm'].fit(r)
            np.testing.assert_array_equal(many['depth'][i], one['depth'])
            np.testing.assert_array_equal(many['status'][i], one['status'])


@needs_numba
def test_invert_image_lm(inversion, endmembers):
    depth = np.array([[1., 2.], [3., np.nan]])
    R = np.full((2, 2, len(CENTER)), np.nan)
    for (i, j), d in np.ndenumerate(depth):
        if np.isfinite(d):
            R[i, j] = inversion.forward(np.r_[np.log10([2., 0.2, 0.03]), d, 0.6, 0.4])
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'sza': 20., 'vza': 28., 'azi': 134.},
                    coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [1., 0.], 'x': [0., 1.]})
    out = invert_image(ds, endmembers, n_jobs=2, chunk_size=1, solver='lm')
    np.testing.assert_allclose(out.depth.values, depth, rtol=1e-3)
    assert np.isnan(out.status.values[1, 1])


def test_solver_option_errors(endmembers):
    with pytest.raises(ValueError, match='solver'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, solver='newton')


def test_invert_image_flags(inversion, endmembers):
    R = np.full((1, 3, len(CENTER)), np.nan)
    R[0, 0] = inversion.forward(np.r_[np.log10([2., 0.2, 0.03]), 2., 0.6, 0.4])
    R[0, 1] = inversion.forward(np.r_[np.log10([2., 0.2, 0.03]), np.inf, 0., 0.])
    l2a = np.array([[0, 5, 1]], dtype=np.uint32)
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'sza': 20., 'vza': 28., 'azi': 134., 'flags': (('y', 'x'), l2a)},
                    coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [0.], 'x': [0., 1., 2.]})
    out = invert_image(ds, endmembers, n_jobs=1, depth_bounds=(0.2, 20.))
    f = out.flags_shallowat.values[0]
    assert f[0] == 0 and f[1] == 1 << 4 and f[2] == 1 << 0
    np.testing.assert_array_equal(out.flags.values, l2a)
    assert out.attrs['bounds_depth'] == [0.2, 20.] and out.attrs['flag_nodata'] == pytest.approx(1 / 3)
    assert '20 m' in out.flags_shallowat.attrs['flag_descriptions'][6]


@needs_numba
@pytest.mark.parametrize('options', [dict(), dict(sum_to_one=True), dict(albedo_bounds=(0.1, 1.5)),
                                     dict(shallow='osoaa2026', transfer='osoaa_eued')])
def test_multi_date_one_date_is_single_date(endmembers, options):
    # with one date, the joint fit is the single-date fit of solver='lm'
    from GRSshallowat.image import MultiDateInversion
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134., solver='lm', **options)
    multi = MultiDateInversion([inv])
    x = _x(inv)
    noise = 1 + 0.01 * np.sin(np.arange(len(CENTER)))
    R = np.array([inv.forward(x) * noise, inv.forward(np.r_[x[:3], np.inf]) * noise])
    a, m = inv.fit_many(R), multi.fit_many([R])
    for k in ('depth', 'depth_sd', 'chi2', 'chi2_deep', 'optically_deep', 'status'):
        np.testing.assert_allclose(m[k], a[k], rtol=1e-6, err_msg=k)
    np.testing.assert_allclose(m['chl'][:, 0], a['chl'], rtol=1e-6)
    np.testing.assert_allclose(m['bottom_share'][:, 0], a['bottom_share'], rtol=1e-6)
    np.testing.assert_allclose(m['fractions'], a['fractions'], rtol=1e-6, atol=1e-9)


@needs_numba
@pytest.mark.parametrize('options', [dict(), dict(shallow='osoaa2026', sed_share=0.85), dict(shallow='osoaa2026', sed_share='chl')])
def test_multi_date_joint_fit(endmembers, options):
    # two sensors (bands, geometry), one depth and bottom, different waters; tide of the second date
    from GRSshallowat.image import MultiDateInversion
    bands = [Bands(CENTER, FWHM), Bands(np.arange(425., 746., 10.), 9.)]
    geom = [dict(sza=20., vza=28., azi=134.), dict(sza=22., vza=2., azi=60.)]
    inv = [PixelInversion(b, endmembers, solver='lm', **g, **options) for b, g in zip(bands, geom)]
    tide = [0., 0.2]
    multi = MultiDateInversion(inv, tide=tide, names=['a', 'b'])
    H, f = 1.8, [0.6, 0.4]
    iops = [np.log10([2., 0.2, 0.03]), np.log10([0.5, 0.5, 0.01])]
    spectra = [o.forward(np.r_[c, H + t, f]) for o, c, t in zip(inv, iops, tide)]
    res = multi.fit(spectra)
    assert res['depth'] == pytest.approx(H, rel=1e-3) and res['n_dates'] == 2 and res['status'] > 0
    np.testing.assert_allclose(res['fractions'], f, atol=2e-3)
    np.testing.assert_allclose(res['chl'], [2., 0.5], rtol=1e-2)
    np.testing.assert_allclose(res['bbp550'], [0.03, 0.01], rtol=1e-2)
    for r, s in zip(res['Rrs'], spectra):
        np.testing.assert_allclose(r, s, rtol=1e-4)
    assert 0 < res['depth_sd'] < H
    # the joint depth is better constrained than that of each date alone
    noise = [1 + 0.02 * np.sin(np.arange(len(b)) * 1.7) for b in bands]
    noisy = [s * n for s, n in zip(spectra, noise)]
    joint = multi.fit(noisy)
    singles = [o.fit(s) for o, s in zip(inv, noisy)]
    assert joint['depth_sd'] < min(s['depth_sd'] for s in singles)
    # a date without data: fitted on the other one
    res = multi.fit([spectra[0], np.full(len(bands[1]), np.nan)])
    assert res['n_dates'] == 1 and np.isnan(res['chl'][1])
    assert res['depth'] == pytest.approx(H, rel=1e-3)
    with pytest.raises(ValueError, match='share'):
        MultiDateInversion([inv[0], PixelInversion(bands[1], endmembers, solver='lm', sum_to_one=True)])


@needs_numba
def test_invert_image_multi(endmembers):
    from GRSshallowat.image import invert_image_multi
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134.)
    depth = np.array([[1., 2.], [3., np.nan]])
    cubes = [np.full((2, 2, len(CENTER)), np.nan) for _ in range(2)]
    for (i, j), d in np.ndenumerate(depth):
        if np.isfinite(d):
            cubes[0][i, j] = inv.forward(np.r_[np.log10([2., 0.2, 0.03]), d, 0.6, 0.4])
            cubes[1][i, j] = inv.forward(np.r_[np.log10([0.5, 0.5, 0.01]), d, 0.6, 0.4])
    cubes[1][0, 0] = np.nan  # pixel seen on the first date only
    ds = [xr.Dataset({'Rrs': (('y', 'x', 'wl'), c), 'sza': 20., 'vza': 28., 'azi': 134.},
                     coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [1., 0.], 'x': [0., 1.]}) for c in cubes]
    out = invert_image_multi(ds, endmembers, names=['d1', 'd2'], n_jobs=2, chunk_size=1)
    np.testing.assert_allclose(out.depth.values, depth, rtol=1e-3)
    assert out.chl.dims == ('date', 'y', 'x') and list(out.date.values) == ['d1', 'd2']
    np.testing.assert_allclose(out.chl.values[:, 0, 1], [2., 0.5], rtol=1e-2)
    assert out.n_dates.values[0, 0] == 1 and np.isnan(out.chl.values[1, 0, 0])
    assert out.flags_shallowat.dims == ('y', 'x') and out.flags_shallowat.values[1, 1] == 1


@needs_numba
def test_multi_date_date_test(endmembers):
    # same depth and bottom, turbid water on the second date: the bottom is not seen on that date, deep with the
    # per-date test, shallow without it
    from GRSshallowat.image import MultiDateInversion
    inv = [PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134., solver='lm') for _ in range(2)]
    clear, turbid = np.log10([1., 0.1, 0.005]), np.log10([5., 2., 0.5])
    spectra = [inv[0].forward(np.r_[clear, 3., 0.6, 0.4]), inv[1].forward(np.r_[turbid, 3., 0.6, 0.4])]
    on, off = MultiDateInversion(inv, date_test=True), MultiDateInversion(inv)
    a, b = on.fit(spectra), off.fit(spectra)
    assert a['chi2_gain_date'][0] > 6 > a['chi2_gain_date'][1]
    assert a['optically_deep'] == 1 and b['optically_deep'] == 0
    assert b['depth'] == pytest.approx(3., rel=1e-3)
    # clear water on both dates: kept
    c = on.fit([o.forward(np.r_[clear, 3., 0.6, 0.4]) for o in inv])
    assert c['optically_deep'] == 0 and np.all(c['chi2_gain_date'] > 6)
    assert on.n_shared == 3


@needs_numba
def test_invert_image_multi_weak_date(endmembers):
    # per-date test off (default): the pixel turbid on the second date is kept, flagged weak_date; with it: deep
    from GRSshallowat.image import invert_image_multi
    from GRSshallowat.flags import create_mask
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134.)
    clear, turbid = np.log10([1., 0.1, 0.005]), np.log10([5., 2., 0.5])
    cubes = [np.full((1, 2, len(CENTER)), np.nan) for _ in range(2)]
    cubes[0][0, 0] = cubes[0][0, 1] = cubes[1][0, 0] = inv.forward(np.r_[clear, 3., 0.6, 0.4])
    cubes[1][0, 1] = inv.forward(np.r_[turbid, 3., 0.6, 0.4])
    ds = [xr.Dataset({'Rrs': (('y', 'x', 'wl'), c), 'sza': 20., 'vza': 28., 'azi': 134.},
                     coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [0.], 'x': [0., 1.]}) for c in cubes]
    # margin 0: the Akaike test alone, as in test_multi_date_date_test
    out = invert_image_multi(ds, endmembers, n_jobs=1, deep_margin=0.)
    assert out.attrs['date_gain_min'] == 6. and out.attrs['date_test'] == 0
    np.testing.assert_allclose(out.depth.values[0], 3., rtol=1e-3)
    weak = create_mask(out.flags_shallowat, tokeep=['weak_date']).values[0] == 0
    assert list(weak) == [False, True]
    assert out.flags_shallowat.attrs['flag_names'][14] == 'weak_date'
    hard = invert_image_multi(ds, endmembers, n_jobs=1, deep_margin=0., date_test=True)
    assert list(hard.optically_deep.values[0]) == [0, 1]
    assert create_mask(hard.flags_shallowat, tokeep=['weak_date']).values.all()
    # default margin of the joint fit
    assert invert_image_multi(ds, endmembers, n_jobs=1).attrs['deep_margin'] == 24.


# ---------------------------------------------------------------------------
# fixed IOPs

SOLVERS = ['scipy', pytest.param('lm', marks=needs_numba)]
S2_CENTER = np.array([443., 490., 560., 665., 705.])
S2_FWHM = np.array([21., 66., 36., 31., 15.])
X_TRUE = np.r_[np.log10([2., 0.2, 0.03]), 2.5, 0.6, 0.4]


@pytest.mark.parametrize('solver', SOLVERS)
def test_fixed_iops(endmembers, solver):
    kw = dict(sza=20., vza=28., azi=134., solver=solver)
    R = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw).forward(X_TRUE)
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, fixed_iops={'ag440': 0.2, 'chl': 2.}, **kw)
    assert inv.fixed_iops == ('chl', 'ag440') and inv.n_free == inv.n_param - 2
    res = inv.fit(R)
    assert res['status'] > 0 and res['optically_deep'] == 0
    assert (res['chl'], res['ag440']) == (pytest.approx(2.), pytest.approx(0.2))
    assert res['bbp550'] == pytest.approx(0.03, rel=1e-3)
    assert res['depth'] == pytest.approx(2.5, rel=1e-3)
    np.testing.assert_allclose(res['fractions'], [0.6, 0.4], atol=2e-3)
    np.testing.assert_array_equal(res['log10_sd'][:2], 0.)
    assert res['log10_sd'][2] > 0
    # values per pixel replace the defaults; NaN keeps the default
    wrong = inv.fit(R, iops=[0.5, np.nan])
    assert wrong['chl'] == pytest.approx(0.5) and wrong['ag440'] == pytest.approx(0.2)
    assert wrong['chi2'] > res['chi2']
    assert inv.fit(R, iops={'chl': 2.})['depth'] == pytest.approx(2.5, rel=1e-3)


@pytest.mark.parametrize('solver', SOLVERS)
def test_fixed_iops_per_pixel(endmembers, solver):
    kw = dict(sza=20., vza=28., azi=134., solver=solver)
    R = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw).forward(X_TRUE)
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, fixed_iops={'chl': None, 'ag440': None, 'bbp550': None},
                         **kw)
    with pytest.raises(ValueError, match='no default'):
        inv.fit(R)
    many = inv.fit_many(np.array([R, R]), iops=np.array([[2., 0.2, 0.03], [np.nan, 0.2, 0.03]]))
    assert many['status'][0] > 0 and many['status'][1] == -3
    assert many['depth'][0] == pytest.approx(2.5, rel=1e-4) and np.isnan(many['depth'][1])
    # all the IOPs fixed: deep water evaluated, not fitted
    deep = inv.fit(PixelInversion(Bands(CENTER, FWHM), endmembers, **kw).forward(np.r_[X_TRUE[:3], np.inf, 0., 0.]),
                   iops=[2., 0.2, 0.03])
    assert deep['optically_deep'] == 1 and deep['status'] > 0
    np.testing.assert_array_equal(deep['log10_sd'], 0.)


@pytest.mark.parametrize('solver', SOLVERS)
def test_fixed_iops_sentinel2(endmembers, solver):
    # 5 bands below the surface: not posed with free IOPs (6 parameters), posed with the IOPs fixed
    kw = dict(sza=20., vza=8., azi=158., solver=solver)
    free = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, **kw)
    R = free.forward(X_TRUE)
    assert free.fit(R)['status'] == -1
    inv = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, fixed_iops={'chl': 2., 'ag440': 0.2, 'bbp550': 0.03},
                         **kw)
    res = inv.fit(R * (1 + 0.003 * np.sin(np.arange(5))))
    assert inv.n_free == 3 and res['status'] > 0 and res['optically_deep'] == 0
    assert res['depth'] == pytest.approx(2.5, rel=2e-2)
    np.testing.assert_allclose(res['fractions'], [0.6, 0.4], atol=2e-2)


@needs_numba
def test_fixed_iops_lm_matches_scipy(endmembers):
    kw = dict(sza=20., vza=28., azi=134., fixed_iops={'ag440': 0.25})
    inv = {s: PixelInversion(Bands(CENTER, FWHM), endmembers, solver=s, **kw) for s in ('scipy', 'lm')}
    noise = 1 + 0.01 * np.sin(np.arange(len(CENTER)))
    for x in (X_TRUE, np.r_[X_TRUE[:3], np.inf, 0., 0.]):
        R = inv['lm'].forward(x) * noise
        a, s = inv['lm'].fit(R), inv['scipy'].fit(R)
        assert a['optically_deep'] == s['optically_deep']
        for k in ('chl', 'ag440', 'bbp550', 'chi2', 'chi2_deep'):
            assert a[k] == pytest.approx(s[k], rel=1e-3, abs=1e-6), k
        np.testing.assert_allclose(a['log10_sd'], s['log10_sd'], rtol=1e-2, atol=1e-12)
        if not a['optically_deep']:
            assert a['depth'] == pytest.approx(s['depth'], rel=1e-4)


def test_fixed_iops_errors(endmembers):
    with pytest.raises(ValueError, match='unknown IOP'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, fixed_iops={'anap440': 0.1})
    with pytest.raises(ValueError, match='> 0'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, fixed_iops={'chl': 0.})


@needs_numba
def test_fixed_iops_multi_date_not_supported(endmembers):
    from GRSshallowat.image import MultiDateInversion
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, fixed_iops={'chl': 1.})
    with pytest.raises(NotImplementedError):
        MultiDateInversion([inv, inv])


@pytest.mark.parametrize('solver', SOLVERS)
def test_invert_image_fixed_iop_maps(endmembers, solver):
    kw = dict(sza=20., vza=8., azi=158.)
    ref = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, **kw)
    depth = np.array([[1., 2.], [3., 4.]])
    chl = np.array([[0.5, 1.], [2., np.nan]])
    R = np.full((2, 2, 5), np.nan)
    for (i, j), d in np.ndenumerate(depth):
        c = chl[i, j] if np.isfinite(chl[i, j]) else 1.
        R[i, j] = ref.forward(np.r_[np.log10([c, 0.2, 0.03]), d, 0.6, 0.4])
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'chl_map': (('y', 'x'), chl), **kw},
                    coords={'wl': S2_CENTER, 'fwhm': ('wl', S2_FWHM), 'y': [1., 0.], 'x': [0., 1.]})
    ag = xr.DataArray(np.full((2, 2), 0.2), dims=('y', 'x'))
    out = invert_image(ds, endmembers, n_jobs=1, solver=solver,
                       fixed_iops={'chl': 'chl_map', 'ag440': ag, 'bbp550': 0.03})
    ok = np.isfinite(chl)
    np.testing.assert_allclose(out.depth.values[ok], depth[ok], rtol=1e-3)
    np.testing.assert_allclose(out.chl.values[ok], chl[ok], rtol=1e-6)
    assert out.status.values[1, 1] == -3 and np.isnan(out.depth.values[1, 1])
    assert out.chl.attrs['fixed_iop'] == 1 and out.attrs['fixed_iops'] == 'chl, ag440, bbp550'
    from GRSshallowat.flags import create_mask
    bits = out.flags_shallowat
    assert int(create_mask(bits, tokeep=['fit_failed'])[1, 1]) == 0          # bit set: kept
    assert (create_mask(bits, tokeep=['chl_at_bound']) == 1).all()           # never at a bound


@pytest.mark.parametrize('solver', SOLVERS)
def test_fixed_iops_sd_propagation(endmembers, solver):
    # depth sd = sqrt(sd0^2 + (dH/dlog10 chl)^2 sd_chl^2), dH/dlog10 chl from refits at perturbed fixed chl
    kw = dict(sza=20., vza=8., azi=158., solver=solver)
    R = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, **kw).forward(X_TRUE)
    iops = {'chl': 2., 'ag440': 0.2, 'bbp550': 0.03}
    exact = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, fixed_iops=iops, **kw)
    sd_chl = 0.1
    inv = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, fixed_iops=iops, fixed_iops_sd={'chl': sd_chl}, **kw)
    r0, r1 = exact.fit(R), inv.fit(R)
    assert r1['depth'] == pytest.approx(r0['depth'], rel=1e-10)
    np.testing.assert_allclose(r0['log10_sd'], 0.)
    np.testing.assert_allclose(r1['log10_sd'], [sd_chl, 0., 0.])
    eps = 1e-3
    h = [exact.fit(R, iops=[2. * 10 ** s, 0.2, 0.03])['depth'] for s in (eps, -eps)]
    dh = (h[0] - h[1]) / (2 * eps)
    assert abs(dh) > 0.1
    assert r1['depth_sd'] == pytest.approx(np.hypot(r0['depth_sd'], dh * sd_chl), rel=2e-2)
    # per pixel: NaN keeps the default, values replace it
    many = inv.fit_many(np.array([R, R]), iops_sd=np.array([[np.nan, np.nan, np.nan], [0.2, 0., 0.]]))
    assert many['depth_sd'][0] == pytest.approx(r1['depth_sd'], rel=1e-8)
    assert many['depth_sd'][1] == pytest.approx(np.hypot(r0['depth_sd'], dh * 0.2), rel=2e-2)
    with pytest.raises(ValueError, match='not in fixed_iops'):
        PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, fixed_iops={'chl': 1.}, fixed_iops_sd={'ag440': 0.1})


@needs_numba
def test_fixed_iops_sd_lm_matches_scipy(endmembers):
    kw = dict(sza=20., vza=28., azi=134., fixed_iops={'ag440': 0.25, 'chl': 2.}, fixed_iops_sd={'ag440': 0.05,
                                                                                               'chl': 0.15})
    inv = {s: PixelInversion(Bands(CENTER, FWHM), endmembers, solver=s, **kw) for s in ('scipy', 'lm')}
    noise = 1 + 0.01 * np.sin(np.arange(len(CENTER)))
    for x in (X_TRUE, np.r_[X_TRUE[:3], np.inf, 0., 0.]):
        R = inv['lm'].forward(x) * noise
        a, s = inv['lm'].fit(R), inv['scipy'].fit(R)
        assert a['optically_deep'] == s['optically_deep']
        np.testing.assert_allclose(a['log10_sd'], s['log10_sd'], rtol=1e-2)
        if not a['optically_deep']:
            assert a['depth_sd'] == pytest.approx(s['depth_sd'], rel=1e-2)


@pytest.mark.parametrize('solver', SOLVERS)
def test_invert_image_fixed_iop_sd_maps(endmembers, solver):
    kw = dict(sza=20., vza=8., azi=158.)
    ref = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, **kw)
    R = np.array([[ref.forward(np.r_[X_TRUE[:3], d, 0.6, 0.4]) for d in (1., 2.)]])
    sd = np.array([[0., 0.2]])
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'chl_sd': (('y', 'x'), sd), **kw},
                    coords={'wl': S2_CENTER, 'fwhm': ('wl', S2_FWHM), 'y': [0.], 'x': [0., 1.]})
    iops = {'chl': 2., 'ag440': 0.2, 'bbp550': 0.03}
    out = invert_image(ds, endmembers, n_jobs=1, solver=solver, fixed_iops=iops, fixed_iops_sd={'chl': 'chl_sd'})
    base = invert_image(ds, endmembers, n_jobs=1, solver=solver, fixed_iops=iops)
    np.testing.assert_allclose(out.chl_log10_sd.values, sd)
    assert out.depth_sd.values[0, 0] == pytest.approx(base.depth_sd.values[0, 0], rel=1e-6)
    assert out.depth_sd.values[0, 1] > (1 + 1e-3) * base.depth_sd.values[0, 1]


def test_fixed_iops_sd_cap(endmembers):
    # a standard deviation larger than the bounds allow is capped at range / sqrt(12) (log10)
    kw = dict(sza=20., vza=8., azi=158., fixed_iops={'chl': 2., 'ag440': 0.2, 'bbp550': 0.03})
    R = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, sza=20., vza=8., azi=158.).forward(X_TRUE)
    inv = PixelInversion(Bands(S2_CENTER, S2_FWHM), endmembers, **kw)
    cap = 4. / np.sqrt(12.)          # chl in 0.01-100
    big, capped = inv.fit(R, iops_sd=[250., 0., 0.]), inv.fit(R, iops_sd=[cap, 0., 0.])
    assert big['log10_sd'][0] == pytest.approx(cap)
    assert big['depth_sd'] == pytest.approx(capped['depth_sd'], rel=1e-10)


# ---------------------------------------------------------------- offset (residual of the atmospheric correction)
@pytest.mark.parametrize('x', [np.r_[np.log10([1., 0.1, 0.01]), np.inf],
                               np.r_[np.log10([1., 0.1, 0.01]), 2., 0.3, 0.5]])
def test_offset_recovered(endmembers, x):
    kw = dict(sza=20., vza=28., azi=134., solver='lm')
    p = PixelInversion(Bands(CENTER, FWHM), endmembers, offset=True, **kw)
    assert p.n_param == len(x) + (1 if np.isfinite(x[-1]) else 3) and p.i_depth == 4
    ref = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw)
    R = ref.forward(x) + 1e-3
    r = p.fit(R)
    assert r['offset'] == pytest.approx(1e-3, abs=2e-5)
    assert r['chl'] == pytest.approx(1., rel=0.05)
    assert r['optically_deep'] == (0. if np.isfinite(x[3]) else 1.)
    if np.isfinite(x[3]):
        assert r['depth'] == pytest.approx(x[3], rel=0.01)
    # the fitted spectrum includes the offset
    np.testing.assert_allclose(r['Rrs'], R, atol=2e-5)
    # without the offset fitted, the IOPs absorb it: chl biased by more than a factor of 2
    assert abs(np.log10(ref.fit(R)['chl'])) > np.log10(2.)


def test_offset_prior(endmembers):
    kw = dict(sza=20., vza=28., azi=134., solver='lm', offset=True)
    b = Bands(CENTER, FWHM)
    x = np.r_[np.log10([1., 0.1, 0.01]), 2., 0.3, 0.5]
    R = PixelInversion(b, endmembers, **kw).forward(np.r_[x[:3], 0., x[3:]])
    # a narrow prior holds the offset at its value; per pixel, NaN: the default of the constructor
    p = PixelInversion(b, endmembers, offset_prior=5e-4, offset_sd=1e-7, **kw)
    assert p.fit(R)['offset'] == pytest.approx(5e-4, abs=1e-6)
    out = p.fit_many(np.vstack([R, R]), offset_prior=np.array([np.nan, -5e-4]))
    np.testing.assert_allclose(out['offset'], [5e-4, -5e-4], atol=1e-6)
    np.testing.assert_allclose(out['offset_sd'], 1e-7, rtol=0.05)
    # a wide prior leaves the data decide
    q = PixelInversion(b, endmembers, offset_prior=5e-4, offset_sd=1., **kw)
    assert q.fit(R)['offset'] == pytest.approx(0., abs=2e-5)
    # results without the offset are unchanged and have no offset key
    assert 'offset' not in PixelInversion(b, endmembers, sza=20., vza=28., azi=134., solver='lm').fit_many(R)


def test_offset_errors(endmembers):
    b = Bands(CENTER, FWHM)
    with pytest.raises(NotImplementedError):
        PixelInversion(b, endmembers, offset=True)                       # scipy
    with pytest.raises(ValueError):
        PixelInversion(b, endmembers, offset=True, solver='lm', offset_sd=0.)
    from GRSshallowat.image import MultiDateInversion
    with pytest.raises(ValueError):   # all the dates or none
        MultiDateInversion([PixelInversion(b, endmembers, offset=True, solver='lm'),
                            PixelInversion(b, endmembers, solver='lm')])


def test_invert_image_offset_maps(endmembers):
    kw = dict(sza=20., vza=28., azi=134.)
    ref = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw)
    depth = np.array([[1., 2.], [3., np.inf]])
    off = np.array([[0., 5e-4], [1e-3, 1.5e-3]])
    R = np.empty((2, 2, len(CENTER)))
    for (i, j), d in np.ndenumerate(depth):
        R[i, j] = ref.forward(np.r_[np.log10([1., 0.1, 0.01]), d] if np.isinf(d) else
                              np.r_[np.log10([1., 0.1, 0.01]), d, 0.3, 0.5]) + off[i, j]
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'swir': (('y', 'x'), off), **kw},
                    coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [1., 0.], 'x': [0., 1.]})
    out = invert_image(ds, endmembers, n_jobs=1, solver='lm', offset=True, offset_prior='swir', offset_sd=2e-4)
    np.testing.assert_allclose(out.offset.values, off, atol=3e-5)
    ok = np.isfinite(depth)
    np.testing.assert_allclose(out.depth.values[ok], depth[ok], rtol=0.02)
    assert out.optically_deep.values[1, 1] == 1
    assert out.attrs['offset'] == 1 and out.attrs['offset_prior'] == 'map' and out.attrs['offset_sd'] == 2e-4
    assert out.offset.attrs['units'] == 'sr-1'


def test_multi_date_offset(endmembers):
    from GRSshallowat.image import MultiDateInversion, invert_image_multi
    b = Bands(CENTER, FWHM)
    geo = [dict(sza=20., vza=28., azi=134.), dict(sza=22., vza=2., azi=80.)]
    iops = [np.log10([1., 0.1, 0.01]), np.log10([3., 0.2, 0.02])]
    off = [1.2e-3, 0.3e-3]
    bottom = [2., 0.3, 0.5]
    R = [PixelInversion(b, endmembers, **g).forward(np.r_[c, bottom]) + o for g, c, o in zip(geo, iops, off)]
    inv = [PixelInversion(b, endmembers, solver='lm', offset=True, **g) for g in geo]
    m = MultiDateInversion(inv)
    assert m.n_block == 4 and len(m.x0) == 3 + 2 * 4
    r = m.fit(R)
    np.testing.assert_allclose(r['offset'], off, atol=3e-5)
    assert r['depth'] == pytest.approx(2., rel=0.01) and r['optically_deep'] == 0
    np.testing.assert_allclose(r['chl'], [1., 3.], rtol=0.05)
    for Ri, Rf in zip(R, r['Rrs']):
        np.testing.assert_allclose(Rf, Ri, atol=3e-5)
    # priors per date: narrow ones hold the offsets
    r = m.fit(R, offset_prior=[1e-3, 0.], offset_sd=[1e-7, 1e-7])
    np.testing.assert_allclose(r['offset'], [1e-3, 0.], atol=1e-6)
    # without the offset, same results as before the option (no offset key)
    assert 'offset' not in MultiDateInversion([PixelInversion(b, endmembers, solver='lm', **g) for g in geo]).fit(R)
    # image: prior maps of each date
    ds = [xr.Dataset({'Rrs': (('y', 'x', 'wl'), np.broadcast_to(Ri, (1, 2, len(CENTER))).copy()),
                      'swir': (('y', 'x'), np.full((1, 2), o)), **g},
                     coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [0.], 'x': [0., 1.]})
          for Ri, o, g in zip(R, off, geo)]
    out = invert_image_multi(ds, endmembers, n_jobs=1, offset=True, deep_margin=0.,
                             date_kw=[dict(offset_prior='swir', offset_sd=2e-4)] * 2)
    np.testing.assert_allclose(out.offset.values[:, 0, 0], off, atol=3e-5)
    assert out.attrs['offset'] == 1 and out.offset.dims == ('date', 'y', 'x')


# ---------------------------------------------------------------- irradiance-weighted bands, hGRS masks
def test_bands_irradiance_weighting():
    from invRrs.forward import smooth_downwelling_irradiance
    S2_LIKE = np.array([443., 490., 560., 665.]), np.array([20., 65., 35., 30.])
    b0, b1 = Bands(*S2_LIKE), Bands(*S2_LIKE, sza=30.)
    np.testing.assert_allclose(b1.matrix.sum(axis=1), 1.)
    # a flat reflectance is unchanged by the weighting
    np.testing.assert_allclose(b1.integrate(np.ones_like(b1.wl_hr)), 1.)
    # same as the explicit irradiance, as array or function
    E = smooth_downwelling_irradiance(b1.wl_hr, 30.)
    np.testing.assert_allclose(Bands(*S2_LIKE, irradiance=E).matrix, b1.matrix)
    np.testing.assert_allclose(Bands(*S2_LIKE, irradiance=lambda w: smooth_downwelling_irradiance(w, 30.)).matrix,
                               b1.matrix)
    # sloped reflectance: weighting changes the wide band by a small amount only
    R = np.exp(-0.01 * (b0.wl_hr - 400.))
    rel = b1.integrate(R) / b0.integrate(R) - 1
    assert np.all(np.abs(rel) < 0.02) and np.abs(rel[1]) > 1e-4
    # selection keeps the weighting
    np.testing.assert_allclose(b1.sel([490.]).matrix[0][b1.sel([490.]).matrix[0] > 0].sum(), 1.)
    assert b1.sel([490.]).sza == 30.
    with pytest.raises(ValueError):
        Bands(*S2_LIKE, irradiance=np.ones(3))


def _fake_hgrs(tmp_path, version, with_masks=True):
    wl = np.arange(420., 751., 10.)
    ny, nx = 4, 5
    R = np.full((wl.size, ny, nx), 2e-3)
    ds = xr.Dataset({'Rrs': (('wl', 'y', 'x'), R)},
                    coords={'wl': wl, 'y': np.arange(ny)[::-1] * 30., 'x': np.arange(nx) * 30.},
                    attrs={'hgrs_version': version, 'L1C_product_name': 'ENMAP_TEST'})
    if with_masks:
        water = np.ones((ny, nx), bool)
        water[0, 0] = False
        cloud = np.zeros((ny, nx), bool)
        cloud[1, 1] = True
        ds['water_mask'] = (('y', 'x'), water)
        ds['cloud_mask'] = (('y', 'x'), cloud)
    f = tmp_path / 'l2a_{}.nc'.format(version)
    ds.to_netcdf(f)
    corner = ''.join('<{0}>{{}}</{0}>'.format(k) for k in
                     ('upper_left', 'upper_right', 'lower_left', 'lower_right', 'center'))
    bands = ''.join('<bandID><wavelengthCenterOfBand>{}</wavelengthCenterOfBand><FWHMOfBand>7.5</FWHMOfBand>'
                    '</bandID>'.format(w) for w in wl)
    xml = ('<root>{}<sunElevationAngle>{}</sunElevationAngle><sunAzimuthAngle>{}</sunAzimuthAngle>'
           '<viewingZenithAngle>{}</viewingZenithAngle><viewingAzimuthAngle>{}</viewingAzimuthAngle></root>').format(
        bands, corner.format(*[60.] * 5), corner.format(*[150.] * 5), corner.format(*[10.] * 5),
        corner.format(*[100.] * 5))
    m = tmp_path / 'meta_{}.xml'.format(version)
    m.write_text(xml)
    return f, m


def test_open_hgrs_enmap_masks(tmp_path):
    from GRSshallowat.image import open_hgrs_enmap
    f, m = _fake_hgrs(tmp_path, '2.1.0')
    ds = open_hgrs_enmap(f, metadata=m)
    assert ds.attrs['hgrs_version'] == '2.1.0'
    assert 'water_mask' in ds and 'cloud_mask' in ds
    valid = np.isfinite(ds.Rrs.isel(wl=0)).values
    assert not valid[0, 0] and not valid[1, 1] and valid.sum() == valid.size - 2
    assert np.isfinite(open_hgrs_enmap(f, metadata=m, masks=False).Rrs).all()
    # hGRS 1.1.x: no mask in the product, nothing changed
    f1, m1 = _fake_hgrs(tmp_path, '1.1.2', with_masks=False)
    ds1 = open_hgrs_enmap(f1, metadata=m1)
    assert 'water_mask' not in ds1 and np.isfinite(ds1.Rrs).all()


def test_invert_image_multi_warns_mixed_hgrs_versions(tmp_path, endmembers):
    from GRSshallowat.image import invert_image_multi, open_hgrs_enmap
    dss = [open_hgrs_enmap(*_fake_hgrs(tmp_path, v), bbox=(0., 60., 30., 90.)) for v in ('1.1.2', '2.1.0')]
    with pytest.warns(UserWarning, match='different hGRS versions'):
        invert_image_multi(dss, endmembers, n_jobs=1)


def test_sigma_model_and_b98(endmembers):
    kw = dict(sza=20., vza=28., azi=134.)
    p0 = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw)
    p1 = PixelInversion(Bands(CENTER, FWHM), endmembers, sigma_model='invRrs', **kw)
    R = np.full(len(CENTER), 5e-3)
    s0, s1 = p0.sigma(R), p1.sigma(R)
    expect = np.sqrt(3e-4 ** 2 + (0.05 ** 2 + p1.model.deep.rmse_rel ** 2) * R ** 2)
    np.testing.assert_allclose(s1, expect)
    assert np.all(s1 > s0)
    with pytest.raises(ValueError):
        PixelInversion(Bands(CENTER, FWHM), endmembers, sigma_model='invRrs', model='grow_pow', **kw)
    # B98 linearized at chl_ref: retrieval of a spectrum simulated with the same shape
    p = PixelInversion(Bands(CENTER, FWHM), endmembers, species='B98', chl_ref=0.5, **kw)
    x = np.r_[np.log10([0.5, 0.05, 0.005]), 3., 0.6, 0.4]
    r = p.fit(p.forward(x))
    assert r['depth'] == pytest.approx(3., rel=0.02) and r['chl'] == pytest.approx(0.5, rel=0.05)


# ---------------------------------------------------------------- tabulated responses, GRS L2A reader
def test_bands_from_srf():
    from GRSshallowat.image import load_srf
    srf = load_srf('S2A')
    b = Bands.from_srf(srf, bands=['B1', 'B2', 'B3', 'B4', 'B5'])
    assert b.srf_names == ['B1', 'B2', 'B3', 'B4', 'B5']
    np.testing.assert_allclose(b.matrix.sum(axis=1), 1.)
    np.testing.assert_allclose(b.integrate(np.ones_like(b.wl_hr)), 1.)
    np.testing.assert_allclose(b.center, srf.center.values[:5])
    # B2 is the widest of B1-B5; equivalent widths in the expected range
    assert b.fwhm.argmax() == 1 and 35. < b.fwhm[1] < 70.
    # same bands selected by approximate centres; selection keeps the responses
    b2 = Bands.from_srf(srf, bands=[443, 490, 560, 665, 705])
    np.testing.assert_allclose(b2.matrix, b.matrix)
    s = b.sel([560.])
    assert s.srf_names == ['B3']
    np.testing.assert_allclose(s.matrix[0], b.matrix[2])
    # irradiance weighting
    bw = Bands.from_srf(srf, bands=['B2'], sza=30.)
    assert not np.allclose(bw.matrix, Bands.from_srf(srf, bands=['B2']).matrix)
    with pytest.warns(UserWarning, match='Sentinel-2C'):
        load_srf('S2C')
    with pytest.raises(ValueError):
        load_srf('S9')


def test_grs_sensor():
    from GRSshallowat.image import grs_sensor
    assert grs_sensor({'satellite': 'S2B'}) == 'S2B'
    assert grs_sensor({'platform': 'Sentinel-2C'}) == 'S2C'
    assert grs_sensor({'satellite': 'LANDSAT_9'}) == 'L9'
    assert grs_sensor({}) is None


def _fake_grs(ny=3, nx=4):
    wl = np.array([443., 490., 560., 665., 705., 740., 783., 842., 865., 1610., 2190.])
    R = np.full((wl.size, ny, nx), 2e-3)
    mask = np.zeros((ny, nx), int)
    mask[0, 0] = 1
    ds = xr.Dataset({'Rrs': (('wl', 'y', 'x'), R), 'mask': (('y', 'x'), mask),
                     'sza': (('y', 'x'), np.full((ny, nx), 30.)), 'vza': (('y', 'x'), np.full((ny, nx), 5.)),
                     'raa': (('y', 'x'), np.full((ny, nx), 90.)),
                     'BRDFg': (('y', 'x'), np.full((ny, nx), 0.01)),
                     'aot550': (('y', 'x'), np.full((ny, nx), 0.1))},
                    coords={'wl': wl, 'y': np.arange(ny)[::-1] * 20., 'x': np.arange(nx) * 20.},
                    attrs={'satellite': 'S2B'})
    ds['vza'][1, 1] = np.nan
    ds['BRDFg'][2, 3] = 0.2
    return ds


def test_open_grs_l2a():
    from GRSshallowat.image import open_grs_l2a, bands_of
    ds = open_grs_l2a(_fake_grs(), glint_max=0.05)
    assert list(ds.wl.values) == [443., 490., 560., 665., 705.]
    assert ds.attrs['srf_sensor'] == 'S2B'
    assert np.isnan(ds.Rrs[0, 0, 0]) and np.isnan(ds.Rrs[0, 2, 3]) and np.isfinite(ds.Rrs[0, 1, 1])
    assert np.isfinite(ds.vza).all() and 'Rrs_swir' in ds and 'Rrs_nir' in ds
    assert float(ds.Rrs_swir[1, 1]) == pytest.approx(2e-3)
    np.testing.assert_allclose(ds.azi, relative_azimuth(0., 90.))
    b = bands_of(ds)
    assert b.srf_names == ['B1', 'B2', 'B3', 'B4', 'B5']
    # subset
    sub = open_grs_l2a(_fake_grs(), bbox=(0., 0., 20., 20.))
    assert sub.sizes['x'] == 2 and sub.sizes['y'] == 2
    with pytest.raises(ValueError):
        open_grs_l2a(_fake_grs().assign_attrs(satellite='unknown'))


# ---------------------------------------------------------------- fusion
def test_fusion_stats_and_repeatability():
    from GRSshallowat import fusion
    wl = np.array([450., 500., 550.])
    rng = np.random.default_rng(0)
    base = np.full((3, 4, 5), 3e-3)
    scenes = {}
    for k, off in zip(('a', 'b', 'c'), (0., 2e-4, -2e-4)):
        scenes[k] = xr.Dataset({'Rrs': (('wl', 'y', 'x'), base + off + 1e-5 * rng.standard_normal(base.shape))},
                               coords={'wl': wl, 'y': np.arange(4.), 'x': np.arange(5.)}).assign_coords(
            fwhm=('wl', [8., 8., 8.]))
    S = fusion.stack(scenes)
    st = fusion.fusion_stats(S)
    np.testing.assert_allclose(st.Rrs_median, 3e-3, atol=3e-5)
    assert float(st.n_scenes.min()) == 3
    sig = fusion.repeatability_sigma(st, np.ones((4, 5), bool))
    np.testing.assert_allclose(sig, 2e-4, rtol=0.1)
    # harmonization to broader bands keeps a flat spectrum
    h = fusion.harmonize(scenes['a'], [500.], [20.])
    np.testing.assert_allclose(h.Rrs.isel(wl=0), scenes['a'].Rrs.sel(wl=500.), atol=2e-4)
    W = fusion.band_matrix(wl, [8., 8., 8.], wl, [8., 8., 8.])
    np.testing.assert_allclose(W, np.eye(3))


def _autocorr_time_fft(r):
    # reference: invRrs.inverse.residual_autocorr_time (feature/fluorescence), FFT and Sokal window
    r = np.asarray(r, dtype=float)
    r = r - r.mean()
    n = r.size
    f = np.fft.rfft(r, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf = acf / acf[0]
    taus = 1 + 2 * np.cumsum(acf[1:])
    ok = np.flatnonzero(np.arange(1, n) >= 5 * taus)
    tau = taus[ok[0]] if ok.size else taus[-1]
    return float(np.clip(tau, 1., n))


def test_autocorr_time():
    from GRSshallowat import _lm
    rng = np.random.default_rng(0)
    white = rng.standard_normal(2000)
    ar = np.empty(2000)
    ar[0] = 0.
    for i in range(1, 2000):
        ar[i] = 0.9 * ar[i - 1] + rng.standard_normal()
    for r in (white, ar, white[:40], np.sin(np.linspace(0, 3, 60))):
        ref = _autocorr_time_fft(r)
        assert _lm.autocorr_time_numpy(r) == pytest.approx(ref, rel=1e-9)
        if _kernels.HAS_NUMBA:
            assert _lm.autocorr_time(r) == pytest.approx(ref, rel=1e-9)
    assert _lm.autocorr_time_numpy(white) == pytest.approx(1., abs=0.3)
    # AR(1): tau = (1 + rho) / (1 - rho) = 19, biased low by the window
    assert 12 < _lm.autocorr_time_numpy(ar) < 22
    assert _lm.autocorr_time_numpy(np.ones(10)) == 1. and _lm.autocorr_time_numpy(np.ones(2)) == 1.


def _ar1(n, rho, seed):
    # AR(1) errors of unit variance, correlated along the bands
    rng = np.random.default_rng(seed)
    e = np.empty(n)
    e[0] = rng.standard_normal()
    for i in range(1, n):
        e[i] = rho * e[i - 1] + np.sqrt(1 - rho ** 2) * rng.standard_normal()
    return e


DENSE = np.arange(420., 751., 1.)


@pytest.mark.parametrize('solver', SOLVERS)
def test_sd_scale(endmembers, solver):
    # errors correlated over 30 nm on 331 bands: tau > 1, standard deviations scaled by sqrt(tau)
    kw = dict(sza=20., vza=28., azi=134., solver=solver)
    inv = {s: PixelInversion(Bands(DENSE, 3.), endmembers, sd_scale=s, **kw) for s in (None, 'tau')}
    noise = 1 + 0.03 * _ar1(len(DENSE), np.exp(-1 / 30.), 1)
    for x in (X_TRUE, np.r_[X_TRUE[:3], np.inf, 0., 0.]):
        R = inv[None].forward(x) * noise
        ref, res = inv[None].fit(R), inv['tau'].fit(R)
        assert ref['tau'] > 2 and res['tau'] == pytest.approx(ref['tau'])
        f = np.sqrt(ref['tau'])
        np.testing.assert_allclose(res['log10_sd'], ref['log10_sd'] * f, rtol=1e-12)
        if not ref['optically_deep']:
            assert res['depth_sd'] == pytest.approx(ref['depth_sd'] * f, rel=1e-12)
    with pytest.raises(ValueError, match='sd_scale'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, sd_scale='information')


@needs_numba
def test_sd_scale_lm_matches_scipy(endmembers):
    kw = dict(sza=20., vza=28., azi=134., sd_scale='tau')
    inv = {s: PixelInversion(Bands(DENSE, 3.), endmembers, solver=s, **kw) for s in ('scipy', 'lm')}
    R = inv['lm'].forward(X_TRUE) * (1 + 0.03 * _ar1(len(DENSE), np.exp(-1 / 30.), 1))
    a, s = inv['lm'].fit(R), inv['scipy'].fit(R)
    assert a['tau'] == pytest.approx(s['tau'], rel=1e-2)
    assert a['depth_sd'] == pytest.approx(s['depth_sd'], rel=2e-2)
    many = inv['lm'].fit_many(np.array([R, R]))
    np.testing.assert_allclose(many['depth_sd'], a['depth_sd'])


def test_invert_image_tau(endmembers):
    inv = PixelInversion(Bands(DENSE, 3.), endmembers, sza=20., vza=28., azi=134.)
    R = inv.forward(X_TRUE) * (1 + 0.03 * _ar1(len(DENSE), np.exp(-1 / 30.), 1))
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), np.broadcast_to(R, (1, 2, len(DENSE)))), 'sza': 20., 'vza': 28.,
                     'azi': 134.}, coords={'wl': DENSE, 'fwhm': ('wl', np.full(DENSE.shape, 3.)), 'y': [0.],
                                           'x': [0., 1.]})
    out = invert_image(ds, endmembers, n_jobs=1)
    scaled = invert_image(ds, endmembers, n_jobs=1, sd_scale='tau')
    assert out.tau.dims == ('y', 'x') and np.all(out.tau.values > 2)
    np.testing.assert_allclose(scaled.depth_sd.values, out.depth_sd.values * np.sqrt(out.tau.values), rtol=1e-5)
    assert scaled.attrs['sd_scale'] == 'tau' and out.attrs['sd_scale'] == 'None'


def test_sd_scale_multi_date_not_supported(endmembers):
    from GRSshallowat.image import MultiDateInversion
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sd_scale='tau')
    with pytest.raises(NotImplementedError, match='sd_scale'):
        MultiDateInversion([inv, inv])


def test_band_correlation():
    from GRSshallowat.image import band_correlation
    c = np.array([400., 410., 430.])
    assert band_correlation(c, None) is None
    R = band_correlation(c, 20.)
    np.testing.assert_allclose(R[0], [1., np.exp(-0.5), np.exp(-1.5)])
    R = band_correlation(c, (20., 0.6))
    np.testing.assert_allclose(np.diag(R), 1.)
    assert R[0, 1] == pytest.approx(0.6 * np.exp(-0.5))
    np.testing.assert_allclose(band_correlation(c, np.eye(3)), np.eye(3))
    for bad in (-1., (20., 1.5), np.ones((2, 2)), 2 * np.eye(3), np.ones((3, 3)) - 2 * np.eye(3)):
        with pytest.raises(ValueError, match='band_corr'):
            band_correlation(c, bad)


@pytest.mark.parametrize('solver', SOLVERS)
def test_band_corr_identity_is_independent(endmembers, solver):
    # zero correlated share: the same fit as without band_corr
    kw = dict(sza=20., vza=28., azi=134., solver=solver)
    a = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw)
    b = PixelInversion(Bands(CENTER, FWHM), endmembers, band_corr=(20., 0.), **kw)
    noise = 1 + 0.01 * np.sin(np.arange(len(CENTER)))
    for x in (X_TRUE, np.r_[X_TRUE[:3], np.inf, 0., 0.]):
        ra, rb = a.fit(a.forward(x) * noise), b.fit(b.forward(x) * noise)
        for k in ('depth', 'depth_sd', 'chl', 'chi2', 'chi2_deep', 'optically_deep', 'tau'):
            np.testing.assert_allclose(rb[k], ra[k], rtol=1e-9, err_msg=k)


@needs_numba
def test_band_corr_lm_matches_scipy(endmembers):
    # whitened fit, same with both solvers, with missing bands and several patterns of valid bands in a batch
    kw = dict(sza=20., vza=28., azi=134., band_corr=(30., 0.8))
    inv = {s: PixelInversion(Bands(CENTER, FWHM), endmembers, solver=s, **kw) for s in ('scipy', 'lm')}
    noise = 1 + 0.02 * _ar1(len(CENTER), np.exp(-8 / 30.), 2)
    R = inv['lm'].forward(X_TRUE) * noise
    R2 = R.copy()
    R2[[3, 10]] = np.nan
    R3 = inv['lm'].forward(np.r_[X_TRUE[:3], np.inf, 0., 0.]) * noise
    batch = np.array([R, R2, R3, R])
    many = inv['lm'].fit_many(batch)
    for i, r in enumerate(batch):
        a, s = inv['lm'].fit(r), inv['scipy'].fit(r)
        assert a['optically_deep'] == s['optically_deep'] == many['optically_deep'][i]
        for k in ('chl', 'chi2', 'chi2_deep', 'tau'):
            assert a[k] == pytest.approx(s[k], rel=2e-3, abs=1e-6), k
            assert many[k][i] == pytest.approx(a[k], rel=1e-9, abs=1e-12), k
        np.testing.assert_allclose(a['log10_sd'], s['log10_sd'], rtol=2e-2)
        if not a['optically_deep']:
            assert a['depth'] == pytest.approx(s['depth'], rel=1e-4)
            assert a['depth_sd'] == pytest.approx(s['depth_sd'], rel=2e-2)


@needs_numba
def test_band_corr_calibrated_uncertainty(endmembers):
    # Monte Carlo: errors of 2 % correlated over 30 nm; without band_corr depth_sd is about 3 times too small,
    # with the right correlation it matches the scatter of the retrieved depths
    step = 3.
    C = np.arange(420., 751., step)
    kw = dict(sza=20., vza=28., azi=134., sigma_abs=1e-6, sigma_rel=0.02, solver='lm')
    R0 = PixelInversion(Bands(C, 3.6), endmembers, **kw).forward(X_TRUE)
    noise = np.array([_ar1(len(C), np.exp(-step / 30.), s) for s in range(150)])
    ratio = {}
    for corr in (None, 30.):
        res = PixelInversion(Bands(C, 3.6), endmembers, band_corr=corr, **kw).fit_many(R0 * (1 + 0.02 * noise))
        ok = (res['status'] >= 0) & (res['optically_deep'] == 0)
        assert ok.mean() > 0.95
        ratio[corr] = res['depth'][ok].std() / np.median(res['depth_sd'][ok])
        if corr:
            assert np.median(res['chi2'][ok]) == pytest.approx(1., abs=0.1)
            assert np.median(res['tau'][ok]) == pytest.approx(1., abs=0.2)
    assert ratio[None] > 2
    assert 0.8 < ratio[30.] < 1.25


@needs_numba
def test_band_corr_multi_date(endmembers):
    # one date: the joint fit is the single-date fit; two dates: block-diagonal whitening
    from GRSshallowat.image import MultiDateInversion
    kw = dict(sza=20., vza=28., azi=134., solver='lm', band_corr=(30., 0.8))
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw)
    noise = 1 + 0.02 * _ar1(len(CENTER), np.exp(-8 / 30.), 3)
    R = np.array([inv.forward(X_TRUE) * noise, inv.forward(np.r_[X_TRUE[:3], np.inf, 0., 0.]) * noise])
    a, m = inv.fit_many(R), MultiDateInversion([inv]).fit_many([R])
    for k in ('depth', 'depth_sd', 'chi2', 'chi2_deep', 'optically_deep', 'status'):
        np.testing.assert_allclose(m[k], a[k], rtol=1e-6, err_msg=k)
    plain = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=30., vza=10., azi=100., solver='lm')
    two = MultiDateInversion([inv, plain])
    R2 = plain.forward(X_TRUE)[None] * (1 + 0.01 * np.sin(np.arange(len(CENTER))))
    res = two.fit_many([R[:1], R2])
    assert res['status'][0] >= 0 and res['depth'][0] == pytest.approx(2.5, rel=0.05)
    assert two._corr.shape == (2 * len(CENTER),) * 2
    np.testing.assert_array_equal(two._corr[len(CENTER):, len(CENTER):], np.eye(len(CENTER)))


def test_invert_image_band_corr(endmembers):
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134.)
    R = inv.forward(X_TRUE)
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), np.broadcast_to(R, (1, 2, len(CENTER)))), 'sza': 20., 'vza': 28.,
                     'azi': 134.}, coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [0.], 'x': [0., 1.]})
    out = invert_image(ds, endmembers, n_jobs=1, band_corr=(30., 0.8))
    np.testing.assert_allclose(out.depth.values, 2.5, rtol=1e-3)
    assert out.attrs['band_corr'] == '(30.0, 0.8)' and out.attrs['albedo_bounds'] == 'none'
    a = invert_image(ds, endmembers, n_jobs=1, albedo_bounds=(0., 1.)).attrs
    assert a['albedo_bounds'] == [0., 1.] and a['sum_to_one'] == 0
    assert invert_image(ds, endmembers, n_jobs=1, sum_to_one=True).attrs['sum_to_one'] == 1
    # threshold of high_depth_sd: whitened default, (0.4, 0.25) without band_corr, flag_kw in the attribute
    assert out.attrs['depth_sd_max'] == [0.8, 0.4] == out.flags_shallowat.attrs['depth_sd_max']
    assert invert_image(ds, endmembers, n_jobs=1).attrs['depth_sd_max'] == [0.4, 0.25]
    out = invert_image(ds, endmembers, n_jobs=1, band_corr=(30., 0.8), flag_kw={'depth_sd_max': (0.5, 0.3)})
    assert out.attrs['depth_sd_max'] == [0.5, 0.3] == out.flags_shallowat.attrs['depth_sd_max']


def test_repeatability_correlation():
    # scenes = truth + smooth errors correlated over 30 nm (60 % of the variance) + white errors
    from GRSshallowat import fusion
    wl = np.arange(420., 701., 5.)
    rng = np.random.default_rng(4)
    ny, nx, n_scene = 6, 8, 4
    base = 3e-3 * np.exp(-(wl - 500.) ** 2 / 2e4)
    R = np.exp(-np.abs(wl[:, None] - wl[None]) / 30.)
    Lc = np.linalg.cholesky(0.6 * R + 0.4 * np.eye(len(wl)))
    scenes = {}
    for s in range(n_scene):
        e = Lc @ rng.standard_normal((len(wl), ny * nx))
        Rrs = base[:, None] * (1 + 0.03 * e)
        scenes[str(s)] = xr.Dataset({'Rrs': (('wl', 'y', 'x'), Rrs.reshape(len(wl), ny, nx))},
                                    coords={'wl': wl, 'y': np.arange(ny), 'x': np.arange(nx)})
    S = fusion.stack(scenes)
    corr = fusion.repeatability_correlation(S, np.ones((ny, nx), bool))
    assert corr.dims == ('wl', 'wl2') and corr.attrs['n_samples'] == n_scene * ny * nx
    np.testing.assert_allclose(np.diag(corr), 1.)
    L, f = fusion.fit_band_correlation(corr)
    assert L == pytest.approx(30., rel=0.3) and f == pytest.approx(0.6, abs=0.12)
    with pytest.raises(ValueError, match='fewer than 3'):
        fusion.repeatability_correlation(S, np.zeros((ny, nx), bool))


@needs_numba
def test_invert_image_multi_deep_margin_default(endmembers):
    # deep_margin (24 / 0), date_gain_min (6 / 2) and depth_sd_max without / with band_corr, an explicit deep_margin kept
    from GRSshallowat.image import invert_image_multi
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134.)
    R = inv.forward(X_TRUE)
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), np.broadcast_to(R, (1, 1, len(CENTER)))), 'sza': 20., 'vza': 28.,
                     'azi': 134.}, coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [0.], 'x': [0.]})
    run = lambda **kw: invert_image_multi([ds, ds], endmembers, n_jobs=1, **kw).attrs
    assert run()['deep_margin'] == 24. and run()['date_gain_min'] == 6. and run()['depth_sd_max'] == [0.4, 0.25]
    a = run(date_kw=[{'band_corr': (20., 0.9)}, {}])
    assert a['deep_margin'] == 0. and a['date_gain_min'] == 2. and a['depth_sd_max'] == [0.8, 0.4]
    assert run(band_corr=(20., 0.9))['deep_margin'] == 0.
    assert run(band_corr=(20., 0.9), deep_margin=10.)['deep_margin'] == 10.


@needs_numba
def test_invert_image_threads_backend(endmembers):
    # threads and processes give the same results (compiled fit, GIL released)
    from GRSshallowat.image import invert_image_multi
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, sza=20., vza=28., azi=134.)
    depth = np.array([[1., 2., 3.], [4., np.nan, 2.5]])
    R = np.full(depth.shape + (len(CENTER),), np.nan)
    for (i, j), d in np.ndenumerate(depth):
        if np.isfinite(d):
            R[i, j] = inv.forward(np.r_[np.log10([2., 0.2, 0.03]), d, 0.6, 0.4])
    ds = xr.Dataset({'Rrs': (('y', 'x', 'wl'), R), 'sza': 20., 'vza': (('y', 'x'), np.full(depth.shape, 28.)), 'azi': 134.},
                    coords={'wl': CENTER, 'fwhm': ('wl', FWHM), 'y': [1., 0.], 'x': [0., 1., 2.]})
    kw = dict(n_jobs=2, chunk_size=1, solver='lm')
    a, b = invert_image(ds, endmembers, backend='processes', **kw), invert_image(ds, endmembers, backend='threads', **kw)
    np.testing.assert_allclose(b.depth.values, a.depth.values, rtol=1e-12)
    np.testing.assert_allclose(b.depth.values, depth, rtol=1e-3)
    m = {be: invert_image_multi([ds, ds], endmembers, backend=be, n_jobs=2, chunk_size=1) for be in ('processes', 'threads')}
    np.testing.assert_allclose(m['threads'].depth.values, m['processes'].depth.values, rtol=1e-12)
    np.testing.assert_array_equal(m['threads'].optically_deep.values, m['processes'].optically_deep.values)
    with pytest.raises(ValueError, match='backend'):
        invert_image(ds, endmembers, backend='dask', **kw)


@pytest.mark.parametrize('solver', SOLVERS)
def test_albedo_bounds(endmembers, solver):
    # fractions = albedo x composition: the sum of the fractions stays within the bounds
    from GRSshallowat.image import MultiDateInversion
    kw = dict(sza=20., vza=28., azi=134., solver=solver)
    free = PixelInversion(Bands(CENTER, FWHM), endmembers, **kw)
    inv = PixelInversion(Bands(CENTER, FWHM), endmembers, albedo_bounds=(0.2, 1.2), **kw)
    assert inv.n_param == free.n_param and inv.mix.mode == 2
    np.testing.assert_array_equal(inv.mix.lower[:1], [0.2])
    np.testing.assert_array_equal(inv.mix.upper[:1], [1.2])
    noise = 1 + 0.005 * np.sin(np.arange(len(CENTER)))
    iop = np.log10([1., 0.1, 0.005])
    # a mixed bottom within the bounds (fractions 0.24, 0.36): recovered as with independent fractions
    r = inv.fit(free.forward(np.r_[iop, 1.5, 0.24, 0.36]) * noise)
    assert r['depth'] == pytest.approx(1.5, rel=0.03)
    np.testing.assert_allclose(r['fractions'], [0.24, 0.36], atol=0.03)
    # brighter (both end-members at 1, 1.5 m) or darker (Zostera at 0.1, 0.5 m) than allowed: the sum of the
    # fractions at the bound, the depth compensating (a dark bottom read deeper)
    for f, H, bound in (([1., 1.], 1.5, 1.2), ([0., 0.1], 0.5, 0.2)):
        r = inv.fit(free.forward(np.r_[iop, H, f]) * noise)
        assert r['optically_deep'] == 0
        assert r['fractions'].sum() == pytest.approx(bound, abs=1e-3) and np.all(r['fractions'] >= 0)
        if bound < 1:
            assert r['depth'] > H + 0.2
    with pytest.raises(ValueError, match='exclusive'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, sum_to_one=True, albedo_bounds=(0., 1.))
    with pytest.raises(ValueError, match='albedo_bounds'):
        PixelInversion(Bands(CENTER, FWHM), endmembers, albedo_bounds=(1., 0.5))
    if solver == 'lm':
        with pytest.raises(ValueError, match='share'):
            MultiDateInversion([inv, free])
