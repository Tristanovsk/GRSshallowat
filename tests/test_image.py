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
    ref = inversion.bands.integrate(m.Rrs(np.asarray(a), np.asarray(bb), rho, 2.))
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
           dict(sum_to_one=True), dict(nap=True), dict(transfer='lee2002')]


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
    np.testing.assert_allclose(inv.evaluate(x)[0], m.Rrs(a, bb, rho, x[inv.i_depth], wl=hr), rtol=1e-12)
    np.testing.assert_allclose(inv.evaluate(np.r_[x[:inv.n_iop], np.inf])[0], m.Rrs_deep(a, bb, wl=hr),
                               rtol=1e-12)


@pytest.mark.parametrize('options', [dict(), dict(sum_to_one=True), dict(nap=True), dict(model='poly2_fd')])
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
@pytest.mark.parametrize('options', [dict(), dict(sum_to_one=True), dict(nap=True), dict(model='poly2_fd'),
                                     dict(level=0)])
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
