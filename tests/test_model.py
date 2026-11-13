import numpy as np
import pytest
import xarray as xr

import shallowat as sw

wl = np.arange(400, 801, 10.)


@pytest.fixture(scope='module')
def iops():
    return sw.water_iops(wl, a_nw=0.2 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)


@pytest.fixture(scope='module')
def model():
    return sw.ShallowWater(sza=30, vza=10)


def test_conversions_roundtrip():
    rrs = np.linspace(0.001, 0.05, 20)
    np.testing.assert_allclose(sw.Rrs2rrs(sw.rrs2Rrs(rrs)), rrs)


def test_deep_water_invRrs(iops):
    from invRrs.solver import load_lut, LUT_BB_A_FILE
    a, bb = iops
    deep = sw.DeepWater(sza=30, vza=0, azi=0, level=1)
    # coefficients of the invRrs grow_pow relationship (bb/a) at a LUT node
    g = load_lut(LUT_BB_A_FILE).sel(level=1, model='grow_pow', sza=30, vza=0, azi=0).squeeze()
    x = (bb / a) ** float(g.g3)
    np.testing.assert_allclose(deep(a, bb), float(g.g1) * x / (float(g.g2) + x))
    assert 0 < deep.rmse < 0.01
    # coordinates of the inputs are kept
    assert deep(a, bb).dims == ('wl',)


def test_deep_water_levels(iops):
    a, bb = iops
    m1 = sw.ShallowWater(sza=30, vza=10, level=1)
    m0 = sw.ShallowWater(sza=30, vza=10, level=0)
    # above-water reflectance of the two levels agree within the fit errors
    np.testing.assert_allclose(m0.Rrs_deep(a, bb), m1.Rrs_deep(a, bb), rtol=0.1)
    np.testing.assert_allclose(m0.rrs_deep(a, bb), m0.deep(a, bb))


def test_deep_water_errors():
    with pytest.raises(ValueError):
        sw.DeepWater(level=2)
    with pytest.raises(ValueError):
        sw.DeepWater(sza=85)
    with pytest.raises(ValueError):
        sw.ShallowWater(vza=70)


def test_refraction(model):
    assert 1.33 < model.nw < 1.35
    assert sw.theta_air2water(0.) == 0.
    assert model.sza_w < model.sza


def test_deep_limit(model, iops):
    a, bb = iops
    rho = np.full(wl.shape, 0.3)
    np.testing.assert_allclose(model.Rrs(a, bb, rho, 1e4), model.Rrs_deep(a, bb), rtol=1e-10)


def test_zero_depth(model, iops):
    a, bb = iops
    rho = np.full(wl.shape, 0.3)
    np.testing.assert_allclose(model.rrs(a, bb, rho, 0.), rho / np.pi)


def test_bottom_brightens_with_decreasing_depth(model, iops):
    a, bb = iops
    rho = xr.full_like(a, 0.3)
    depth = xr.DataArray([0.5, 1., 2., 5.], dims='depth')
    Rrs = model.Rrs(a, bb, rho, depth)
    assert set(Rrs.dims) == {'depth', 'wl'}
    assert (Rrs.diff('depth') < 0).all()
    frac = model.bottom_contribution(a, bb, rho, depth)
    assert ((frac > 0) & (frac < 1)).all()


def test_load_bottom():
    bottom = sw.load_bottom(wl=wl)
    assert bottom.reflectance.dims == ('name', 'wl')
    assert set(bottom.type.values) == {'sand', 'mud', 'seagrass', 'algae', 'cyanobacteria'}
    assert str(bottom.type.sel(name='Average Calerpa Cupressoides').values) == 'algae'


def test_fit_depth_bottom(model, iops):
    a, bb = iops
    bottom = sw.load_bottom(wl=wl)
    em = bottom.reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri']).values
    Rrs = model.Rrs(a.values, bb.values, 0.7 * em[0] + 0.3 * em[1], 3.)
    res = model.fit_depth_bottom(Rrs, a, bb, em)
    assert res['depth'] == pytest.approx(3., rel=1e-3)
    np.testing.assert_allclose(res['fractions'], [0.7, 0.3], atol=1e-3)


def test_smooth_spectra_preserves_band_and_removes_noise():
    from shallowat.bottom import smooth_spectra
    rng = np.random.default_rng(0)
    x = np.arange(400, 900, 0.69)
    # smooth continuum with a 20 nm wide absorption band (like Chl-a at 675 nm)
    truth = 0.1 + 1e-4 * (x - 400) - 0.03 * np.exp(-0.5 * ((x - 675) / (20 / 2.3548)) ** 2)
    noisy = truth + rng.normal(0, 0.002, x.size)
    wl_out = np.arange(450, 851, 1.)
    smoothed, noise = smooth_spectra(x, noisy[None], wl_out, fwhm=6.)
    ref = np.interp(wl_out, x, truth)
    # residual noise much lower than the original one (0.002)
    assert np.sqrt(np.mean((smoothed[0] - ref) ** 2)) < 0.6 * 0.002
    # band depth kept within 10 %
    assert abs((smoothed[0] - ref)[wl_out == 675][0]) < 0.003
    # noise estimate close to the true value
    assert np.median(noise) == pytest.approx(0.002, rel=0.15)


def test_bottom_library_files():
    smoothed = sw.load_bottom()
    raw = sw.load_bottom(raw=True)
    assert 'Average White sand' in raw.name.values
    assert 'Average White sand' not in smoothed.name.values
    assert np.all(np.diff(smoothed.wl.values) == 1.)
    assert smoothed.wl.values[[0, -1]].tolist() == [350., 950.]
    for var in ('reflectance', 'reflectance_noise', 'smoothing_fwhm'):
        assert var in smoothed
    assert (smoothed.reflectance >= 0).all()
    assert 'PANGAEA.864310' in smoothed.attrs['references']
    assert str(smoothed.taxon.sel(name='Average Calerpa taxifolia').values) == 'Caulerpa taxifolia'
    # the smoothed spectra are much less noisy than the original ones
    r = raw.reflectance.sel(name='Average Halodue univervis').interp(wl=smoothed.wl)
    s = smoothed.reflectance.sel(name='Average Halodue univervis')
    assert float(s.diff('wl', 2).sel(wl=slice(400, 450)).std()) < 0.2 * float(r.diff('wl', 2).sel(wl=slice(400, 450)).std())


def test_stick_breaking():
    from shallowat.model import _stick_breaking
    rng = np.random.default_rng(0)
    for n in (1, 2, 4):
        f = _stick_breaking(rng.uniform(size=n))
        assert f.size == n + 1
        assert np.all(f >= 0)
        assert f.sum() == pytest.approx(1.)
    np.testing.assert_allclose(_stick_breaking([1 / 3, 1 / 2]), [1 / 3, 1 / 3, 1 / 3])


def test_fit_depth_bottom_sum_to_one(model, iops):
    a, bb = iops
    bottom = sw.load_bottom(wl=wl)
    em = bottom.reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri', 'Brown mud']).values
    true_f = np.array([0.5, 0.2, 0.3])
    Rrs = model.Rrs(a.values, bb.values, true_f @ em, 2.)
    res = model.fit_depth_bottom(Rrs, a, bb, em, sum_to_one=True)
    assert res['fractions'].sum() == pytest.approx(1.)
    assert res['depth'] == pytest.approx(2., rel=1e-3)
    np.testing.assert_allclose(res['fractions'], true_f, atol=1e-3)


def test_iop_model():
    a, bb = sw.iop_model(wl, chl=2., ag440=0.1, bbp550=0.01, Y=1.5, salinity=35)
    aw, bbw = sw.water_iops(wl, salinity=35)
    a_nw = 2. * sw.phyto_absorption(wl) + 0.1 * np.exp(-0.015 * (wl - 440))
    np.testing.assert_allclose(a - aw, a_nw)
    np.testing.assert_allclose(bb - bbw, 0.01 * (550 / wl) ** 1.5)
    assert np.all(sw.phyto_absorption(wl) > 0)


@pytest.mark.parametrize('sum_to_one', [False, True])
def test_fit_iops_depth_bottom(model, sum_to_one):
    bottom = sw.load_bottom(wl=wl)
    em = bottom.reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri']).values
    true_f = np.array([0.6, 0.4])
    a, bb = sw.iop_model(wl, chl=2., ag440=0.2, bbp550=0.02, Twater=model.Twater, salinity=model.salinity)
    Rrs = model.Rrs(a.values, bb.values, true_f @ em, 1.5)
    res = model.fit_iops_depth_bottom(Rrs, wl, em, sum_to_one=sum_to_one)
    assert res['chl'] == pytest.approx(2., rel=1e-2)
    assert res['ag440'] == pytest.approx(0.2, rel=1e-2)
    assert res['bbp550'] == pytest.approx(0.02, rel=1e-2)
    assert res['depth'] == pytest.approx(1.5, rel=1e-2)
    np.testing.assert_allclose(res['fractions'], true_f, atol=1e-2)
    np.testing.assert_allclose(res['Rrs'], Rrs, rtol=1e-4)


def test_stick_breaking_jac():
    from scipy.optimize import approx_fprime
    from shallowat.model import _stick_breaking, _stick_breaking_jac
    rng = np.random.default_rng(1)
    for v in (rng.uniform(size=1), rng.uniform(size=3), np.array([0.3, 1., 0.5]), np.array([0., 0.4])):
        J = _stick_breaking_jac(v)
        J_fd = np.array([approx_fprime(v, lambda x, i=i: _stick_breaking(x)[i], 1e-7) for i in range(v.size + 1)])
        np.testing.assert_allclose(J, J_fd, atol=1e-6)


@pytest.mark.parametrize('sum_to_one', [False, True])
def test_fit_depth_bottom_jacobian(model, iops, sum_to_one):
    # analytic Jacobian of the residuals == finite differences of the forward model
    from shallowat.model import _BottomMixture
    a, bb = iops
    em = sw.load_bottom(wl=wl).reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri',
                                                     'Brown mud']).values
    Rrs = model.Rrs(a.values, bb.values, np.array([0.5, 0.2, 0.3]) @ em, 2.) * (1 + 0.02 * np.sin(wl / 9))
    sigma = 1e-4 * (1 + wl / 800)
    res = model.fit_depth_bottom(Rrs, a, bb, em, sigma=sigma, sum_to_one=sum_to_one)
    mix = _BottomMixture(em, sum_to_one)
    x = res['result'].x
    J_fd = np.empty((wl.size, x.size))
    for k in range(x.size):
        h = np.zeros_like(x)
        h[k] = 1e-6
        f = [model.Rrs(a.values, bb.values, mix.reflectance(y[1:]), y[0]) / sigma for y in (x + h, x - h)]
        J_fd[:, k] = (f[0] - f[1]) / 2e-6
    np.testing.assert_allclose(res['result'].jac, J_fd, rtol=1e-5, atol=1e-6 * np.abs(J_fd).max())


def test_deep_water_rmse_interpolation():
    # fast interpolator of the fit error == xarray interpolation of the LUT
    from invRrs.solver import load_lut, LUT_BB_A_FILE
    for level in (0, 1):
        rmse = load_lut(LUT_BB_A_FILE).sel(level=level).squeeze().rmse.sel(model='grow_pow')
        deep = sw.DeepWater(level=level)
        for sza, vza, azi in [(0, 0, 0), (33.3, 17.1, 97.), (80, 62.3, 180)]:
            deep.set_coef(sza=sza, vza=vza, azi=azi)
            assert deep.rmse == pytest.approx(float(rmse.interp(sza=sza, vza=vza, azi=azi)), rel=1e-12)


def test_set_geometry_matches_new_model():
    m = sw.ShallowWater(sza=30, vza=10)
    m.set_geometry(50, 20, 60)
    ref = sw.ShallowWater(sza=50, vza=20, azi=60)
    np.testing.assert_array_equal(m.deep.B, ref.deep.B)
    assert (m.deep.rmse, m.mu_s, m.mu_v) == (ref.deep.rmse, ref.mu_s, ref.mu_v)


def test_pure_water_cached():
    # pure water tables read once and shared; results identical to a fresh invRrs iopw
    from invRrs.data.auxdata import iopw
    from shallowat.model import _iopw
    a1, _ = sw.water_iops(wl, Twater=12, salinity=30)
    a2, bb2 = sw.water_iops(wl + 1, Twater=25, salinity=0)
    assert _iopw.cache_info().currsize == 1
    aw, bbw = iopw().get_iopw(wl + 1, Twater=25, Salinity=0)
    np.testing.assert_array_equal(a2, aw)
    np.testing.assert_array_equal(bb2, bbw)
    assert not np.allclose(a1.values, a2.values)
