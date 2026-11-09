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
    for g in sw.G_COEFS:
        u = np.linspace(0.01, 0.5, 20)
        np.testing.assert_allclose(sw.rrs_to_u(sw.u_to_rrs(u, g), g), u)


def test_unknown_g():
    with pytest.raises(ValueError):
        sw.u_to_rrs(0.1, 'foo')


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
