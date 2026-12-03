import numpy as np
import pytest
import xarray as xr

import GRSshallowat as sw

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
    from invRrs.forward import load_lut, LUT_BB_A_FILE
    a, bb = iops
    deep = sw.DeepWater(sza=30, vza=0, azi=0, level=1, model='grow_pow')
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
    Rrs = model.Rrs(a.values, bb.values, 0.7 * em[0] + 0.3 * em[1], 3., wl=wl)
    res = model.fit_depth_bottom(Rrs, a, bb, em)
    assert res['depth'] == pytest.approx(3., rel=1e-3)
    np.testing.assert_allclose(res['fractions'], [0.7, 0.3], atol=1e-3)


def test_smooth_spectra_preserves_band_and_removes_noise():
    from GRSshallowat.bottom import smooth_spectra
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
    from GRSshallowat.model import _stick_breaking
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
    Rrs = model.Rrs(a.values, bb.values, true_f @ em, 2., wl=wl)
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
    Rrs = model.Rrs(a.values, bb.values, true_f @ em, 1.5, wl=wl)
    res = model.fit_iops_depth_bottom(Rrs, wl, em, sum_to_one=sum_to_one)
    assert res['chl'] == pytest.approx(2., rel=1e-2)
    assert res['ag440'] == pytest.approx(0.2, rel=1e-2)
    assert res['bbp550'] == pytest.approx(0.02, rel=1e-2)
    assert res['depth'] == pytest.approx(1.5, rel=1e-2)
    np.testing.assert_allclose(res['fractions'], true_f, atol=1e-2)
    np.testing.assert_allclose(res['Rrs'], Rrs, rtol=1e-4)


def test_stick_breaking_jac():
    from scipy.optimize import approx_fprime
    from GRSshallowat.model import _stick_breaking, _stick_breaking_jac
    rng = np.random.default_rng(1)
    for v in (rng.uniform(size=1), rng.uniform(size=3), np.array([0.3, 1., 0.5]), np.array([0., 0.4])):
        J = _stick_breaking_jac(v)
        J_fd = np.array([approx_fprime(v, lambda x, i=i: _stick_breaking(x)[i], 1e-7) for i in range(v.size + 1)])
        np.testing.assert_allclose(J, J_fd, atol=1e-6)


@pytest.mark.parametrize('sum_to_one', [False, True])
def test_fit_depth_bottom_jacobian(model, iops, sum_to_one):
    # analytic Jacobian of the residuals == finite differences of the forward model
    from GRSshallowat.model import _BottomMixture
    a, bb = iops
    em = sw.load_bottom(wl=wl).reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri',
                                                     'Brown mud']).values
    Rrs = model.Rrs(a.values, bb.values, np.array([0.5, 0.2, 0.3]) @ em, 2., wl=wl) * (1 + 0.02 * np.sin(wl / 9))
    sigma = 1e-4 * (1 + wl / 800)
    res = model.fit_depth_bottom(Rrs, a, bb, em, sigma=sigma, sum_to_one=sum_to_one)
    mix = _BottomMixture(em, sum_to_one)
    x = res['result'].x
    J_fd = np.empty((wl.size, x.size))
    for k in range(x.size):
        h = np.zeros_like(x)
        h[k] = 1e-6
        f = [model.Rrs(a.values, bb.values, mix.reflectance(y[1:]), y[0], wl=wl) / sigma for y in (x + h, x - h)]
        J_fd[:, k] = (f[0] - f[1]) / 2e-6
    np.testing.assert_allclose(res['result'].jac, J_fd, rtol=1e-5, atol=1e-6 * np.abs(J_fd).max())


def test_deep_water_rmse_interpolation():
    # fast interpolator of the fit error == xarray interpolation of the LUT
    from invRrs.forward import load_lut, LUT_BB_A_FILE
    for level in (0, 1):
        rmse = load_lut(LUT_BB_A_FILE).sel(level=level).squeeze().rmse.sel(model='grow_pow')
        deep = sw.DeepWater(level=level, model='grow_pow')
        for sza, vza, azi in [(0, 0, 0), (33.3, 17.1, 97.), (80, 62.3, 180)]:
            deep.set_coef(sza=sza, vza=vza, azi=azi)
            # the coefficients of level 0 are tabulated against the viewing angle in water
            vza_lut = sw.theta_air2water(vza, 1.34) if level == 0 else vza
            assert deep.rmse == pytest.approx(float(rmse.interp(sza=sza, vza=vza_lut, azi=azi)), rel=1e-12)


def test_deep_water_level0_refracted_vza():
    from invRrs.forward import load_lut, LUT_BB_A_FILE
    lut = load_lut(LUT_BB_A_FILE).sel(level=0, model='grow_pow').squeeze()
    deep = sw.DeepWater(sza=30, vza=40, azi=90, level=0, nw=1.34, model='grow_pow')
    g = lut[['g1', 'g2', 'g3']].interp(sza=30, vza=sw.theta_air2water(40, 1.34), azi=90)
    np.testing.assert_allclose(deep.B, [float(g.g1), float(g.g2), float(g.g3)], rtol=1e-12)
    # level 1: viewing angle in air
    deep1 = sw.DeepWater(sza=30, vza=40, azi=90, level=1, model='grow_pow')
    g1 = load_lut(LUT_BB_A_FILE).sel(level=1, model='grow_pow').squeeze()[['g1']].interp(sza=30, vza=40, azi=90)
    assert deep1.B[0] == pytest.approx(float(g1.g1), rel=1e-12)


@pytest.mark.parametrize('level', [0, 1])
def test_deep_water_ed_models(iops, level):
    from invRrs.forward import load_lut, LUT_ED_FD_FILE
    a, bb = iops
    lut = load_lut(LUT_ED_FD_FILE)
    vza_lut = 0.
    for name in ('poly2_fd', 'grow_pow_k_fd'):
        deep = sw.DeepWater(sza=30, vza=0, azi=0, level=level, model=name)
        g = lut.sel(level=level, model=name, sza=30, vza=vza_lut, azi=0)
        # diffuse fraction: table of invRrs at the sun zenith angle (nodes at 440 and 560 nm)
        fd = lut.fd.sel(sza=30)
        np.testing.assert_allclose(deep.diffuse_fraction([440., 560.]), fd.sel(wl_fd=[440., 560.]), rtol=1e-12)
        fd_wl = deep.diffuse_fraction(wl)
        if name == 'poly2_fd':
            u = bb / (a + bb)
            F = float(g.g1) * u + float(g.g2) * u ** 2
        else:
            x = (bb / a) ** float(g.g3)
            F = float(g.g1) * x / (float(g.g2) + x)
        ref = F * (1 + float(g.c) * fd_wl)
        out = deep(a, bb)  # wavelengths from the wl coordinate
        assert out.dims == ('wl',)
        np.testing.assert_allclose(out, ref, rtol=1e-12)
        # numpy inputs with the wavelengths
        np.testing.assert_allclose(deep(a.values, bb.values, wl=wl), ref.values, rtol=1e-12)
        assert deep.rmse == pytest.approx(float(g.rmse), rel=1e-12)
        with pytest.raises(ValueError):
            deep(a.values, bb.values)
    # user diffuse fraction
    deep = sw.DeepWater(sza=30, vza=0, azi=0, level=level, model='poly2_fd', fd=0.)
    g = lut.sel(level=level, model='poly2_fd', sza=30, vza=0, azi=0)
    u = bb / (a + bb)
    np.testing.assert_allclose(deep(a, bb), float(g.g1) * u + float(g.g2) * u ** 2, rtol=1e-12)


@pytest.mark.parametrize('level', [0, 1])
@pytest.mark.parametrize('name, iop_var', [('grow_pow', 'bb_a'), ('poly2_fd', 'bssa'), ('grow_pow_k_fd', 'bb_a')])
def test_deep_water_matches_invRrs_forward(iops, name, iop_var, level):
    # same reflectance as the forward model of invRrs >= 1.4 (relationship x illumination term),
    # with the viewing angle in air refracted for level 0; without the water term that invRrs >= 1.6 adds by
    # default to poly2_fd above the surface (relationship of the article, as DeepWater)
    from invRrs.forward import ForwardModel
    a, bb = iops
    star = xr.DataArray(np.full(wl.shape, 0.02), coords={'wl': wl}, dims='wl')
    fm = ForwardModel(star, star, sza=30, level=level, model=name, iop_var=iop_var, wl_=wl, water_term=False)
    fm.set_coef(sza=30, vza=25, azi=90, vza_air=True)
    a_sed = 0.3 * a.values
    ref = fm._relation_np(a.values, bb.values, a_sed=a_sed) * fm._fd_factor
    deep = sw.DeepWater(sza=30, vza=25, azi=90, level=level, model=name)
    out = deep(a.values, bb.values, wl=wl, a_sed=a_sed if name == 'grow_pow_k_fd' else 0.)
    np.testing.assert_allclose(out, ref, rtol=1e-12)


def test_deep_water_grow_pow_k_sediment(iops):
    a, bb = iops
    deep = sw.DeepWater(sza=30, vza=0, azi=0, model='grow_pow_k_fd')
    # x_k = bb / (a + k a_sed): for the same total absorption, absorbing minerals lower the reflectance
    # k of the invRrs LUT (0.136 before the refit on 5 n_i of invRrs 3d987e7, 0.145 after)
    assert deep.k_sed == pytest.approx(float(deep.lut_coef.attrs['k_sed']))
    assert 0.1 < deep.k_sed < 0.2
    assert np.all(deep(a, bb, a_sed=0.5 * a) < deep(a, bb))


def test_shallow_water_ed_model(iops):
    a, bb = iops
    m = sw.ShallowWater(sza=30, vza=10, model='poly2_fd')
    rho = np.full(wl.shape, 0.3)
    np.testing.assert_allclose(m.Rrs(a, bb, rho, 1e4), m.Rrs_deep(a, bb), rtol=1e-10)
    # numpy IOPs with the wavelengths: same as the DataArray inputs
    np.testing.assert_allclose(m.Rrs(a.values, bb.values, rho, 2., wl=wl), m.Rrs(a, bb, rho, 2., wl=wl), rtol=1e-12)
    # fit of the depth and bottom on a simulated spectrum
    em = sw.load_bottom(wl=wl).reflectance.isel(name=[0, 5]).values
    Rrs = m.Rrs(a.values, bb.values, 0.7 * em[0] + 0.3 * em[1], 3., wl=wl)
    res = m.fit_depth_bottom(Rrs, a.values, bb.values, em, sum_to_one=True, wl=wl)
    assert res['depth'] == pytest.approx(3., rel=1e-3)
    np.testing.assert_allclose(res['fractions'], [0.7, 0.3], atol=1e-3)
    res = m.fit_iops_depth_bottom(Rrs, wl, em, sum_to_one=True)
    assert res['result'].success


def test_deep_water_model_errors():
    with pytest.raises(ValueError):
        sw.DeepWater(model='poly2')


def test_set_geometry_matches_new_model():
    m = sw.ShallowWater(sza=30, vza=10)
    m.set_geometry(50, 20, 60)
    ref = sw.ShallowWater(sza=50, vza=20, azi=60)
    np.testing.assert_array_equal(m.deep.B, ref.deep.B)
    assert (m.deep.rmse, m.mu_s, m.mu_v) == (ref.deep.rmse, ref.mu_s, ref.mu_v)


def test_pure_water_cached():
    # pure water tables read once and shared; results identical to a fresh invRrs iopw
    from invRrs.data.auxdata import iopw
    from GRSshallowat.model import _iopw
    a1, _ = sw.water_iops(wl, Twater=12, salinity=30)
    a2, bb2 = sw.water_iops(wl + 1, Twater=25, salinity=0)
    assert _iopw.cache_info().currsize == 1
    aw, bbw = iopw().get_iopw(wl + 1, Twater=25, Salinity=0)
    np.testing.assert_array_equal(a2, aw)
    np.testing.assert_array_equal(bb2, bbw)
    assert not np.allclose(a1.values, a2.values)


def test_transfer_coefficients():
    from GRSshallowat.model import TRANSFER_OSOAA_SZA, TRANSFER_OSOAA_VZA, TRANSFER_OSOAA_ETA, TRANSFER_OSOAA_GAMMA
    # values of the table at its nodes
    for i, sza in enumerate(TRANSFER_OSOAA_SZA):
        for j, vza in enumerate(TRANSFER_OSOAA_VZA):
            assert sw.transfer_coefficients(sza, vza) == pytest.approx(
                (TRANSFER_OSOAA_ETA[i, j], TRANSFER_OSOAA_GAMMA[i, j]), rel=1e-12)
    # bilinear interpolation between the nodes, broadcast arrays
    eta, gamma = sw.transfer_coefficients(np.array([25., 65.]), 35.)
    E, G = TRANSFER_OSOAA_ETA, TRANSFER_OSOAA_GAMMA
    np.testing.assert_allclose(eta, [E[2:4, 3:5].mean(), E[6:8, 3:5].mean()], rtol=1e-12)
    np.testing.assert_allclose(gamma, [G[2:4, 3:5].mean(), G[6:8, 3:5].mean()], rtol=1e-12)
    # eta decreases with both angles
    assert sw.transfer_coefficients(30., 60.)[0] < sw.transfer_coefficients(30., 0.)[0]
    assert sw.transfer_coefficients(70., 0.)[0] < sw.transfer_coefficients(30., 0.)[0]
    with pytest.raises(ValueError):
        sw.transfer_coefficients(85., 10.)
    with pytest.raises(ValueError):
        sw.transfer_coefficients(30., 62.)


def test_transfer_geometry():
    rrs = np.linspace(0.001, 0.08, 20)
    # default: Lee et al. (2002), unchanged
    np.testing.assert_allclose(sw.rrs2Rrs(rrs), 0.52 * rrs / (1 - 1.7 * rrs), rtol=1e-12)
    eta, gamma = sw.transfer_coefficients(70., 40.)
    np.testing.assert_allclose(sw.rrs2Rrs(rrs, sza=70., vza=40.), eta * rrs / (1 - gamma * rrs), rtol=1e-12)
    np.testing.assert_allclose(sw.Rrs2rrs(sw.rrs2Rrs(rrs, sza=70., vza=40.), sza=70., vza=40.), rrs, rtol=1e-12)
    # angles as DataArrays: broadcast with their coordinates
    sza = xr.DataArray([10., 70.], dims='sza', coords={'sza': [10., 70.]})
    vza = xr.DataArray([0., 40.], dims='vza', coords={'vza': [0., 40.]})
    out = sw.rrs2Rrs(xr.DataArray(rrs, dims='i'), sza=sza, vza=vza)
    assert set(out.dims) == {'i', 'sza', 'vza'}
    np.testing.assert_allclose(out.sel(sza=70., vza=40.).transpose('i'), sw.rrs2Rrs(rrs, sza=70., vza=40.), rtol=1e-12)
    out = sw.rrs2Rrs(xr.DataArray(rrs, dims='i'), sza=sza, vza=40.)
    np.testing.assert_allclose(out.sel(sza=70.).transpose('i'), sw.rrs2Rrs(rrs, sza=70., vza=40.), rtol=1e-12)
    with pytest.raises(ValueError):
        sw.rrs2Rrs(rrs, eta=0.5, sza=30., vza=10.)
    with pytest.raises(ValueError):
        sw.rrs2Rrs(rrs, sza=30.)


def test_shallow_water_transfer_osoaa(iops):
    a, bb = iops
    rho = np.full(wl.shape, 0.3)
    m = sw.ShallowWater(sza=60, vza=45, transfer='osoaa')  # default, explicit
    assert (m.eta, m.gamma) == pytest.approx(sw.transfer_coefficients(60., 45.))
    rrs = m.rrs(a, bb, rho, 2.)
    np.testing.assert_allclose(m.Rrs(a, bb, rho, 2.), sw.rrs2Rrs(rrs, sza=60., vza=45.), rtol=1e-12)
    # level 1: still tends to the invRrs reflectance for large depths
    np.testing.assert_allclose(m.Rrs(a, bb, rho, 1e4), m.deep(a, bb), rtol=1e-10)
    # coefficients follow the geometry
    m.set_geometry(sza=30, vza=10)
    assert (m.eta, m.gamma) == pytest.approx(sw.transfer_coefficients(30., 10.))
    # fit with the analytic Jacobian of the transfer
    em = sw.load_bottom(wl=wl).reflectance.isel(name=[0, 5]).values
    Rrs = m.Rrs(a.values, bb.values, 0.6 * em[0] + 0.4 * em[1], 4., wl=wl)
    res = m.fit_depth_bottom(Rrs, a.values, bb.values, em, sum_to_one=True, wl=wl)
    assert res['depth'] == pytest.approx(4., rel=1e-4)
    # default: OSOAA; constants with transfer='lee2002' or eta/gamma given
    d = sw.ShallowWater(sza=60, vza=45)
    assert d.transfer == 'osoaa' and (d.eta, d.gamma) == sw.transfer_coefficients(60., 45.)
    assert isinstance(d.eta, float) and isinstance(d.gamma, float)
    assert (sw.ShallowWater(transfer='lee2002').eta, sw.ShallowWater(transfer='lee2002').gamma) == (0.52, 1.7)
    c = sw.ShallowWater(eta=0.5)
    assert (c.transfer, c.eta, c.gamma) == ('lee2002', 0.5, 1.7)
    c.set_geometry(sza=60, vza=45)
    assert (c.eta, c.gamma) == (0.5, 1.7)
    # vza 60-62.4 deg (invRrs table): coefficients at 60 deg
    assert (sw.ShallowWater(sza=30, vza=62).eta, sw.ShallowWater(sza=30, vza=62).gamma) == \
        pytest.approx(sw.transfer_coefficients(30., 60.))
    # inconsistent arguments
    with pytest.raises(ValueError):
        sw.ShallowWater(transfer='osoaa', eta=0.5)
    with pytest.raises(ValueError):
        sw.ShallowWater(transfer='hydrolight')


def test_phyto_absorption_b98():
    w = np.array([380., 440., 550., 675., 750.])
    a1, a17 = sw.phyto_absorption(w, 'B98', chl=1.), sw.phyto_absorption(w, 'B98', chl=17.)
    # Bricaud et al. (1998): a*(440) about 0.038 at Chl 1 and 0.013 at Chl 17 (package effect)
    assert a1[1] == pytest.approx(0.038, rel=0.1) and a17[1] == pytest.approx(0.013, rel=0.15)
    assert np.all(np.isfinite(a1)) and np.all(a1 > 0)
    # iop_model: a_phy = A Chl^E
    a, _ = sw.iop_model(w, chl=5., ag440=0., bbp550=0., species='B98')
    aw, _ = sw.water_iops(w, a_nw=0., bb_p=0.)
    np.testing.assert_allclose(a.values - aw.values, 5. * sw.phyto_absorption(w, 'B98', chl=5.), rtol=1e-9, atol=1e-12)


def test_fit_iops_depth_bottom_b98(model):
    em = sw.load_bottom(wl=wl).reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri']).values
    a, bb = sw.iop_model(wl, chl=0.5, ag440=0.05, bbp550=0.005, species='B98', salinity=model.salinity,
                         Twater=model.Twater)
    Rrs = np.where(wl <= 750, model.Rrs(a, bb, 0.6 * em[0] + 0.4 * em[1], 3.), np.nan)
    res = model.fit_iops_depth_bottom(Rrs, wl, em, species='B98', depth_init=5.)
    assert res['depth'] == pytest.approx(3., rel=0.02)
    assert res['chl'] == pytest.approx(0.5, rel=0.1)


def test_deep_water_rmse_rel():
    assert 0.03 < sw.DeepWater(model='poly2_fd').rmse_rel < 0.15
    assert np.isnan(sw.DeepWater(model='grow_pow').rmse_rel)
