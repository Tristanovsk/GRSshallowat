import os

import numpy as np
import pytest

import GRSshallowat as sw
from GRSshallowat import osoaa2026 as F

WL = np.arange(400., 801., 10.)
#: tables of the OSOAA runs of the fit (workstation of the study); the test against them is skipped elsewhere
OSOAA_TABLES = '/data/vrtc/lut/research/shallow_water/tables/'


def _iops(chl=2., ag440=0.2, bbp550=0.02):
    return sw.iop_model(WL, chl=chl, ag440=ag440, bbp550=bbp550)


def test_coefficients_set():
    assert F.F4_COEF.shape == (10,) and np.all(np.isfinite(F.F4_COEF))
    assert 0 <= F.W_GLORY <= 1 and 0 <= F.SED_SHARE <= 1 and F.PROVENANCE
    t = F.chi_tables()
    assert t['psi'][0] <= 90 and t['psi'][-1] == 180 and np.all(t['chi_phy'] > 0) and np.all(t['chi_sed'] > 0)


def test_f0_below():
    # no sky: no diffuse light below; all sky: all diffuse; the direct beam is transmitted better than the sky
    assert F.f0_below(0., 30.) == 0 and F.f0_below(1., 30.) == pytest.approx(1.)
    assert F.f0_below(0.2, 30.) < 0.2


def test_column_tends_to_deep_and_single_scattering():
    m = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026')
    a, bb = _iops()
    rho = np.full(WL.shape, 0.2)
    deep = m.rrs_deep(a, bb, wl=WL)
    col, bot = m.rrs_components(a, bb, rho, 200., wl=WL, chl=2.)
    np.testing.assert_allclose(col, deep, rtol=1e-10)
    assert np.all(bot < 1e-12)
    np.testing.assert_allclose(m.Rrs(a, bb, rho, 200., wl=WL, chl=2.), m.Rrs_deep(a, bb, wl=WL), rtol=1e-8)
    # slope of the column at H = 0: the single scattering
    h = 1e-5
    b, s, f0 = m.scattering(a, bb, WL, chl=2.)
    col = m.rrs_components(a, bb, rho, h, wl=WL, chl=2.)[0]
    np.testing.assert_allclose(col / h, s, rtol=1e-3)
    # bottom term at H = 0: rho/pi
    np.testing.assert_allclose(m.rrs_components(a, bb, rho, 0., wl=WL, chl=2.)[1], rho / np.pi, rtol=1e-12)


def test_transfer_eued():
    # same deep limit as 'osoaa'; over a bright shallow bottom, the bottom flux reflected back by the surface
    # lowers Rrs (the 'osoaa' transfer overestimates it by 3-8 % for albedos 0.25-0.6)
    a, bb = _iops(0.5, 0.05, 0.005)
    rho = np.full(WL.shape, 0.5)
    m = {t: sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', transfer=t,
                            sed_share=F.SED_SHARE) for t in ('osoaa', 'osoaa_eued')}
    np.testing.assert_allclose(m['osoaa_eued'].Rrs_deep(a, bb, wl=WL), m['osoaa'].Rrs_deep(a, bb, wl=WL))
    np.testing.assert_allclose(m['osoaa_eued'].Rrs(a, bb, rho, 300., wl=WL), m['osoaa'].Rrs_deep(a, bb, wl=WL),
                               rtol=1e-8)
    r = m['osoaa_eued'].Rrs(a, bb, rho, 0.5, wl=WL) / m['osoaa'].Rrs(a, bb, rho, 0.5, wl=WL)
    assert np.all(r < 1) and np.all(r[WL < 550] > 0.9)


def test_sed_share():
    # the share sets b and the single scattering; without bottom it changes the thin columns, not the deep limit
    a, bb = _iops(0.5, 0.05, 0.02)
    rho = np.zeros(WL.shape)
    m = {s: sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', sed_share=s) for s in (0., 1.)}
    thin = [m[s].Rrs(a, bb, rho, 0.5, wl=WL) for s in (0., 1.)]
    assert np.all(np.abs(thin[1] / thin[0] - 1) > 0.01)
    np.testing.assert_allclose(m[0.].Rrs(a, bb, rho, 300., wl=WL), m[1.].Rrs(a, bb, rho, 300., wl=WL), rtol=1e-8)
    with pytest.raises(ValueError, match='sed_share'):
        sw.ShallowWater(shallow='osoaa2026', sed_share=1.5)


def test_sed_share_chl():
    # share from Chl-a: the OSOAA phytoplankton bbp(550), the rest mineral; same model as that fixed share
    assert F.phy_bbp550(1.) == pytest.approx(F.PHY_BBP550[0])
    assert F.share_from_chl(1., F.PHY_BBP550[0]) == pytest.approx(0.)
    assert F.share_from_chl(100., 0.001) == 0. and F.share_from_chl(0., 0.01) == 1.
    a, bb = _iops(2., 0.1, 0.02)
    rho = 0.2 * np.ones(WL.shape)
    m = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', sed_share='chl')
    s = float(F.share_from_chl(2., 0.02))
    fixed = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', sed_share=s)
    np.testing.assert_allclose(m.Rrs(a, bb, rho, 1.5, wl=WL, chl=2.), fixed.Rrs(a, bb, rho, 1.5, wl=WL), rtol=1e-10)
    assert m.particle_share(bb, WL, chl=2.).item() == pytest.approx(s, rel=1e-10)
    with pytest.raises(ValueError, match='needs chl'):
        m.Rrs(a, bb, rho, 1.5, wl=WL)
    # the default share is tied to Chl-a
    default = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026')
    assert default.sed_share == 'chl'
    np.testing.assert_allclose(default.Rrs(a, bb, rho, 1.5, wl=WL, chl=2.), m.Rrs(a, bb, rho, 1.5, wl=WL, chl=2.))
    with pytest.raises(ValueError, match='needs chl'):
        default.Rrs(a, bb, rho, 1.5, wl=WL)
    with pytest.raises(ValueError, match='sed_share'):
        sw.ShallowWater(shallow='osoaa2026', sed_share='phy')


def test_minnaert_factor():
    # Lambertian: 1; dark k < 1 bottoms seen from above at high sun reflect less (mu^(k-1) > 1 for mu < 1 ...)
    assert np.all(F.minnaert_factor(1., np.ones(3), 2., 0.2, 0.9, 0.95) == 1)
    # deep in a turbid column, all light diffuse: M -> (k + 1)^2/4 (2/(k + 1))^2 = 1
    assert F.minnaert_factor(0.7, 50., 10., 0.2, 0.9, 0.95) == pytest.approx(1., abs=1e-6)
    m = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', minnaert_k=1.4, sed_share=F.SED_SHARE)
    a, bb = _iops()
    rho = np.full(WL.shape, 0.2)
    lam = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', sed_share=F.SED_SHARE)
    assert np.all(m.rrs_components(a, bb, rho, 1., wl=WL)[1] != lam.rrs_components(a, bb, rho, 1., wl=WL)[1])
    with pytest.raises(ValueError, match='Minnaert'):
        sw.ShallowWater(minnaert_k=0.7)


def test_options_errors():
    with pytest.raises(ValueError, match='shallow'):
        sw.ShallowWater(shallow='lee1998')
    with pytest.raises(ValueError, match='wavelengths'):
        sw.ShallowWater(shallow='osoaa2026').rrs(0.1, 0.01, 0.2, 1.)
    with pytest.raises(ValueError, match='attenuation'):
        sw.ShallowWater(shallow='osoaa2026').attenuation(0.1, 0.01)


def test_fit_depth_bottom_osoaa2026():
    m = sw.ShallowWater(sza=30., vza=10., azi=120., shallow='osoaa2026', transfer='osoaa_eued')
    a, bb = _iops()
    em = sw.load_bottom(wl=WL).reflectance.sel(name=['Average White Sand', 'Average Zostera muelleri']).values
    R = m.Rrs(a, bb, 0.7 * em[0] + 0.3 * em[1], 2.2, wl=WL, chl=2.)
    fit = m.fit_depth_bottom(R, a, bb, em, sum_to_one=True, wl=WL, chl=2.)
    # numerical Jacobian of scipy for this form
    assert fit['depth'] == pytest.approx(2.2, rel=1e-3)
    np.testing.assert_allclose(fit['fractions'], [0.7, 0.3], atol=1e-3)


@pytest.mark.skipif(not os.path.exists(OSOAA_TABLES + 's1_a.parquet'), reason='OSOAA tables of the fit')
def test_against_osoaa():
    # the form with b and S0 from b_bp (share of the mineral particles of each water) reproduces OSOAA (stage a:
    # Chl 0.2-10, mineral particles, CDOM 0.1, albedo 0 and 0.25) within the errors of the fit (2-5 %, 1.6-1.9 %),
    # with the r_inf of OSOAA
    import pandas as pd
    K = ['chl', 'sed', 'ys', 'wl', 'sza', 'vza', 'azi']
    d = pd.read_parquet(OSOAA_TABLES + 's1_a.parquet', columns=K + [
        'vza_w', 'depth', 'alb', 'rrs', 'a', 'bb', 'bbw', 'Edir0m', 'Ed0m', 'b_sed', 'bbr_sed'])
    rinf = d[d.depth >= 100].groupby(K).rrs.first().rename('rinf')
    d = d[(d.depth < 20) & (d.vza <= 40) & (d.sza <= 60)].join(rinf, on=K).sample(4000, random_state=0)
    err = []
    for r in d.itertuples():
        mu_w = np.sqrt(1 - (np.sin(np.radians(r.sza)) / 1.34) ** 2)
        mu_v = np.cos(np.radians(r.vza_w))
        f0 = 1 - r.Edir0m / r.Ed0m
        bbp = r.bb - r.bbw
        share = min(1., np.nan_to_num(r.b_sed * r.bbr_sed) / bbp)
        s_w, s_p = F.ss_slope_coefficients(mu_w, mu_v, r.azi, f0, r.wl, share=share)
        b = 2 * r.bbw + bbp * F.particle_b_per_bbp(r.wl, share)
        s = 2 * r.bbw * s_w + bbp * s_p
        col, Td, Tu = F.f4_terms(r.a, r.bb, b, s, r.rinf, r.depth + 0.01, f0, mu_w, mu_v)
        err.append((col + r.alb / np.pi * Td * Tu) / r.rrs - 1)
    e = 100 * np.array(err)
    alb = d.alb.values
    ok = d.rrs.values > 1e-4
    for a0, tol in ((0., 6.), (0.25, 3.)):
        m = ok & (alb == a0)
        assert np.sqrt(np.mean(e[m] ** 2)) < tol, a0


def test_pure_water_bb_kept_per_grid():
    m = sw.ShallowWater(shallow='osoaa2026')
    ref = np.asarray(sw.model._pure_water(WL, m.Twater, m.salinity)[1], dtype=float)
    bbw = m.pure_water_bb(WL)
    np.testing.assert_array_equal(bbw, ref)
    assert m.pure_water_bb(WL.copy()) is bbw              # same grid: no new interpolation
    assert not bbw.flags.writeable
    assert m.pure_water_bb(WL[::2]).shape == WL[::2].shape
    m.Twater, m.salinity = 10., 0.                         # the key follows the water
    np.testing.assert_array_equal(m.pure_water_bb(WL),
                                  np.asarray(sw.model._pure_water(WL, 10., 0.)[1], dtype=float))
