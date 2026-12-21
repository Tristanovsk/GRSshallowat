"""Near infrared (750-880 nm): IOPs defined, retrieval with and without these bands, band selection."""
import numpy as np
import pytest
import xarray as xr

import GRSshallowat as sw
from GRSshallowat import image

NAMES = ['Average White Sand', 'Average Zostera muelleri']


@pytest.mark.parametrize('species', ['Bricaud1995', 'Ciotti2002_Sf03', 'B98'])
def test_phyto_absorption_nir(species):
    wl = np.arange(780., 901., 5.)
    a = sw.phyto_absorption(wl, species, chl=5.)
    assert np.all(np.isfinite(a)) and np.all(a >= 0) and np.all(a < 1e-6)
    assert np.all(a[wl > 800] == 0)
    assert np.isnan(sw.phyto_absorption([300.], 'Bricaud1995')).all()  # still undefined below the datasets


def test_forward_nir_finite_and_visible_unchanged():
    wl = np.arange(400., 881., 10.)
    a, bb = sw.iop_model(wl, chl=2., ag440=0.1, bbp550=0.01)
    vis = wl <= 800
    a_v, bb_v = sw.iop_model(wl[vis], chl=2., ag440=0.1, bbp550=0.01)
    np.testing.assert_array_equal(a.values[vis], a_v.values)
    rho = sw.load_bottom(wl=wl).reflectance.sel(name=NAMES[0])
    R = sw.ShallowWater(sza=30).Rrs(a, bb, rho, 0.5).values
    assert np.all(np.isfinite(R)) and np.all(R > 0)


#: hyperspectral bands up to 880 nm without the O2-A band, and the S2 bands with the NIR ones
NIR_BANDS = [image.Bands(np.r_[np.arange(430., 751., 10.), np.arange(780., 881., 10.)], 8.),
             image.Bands.from_srf(image.load_srf('S2B'), bands=list(image.S2_SHALLOW_BANDS + image.S2_NIR_BANDS))]
#: shallow-water form fitted on OSOAA (0.7.0), with both surface transfers and both ways of setting the share
OSOAA2026 = [dict(shallow='osoaa2026', sed_share=0.85),
             dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share=0.85),
             dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share='chl')]


@pytest.mark.parametrize('kw', OSOAA2026[:2])
def test_forward_nir_osoaa2026(kw):
    wl = np.arange(400., 881., 10.)
    a, bb = sw.iop_model(wl, chl=2., ag440=0.1, bbp550=0.01)
    rho = sw.load_bottom(wl=wl).reflectance.sel(name=NAMES[0])
    R = sw.ShallowWater(sza=30, **kw).Rrs(a, bb, rho, 0.5).values
    assert np.all(np.isfinite(R)) and np.all(R > 0)


@pytest.mark.parametrize('kw', [{}] + OSOAA2026, ids=['lee1999', 'osoaa2026', 'osoaa2026_eued', 'osoaa2026_chl'])
@pytest.mark.parametrize('bands', NIR_BANDS, ids=['hyper', 'S2'])
@pytest.mark.parametrize('depth', [0.5, 2.])
def test_round_trip_nir(bands, depth, kw):
    em = sw.load_bottom().reflectance.sel(name=NAMES)
    inv = image.PixelInversion(bands, em, sza=35., sum_to_one=True, depth_starts=(0.3, 1., 4.), **kw)
    x = np.r_[np.log10([2., 0.1, 0.01]), depth, 0.7]
    res = inv.fit(inv.forward(x))
    assert res['optically_deep'] == 0
    assert res['depth'] == pytest.approx(depth, rel=0.03)


def test_s2_nir_bands_centres():
    b = image.Bands.from_srf(image.load_srf('S2A'), bands=list(image.S2_NIR_BANDS))
    assert np.all(np.abs(b.center - np.array(image.S2_NIR_BANDS)) < 5)


def test_open_hgrs_enmap_wl_exclude(monkeypatch, tmp_path):
    wl = np.arange(400., 901., 5.)
    f = tmp_path / 'l2a.nc'
    xr.Dataset({'Rrs': (('wl', 'y', 'x'), np.full((len(wl), 2, 2), 0.01))},
               coords={'wl': wl, 'y': [1., 0.], 'x': [0., 1.]}).to_netcdf(f)
    corners = dict(center=wl, fwhm=np.full(len(wl), 8.), **{k: np.full(4, 30.) for k in ('sza', 'saa', 'vza', 'vaa')})
    monkeypatch.setattr(image, 'read_enmap_metadata', lambda _: corners)
    monkeypatch.setattr(image, '_bilinear_corners', lambda c, ny, nx: np.full((ny, nx), 30.))
    get = lambda **k: image.open_hgrs_enmap(f, metadata='m', **k).wl.values  # noqa: E731
    assert get().max() == 750. and len(get()) == 71
    w = get(wl_range=(400., 880.))
    assert w.max() == 880. and not np.any((w >= 755) & (w <= 775))
    assert len(get(wl_range=(400., 880.), wl_exclude=None)) == len(w) + 5
