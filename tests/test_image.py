import numpy as np
import pytest
import xarray as xr

import shallowat as sw
from shallowat.image import Bands, PixelInversion, invert_image, relative_azimuth, _bilinear_corners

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
