'''
Coefficients of the transfer across the sea surface of Lee et al. (2002),

    Rrs(0+) = eta rrs(0-) / (1 - gamma rrs(0-)),

fitted per sun zenith angle on the OSOAA simulations normalized by the
downwelling irradiance at both levels (invRrs repository,
``data/lut/lut_sediment_PSDs_article_v2023_Ed.nc``): Lw(0+)/Ed(0+) against
Lu(0-)/Ed(0-) for the same viewing direction (refracted beneath the surface,
n = 1.34), all the simulations (1944: wavelengths, sediments, particle size
distributions, refractive indices), viewing angles 0-40 deg in air (the
transfer depends on the viewing angle beyond: eta lower by 1-2 % at 50 deg and
4-5 % at 60 deg) and relative azimuths 0-180 deg; least squares on ln Rrs(0+)::

    python fit_transfer_osoaa.py /path/to/invRrs/data/lut

prints the table ``TRANSFER_OSOAA`` of :mod:`shallowat.model`.
'''
import os
import sys

import numpy as np
import xarray as xr
from scipy.optimize import least_squares

N_WATER = 1.34
VZA = np.array([0., 10., 20., 30., 40., 50., 60.])
VZA_MAX_FIT = 40.


def _valid(t0, t1):
    ok = np.isfinite(t0) & np.isfinite(t1) & (t0 > 0)
    return t0[ok], t1[ok]


def fit(t0, t1):
    t0, t1 = _valid(t0, t1)
    return least_squares(lambda p: np.log(p[0] * t0 / (1 - p[1] * t0)) - np.log(t1), [0.52, 1.7]).x


def error(p, t0, t1):
    '''Median and RMS of the relative error of Rrs(0+) (%).'''
    t0, t1 = _valid(t0, t1)
    err = 100 * (p[0] * t0 / (1 - p[1] * t0) / t1 - 1)
    return np.median(err), np.sqrt(np.mean(err ** 2))


def main(lut_dir):
    lut = xr.open_dataset(os.path.join(lut_dir, 'lut_sediment_PSDs_article_v2023_Ed.nc'))
    vza_w = np.degrees(np.arcsin(np.sin(np.radians(VZA)) / N_WATER))
    R0 = lut.Rrs.sel(level=0).interp(vza=xr.DataArray(vza_w, dims='v')).load()
    R1 = lut.Rrs.sel(level=1).interp(vza=xr.DataArray(VZA, dims='v')).load()
    fitted = R0.v <= np.argmax(VZA > VZA_MAX_FIT) - 1
    print('# sza: (eta, gamma),  # relative error of Rrs(0+), median and RMS (%): this fit, vza 0-40 | '
          'vza 50 | vza 60 | Lee et al. (2002), vza 0-40')
    for sza in lut.sza.values:
        t0, t1 = R0.sel(sza=sza), R1.sel(sza=sza)
        sel = lambda x, m: x.isel(v=np.where(m)[0]).values.ravel()
        p = fit(sel(t0, fitted), sel(t1, fitted))
        e = [error(p, sel(t0, fitted), sel(t1, fitted))]
        e += [error(p, sel(t0, VZA == v), sel(t1, VZA == v)) for v in (50., 60.)]
        e += [error((0.52, 1.7), sel(t0, fitted), sel(t1, fitted))]
        print('    {:4.1f}: ({:.4f}, {:.3f}),  # '.format(sza, p[0], p[1])
              + ' | '.join('{:5.2f} {:5.2f}'.format(*x) for x in e))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '../../../../../../../vrtc/invRrs/data/lut')
