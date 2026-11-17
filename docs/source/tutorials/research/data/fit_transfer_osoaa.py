'''
Coefficients of the transfer across the sea surface of Lee et al. (2002),

    Rrs(0+) = eta rrs(0-) / (1 - gamma rrs(0-)),

fitted per sun zenith angle and viewing zenith angle on the OSOAA simulations
normalized by the downwelling irradiance at both levels (invRrs repository,
``data/lut/lut_sediment_PSDs_article_v2023_Ed.nc``): Lw(0+)/Ed(0+) against
Lu(0-)/Ed(0-) for the same viewing direction (refracted beneath the surface,
n = 1.34), all the simulations (1944: wavelengths, sediments, particle size
distributions, refractive indices) and relative azimuths 0-180 deg (the
transfer depends on the azimuth by less than 0.5 %); least squares on
ln Rrs(0+)::

    python fit_transfer_osoaa.py /path/to/invRrs/data/lut

prints the table of :mod:`GRSshallowat.model` (``TRANSFER_OSOAA_*``) and the
error of the bilinear interpolation of the table on the native viewing angles
of the simulations (0-60 deg), between the nodes.
'''
import os
import sys

import numpy as np
import xarray as xr
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares

N_WATER = 1.34
VZA_NODES = np.array([0., 10., 20., 30., 40., 45., 50., 55., 60.])
VZA_MAX = 60.


def _valid(t0, t1):
    ok = np.isfinite(t0) & np.isfinite(t1) & (t0 > 0)
    return t0[ok], t1[ok]


def fit(t0, t1):
    t0, t1 = _valid(t0, t1)
    return least_squares(lambda p: np.log(p[0] * t0 / (1 - p[1] * t0)) - np.log(t1), [0.52, 1.7]).x


def rel_error(eta, gamma, t0, t1):
    '''Relative error of Rrs(0+) (%).'''
    return 100 * (eta * t0 / (1 - gamma * t0) / t1 - 1)


def levels(lut, vza):
    '''Rrs at 0- (refracted viewing angle) and 0+ for viewing angles `vza` in air.'''
    vza_w = np.degrees(np.arcsin(np.sin(np.radians(vza)) / N_WATER))
    R0 = lut.Rrs.sel(level=0).interp(vza=xr.DataArray(vza_w, dims='v')).load()
    R1 = lut.Rrs.sel(level=1).interp(vza=xr.DataArray(vza, dims='v')).load()
    return R0, R1


def main(lut_dir):
    lut = xr.open_dataset(os.path.join(lut_dir, 'lut_sediment_PSDs_article_v2023_Ed.nc'))
    sza = lut.sza.values.astype(float)
    R0, R1 = levels(lut, VZA_NODES)
    coef = np.zeros((sza.size, VZA_NODES.size, 2))
    for i, s in enumerate(sza):
        for j in range(VZA_NODES.size):
            coef[i, j] = fit(R0.sel(sza=s).isel(v=j).values.ravel(), R1.sel(sza=s).isel(v=j).values.ravel())
    np.set_printoptions(linewidth=120)
    print('TRANSFER_OSOAA_SZA = np.array([{}])'.format(', '.join('{:g}.'.format(x) for x in sza)))
    print('TRANSFER_OSOAA_VZA = np.array([{}])'.format(', '.join('{:g}.'.format(x) for x in VZA_NODES)))
    for k, name, fmt in [(0, 'ETA', '{:.4f}'), (1, 'GAMMA', '{:.3f}')]:
        print('TRANSFER_OSOAA_{} = np.array(['.format(name))
        for i in range(sza.size):
            print('    [' + ', '.join(fmt.format(x) for x in coef[i, :, k]) + '],  # sza {:g}'.format(sza[i]))
        print('])')

    # error with the interpolated table, on the native viewing angles of the simulations
    coef_r = np.stack([np.round(coef[..., 0], 4), np.round(coef[..., 1], 3)], -1)  # as printed
    interp = RegularGridInterpolator((sza, VZA_NODES), coef_r)
    vza = lut.vza.values.astype(float)
    vza = vza[vza <= VZA_MAX]
    T0, T1 = levels(lut, vza)
    print('# relative error of Rrs(0+) with the interpolated table (median, rms %) | constant 0.52, 1.7 '
          '(median, rms %); viewing angles 0-40 deg, 40-60 deg')
    for s in sza:
        out = []
        for lo, hi in ((0., 40.), (40., VZA_MAX)):
            j = np.where((vza >= lo) & (vza <= hi))[0]
            t0 = T0.sel(sza=s).isel(v=j).transpose(..., 'v').values
            t1 = T1.sel(sza=s).isel(v=j).transpose(..., 'v').values
            e, g = interp(np.stack([np.full(j.size, s), vza[j]], -1)).T
            ok = np.isfinite(t0) & np.isfinite(t1) & (t0 > 0)
            err = rel_error(np.broadcast_to(e, t0.shape), np.broadcast_to(g, t0.shape), t0, t1)[ok]
            lee = rel_error(0.52, 1.7, t0, t1)[ok]
            out += [np.median(err), np.sqrt(np.mean(err ** 2)), np.median(lee), np.sqrt(np.mean(lee ** 2))]
        print('# sza {:4.1f}: '.format(s) + ' | '.join('{:5.2f} {:5.2f}'.format(*out[k:k + 2]) for k in range(0, 8, 2)))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '../../../../../../../vrtc/invRrs/data/lut')
