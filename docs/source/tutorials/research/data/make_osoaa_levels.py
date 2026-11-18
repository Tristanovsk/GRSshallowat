'''
OSOAA reflectances beneath (0-) and above (0+) the surface, normalized by the
downwelling irradiance at the same level, with the total IOPs of each
simulation, for the notebook ``level_comparison.ipynb``.

Source: the look-up tables of the invRrs repository (not shipped with the
package), ``data/lut/lut_sediment_PSDs_article_v2023_Ed.nc`` (built by
``invRrs/lut_factory/renormalize_ed.py``) and ``data/lut/iops_PSDs_article_v2023.nc``,
the same simulations and IOPs as the fits of the invRrs models 'poly2_fd' and
'grow_pow_k_fd' (``invRrs/lut_factory/fit_ed_fd.py``)::

    python make_osoaa_levels.py /path/to/invRrs/data/lut

writes ``osoaa_levels.nc`` next to this script: ``Rrs(level, sza, vza, azi, s)``
on a subset of geometries, with `vza` the viewing angle in air (the level 0
values are interpolated at the refracted angle, n = 1.34, as in invRrs), and
the IOPs ``a``, ``bb``, ``a_sed`` of the 1944 simulations ``s`` (wl, sed, PSD
model, nr, ni).
'''
import os
import sys

import numpy as np
import xarray as xr

N_WATER = 1.34
ST = ('wl', 'sed', 'model', 'nr', 'ni')
SZA = [0., 10., 20., 30., 40., 50., 60., 70.]
VZA = [0., 10., 20., 30., 40., 50.]
AZI = [45., 90., 135.]


def main(lut_dir):
    lut = xr.open_dataset(os.path.join(lut_dir, 'lut_sediment_PSDs_article_v2023_Ed.nc'))
    iops = xr.load_dataset(os.path.join(lut_dir, 'iops_PSDs_article_v2023.nc'))
    # same assembly of the IOPs as invRrs/lut_factory/fit_ed_fd.py
    iops = iops.assign_coords(nr=lut.nr.values, ni=np.round(iops.ni.values.astype(float), 6), wl=lut.wl.values)
    lut = lut.assign_coords(ni=np.round(lut.ni.values.astype(float), 6))
    iops = iops.sel(ni=lut.ni.values)
    sed = lut.sed
    b_sed = iops.Cscat_vol * sed
    a_sed = iops.Cext / iops.vol_mean_particle * sed - b_sed
    v = xr.Dataset({'a': iops.a_w + iops.a_phy + iops.a_cdom + iops.a_cdim + a_sed,
                    'bb': 0.5 * iops.b_w + iops.b_phy * iops.bbp_ratio_phy + b_sed * iops.bbp_ratio,
                    'a_sed': a_sed}).transpose(*ST).astype(float)

    vza = xr.DataArray(VZA, dims='vza', coords={'vza': VZA})
    vza_w = np.degrees(np.arcsin(np.sin(np.radians(vza)) / N_WATER))
    R = lut.Rrs.sel(sza=SZA, azi=AZI)
    R0 = R.sel(level=0).interp(vza=vza_w).assign_coords(vza=VZA)
    R1 = R.sel(level=1).interp(vza=vza)
    R = xr.concat([R0, R1], dim=xr.DataArray([0, 1], dims='level', name='level')).transpose(*ST, 'level', 'sza', 'vza', 'azi')

    out = xr.Dataset({'Rrs': R.astype('float32'), 'a': v.a, 'bb': v.bb, 'a_sed': v.a_sed})
    out = out.stack(s=ST).reset_index('s')
    out['Rrs'] = out.Rrs.transpose('level', 'sza', 'vza', 'azi', 's')
    out.attrs = {'description': 'OSOAA Rrs normalized by Ed at the same level: level 0 Lu(0-)/Ed(0-), level 1 '
                                'Lw(0+)/Ed(0+); vza: viewing angle in air (level 0 interpolated at the refracted '
                                'angle, n = 1.34); a, bb, a_sed: total absorption, backscattering and sediment '
                                'absorption (m-1) of each simulation',
                 'source': 'make_osoaa_levels.py from invRrs data/lut/lut_sediment_PSDs_article_v2023_Ed.nc'}
    enc = {k: {'zlib': True, 'complevel': 6} for k in out.data_vars}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'osoaa_levels.nc')
    out.to_netcdf(path, encoding=enc)
    print(path, os.path.getsize(path) / 1e6, 'MB')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '../../../../../../../vrtc/invRrs/data/lut')
