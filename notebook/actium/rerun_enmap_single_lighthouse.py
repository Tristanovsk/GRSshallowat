'''
Single-scene retrieval of EnMAP 10 and 11 June 2026 (hGRS 2.1.0) over the Lighthouse area, with the processing of
the EnMAP tutorial of the documentation (docs/source/tutorials/enmap_bottom_cover.ipynb):

1. Rrs of the hGRS 2.1.0 L2A over the area and over a box of clearly deep water 6 km south, bands 432-720 nm;
2. additive band offset estimated on 300 pixels of the deep water (forced-deep fits, high-frequency part, three
   iterations); sigma_band 5e-4 above 690 nm;
3. three IOPs free, depth and three end-members (Average White Sand, Zostera, Caulerpa taxifolia), band_corr
   (20 nm, 0.9), no test of optically deep water.

Output: data/actium/single_v2.1.0/enmap_YYYYMMDD_lighthouse.nc (chl, ag440, bbp550 and their log10 sd, depth,
bottom share, fractions...). The Sentinel-2 bottom-cover notebooks fix chl and bbp550 to that of 10 June over the
south-east lobe, where the water of 10 June is clear (bbp550 about 0.014 m-1) and that of 11 June turbid (0.04 m-1):
the joint fit B keeps the lobe optically deep and gives it the turbid water of 11 June on both EnMAP dates.

    python rerun_enmap_single_lighthouse.py [0610] [0611]
'''
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.ndimage import uniform_filter1d

import GRSshallowat as sw
from GRSshallowat.image import Bands, PixelInversion, open_hgrs_enmap, invert_image

import actium_tools as at

AREA = (503870, 4318480, 506570, 4321460)   # Lighthouse area, UTM 34N (m)
DEEP = (502200, 4311640, 508200, 4315640)   # clearly deep water, 6 km south
WL = (432., 720.)
ENDMEMBERS = {'Bare sediment': 'Average White Sand', 'Seagrass': 'Average Zostera muelleri',
              'Green macroalgae': 'Average Calerpa taxifolia'}
SCENES = {'0610': (at.ENMAP_L2A_V21, at.ENMAP_META), '0611': (at.HGRS_V21 / 'enmap' / (
    'ENMAP01-____L2A_hgrs-DT0000198049_20260611T101251Z_004_V010506_20260617T061732Z_V2.1.0.nc'), at.ENMAP11_META)}
ODIR = Path(__file__).parent / 'data' / 'actium' / 'single_v2.1.0'
N_JOBS = 16


def run(key):
    l2a, meta = SCENES[key]
    t0 = time.time()

    def read(bbox):
        return open_hgrs_enmap(l2a, metadata=meta, wl_range=(400., 720.), bbox=bbox).load().sel(wl=slice(*WL))

    img, img_deep = read(AREA), read(DEEP)
    deep_ok = np.isfinite(img_deep.Rrs).all('wl')
    em = sw.load_bottom().reflectance.sel(name=list(ENDMEMBERS.values()))
    # band offset of the L2A, estimated on the deep water
    rng = np.random.default_rng(7)
    iy, ix = np.nonzero(deep_ok.values)
    k = rng.choice(len(iy), min(300, len(iy)), replace=False)
    train = img_deep.Rrs.transpose('y', 'x', 'wl').values[iy[k], ix[k]]
    wl = img.wl.values
    geom = {a: float(img_deep[a].mean()) for a in ('sza', 'vza', 'azi')}
    p = PixelInversion(Bands(wl, img.fwhm.values), em, deep_margin=1e9, **geom)   # forced without bottom
    offset = np.zeros(len(wl))
    for _ in range(3):
        R = train - offset
        d = np.nanmedian(R - np.array([p.fit(r)['Rrs'] for r in R]), axis=0)
        hf = d - uniform_filter1d(d, 7, mode='nearest')
        hf[wl > 690] = 0.
        offset = offset + hf
    img = img.assign(Rrs=img.Rrs - xr.DataArray(offset, dims='wl', coords={'wl': img.wl}))
    sigma_band = np.where(wl > 690, 5e-4, 0.)
    res = invert_image(img[['Rrs', 'sza', 'vza', 'azi']], em, bands=Bands(wl, img.fwhm.values, step=4.),
                       sigma_band=sigma_band, band_corr=(20., 0.9), solver='lm', deep_test=False, n_jobs=N_JOBS,
                       chunk_size=50)
    res = res.assign_coords(endmember=list(ENDMEMBERS))
    res.attrs.update(source=l2a.name, processing='rerun_enmap_single_lighthouse.py: band offset from the deep water, '
                     'three IOPs free, depth and three end-members, no test of optically deep water',
                     band_offset_rms=float(np.sqrt((offset ** 2).mean())))
    ODIR.mkdir(parents=True, exist_ok=True)
    out = ODIR / 'enmap_2026{}_lighthouse.nc'.format(key)
    res.to_netcdf(out)
    print('{}: {} pixels, median chi2 {:.2f}, written {} ({:.0f} s)'.format(
        key, int(np.isfinite(res.chi2).sum()), float(res.chi2.median()), out, time.time() - t0))


if __name__ == '__main__':
    for key in sys.argv[1:] or SCENES:
        run(key)
