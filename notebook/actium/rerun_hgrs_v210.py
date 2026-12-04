'''
ACTIUM whole-gulf rerun on the hGRS 2.1.0 scenes (ROADMAP section 0, step 5).

1. Gulf cubes of EnMAP 10 June (and its vnir_ramp variant), EnMAP 11 June and
   PRISMA 2 June (flat SWIR glint baseline removed, as before) from
   `actium_tools.HGRS_V21`, cached in `data/actium/hgrs_v2.1.0`, the same
   files as `data/actium/hgrs_v2` (e186d8d).
2. Band offsets re-estimated on the 2.1.0 cubes (same masks as the e186d8d
   ones), and the PRISMA band noise (`actium_tools.band_noise`).
3. Joint fit of the three scenes, setup B of ROADMAP 3ter (offset per date,
   PRISMA band noise in sigma_band, band_corr (20, 0.9) per date,
   deep_margin 0, Bands(step=4), threads), in `data/actium/fusion_v2.1.0`.
4. Comparison with the e186d8d run of the same setup
   (`data/actium/fusion/retrieval_joint3_B0_step4.nc`): Rrs of the deep water,
   classes, false bottoms, confidence, stations.

Every step is skipped when its file exists. Run from this folder:
    runjob -m 16G -n actium_v210 -- python rerun_hgrs_v210.py
'''
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

warnings.filterwarnings('ignore')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import actium_tools as at  # noqa: E402
import fusion_tools as ft  # noqa: E402
import GRSshallowat as sw  # noqa: E402
from GRSshallowat.image import Bands, invert_image_multi  # noqa: E402

V21 = at.DATA / 'hgrs_v2.1.0'
FUS21 = at.DATA / 'fusion_v2.1.0'
V2, FUS = at.DATA / 'hgrs_v2', at.DATA / 'fusion'
WL = (432., 720.)
#: float variables stored as float32; integer ones (flags_shallowat) kept as they are
enc = lambda ds: {v: {'dtype': 'float32', 'zlib': True} if ds[v].dtype.kind == 'f' else {'zlib': True}  # noqa: E731
                 for v in ds.data_vars}
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 30)


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def cache(name, make):
    f = V21 / name
    if not f.exists():
        t = time.time()
        d = make()
        d.to_netcdf(f, encoding=enc(d))
        log('{} written ({:.0f} s)'.format(name, time.time() - t))
    return xr.load_dataset(f)


def main():
    V21.mkdir(parents=True, exist_ok=True)
    FUS21.mkdir(parents=True, exist_ok=True)
    import GRSshallowat, invRrs
    log('GRSshallowat', GRSshallowat.__version__, '| invRrs', invRrs.__version__, '| hGRS inputs', at.HGRS_V21)

    # 1. cubes
    en10 = cache('enmap_gulf.nc', lambda: at.open_enmap(file=at.ENMAP_L2A_V21))
    ramp = cache('enmap_ramp_gulf.nc', lambda: at.open_enmap(file=at.ENMAP_L2A_V21_RAMP))
    grid = at.grid_of(en10)
    pr = cache('prisma_gulf.nc', lambda: at.remove_glint(at.open_prisma(grid, file=at.PRISMA_L2A_V21)))
    en11 = cache('enmap11_gulf.nc', lambda: ft.open_enmap_on(grid, at.ENMAP11_L2A_V21, at.ENMAP11_META))

    # 2. band offsets: EnMAP 10 June and PRISMA on the water deeper than 20 m valid in every product
    #    (old and new, as in actium_hgrs_reprocessing.ipynb), EnMAP 11 June on the clearly deep water
    #    (as in actium_fusion_hyper.ipynb)
    old = {'enmap': xr.load_dataset(at.GULF / 'enmap_gulf.nc'), 'prisma': xr.load_dataset(at.GULF / 'prisma_gulf.nc'),
           'enmap_e186': xr.load_dataset(V2 / 'enmap_gulf.nc'), 'prisma_e186': xr.load_dataset(V2 / 'prisma_gulf.nc'),
           'enmap11_e186': xr.load_dataset(V2 / 'enmap11_gulf.nc')}
    same_grid = all(np.array_equal(o.x, en10.x) and np.array_equal(o.y, en10.y) for o in old.values())
    log('same grid as the e186d8d caches:', same_grid)
    zE = at.emodnet(grid).values
    CLEAR = at.clearly_deep(grid).values
    cubes = [en10, ramp, pr] + ([old['enmap'], old['prisma'], old['enmap_e186'], old['prisma_e186']] if same_grid else [])
    deep20 = (zE > 20) & np.logical_and.reduce([np.isfinite(c.Rrs).any('wl').values for c in cubes])
    OFF = {}
    for n, d, mask in (('enmap', en10, deep20), ('enmap_ramp', ramp, deep20), ('prisma', pr, deep20),
                       ('enmap11', en11, CLEAR)):
        f = V21 / 'band_offset_{}.npz'.format(n)
        if not f.exists():
            s = d.sel(wl=slice(*WL))
            np.savez(f, wl=s.wl.values, offset=at.estimate_offset(s, mask))
            log(f.name, 'written')
        OFF[n] = np.load(f)['offset']
    old_off = {n: np.load(V2 / 'band_offset_{}.npz'.format(n))['offset'] for n in ('enmap', 'prisma', 'enmap11')}
    log('band offsets, rms (1e-4 sr-1), 2.1.0 vs e186d8d:',
        {n: (round(1e4 * float(np.sqrt(np.mean(OFF[n] ** 2))), 2), round(1e4 * float(np.sqrt(np.mean(old_off[n] ** 2))), 2))
         for n in old_off})

    NAT = {'PRISMA 06-02': pr[['Rrs', 'sza', 'vza', 'azi']], 'EnMAP 06-10': en10, 'EnMAP 06-11': en11}
    NAT = {k: ft.fill_angles(d) for k, d in NAT.items()}
    key = {'PRISMA 06-02': 'prisma', 'EnMAP 06-10': 'enmap', 'EnMAP 06-11': 'enmap11'}
    SC = {k: at.apply_offset(d.sel(wl=slice(*WL)), OFF[key[k]]) for k, d in NAT.items()}

    # Rrs of the clearly deep water, 2.1.0 / e186d8d (raw cubes, no offset)
    if same_grid:
        rows = {}
        for k, new, o in (('EnMAP 06-10', en10, old['enmap_e186']), ('EnMAP 06-11', en11, old['enmap11_e186']),
                          ('PRISMA 06-02', pr, old['prisma_e186'])):
            row = {}
            for w in (443, 490, 560, 665, 705):
                a = new.Rrs.sel(wl=w, method='nearest').values[CLEAR]
                b = o.Rrs.sel(wl=w, method='nearest').values[CLEAR]
                ok = np.isfinite(a) & np.isfinite(b)
                row['{} nm'.format(w)] = np.median(a[ok]) / np.median(b[ok])
            row['water pixels 2.1.0'] = int(np.isfinite(new.Rrs.sel(wl=560, method='nearest')).sum())
            row['water pixels e186d8d'] = int(np.isfinite(o.Rrs.sel(wl=560, method='nearest')).sum())
            rows[k] = row
        log('median Rrs over the clearly deep water, 2.1.0 / e186d8d:\n' + pd.DataFrame(rows).T.round(3).to_string())

    # PRISMA band noise
    f = V21 / 'prisma_band_noise.npy'
    if not f.exists():
        np.save(f, np.c_[SC['PRISMA 06-02'].wl.values, at.band_noise(SC['PRISMA 06-02'], CLEAR)])
    nz = np.load(f)
    log('PRISMA band noise (1e-4 sr-1): median {:.2f}, max {:.2f}'.format(1e4 * np.median(nz[:, 1]), 1e4 * nz[:, 1].max()))

    # 3. joint fit, setup B (step 4)
    fB = FUS21 / 'retrieval_joint3_B0_step4.nc'
    if not fB.exists():
        date_kw = []
        for k, d in SC.items():
            wl = d.wl.values
            red = np.where(wl > 690, 5e-4, 0.)
            s = np.sqrt(red ** 2 + np.interp(wl, nz[:, 0], nz[:, 1]) ** 2) if k.startswith('PRISMA') else red
            date_kw.append({'sigma_band': s, 'band_corr': (20., 0.9)})
        bands = [Bands(d.wl.values, d.fwhm.values, step=4.) for d in SC.values()]
        em = sw.load_bottom().reflectance.sel(name=at.ENDMEMBERS)
        t0 = time.time()
        log('joint fit B (step 4) started')
        o = invert_image_multi(list(SC.values()), em, names=list(SC), bands=bands, date_kw=date_kw, offset=True,
                               deep_margin=0., n_jobs=32, chunk_size=200, backend='threads')
        o.attrs['setup'] = ('B, deep_margin 0, Bands(step=4): offset per date, PRISMA band noise in sigma_band, '
                            'band_corr (20, 0.9) per date; hGRS 2.1.0 inputs')
        o.to_netcdf(fB, encoding=enc(o))
        log('joint fit B: {:.0f} s'.format(time.time() - t0))

    # 4. comparison with the e186d8d run
    # flags_shallowat of the e186d8d step-4 run (and of a 2.1.0 run written before the fix of enc) stored as float32
    flags_int = lambda o: o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32'))  # noqa: E731
    runs = {'e186d8d': flags_int(xr.load_dataset(FUS / 'retrieval_joint3_B0_step4.nc')),
            '2.1.0': flags_int(xr.load_dataset(fB))}
    log('classes:\n' + at.class_table(runs, CLEAR).to_string())
    st = at.stations()
    best = {k: at.joint_best(o) for k, o in runs.items()}
    val = {k: at.station_validation(st, b) for k, b in best.items()}
    log('stations:\n' + pd.concat(val, axis=1).to_string())
    for k, b in best.items():
        c = b.confidence.values
        v = val[k]
        sh = v[v['field (m)'] < 5]
        log('{}: shallow stations (< 5 m) within 2u {}/{}, MdAE {:.2f} m; confidence (km2) {}; false bottoms of the '
            'clearly deep water by class (%) {}'.format(
                k, int(sh['within 2u'].fillna(False).sum()), len(sh),
                float(np.nanmedian(np.abs(sh['H best (m)'] - sh['field (m)']))),
                {lab: round(float(np.sum(c == i)) * 9e-4, 2) for i, lab in enumerate(at.CONFIDENCE_LABELS)},
                {lab: round(100 * float(np.mean(c[CLEAR & np.isfinite(c)] == i)), 2)
                 for i, lab in enumerate(at.CONFIDENCE_LABELS)}))
    if same_grid:
        a, b = best['e186d8d'].depth.values, best['2.1.0'].depth.values
        both = np.isfinite(a) & np.isfinite(b)
        log('shallow in both: {} px, median 2.1.0 - e186d8d {:+.2f} m, MdAD {:.2f} m; shallow in e186d8d only {} px, '
            'in 2.1.0 only {} px'.format(both.sum(), np.median(b[both] - a[both]), np.median(np.abs(b[both] - a[both])),
                                         int((np.isfinite(a) & ~np.isfinite(b)).sum()),
                                         int((~np.isfinite(a) & np.isfinite(b)).sum())))
        for name, (x0, y0, x1, y1) in at.REGIONS.items():
            sel = lambda o: o.sel(x=slice(x0, x1), y=slice(y1, y0))  # noqa: E731
            log('{:25s} shallow (%) e186d8d {:5.1f}  2.1.0 {:5.1f}'.format(name, *(
                100 * float((sel(o).optically_deep == 0).sum() / np.isfinite(sel(o).status).sum()) for o in runs.values())))
    o = runs['2.1.0']
    if 'date' in o.offset.dims:
        log('offset per date, median over the clearly deep water (1e-4 sr-1):',
            {str(n): round(1e4 * float(o.offset.sel(date=n).where(xr.DataArray(CLEAR, dims=('y', 'x'))).median()), 2)
             for n in o.date.values})
    log('done')


if __name__ == '__main__':
    main()
