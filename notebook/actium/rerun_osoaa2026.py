'''
ACTIUM R4: joint fit B with the shallow-water form fitted on OSOAA
(``shallow='osoaa2026'``, GRSshallowat feature/f4-osoaa2026, bdc20bc;
released in GRSshallowat 0.7.0, a86024e).

Same inputs and setup as `rerun_hgrs_v210.py` step 3 (hGRS 2.1.0 cubes and
band offsets of `data/actium/hgrs_v2.1.0`, offset per date, PRISMA band noise
in sigma_band, band_corr (20, 0.9) per date, deep_margin 0, Bands(step=4)),
only the model changes:

- ``F4_eued``: shallow='osoaa2026', transfer='osoaa_eued', sed_share 0.85
  (the median share of the OSOAA waters with mineral particles; the default
  of shallow='osoaa2026' is 'chl' from GRSshallowat bb38bf0);
- ``F4_eued_s03``: the same with sed_share 0.3 (more phytoplankton);
- ``lee_eued``: shallow='lee1999' with transfer='osoaa_eued' (transfer only);
- ``F4_eued_chl``: F4 with the share tied to Chl-a per pixel and date
  (sed_share='chl', GRSshallowat feature/f4-osoaa2026, 7274265).

Each run is compared with joint fit B of 2.1.0 (`data/actium/fusion_v2.1.0`,
shallow='lee1999', transfer='osoaa'): classes, stations, confidence, false
bottoms of the clearly deep water, depth difference, chi-square.

Every run is skipped when its file exists. Run from this folder, with the
pinned GRSshallowat and invRrs first on PYTHONPATH:
    runjob -m 16G -n actium_osoaa2026 -- /usr/bin/env PYTHONPATH=<GRSshallowat_f4>:<invRrs_01c3f63> \
        python rerun_osoaa2026.py [test] [run names]
`test`: a 60 x 60 window around the Koronisia flats, written in /tmp-like
`data/actium/fusion_osoaa2026/test`, timed against shallow='lee1999'.
'''
import subprocess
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
OUT = at.DATA / 'fusion_osoaa2026'
WL = (432., 720.)
RUNS = {
    'F4_eued': dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share=0.85),
    'F4_eued_s03': dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share=0.3),
    'lee_eued': dict(shallow='lee1999', transfer='osoaa_eued'),
    'F4_eued_chl': dict(shallow='osoaa2026', transfer='osoaa_eued', sed_share='chl'),
}
enc = lambda ds: {v: {'dtype': 'float32', 'zlib': True} if ds[v].dtype.kind == 'f' else {'zlib': True}  # noqa: E731
                 for v in ds.data_vars}
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 30)


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def commit(path):
    try:
        return subprocess.run(['git', '-C', str(Path(path).parent), 'rev-parse', '--short', 'HEAD'],
                              capture_output=True, text=True).stdout.strip()
    except OSError:
        return '?'


def inputs():
    en10 = xr.load_dataset(V21 / 'enmap_gulf.nc')
    pr = xr.load_dataset(V21 / 'prisma_gulf.nc')
    en11 = xr.load_dataset(V21 / 'enmap11_gulf.nc')
    OFF = {n: np.load(V21 / 'band_offset_{}.npz'.format(n))['offset'] for n in ('enmap', 'prisma', 'enmap11')}
    NAT = {'PRISMA 06-02': pr[['Rrs', 'sza', 'vza', 'azi']], 'EnMAP 06-10': en10, 'EnMAP 06-11': en11}
    NAT = {k: ft.fill_angles(d) for k, d in NAT.items()}
    key = {'PRISMA 06-02': 'prisma', 'EnMAP 06-10': 'enmap', 'EnMAP 06-11': 'enmap11'}
    SC = {k: at.apply_offset(d.sel(wl=slice(*WL)), OFF[key[k]]) for k, d in NAT.items()}
    nz = np.load(V21 / 'prisma_band_noise.npy')
    return SC, nz, at.grid_of(en10)


def joint_fit(SC, nz, model_kw, n_jobs=32):
    date_kw = []
    for k, d in SC.items():
        wl = d.wl.values
        red = np.where(wl > 690, 5e-4, 0.)
        s = np.sqrt(red ** 2 + np.interp(wl, nz[:, 0], nz[:, 1]) ** 2) if k.startswith('PRISMA') else red
        date_kw.append({'sigma_band': s, 'band_corr': (20., 0.9)})
    bands = [Bands(d.wl.values, d.fwhm.values, step=4.) for d in SC.values()]
    em = sw.load_bottom().reflectance.sel(name=at.ENDMEMBERS)
    return invert_image_multi(list(SC.values()), em, names=list(SC), bands=bands, date_kw=date_kw, offset=True,
                              deep_margin=0., n_jobs=n_jobs, chunk_size=200, backend='threads', **model_kw)


flags_int = lambda o: o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32'))  # noqa: E731


def compare(runs, clear):
    log('classes:\n' + at.class_table(runs, clear).to_string())
    st = at.stations()
    best = {k: at.joint_best(o) for k, o in runs.items()}
    val = {k: at.station_validation(st, b) for k, b in best.items()}
    log('stations:\n' + pd.concat(val, axis=1).to_string())
    rows = {}
    ref = best['B lee1999']
    for k, b in best.items():
        c = b.confidence.values
        v = val[k]
        sh = v[v['field (m)'] < 5]
        a, h = ref.depth.values, b.depth.values
        both = np.isfinite(a) & np.isfinite(h)
        o = runs[k]
        rows[k] = {'shallow st. within 2u': '{}/{}'.format(int(sh['within 2u'].fillna(False).sum()), len(sh)),
                   'shallow st. MdAE (m)': float(np.nanmedian(np.abs(sh['H best (m)'] - sh['field (m)']))),
                   'shallow st. bias (m)': float(np.nanmedian(sh['H best (m)'] - sh['field (m)'])),
                   **{'{} (km2)'.format(lab): float(np.sum(c == i)) * 9e-4
                      for i, lab in enumerate(at.CONFIDENCE_LABELS)},
                   'false bottoms clear (%)': 100 * float(np.mean(np.isfinite(h[clear & np.isfinite(c)]))),
                   'dH vs B median (m)': float(np.median(h[both] - a[both])),
                   'dH vs B MdAD (m)': float(np.median(np.abs(h[both] - a[both]))),
                   'shallow B only (px)': int((np.isfinite(a) & ~np.isfinite(h)).sum()),
                   'shallow run only (px)': int((~np.isfinite(a) & np.isfinite(h)).sum()),
                   'chi2 median': float(o.chi2.median()),
                   'chi2 median shallow': float(o.chi2.where(np.isfinite(b.depth)).median())}
    log('summary:\n' + pd.DataFrame(rows).T.to_string(float_format=lambda x: '{:.3g}'.format(x)))
    for k, o in runs.items():
        if 'date' in o.offset.dims:
            log(k, 'offset per date, median over the clearly deep water (1e-4 sr-1):',
                {str(n): round(1e4 * float(o.offset.sel(date=n).where(xr.DataArray(clear, dims=('y', 'x'))).median()), 2)
                 for n in o.date.values})
    return best


BBP_BINS = [0., 0.01, 0.02, 0.04, 0.08, 1.]


def split(names=('F4_eued', 'F4_eued_s03', 'F4_eued_chl')):
    '''
    Depth difference run - B by turbidity (bbp550 of B, median over the
    dates) and habitat class of B (fusion_tools.habitat), over the pixels
    shallow in both (depth of at.joint_best); habitat agreement (kappa).
    '''
    B = flags_int(xr.load_dataset(FUS21 / 'retrieval_joint3_B0_step4.nc'))
    hB, bB = ft.habitat(B).values, at.joint_best(B).depth.values
    med = lambda v: (v.median('date') if 'date' in v.dims else v).values  # noqa: E731
    bbp = med(B.bbp550)
    lab = {i: ft.HABITAT_LABELS[i] for i in (1, 2, 3)}
    tabs = {}
    for n in names:
        o = flags_int(xr.load_dataset(OUT / 'retrieval_joint3_B0_step4_{}.nc'.format(n)))
        h = at.joint_best(o).depth.values
        hc = ft.habitat(o).values
        both = np.isfinite(h) & np.isfinite(bB) & np.isin(hB, list(lab))
        df = pd.DataFrame({'turbidity': pd.cut(bbp[both], BBP_BINS), 'habitat': pd.Categorical(
            [lab[int(c)] for c in hB[both]], categories=list(lab.values())),
            'dH': h[both] - bB[both], 'H': bB[both], 'same': hc[both] == hB[both]})
        g = df.groupby(['turbidity', 'habitat'], observed=True)
        tabs[n] = pd.DataFrame({'n': g.size(), 'H B': g.H.median(), 'dH med': g.dH.median(),
                                'dH q25': g.dH.quantile(0.25), 'dH q75': g.dH.quantile(0.75),
                                'MdAD': g.dH.apply(lambda x: np.median(np.abs(x))),
                                'same hab. (%)': 100 * g.same.mean()})
        for by in ('turbidity', 'habitat'):
            gg = df.groupby(by, observed=True)
            log('{} by {}:\n'.format(n, by) + pd.DataFrame({'n': gg.size(), 'H B': gg.H.median(),
                                                            'dH med': gg.dH.median(),
                                                            'MdAD': gg.dH.apply(lambda x: np.median(np.abs(x))),
                                                            'same hab. (%)': 100 * gg.same.mean()}).round(3).to_string())
        if RUNS[n].get('sed_share') == 'chl':
            from GRSshallowat.osoaa2026 import PHY_BBP550
            q = PHY_BBP550[0] * o.chl ** PHY_BBP550[1]
            s = 1 - xr.where(q < o.bbp550, q, o.bbp550) / o.bbp550
            s = (s.median('date') if 'date' in s.dims else s).values[both]
            gs = pd.Series(s).groupby([df.turbidity.values, df.habitat.values], observed=True)
            log('{}: share of the mineral particles (median over the dates) by turbidity and habitat of B:\n'
                .format(n) + pd.DataFrame({'q10': gs.quantile(0.1), 'median': gs.median(),
                                          'q90': gs.quantile(0.9)}).round(3).to_string())
        sh = np.isin(hB, [1, 2, 3]) & np.isin(hc, [1, 2, 3])
        log('{}: habitat vs B (shallow in both): agreement {:.3f}, kappa {:.3f}, n {}'.format(n, *ft.kappa(hB[sh], hc[sh])))
    t = pd.concat(tabs, axis=1)
    log('depth difference run - B (m) by turbidity (bbp550 of B, m-1) and habitat of B:\n'
        + t.round(3).to_string())
    t.to_csv(OUT / 'split_turbidity_habitat.csv')


def main(args):
    if 'split' in args:
        return split()
    import invRrs
    test = 'test' in args
    names = [a for a in args if a in RUNS] or list(RUNS)
    out = OUT / 'test' if test else OUT
    out.mkdir(parents=True, exist_ok=True)
    log('GRSshallowat', sw.__version__, sw.__file__, commit(sw.__file__), '| invRrs', invRrs.__version__,
        invRrs.__file__, commit(invRrs.__file__))
    SC, nz, grid = inputs()
    clear = at.clearly_deep(grid).values
    if test:
        st = at.stations()
        s = st[st.STATION_ID.str.startswith('AR2')].iloc[0] if st.STATION_ID.str.startswith('AR2').any() \
            else st[st.z_field.notna()].iloc[0]
        ix, iy = int(np.abs(grid.x.values - s.X).argmin()), int(np.abs(grid.y.values - s.Y).argmin())
        win = dict(x=slice(max(ix - 30, 0), ix + 30), y=slice(max(iy - 30, 0), iy + 30))
        SC = {k: d.isel(**win) for k, d in SC.items()}
        clear = clear[win['y'], win['x']]
        log('test window around', s.STATION_ID, dict(SC['EnMAP 06-11'].Rrs.isel(wl=0).sizes))
        names = ['lee_osoaa'] + names
    runs = {}
    ref = FUS21 / 'retrieval_joint3_B0_step4.nc'
    for n in names:
        f = out / 'retrieval_joint3_B0_step4_{}.nc'.format(n)
        kw = RUNS.get(n, dict(shallow='lee1999', transfer='osoaa'))
        if not f.exists():
            t0 = time.time()
            log(n, kw, 'started')
            o = joint_fit(SC, nz, kw, n_jobs=8 if test else 32)
            o.attrs['setup'] = ('B, deep_margin 0, Bands(step=4): offset per date, PRISMA band noise in sigma_band, '
                                'band_corr (20, 0.9) per date; hGRS 2.1.0 inputs; model {}; GRSshallowat {}, invRrs {}'
                                .format(kw, commit(sw.__file__), commit(invRrs.__file__)))
            o.to_netcdf(f, encoding=enc(o))
            log('{}: {:.0f} s'.format(n, time.time() - t0))
        runs[n] = flags_int(xr.load_dataset(f))
    if test:
        log('test done')
        return
    runs = {'B lee1999': flags_int(xr.load_dataset(ref)), **runs}
    best = compare(runs, clear)
    for k, b in best.items():
        if k != 'B lee1999':
            b.to_netcdf(OUT / 'best_{}.nc'.format(k.replace(' ', '_')), encoding=enc(b))
    log('done')


if __name__ == '__main__':
    main(sys.argv[1:])
