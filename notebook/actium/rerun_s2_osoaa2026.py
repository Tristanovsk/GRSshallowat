'''
ACTIUM R4, Sentinel-2: the S2 configuration with the shallow-water form fitted
on OSOAA (``shallow='osoaa2026'``, GRSshallowat 0.7.0).

S2 inputs as in `rerun_s2_offset.py` step 1 (same dates, harmonized to the
median band centres, fused median, repeatability sigma + B1 down-weighted).
Configuration adopted for S2 (ROADMAP_fusion, decision 3): IOPs fixed to the
EnMAP 06-11 date of the hyperspectral joint fit (gaps filled with EnMAP 06-10),
no offset, no gain. Runs (in `data/actium/fusion_s2/osoaa2026`):

- ``lee_check``: shallow='lee1999', transfer='osoaa', IOPs of B (Lee): must
  reproduce `offset_v2.1.0/retrieval_s2_fused_B0611f0610iops.nc` (control of
  the inputs and of the pinned code);
- ``F4chl_Biops``: F4, transfer='osoaa_eued', share of the mineral particles
  tied to Chl (the default of the form), IOPs of B (Lee): the model alone;
- ``F4chl``: the same with the IOPs of the F4 joint fit with that share
  (`fusion_osoaa2026/retrieval_joint3_B0_step4_F4_eued_chl.nc`): the whole chain;
- ``F4s085``: share 0.85, IOPs of the F4 joint fit with share 0.85 (F4_eued).

Scores as in `rerun_s2_offset.py` step 5, against joint fit B (Lee) and
against the hyperspectral joint fit of the same model (its own reference):
depth difference, same deep/shallow class, false bottoms of the clearly deep
water, habitat kappa, stations, black and bright bottoms.

Every run is skipped when its file exists. Run from this folder, with the
pinned GRSshallowat (v0.7.0) and invRrs first on PYTHONPATH:
    runjob -m 12G -n actium_s2_osoaa2026 -- /usr/bin/env PYTHONPATH=<GRSshallowat_v0.7.0>:<invRrs_01c3f63> \\
        python rerun_s2_osoaa2026.py [--test] [run names]
`--test`: a 40 x 40 pixel window of the Arachtos delta, in `osoaa2026/test`.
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
from GRSshallowat.image import invert_image  # noqa: E402
from GRSshallowat.flags import black_bottom, bright_bottom  # noqa: E402

S2DIR = at.DATA / 'fusion_s2'
TEST = '--test' in sys.argv
OUT = S2DIR / 'osoaa2026' / ('test' if TEST else '')
FB = at.DATA / 'fusion_v2.1.0' / 'retrieval_joint3_B0_step4.nc'
F4DIR = at.DATA / 'fusion_osoaa2026'
LEE_S2 = S2DIR / 'offset_v2.1.0' / 'retrieval_s2_fused_B0611f0610iops.nc'
PERIOD = ('2026-05-25', '2026-06-25')
MIN_VALID = 0.6
MAX_DATES_JOINT = 8
B1_SIGMA = 3e-3
IOPS = ('chl', 'ag440', 'bbp550')
N_JOBS = 16
EXPECTED_DATES = {'06-06 S2B', '06-13 S2A', '06-21 S2C'}
F4 = dict(shallow='osoaa2026', transfer='osoaa_eued')
RUNS = {
    'lee_check': (dict(shallow='lee1999', transfer='osoaa'), FB),
    'F4chl_Biops': (dict(F4, sed_share='chl'), FB),
    'F4chl': (dict(F4, sed_share='chl'), F4DIR / 'retrieval_joint3_B0_step4_F4_eued_chl.nc'),
    'F4s085': (dict(F4, sed_share=0.85), F4DIR / 'retrieval_joint3_B0_step4_F4_eued.nc'),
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


def flags_int(o):
    return o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32')) if 'flags_shallowat' in o else o


def s2_inputs():
    '''fused median, sigma_band, grid and clearly deep water: rerun_s2_offset.py step 1'''
    files = sorted(f for f in S2DIR.glob('S2_S2?_2026*.nc') if not f.stem.endswith(('_arachtos',)))
    DATES = {}
    for f in files:
        sat, t = f.stem.split('_')[1:3]
        t = pd.Timestamp(t)
        if PERIOD[0] <= t.strftime('%Y-%m-%d') <= PERIOD[1]:
            DATES['{:%m-%d} {}'.format(t, sat)] = xr.load_dataset(f)
    if TEST:
        x0, y0, x1, y1 = at.REGIONS['Arachtos delta']
        DATES = {k: d.sel(x=slice(x0, x1), y=slice(y1, y0)).isel(x=slice(100, 140), y=slice(100, 140))
                 for k, d in DATES.items()}
    grid = at.grid_of(next(iter(DATES.values())))
    CLEAR = at.clearly_deep(grid).values
    water_any = np.zeros_like(CLEAR)
    for d in DATES.values():
        water_any |= np.isfinite(d.Rrs).all('wl').values
    rows = {}
    for k, d in DATES.items():
        v = np.isfinite(d.Rrs).all('wl').values
        rows[k] = {'valid water (%)': 100 * v.sum() / water_any.sum(),
                   'Rrs560 deep (1e-3)': 1e3 * float(np.nanmedian(d.Rrs.sel(wl=560, method='nearest').values[CLEAR & v]))
                   if (CLEAR & v).any() else np.nan}
    qc = pd.DataFrame(rows).T
    r = qc['Rrs560 deep (1e-3)']
    qc['outlier'] = np.abs(r - r.median()) > 3 * 1.4826 * np.abs(r - r.median()).median()
    qc['kept'] = (qc['valid water (%)'] >= 100 * MIN_VALID) & ~qc.outlier
    log('dates:\n' + qc.round(2).to_string())
    SEL = {k: d for k, d in DATES.items() if qc.kept[k]}
    JD = list(qc[qc.kept].sort_values('valid water (%)', ascending=False).index[:MAX_DATES_JOINT])
    if set(JD) != EXPECTED_DATES:
        log('WARNING: dates {} differ from the 20 November run {}'.format(JD, sorted(EXPECTED_DATES)))
    CEN = np.median(np.array([d.wl.values for d in SEL.values()]), axis=0)
    FW = np.array([ft.S2_FWHM[b] for b in ft.S2_FWHM])
    HS = {k: ft.harmonize(d[['Rrs', 'sza', 'vza', 'azi']], CEN, FW).assign(Rrs_swir=d.Rrs_swir)
          .assign_coords(fwhm=('wl', FW)) for k, d in SEL.items()}
    stats = ft.fusion_stats(ft.stack({k: d.drop_vars('Rrs_swir') for k, d in HS.items()}), min_n=2)
    rep = ft.repeatability(stats, CLEAR)
    SIG = np.sqrt(rep['MAD'].fillna(0).values ** 2 + np.r_[B1_SIGMA, np.zeros(len(CEN) - 1)] ** 2)
    log('sigma_band (1e-4 sr-1):', np.round(1e4 * SIG, 2))
    swir_med = xr.concat([d.Rrs_swir for d in HS.values()], 'date').median('date')
    fused = ft.fused_input(stats, {k: d.drop_vars('Rrs_swir') for k, d in HS.items()}, FW, 'median', 2)
    fused = fused.assign(Rrs_swir=swir_med).assign_coords(fwhm=('wl', FW))
    return fused, SIG, grid, CLEAR


def iops_0611(f, grid):
    '''IOPs and log10 sd of EnMAP 06-11 of a joint fit, gaps filled with EnMAP 06-10'''
    B = flags_int(xr.load_dataset(f)).sel(x=grid.x, y=grid.y)
    assert np.array_equal(B.x, grid.x) and np.array_equal(B.y, grid.y), 'grid of the joint fit differs from S2'
    iop = {n: B[n].sel(date='EnMAP 06-11') for n in IOPS}
    sd = {n: B[n + '_log10_sd'].sel(date='EnMAP 06-11') for n in IOPS}
    gap = np.isnan(iop['chl'])
    iop = {n: iop[n].where(~gap, B[n].sel(date='EnMAP 06-10')) for n in IOPS}
    sd = {n: sd[n].where(~gap, B[n + '_log10_sd'].sel(date='EnMAP 06-10')) for n in IOPS}
    return B, iop, sd


def score(R, ref_ds, grid, CLEAR, name):
    ref = at.joint_best(ref_ds)
    href = ref.depth.where(ref.confidence >= 2).values
    hab_ref = ft.habitat(ref_ds).values
    st = at.stations()
    stz = st[st.z_field.notna() & ~st.STATION_ID.isin(['AW3', 'AR2b'])]
    rows = {}
    for k, o in R.items():
        for ends in ('low', 'deep'):
            b = at.joint_best(o, black_bottom=ends, bright_bottom=ends)
            h = b.depth.where(b.confidence >= 2).values
            m = np.isfinite(href) & np.isfinite(h)
            c, cr = b.confidence.values, ref.confidence.values
            both = np.isfinite(c) & np.isfinite(cr)
            v = at.station_validation(stz, b)
            e = (v['H best (m)'] - v['field (m)'])[v['field (m)'] < 3]
            row = {'med-high both (px)': int(m.sum()),
                   'median H - H_ref (m)': np.median((h - href)[m]) if m.any() else np.nan,
                   'MdAD (m)': np.median(np.abs(h - href)[m]) if m.any() else np.nan,
                   'same deep/shallow (%)': 100 * np.mean((c[both] == 0) == (cr[both] == 0)),
                   'false bottoms clear (%)': 100 * np.nanmean((c >= 1)[CLEAR & np.isfinite(c)]),
                   'shallow (km2)': float(np.sum(c >= 1)) * 9e-4,
                   'stations shallow retrieved': int(e.notna().sum()),
                   'MdAE (m)': e.abs().median(), 'bias (m)': e.median(),
                   'within 2u': int(v['within 2u'].fillna(False).sum())}
            if ends == 'low':
                sh = (o.optically_deep == 0).values
                bb, br = black_bottom(o).values, bright_bottom(o).values
                row['black (% shallow)'] = 100 * np.mean(bb[sh]) if sh.any() else np.nan
                row['bright (% shallow)'] = 100 * np.mean(br[sh]) if sh.any() else np.nan
                row['habitat kappa vs ref'] = ft.kappa(hab_ref, ft.habitat(o).values)[1]
            rows[(k, ends)] = row
    tab = pd.DataFrame(rows).T
    tab.index.names = ['run', 'black/bright as']
    log('against {}:\n'.format(name) + tab.round(2).to_string())
    return tab


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    import invRrs
    log('GRSshallowat', sw.__version__, sw.__file__, commit(sw.__file__), '| invRrs', invRrs.__version__,
        invRrs.__file__, commit(invRrs.__file__))
    names = [a for a in sys.argv[1:] if a in RUNS] or list(RUNS)
    fused, SIG, grid, CLEAR = s2_inputs()
    em = sw.load_bottom().reflectance.sel(name=at.ENDMEMBERS)
    R, REF = {}, {}
    for n in names:
        kw, src = RUNS[n]
        B, iop, sd = iops_0611(src, grid)
        REF[n] = B
        f = OUT / 'retrieval_s2_fused_0611iops_{}.nc'.format(n)
        if not f.exists():
            t0 = time.time()
            log(n, kw, 'IOPs of', src.name, 'started')
            o = invert_image(fused, em, n_jobs=N_JOBS, chunk_size=200, sigma_band=SIG, solver='lm',
                             fixed_iops=iop, fixed_iops_sd=sd, **kw)
            o.attrs['setup'] = ('S2 fused median, IOPs of EnMAP 06-11 (gaps 06-10) of {}, no offset; model {}; '
                                'GRSshallowat {} {}, invRrs {}'.format(src.name, kw, sw.__version__,
                                                                      commit(sw.__file__), commit(invRrs.__file__)))
            tmp = f.with_suffix('.tmp')
            o.to_netcdf(tmp, encoding=enc(o))
            tmp.rename(f)
            log('{}: {:.0f} s'.format(n, time.time() - t0))
        R[n] = flags_int(xr.load_dataset(f))
    if 'lee_check' in R and LEE_S2.exists() and not TEST:
        old = flags_int(xr.load_dataset(LEE_S2))
        for v in ('depth', 'chi2'):
            dd = np.abs(R['lee_check'][v].values - old[v].values)
            log('lee_check against {}: {} max |diff| {:.3g}, NaN pattern equal {}'.format(
                LEE_S2.name, v, np.nanmax(dd), bool(np.array_equal(np.isnan(R['lee_check'][v].values),
                                                                   np.isnan(old[v].values)))))
    if TEST:
        log('test done')
        return
    tabs = {'vs B (lee1999)': score(R, REF['lee_check'] if 'lee_check' in REF else iops_0611(FB, grid)[0], grid,
                                    CLEAR, 'joint fit B (lee1999)')}
    for n in ('F4chl', 'F4s085'):
        if n in R:
            tabs['vs own (' + n + ')'] = score({n: R[n]}, REF[n], grid, CLEAR, 'the hyperspectral fit of ' + n)
    t = pd.concat(tabs, names=['reference'])
    t.to_csv(OUT / 'scores.csv')
    log('done')


if __name__ == '__main__':
    main()
