'''
ACTIUM Sentinel-2 rerun with an offset per date and the hGRS 2.1.0 IOPs
(ROADMAP section 3ter, "S2 rerun with an offset per date and the 2.1.0
hyperspectral IOPs"; ROADMAP_fusion phase B).

The S2 runs of `actium_fusion_s2.ipynb` (whole gulf, 20 November) had no
offset, and their fixed IOPs came from the hyperspectral fusion on hGRS 2.0
(e186d8d). Over the deep water S2 is darker than the model with those IOPs
(0.90-0.94 of EnMAP on the same day), and the fit adds black bottoms at about
4 m. Here:

1. The same dates as on 20 November (cached GRS L2A subsets in
   `data/actium/fusion_s2`, same selection rules), harmonized to the median band
   centres, fused (median), repeatability sigma + B1 down-weighted.
2. IOPs fixed to joint fit B on hGRS 2.1.0 (`fusion_v2.1.0/retrieval_joint3_B0_step4.nc`):
   geometric mean of its three dates; log10 sd = sqrt(mean of the per-date
   log10 sd^2 + variance of log10 over the dates), the change of the water
   between the dates counted in the uncertainty.
3. Offset per date (flat, `offset=True`), Gaussian prior Rrs(1610) of the date
   (NIR/SWIR residual of GRS) +- OFFSET_SD; for the fused median, the median
   Rrs(1610) of the dates.
4. Runs (in `data/actium/fusion_s2/offset_v2.1.0`):
   - joint fit of the dates, free IOPs, offset;
   - one date (the clearest), B IOPs, offset;
   - fused median, B IOPs, offset;
   - fused median, B IOPs, no offset (control: effect of the IOPs alone);
   - fused median, B IOPs exact (no propagated IOP uncertainty), offset: are
     the false bottoms of the clearly deep water due to the IOP sd? (no: same fit);
   - fused median, IOPs of the EnMAP 06-11 date of B (same day as S2C), offset:
     are they due to the clearer water of the mean of the three dates?
     (false bottoms 20 -> 6 %, all black: the mean of the dates mixes their
     chl/CDOM partitions);
   - the same with the gaps of EnMAP 06-11 filled with EnMAP 06-10: full area;
   - with these IOPs, a gain instead of the offset (`band_bias`, S2 divided by the gain before
     the fit): per band, the median ratio S2C / EnMAP 06-11 over the water seen by both on the
     same day (hGRS 2.1.0, band offsets of joint fit B), without and with the offset; a flat
     gain of 0.90; and the control with neither gain nor offset.
   - IOPs from the optically deep neighbours, for S2 dates without a hyperspectral scene
     (no offset, no gain): log10 IOPs of the neighbour pixels spread by a normalized Gaussian
     average (NB_SCALES, the first scale that reaches a pixel), log10 sd = sqrt(local variance +
     mean fit sd^2). Neighbours: the clearly deep water (EMODnet) or the pixels optically deep
     in the S2 fit with free IOPs (no bathymetry). IOPs: those of that free fit (deep water
     without bottom), or, as a control of the interpolation alone, those of EnMAP 06-11.
   - turbidity factor, for the same dates: the chl/CDOM/particle partition of a hyperspectral date
     times one factor k per pixel on the three IOPs, profiled over TF_GRID (log10 k; parabola at the
     minimum of the cost of the retained model), then fitted with the IOPs times k. Partitions: the
     06-11 IOPs of the clearly deep neighbours (does k recover the more turbid water over the flats?),
     the 06-11 IOPs per pixel (does k drift from 1 where the IOPs are right?), PRISMA 06-02 per pixel
     (another date, 4-19 days from the S2 dates), and that one without k. Also: chl and ag440 of the
     deep neighbours, bbp550 free (a turbidity of the particles only, fitted).
   - deep-water factor: k of the pixels that the fit with k calls optically deep (where k is determined),
     among the clearly deep water or all of them (no bathymetry), spread to the other pixels like the
     deep-neighbour IOPs (NB_SCALES), times the partition of the pixel (06-11, PRISMA 06-02; the 06-11 deep
     neighbours with the clearly deep water only).
   - habitat turbidity: bbp550 of these IOPs times one factor per habitat class (bare, sparse, dense seagrass)
     and depth bin of joint fit B (habitat and depth known independently of the S2 fit), profiled on
     HF_GRID over the summed cost of each group, then a final fit (PRISMA 06-02 and the 06-11 deep
     neighbours, each with its k_d).
5. Against joint fit B (reference, `joint_best` 'low'): depth MdAD, same
   deep/shallow class, false bottoms of the clearly deep water, habitat kappa,
   stations; black and bright bottoms; the 20 November runs scored the same way.

Every run is skipped when its file exists. Run from this folder:
    runjob -m 12G -n actium_s2_offset -- python rerun_s2_offset.py
`--test`: a 40 x 40 pixel window of the Arachtos delta, in `offset_v2.1.0/test`.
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
from GRSshallowat.image import invert_image, invert_image_multi  # noqa: E402
from GRSshallowat.flags import black_bottom, bright_bottom  # noqa: E402

S2DIR = at.DATA / 'fusion_s2'
TEST = '--test' in sys.argv
OUT = S2DIR / 'offset_v2.1.0' / ('test' if TEST else '')
FB = at.DATA / 'fusion_v2.1.0' / 'retrieval_joint3_B0_step4.nc'
PERIOD = ('2026-05-25', '2026-06-25')
MIN_VALID = 0.6
MAX_DATES_JOINT = 8
B1_SIGMA = 3e-3
OFFSET_SD = 5e-4
IOPS = ('chl', 'ag440', 'bbp550')
N_JOBS = 16
NB_SCALES = (2000., 8000.)   # m, Gaussian sd of the deep-neighbour interpolation
NB_MIN_WEIGHT = 0.02         # share of the kernel on neighbour pixels to accept a scale
NB_CHI2_MAX = 3.             # optically deep neighbours of the free fit: chi2_deep below
TF_GRID = np.arange(-0.5, 1.26, 0.25)   # log10 of the turbidity factor, profiled
HF_GRID = np.arange(-1., 1.01, 0.25)    # log10 of the factor on bbp550 per habitat class and depth, profiled
HF_MIN_PX = 200                         # pixels of a habitat group to fit its factor
EXPECTED_DATES = {'06-06 S2B', '06-13 S2A', '06-21 S2C'}   # dates of the 20 November joint fit
enc = lambda ds: {v: {'dtype': 'float32', 'zlib': True} if ds[v].dtype.kind == 'f' else {'zlib': True}  # noqa: E731
                 for v in ds.data_vars}
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 30)


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def cached(name, make):
    f = OUT / name
    if not f.exists():
        t = time.time()
        o = make()
        tmp = f.with_suffix('.tmp')
        o.to_netcdf(tmp, encoding=enc(o))
        tmp.rename(f)
        log('{} written ({:.0f} s)'.format(name, time.time() - t))
    return xr.load_dataset(f)


def flags_int(o):
    return o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32')) if 'flags_shallowat' in o else o


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    import invRrs
    log('GRSshallowat', sw.__version__, sw.__file__, '| invRrs', invRrs.__version__, invRrs.__file__)

    # 1. dates (whole-gulf caches of the notebook, same selection)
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
                   if (CLEAR & v).any() else np.nan,
                   'Rrs1610 deep (1e-4)': 1e4 * float(np.nanmedian(d.Rrs_swir.values[CLEAR & v])) if (CLEAR & v).any()
                   else np.nan}
    qc = pd.DataFrame(rows).T
    r = qc['Rrs560 deep (1e-3)']
    qc['outlier'] = np.abs(r - r.median()) > 3 * 1.4826 * np.abs(r - r.median()).median()
    qc['kept'] = (qc['valid water (%)'] >= 100 * MIN_VALID) & ~qc.outlier
    log('dates:\n' + qc.round(2).to_string())
    SEL = {k: d for k, d in DATES.items() if qc.kept[k]}
    JD = list(qc[qc.kept].sort_values('valid water (%)', ascending=False).index[:MAX_DATES_JOINT])
    if set(JD) != EXPECTED_DATES:
        log('WARNING: dates {} differ from the 20 November run {}'.format(JD, sorted(EXPECTED_DATES)))
    best_date = JD[0]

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
    del DATES, SEL, stats   # memory: only HS (the selected dates) and fused are needed below

    # 2. IOPs of joint fit B (hGRS 2.1.0)
    B = flags_int(xr.load_dataset(FB)).sel(x=grid.x, y=grid.y)
    assert np.array_equal(B.x, grid.x) and np.array_equal(B.y, grid.y), 'grid of joint fit B differs from the S2 grid'
    IOP, IOP_SD = {}, {}
    for n in IOPS:
        lg = np.log10(B[n])
        IOP[n] = 10 ** lg.mean('date')
        IOP_SD[n] = np.sqrt((B[n + '_log10_sd'] ** 2).mean('date') + lg.var('date'))
    log('IOPs of joint fit B over the S2 water, median (log10 sd median):',
        {n: (round(float(IOP[n].median()), 4), round(float(IOP_SD[n].median()), 3)) for n in IOPS})

    em = sw.load_bottom().reflectance.sel(name=at.ENDMEMBERS)
    off_kw = dict(offset=True, offset_prior='Rrs_swir', offset_sd=OFFSET_SD)

    # IOPs of one date of joint fit B: EnMAP 11 June, same day as S2C (50 min apart)
    IOP11 = {n: B[n].sel(date='EnMAP 06-11') for n in IOPS}
    IOP11_SD = {n: B[n + '_log10_sd'].sel(date='EnMAP 06-11') for n in IOPS}
    # EnMAP 06-11, gaps filled with EnMAP 06-10 (same pixel, IOPs and sd of that date)
    gap = np.isnan(IOP11['chl'])
    IOP1110 = {n: IOP11[n].where(~gap, B[n].sel(date='EnMAP 06-10')) for n in IOPS}
    IOP1110_SD = {n: IOP11_SD[n].where(~gap, B[n + '_log10_sd'].sel(date='EnMAP 06-10')) for n in IOPS}
    log('EnMAP 06-11 IOPs: {} px, + {} px filled with EnMAP 06-10'.format(
        int(np.isfinite(IOP11['chl']).sum()), int((gap & np.isfinite(IOP1110['chl'])).sum())))
    log('IOPs over the clearly deep water, median: geometric mean of B {} | EnMAP 06-11 {}'.format(
        {n: round(float(np.nanmedian(IOP[n].values[CLEAR])), 4) for n in IOPS},
        {n: round(float(np.nanmedian(IOP11[n].values[CLEAR])), 4) for n in IOPS}))

    # gain of S2 against the hyperspectral L2A: S2C / EnMAP 06-11 (hGRS 2.1.0, band offsets of joint fit B),
    # same day 50 min apart, EnMAP harmonized to the S2 bands; median ratio over all the water seen by both
    s2c = xr.load_dataset(S2DIR / 'S2_S2C_20260611T092031.nc')
    en = xr.load_dataset(at.DATA / 'hgrs_v2.1.0' / 'enmap11_gulf.nc').sel(wl=slice(432., 720.))
    en = at.apply_offset(en, np.load(at.DATA / 'hgrs_v2.1.0' / 'band_offset_enmap11.npz')['offset'])
    eh = ft.harmonize(en[['Rrs']], CEN, FW).Rrs.sel(x=grid.x, y=grid.y)
    s2h = ft.harmonize(s2c[['Rrs']], CEN, FW).Rrs.sel(x=grid.x, y=grid.y)
    both = (np.isfinite(eh).all('wl') & np.isfinite(s2h).all('wl')).values
    GAIN = np.nanmedian(s2h.values[:, both] / eh.values[:, both], axis=1) if both.any() else np.ones(len(CEN))
    GAIN_FLAT = 0.90
    log('S2C / EnMAP 06-11 gain per band ({} px): {}; flat gain {}'.format(int(both.sum()), np.round(GAIN, 3), GAIN_FLAT))
    del s2c, en, eh, s2h   # memory: the fits run in N_JOBS processes

    def single(ds, offset, exact=False, iops=None, iops_sd=None, gain=None):
        iops, iops_sd = (IOP, IOP_SD) if iops is None else (iops, iops_sd)
        kw = dict(sigma_band=SIG, solver='lm', fixed_iops=iops, fixed_iops_sd=None if exact else iops_sd)
        if gain is not None:
            kw['band_bias'] = np.broadcast_to(gain, (len(CEN),)) - 1.
        if offset:
            kw.update(off_kw)
        return invert_image(ds, em, n_jobs=N_JOBS, chunk_size=200, **kw)

    # 3. runs
    R = {}
    R['joint {} dates, free IOPs, offset'.format(len(JD))] = cached(
        'retrieval_s2_joint_offset.nc', lambda: invert_image_multi(
            [HS[k] for k in JD], em, names=JD, date_kw=[dict(sigma_band=SIG, offset_prior='Rrs_swir',
                                                             offset_sd=OFFSET_SD)] * len(JD),
            offset=True, n_jobs=N_JOBS, chunk_size=200, backend='threads'))
    R['one date ({}), B IOPs, offset'.format(best_date)] = cached(
        'retrieval_s2_one_Biops_offset.nc', lambda: single(HS[best_date], True))
    R['fused median, B IOPs, offset'] = cached('retrieval_s2_fused_Biops_offset.nc', lambda: single(fused, True))
    R['fused median, B IOPs, no offset'] = cached('retrieval_s2_fused_Biops.nc', lambda: single(fused, False))
    R['fused median, B IOPs exact, offset'] = cached('retrieval_s2_fused_Biops_exact_offset.nc',
                                                     lambda: single(fused, True, exact=True))
    R['fused median, B EnMAP 06-11 IOPs, offset'] = cached(
        'retrieval_s2_fused_B0611iops_offset.nc', lambda: single(fused, True, iops=IOP11, iops_sd=IOP11_SD))
    R['fused median, B EnMAP 06-11 (gaps 06-10) IOPs, offset'] = cached(
        'retrieval_s2_fused_B0611f0610iops_offset.nc', lambda: single(fused, True, iops=IOP1110, iops_sd=IOP1110_SD))
    k11 = dict(iops=IOP1110, iops_sd=IOP1110_SD)
    R['fused median, 06-11 IOPs, no offset'] = cached(
        'retrieval_s2_fused_B0611f0610iops.nc', lambda: single(fused, False, **k11))
    R['fused median, 06-11 IOPs, band gain'] = cached(
        'retrieval_s2_fused_B0611f0610iops_gain.nc', lambda: single(fused, False, gain=GAIN, **k11))
    R['fused median, 06-11 IOPs, band gain, offset'] = cached(
        'retrieval_s2_fused_B0611f0610iops_gain_offset.nc', lambda: single(fused, True, gain=GAIN, **k11))
    R['fused median, 06-11 IOPs, flat gain 0.90'] = cached(
        'retrieval_s2_fused_B0611f0610iops_gainflat.nc', lambda: single(fused, False, gain=GAIN_FLAT, **k11))
    # IOPs from the optically deep neighbours (no offset, no gain)
    from scipy.ndimage import gaussian_filter
    px = float(abs(grid.x[1] - grid.x[0]))

    def spread(lg, s2, mask):
        '''log10 values and variances of the `mask` pixels spread by a normalized Gaussian average (NB_SCALES)'''
        m = mask & np.isfinite(lg) & np.isfinite(s2)
        v, sd = np.full(lg.shape, np.nan), np.full(lg.shape, np.nan)
        for L in NB_SCALES:
            g = lambda a: gaussian_filter(np.where(m, a, 0.), L / px, mode='constant')  # noqa: E731
            w = g(np.ones_like(lg))
            ok = np.isnan(v) & (w >= NB_MIN_WEIGHT)
            w = np.maximum(w, 1e-12)
            mu = g(lg) / w
            var = np.clip(g(lg ** 2) / w - mu ** 2, 0., None)
            v[ok], sd[ok] = mu[ok], np.sqrt(var + g(s2) / w)[ok]
        rest = np.isnan(v)
        v[rest], sd[rest] = np.median(lg[m]), np.sqrt(np.var(lg[m]) + np.median(s2[m]))
        return v, sd

    def neighbours(iops, iops_sd, mask):
        out, out_sd = {}, {}
        for n in IOPS:
            v, sd = spread(np.log10(np.asarray(iops[n], dtype=float)), np.asarray(iops_sd[n], dtype=float) ** 2, mask)
            out[n] = xr.DataArray(10 ** v, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
            out_sd[n] = xr.DataArray(sd, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
        return out, out_sd

    # free IOPs on one date or the fused median: 5 bands for 3 IOPs + depth + 2 fractions is not fitted
    # (status -1); one end-member (white sand, fraction 1 with sum_to_one) leaves 4 parameters, so that the
    # test of the optically deep water (fit of the 3 IOPs without bottom) runs and gives the deep IOPs
    F = cached(   # source of the IOPs only, not scored (one end-member: no habitat)
        'retrieval_s2_fused_free_sand.nc', lambda: invert_image(fused, em.isel(name=[0]), n_jobs=N_JOBS,
                                                                chunk_size=200, sigma_band=SIG, solver='lm',
                                                                sum_to_one=True))
    fdeep = (F.optically_deep == 1).values & (F.chi2_deep < NB_CHI2_MAX).values
    log('free fit: optically deep {:.1f} % of the water, {:.1f} % of the clearly deep water; IOPs over the '
        'clearly deep water, median: {}'.format(
            100 * np.mean(fdeep[np.isfinite(F.chi2.values)]), 100 * np.mean(fdeep[CLEAR]),
            {n: round(float(np.nanmedian(F[n].values[CLEAR & fdeep])), 4) for n in IOPS}))
    FS, FS_SD = {n: F[n] for n in IOPS}, {n: F[n + '_log10_sd'] for n in IOPS}
    NB = {'06-11 IOPs of the clearly deep neighbours': ('retrieval_s2_fused_nb_B0611_clear.nc',
                                                         neighbours(IOP1110, IOP1110_SD, CLEAR)),
          'S2 IOPs of the clearly deep neighbours': ('retrieval_s2_fused_nb_S2_clear.nc',
                                                     neighbours(FS, FS_SD, CLEAR & fdeep)),
          'S2 IOPs of the optically deep neighbours': ('retrieval_s2_fused_nb_S2_od.nc',
                                                       neighbours(FS, FS_SD, fdeep))}
    for k, (f, (iops, sd)) in NB.items():
        R['fused median, ' + k] = cached(f, lambda: single(fused, False, iops=iops, iops_sd=sd))

    # turbidity factor: the chl/CDOM/particle partition of a hyperspectral date, times one factor k per
    # pixel on the three IOPs (no offset, no gain). Not a parameter of the fit: profiled over TF_GRID
    # (log10 k), cost of the retained model min(chi2 with bottom + Akaike penalty, chi2 without), parabola
    # through the lowest grid point and its neighbours (edges: the grid point), then a final fit with the
    # IOPs times k; log10 sd of k (curvature, delta chi2 = 1) added in quadrature to that of the IOPs.
    wl_fit = fused.Rrs.sel(wl=slice(None, 720.))
    nb = np.isfinite(wl_fit).sum('wl').values.astype(float)
    n_sh = 1 + len(em.name)   # depth + fractions (all IOPs fixed)
    (OUT / 'tf').mkdir(exist_ok=True)

    def turbidity(tag, iops, iops_sd):
        cost = []
        for j, lk in enumerate(TF_GRID):
            o = cached('tf/retrieval_s2_fused_tf_{}_{:+.2f}.nc'.format(tag, lk), lambda: single(
                fused, False, iops={n: iops[n] * 10 ** lk for n in IOPS}, iops_sd=iops_sd))
            c_sh = o.chi2.values * np.maximum(nb - n_sh, 1) + 2 * n_sh
            cost.append(np.fmin(c_sh, o.chi2_deep.values * nb))
            del o
        cost = np.array(cost)
        ok = np.isfinite(cost).all(0)
        i = np.where(ok, np.argmin(np.where(np.isfinite(cost), cost, np.inf), 0), 0)
        h = TF_GRID[1] - TF_GRID[0]
        inner = ok & (i > 0) & (i < len(TF_GRID) - 1)
        ii = np.clip(i, 1, len(TF_GRID) - 2)
        cm, c0, cp = (np.take_along_axis(cost, (ii + d)[None], 0)[0] for d in (-1, 0, 1))
        a = (cm - 2 * c0 + cp) / (2 * h ** 2)
        lk = np.where(inner & (a > 0), TF_GRID[ii] + np.where(a > 0, (cm - cp) / (4 * a * h + 1e-30), 0.), TF_GRID[i])
        lk = np.clip(lk, TF_GRID[0], TF_GRID[-1])
        lk_sd = np.where(inner & (a > 0), 1 / np.sqrt(np.where(a > 0, a, np.inf)), h)
        lk, lk_sd = np.where(ok, lk, np.nan), np.where(ok, lk_sd, np.nan)
        LK = xr.DataArray(lk, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
        sd_k = xr.DataArray(lk_sd, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
        out = {n: (iops[n] * 10 ** LK).where(np.isfinite(LK)) for n in IOPS}
        out_sd = {n: np.sqrt(iops_sd[n] ** 2 + sd_k ** 2) for n in IOPS}
        edge = ok & ~inner
        log('turbidity factor {}: log10 k median {:.2f} (shallow medium-high of B {:.2f}, clearly deep {:.2f}); '
            'at a grid edge {:.1f} % of the pixels; log10 sd median {:.2f}'.format(
                tag, np.nanmedian(lk), np.nanmedian(lk[SHB]), np.nanmedian(lk[CLEAR]), 100 * edge.sum() / ok.sum(),
                np.nanmedian(lk_sd)))
        return out, out_sd, LK, sd_k

    ref0 = at.joint_best(B)
    SHB = (ref0.confidence >= 2).values
    TFP = {'06-11 IOPs of the clearly deep neighbours': ('nb0611', NB['06-11 IOPs of the clearly deep neighbours'][1]),
           '06-11 IOPs': ('B0611', (IOP1110, IOP1110_SD)),
           'PRISMA 06-02 IOPs': ('P0602', ({n: B[n].sel(date='PRISMA 06-02') for n in IOPS},
                                           {n: B[n + '_log10_sd'].sel(date='PRISMA 06-02') for n in IOPS}))}
    R['fused median, PRISMA 06-02 IOPs'] = cached(
        'retrieval_s2_fused_P0602iops.nc', lambda: single(fused, False, iops=TFP['PRISMA 06-02 IOPs'][1][0],
                                                          iops_sd=TFP['PRISMA 06-02 IOPs'][1][1]))
    TF, TFD = {}, {}
    for k, (tag, (iops, sd)) in TFP.items():
        iops_k, sd_k, LK, LKSD = turbidity(tag, iops, sd)
        TF[k + ' x k'] = iops_k
        o = R['fused median, {} x turbidity factor'.format(k)] = cached(
            'retrieval_s2_fused_tf_{}.nc'.format(tag), lambda: single(fused, False, iops=iops_k, iops_sd=sd_k)
            .assign(log10_k=LK.astype('float32')))
        # deep-water factor: k kept where the fit with k calls the water optically deep (k determined there),
        # among the clearly deep water (bathymetry) or not, spread to the other pixels like the deep-neighbour
        # IOPs; the partition of the pixel times that k, log10 sd of the spread k added in quadrature
        od = (o.optically_deep == 1).values & (o.chi2_deep < NB_CHI2_MAX).values
        for mk, mask in (('clear', CLEAR & od), ('od', od)):
            if tag == 'nb0611' and mk == 'od':
                continue
            v, vsd = spread(LK.values, LKSD.values ** 2, mask)
            kd = xr.DataArray(v, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
            kd_sd = xr.DataArray(vsd, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
            iops_d = {n: iops[n] * 10 ** kd for n in IOPS}
            sd_d = {n: np.sqrt(sd[n] ** 2 + kd_sd ** 2) for n in IOPS}
            name = '{} x k of the {} deep water'.format(k, 'clearly' if mk == 'clear' else 'optically')
            log('{}: {} source px; spread log10 k median: shallow medium-high of B {:.2f}, clearly deep {:.2f}; '
                'log10 sd median {:.2f}'.format(name, int(mask.sum()), np.nanmedian(v[SHB]), np.nanmedian(v[CLEAR]),
                                                np.nanmedian(vsd[SHB])))
            TF[name] = iops_d
            TFD[(tag, mk)] = (name, iops_d, sd_d)
            R['fused median, ' + name] = cached(
                'retrieval_s2_fused_tfd_{}_{}.nc'.format(tag, mk), lambda: single(fused, False, iops=iops_d, iops_sd=sd_d)
                .assign(log10_k=kd.astype('float32')))
    # habitat turbidity: bbp550 of the IOPs x k_d times one factor per habitat class (bare, sparse, dense seagrass)
    # and depth bin (0-1, 1-2, > 2 m) of joint fit B, the habitat and depth known independently of the S2 fit;
    # other pixels (optically deep, low confidence, macroalgae) factor 1. The factor of a group is profiled on
    # HF_GRID: cost of the retained model summed over the pixels of the group (all fitted at each grid value),
    # parabola at the minimum; then a final fit.
    HAB = ft.habitat(B).values
    HB = ref0.depth.where(ref0.confidence >= 2).values
    groups = {}
    for c, cn in ((1, 'bare'), (2, 'sparse'), (3, 'dense')):
        for b, (lo, hi) in enumerate(((0., 1.), (1., 2.), (2., 99.))):
            groups['{} {:g}-{:g} m'.format(cn, lo, hi) if hi < 99 else '{} > {:g} m'.format(cn, lo)] = \
                (HAB == c) & (HB >= lo) & (HB < hi)
    (OUT / 'hab').mkdir(exist_ok=True)
    for (tag, mk) in (('P0602', 'od'), ('nb0611', 'clear')):
        name, iops_d, sd_d = TFD[(tag, mk)]
        cost = []
        for lf in HF_GRID:
            o = cached('hab/retrieval_s2_fused_hab_{}_{}_{:+.2f}.nc'.format(tag, mk, lf), lambda: single(
                fused, False, iops={**iops_d, 'bbp550': iops_d['bbp550'] * 10 ** lf}, iops_sd=sd_d))
            c_sh = o.chi2.values * np.maximum(nb - n_sh, 1) + 2 * n_sh
            cost.append(np.fmin(c_sh, o.chi2_deep.values * nb))
            del o
        cost = np.array(cost)
        allok = np.isfinite(cost).all(0)
        LF = np.zeros(HAB.shape)
        rows = {}
        h = HF_GRID[1] - HF_GRID[0]
        for g, m in groups.items():
            m = m & allok
            if m.sum() < HF_MIN_PX:
                continue
            C = cost[:, m].sum(1)
            i = int(np.argmin(C))
            if 0 < i < len(HF_GRID) - 1:
                a = (C[i - 1] - 2 * C[i] + C[i + 1]) / (2 * h ** 2)
                lf = HF_GRID[i] + (C[i - 1] - C[i + 1]) / (4 * a * h) if a > 0 else HF_GRID[i]
            else:
                lf = HF_GRID[i]
            LF[m] = lf
            rows[g] = {'px': int(m.sum()), 'log10 f': round(float(lf), 3), 'at edge': not 0 < i < len(HF_GRID) - 1,
                       **{'{:+.2f}'.format(v): round(float((C[j] - C.min()) / m.sum()), 3)
                          for j, v in enumerate(HF_GRID)}}
        log('habitat turbidity, {}: log10 factor on bbp550 per group and cost curve (summed cost minus its minimum, '
            'per pixel):\n{}'.format(name, pd.DataFrame(rows).T.to_string()))
        LFa = xr.DataArray(LF, coords={'y': grid.y, 'x': grid.x}, dims=('y', 'x'))
        iops_h = {**iops_d, 'bbp550': iops_d['bbp550'] * 10 ** LFa}
        TF[name + ', habitat factor on bbp550'] = iops_h
        R['fused median, {}, habitat factor on bbp550'.format(name)] = cached(
            'retrieval_s2_fused_hab_{}_{}.nc'.format(tag, mk), lambda: single(fused, False, iops=iops_h, iops_sd=sd_d)
            .assign(log10_f_habitat=LFa.astype('float32')))

    # particles only: chl and ag440 of the deep neighbours, bbp550 free
    nbi, nbs = NB['06-11 IOPs of the clearly deep neighbours'][1]
    R['fused median, 06-11 chl, ag440 of the clearly deep neighbours, bbp550 free'] = cached(
        'retrieval_s2_fused_nb0611_bbpfree.nc', lambda: invert_image(
            fused, em, n_jobs=N_JOBS, chunk_size=200, sigma_band=SIG, solver='lm',
            fixed_iops={n: nbi[n] for n in ('chl', 'ag440')}, fixed_iops_sd={n: nbs[n] for n in ('chl', 'ag440')}))

    OLD = {} if TEST else {'20 Nov: joint 3 dates, free IOPs': S2DIR / 'retrieval_s2_joint.nc',
           '20 Nov: one date, e186d8d IOPs': S2DIR / 'retrieval_s2_one_hyperiops.nc',
           '20 Nov: fused median, e186d8d IOPs': S2DIR / 'retrieval_s2_fused_hyperiops.nc'}
    R = {**{k: xr.load_dataset(f) for k, f in OLD.items() if f.exists()}, **R}
    R = {k: flags_int(o) for k, o in R.items()}

    # 4. offsets
    for k, o in R.items():
        if 'offset' not in o:
            continue
        if 'date' in o.offset.dims:
            v = {str(n): round(1e4 * float(np.nanmedian(o.offset.sel(date=n).values[CLEAR])), 2) for n in o.date.values}
        else:
            v = round(1e4 * float(np.nanmedian(o.offset.values[CLEAR])), 2)
        log('{}: offset, median over the clearly deep water (1e-4 sr-1): {}'.format(k, v))

    # 5. scores against joint fit B
    ref = at.joint_best(B)
    href = ref.depth.where(ref.confidence >= 2).values
    hab_ref = ft.habitat(B).values
    # deep-neighbour IOPs against those of EnMAP 06-11 (gaps 06-10): log10 difference, median and MdAD
    shB = (ref.confidence >= 2).values
    rows = {}
    for k, (f, (iops, sd)) in NB.items():
        for where, msk in (('B shallow, medium-high', shB), ('clearly deep', CLEAR)):
            for n in IOPS:
                d = (np.log10(iops[n]) - np.log10(IOP1110[n])).values[msk]
                d = d[np.isfinite(d)]
                rows[(k, where, n)] = {'median dlog10': np.median(d), 'MdAD log10': np.median(np.abs(d)),
                                       'median sd log10': float(np.nanmedian(sd[n].values[msk])), 'px': d.size}
    for k, iops in TF.items():
        for where, msk in (('B shallow, medium-high', shB), ('clearly deep', CLEAR)):
            for n in IOPS:
                d = (np.log10(iops[n]) - np.log10(IOP1110[n])).values[msk]
                d = d[np.isfinite(d)]
                rows[(k, where, n)] = {'median dlog10': np.median(d), 'MdAD log10': np.median(np.abs(d)),
                                       'median sd log10': np.nan, 'px': d.size}
    log('deep-neighbour and turbidity-factor IOPs against EnMAP 06-11:\n' + pd.DataFrame(rows).T.round(3).to_string())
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
                   'median H - H_B (m)': np.median((h - href)[m]) if m.any() else np.nan,
                   'MdAD (m)': np.median(np.abs(h - href)[m]) if m.any() else np.nan,
                   'same deep/shallow (%)': 100 * np.mean((c[both] == 0) == (cr[both] == 0)),
                   'false bottoms clear (%)': 100 * np.nanmean((c >= 1)[CLEAR & np.isfinite(c)]),
                   'shallow (km2)': float(np.sum(c >= 1)) * 9e-4,
                   'stations shallow retrieved': int(e.notna().sum()),
                   'MdAE (m)': e.abs().median(), 'within 2u': int(v['within 2u'].fillna(False).sum())}
            if ends == 'low':
                sh = (o.optically_deep == 0).values
                bb, br = black_bottom(o).values, bright_bottom(o).values
                row['black (% shallow)'] = 100 * np.mean(bb[sh]) if sh.any() else np.nan
                row['black, median H (m)'] = float(np.nanmedian(o.depth.values[sh & bb])) if (sh & bb).any() else np.nan
                row['bright (% shallow)'] = 100 * np.mean(br[sh]) if sh.any() else np.nan
                row['habitat kappa vs B'] = ft.kappa(hab_ref, ft.habitat(o).values)[1]
            rows[(k, ends)] = row
    tab = pd.DataFrame(rows).T
    tab.index.names = ['run', 'black/bright as']
    log('against joint fit B (hGRS 2.1.0):\n' + tab.round(2).to_string())
    tab.to_csv(OUT / 'scores_vs_jointB.csv')
    log('done')


if __name__ == '__main__':
    main()
