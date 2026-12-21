"""
Figures of the roadmap 2027 of GRSshallowat (reports/roadmap_2026-12, Overleaf project 6b187f65472be9f16246cb89),
built after the roadmap of radcalnet_oc (Overleaf 6b1877b7ce219711a3ef2910). Style of the author: Times, large fonts.

    python make_figures.py [activity] [collect] [s2_iops] [s2_no_hyper] [osoaa_du]

activity: commits per month and release tags in 2026 of GRSshallowat and of the packages it consumes or feeds
          (git history of ~/Dropbox/Dropbox/work/git)
collect:  figures of the ACTIUM study (notebook/actium/report/fig) copied into figures/ (prefix actium_)
s2_iops:  Sentinel-2 with the IOPs of joint fit B averaged over the dates or of EnMAP 11 June (confidence maps), and
          the IOPs of each date over the clearly deep water (notebook/actium/rerun_s2_offset.py products)
osoaa_du: D_u of the shallow-water model refitted on the OSOAA finite-depth runs (OSOAA_profile research/finite_depth)
"""
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SERIF = ["Times New Roman", "Nimbus Roman", "Liberation Serif", "STIXGeneral"]
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix", "font.serif": SERIF, 'font.size': 16,
                     'axes.labelsize': 17, 'legend.fontsize': 13, 'xtick.labelsize': 14, 'ytick.labelsize': 14,
                     'axes.titlesize': 17, 'savefig.dpi': 200})
GIT = Path('/home/harmel/Dropbox/Dropbox/work/git')
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/roadmap_2026-12/figures'
OUT.mkdir(parents=True, exist_ok=True)

#: GRSshallowat, its upstream packages (physics, L2A processors and readers) and downstream / validation packages
FAMILIES = {
    'shallow water': ('navy', ['satellite_app/GRSshallowat']),
    'physics and L2A inputs': ('forestgreen', ['vrtc/invRrs', 'satellite_app/hgrs', 'satellite_app/grs',
                                               'satellite_app/GRSdriver', 'satellite_app/grstbx']),
    'products and validation': ('darkorange', ['satellite_app/GRSl2bgen', 'insitu_app/aqua3cs',
                                               'vrtc/radcalnet_oc']),
}


def save(fig, name):
    fig.savefig(OUT / f'{name}.pdf', bbox_inches='tight')
    fig.savefig(OUT / f'{name}.png', bbox_inches='tight')
    plt.close(fig)
    print('written', OUT / f'{name}.pdf')


def git(repo, *args):
    return subprocess.run(['git', '-C', str(GIT / repo), *args], capture_output=True, text=True).stdout.split('\n')


def activity():
    """Commits per month (all branches) and release tags of 2026 (date of the tagged commit), one row per package."""
    rows, tags = [], []
    order = [Path(r).name for _, (_, rr) in FAMILIES.items() for r in rr]
    for fam, (col, repos) in FAMILIES.items():
        for r in repos:
            n = Path(r).name
            rows += [(n, d) for d in git(r, 'log', '--all', '--since=2026-01-01', '--format=%cs') if d]
            fmt = '%(if)%(*committerdate)%(then)%(*committerdate:short)%(else)%(committerdate:short)%(end) ' \
                  '%(refname:short)'
            for line in git(r, 'for-each-ref', f'--format={fmt}', 'refs/tags'):
                if line and line[:10] >= '2026-01-01':
                    tags.append((n, line[:10], line[11:]))
    c = pd.DataFrame(rows, columns=['repo', 'date'])
    c['month'] = pd.to_datetime(c.date).dt.to_period('M')
    t = pd.DataFrame(tags, columns=['repo', 'date', 'tag'])
    t['date'] = pd.to_datetime(t.date)
    months = pd.period_range('2026-01', '2026-12', freq='M')
    m = c.groupby(['repo', 'month']).size().unstack(fill_value=0).reindex(index=order, columns=months, fill_value=0)

    fig, ax = plt.subplots(figsize=(13, 5.6))
    norm = mpl.colors.LogNorm(1, max(2, m.values.max()))
    cmap = mpl.colors.LinearSegmentedColormap.from_list('', ['whitesmoke', 'lightskyblue', 'blue', 'navy'])
    im = ax.imshow(np.ma.masked_equal(m.values, 0), aspect='auto', cmap=cmap, norm=norm,
                   extent=[-0.5, 11.5, len(order) - 0.5, -0.5], interpolation='none')
    for i, n in enumerate(order):
        tt = t[t.repo == n]
        x = (tt.date.dt.month - 1) + (tt.date.dt.day - 1) / 31. - 0.5
        ax.plot(x, np.full(len(x), i), 'v', color='red', mec='k', mew=0.5, ms=9, zorder=3,
                label='release tag' if i == 0 else None)
        ax.text(11.65, i, f'{m.loc[n].sum():d}', va='center', fontsize=13)
    ax.text(11.65, -0.9, 'commits', fontsize=13, ha='left', va='center')
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    for lab, n in zip(ax.get_yticklabels(), order):
        fam = [f for f, (_, rr) in FAMILIES.items() if any(Path(r).name == n for r in rr)][0]
        lab.set_color(FAMILIES[fam][0])
    ax.set_xticks(range(12))
    ax.set_xticklabels(['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'])
    b = 0
    for fam, (col, rr) in FAMILIES.items():
        b += len(rr)
        if b < len(order):
            ax.axhline(b - 0.5, color='k', lw=1)
    cb = fig.colorbar(im, ax=ax, pad=0.08, shrink=0.85)
    cb.set_label('commits per month')
    ax.legend(loc='lower left', framealpha=0.95)
    ax.set_title(f'2026: {len(c)} commits and {len(t)} release tags in the {len(order)} packages of the chain')
    save(fig, 'activity_2026')
    t.to_csv(OUT / 'tags_2026.csv', index=False)


#: ACTIUM figures reused (notebook/actium/report/fig)
COLLECT = ['fusion_depth_confidence.png', 's2_vs_hyper_scatter.png', 'band_offset.png']


def collect():
    src = ROOT / 'notebook/actium/report/fig'
    for f in COLLECT:
        shutil.copy2(src / f, OUT / f'actium_{f}')
        print('copied', OUT / f'actium_{f}')
    # joint fit B on hGRS 2.1.0 (notebook/actium/presentation/make_figures_docs.py)
    shutil.copy2(ROOT / 'docs/source/tutorials/actium_fig/actium_jointB.png', OUT / 'actium_jointB.png')
    print('copied', OUT / 'actium_jointB.png')


def s2_iops():
    """S2 fused median with the IOPs of joint fit B: mean of the dates against EnMAP 11 June (gaps 10 June), no offset."""
    import xarray as xr
    sys.path.insert(0, str(ROOT / 'notebook/actium'))
    import actium_tools as at
    S2 = at.DATA / 'fusion_s2' / 'offset_v2.1.0'
    fl = lambda o: o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32'))  # noqa: E731
    B = fl(xr.load_dataset(at.DATA / 'fusion_v2.1.0' / 'retrieval_joint3_B0_step4.nc'))
    runs = {'joint fit B (PRISMA, EnMAP), reference': (B, 'low'),
            'S2, IOPs of B averaged over the dates': (fl(xr.load_dataset(S2 / 'retrieval_s2_fused_Biops.nc')), 'deep'),
            'S2, IOPs of B on EnMAP 11 June': (fl(xr.load_dataset(S2 / 'retrieval_s2_fused_B0611f0610iops.nc')), 'deep')}
    sc = pd.read_csv(S2 / 'scores_vs_jointB.csv', index_col=[0, 1])
    scores = [None, sc.loc[('fused median, B IOPs, no offset', 'deep')],
              sc.loc[('fused median, 06-11 IOPs, no offset', 'deep')]]
    clear = at.clearly_deep(B.depth.rio.write_crs(at.CRS).rio.set_spatial_dims('x', 'y')).values
    st = at.stations()
    fig = plt.figure(figsize=(20, 10.5), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.45, 1])
    for i, ((title, (o, ends)), s) in enumerate(zip(runs.items(), scores)):
        ax = fig.add_subplot(gs[0, i])
        best = at.joint_best(o, black_bottom=ends, bright_bottom=ends)
        im = ax.imshow(best.confidence, extent=at.extent(o), cmap=at.CONFIDENCE_CMAP, vmin=-0.5, vmax=3.5,
                       interpolation='nearest')
        at.show_stations(ax, st[st.z_field.notna()], labels=False)
        ax.set_xticks([]), ax.set_yticks([])
        sub = '' if s is None else '\nfalse bottoms {:.2g} %, $|H-H_B|$ {:.2f} m, stations {:.2f} m'.format(
            s['false bottoms clear (%)'], s['MdAD (m)'], s['MdAE (m)'])
        ax.set_title(title + sub, fontsize=15)
    cb = fig.colorbar(im, ax=fig.axes[:3], shrink=0.8, aspect=30)
    cb.set_ticks(range(len(at.CONFIDENCE_LABELS)))
    cb.set_ticklabels(at.CONFIDENCE_LABELS)
    names = {'chl': 'Chl (mg m$^{-3}$)', 'ag440': '$a_g(440)$ (m$^{-1}$)', 'bbp550': '$b_{bp}(550)$ (m$^{-1}$)'}
    colors = {'PRISMA 06-02': 'tab:green', 'EnMAP 06-10': 'tab:blue', 'EnMAP 06-11': 'tab:red'}
    for i, (n, lab) in enumerate(names.items()):
        ax = fig.add_subplot(gs[1, i])
        lg = np.log10(B[n].where(B[n] > 0))
        series = {str(d): lg.sel(date=d).values[clear] for d in B.date.values}
        series['geometric mean of the dates'] = lg.mean('date').values[clear]
        lo, hi = np.percentile(np.concatenate([v[np.isfinite(v)] for v in series.values()]), [0.5, 99.5])
        bins = np.linspace(lo - 0.05, hi + 0.05, 70)   # the outliers (a few pixels at the bounds) are left out
        for k, v in series.items():
            ax.hist(v[np.isfinite(v)], bins=bins, histtype='step', lw=3 if 'mean' in k else 2, density=True,
                    color=colors.get(k, 'k'), ls='--' if 'mean' in k else '-', label=k)
        ax.set_xlim(bins[0], bins[-1])
        ax.set_xlabel('log$_{10}$ ' + lab)
        ax.set_yticks([])
        if i == 0:
            ax.set_title('IOPs of joint fit B over the clearly deep water', loc='left', fontsize=15)
            ax.legend(loc='upper left', fontsize=12, frameon=False)
    save(fig, 'actium_s2_iops')


def s2_no_hyper():
    """S2 fused median with the IOPs of another date (PRISMA 2 June): without factor, with a turbidity factor per
    pixel, with the factor of the optically deep water spread to the shallows; the factors, and the stations."""
    import xarray as xr
    sys.path.insert(0, str(ROOT / 'notebook/actium'))
    import actium_tools as at
    S2 = at.DATA / 'fusion_s2' / 'offset_v2.1.0'
    fl = lambda o: o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32'))  # noqa: E731
    ld = lambda f: fl(xr.load_dataset(S2 / f))  # noqa: E731
    sc = pd.read_csv(S2 / 'scores_vs_jointB.csv', index_col=[0, 1])
    runs = {'PRISMA 2 June IOPs': ('retrieval_s2_fused_P0602iops.nc', 'fused median, PRISMA 06-02 IOPs'),
            'x factor k per pixel': ('retrieval_s2_fused_tf_P0602.nc',
                                     'fused median, PRISMA 06-02 IOPs x turbidity factor'),
            'x factor $k_d$ of the deep water': ('retrieval_s2_fused_tfd_P0602_od.nc',
                                                 'fused median, PRISMA 06-02 IOPs x k of the optically deep water')}
    st = at.stations()
    stz = st[st.z_field.notna() & ~st.STATION_ID.isin(['AW3', 'AR2b'])]
    fig = plt.figure(figsize=(20, 11), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.45, 1])
    O = {}
    for i, (title, (f, key)) in enumerate(runs.items()):
        o = O[title] = ld(f)
        s = sc.loc[(key, 'deep')]
        ax = fig.add_subplot(gs[0, i])
        best = at.joint_best(o, black_bottom='deep', bright_bottom='deep')
        im = ax.imshow(best.confidence, extent=at.extent(o), cmap=at.CONFIDENCE_CMAP, vmin=-0.5, vmax=3.5,
                       interpolation='nearest')
        at.show_stations(ax, stz, labels=False)
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_title('S2, {}\nfalse bottoms {:.2g} %, $|H-H_B|$ {:.2f} m, stations {:.2f} m'.format(
            title, s['false bottoms clear (%)'], s['MdAD (m)'], s['MdAE (m)']), fontsize=15)
    cb = fig.colorbar(im, ax=fig.axes[:3], shrink=0.8, aspect=30)
    cb.set_ticks(range(len(at.CONFIDENCE_LABELS)))
    cb.set_ticklabels(at.CONFIDENCE_LABELS)
    for i, (title, lab) in enumerate((('x factor k per pixel', 'per pixel: $\\log_{10} k$'),
                                      ('x factor $k_d$ of the deep water',
                                       'of the optically deep water, spread: $\\log_{10} k_d$'))):
        ax = fig.add_subplot(gs[1, i])
        im = ax.imshow(O[title].log10_k.where(np.isfinite(O[title].chi2)), extent=at.extent(O[title]), cmap='RdBu_r', vmin=-0.6, vmax=0.6,
                       interpolation='nearest')
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_title('turbidity factor ' + lab, fontsize=15)
        fig.colorbar(im, ax=ax, shrink=0.85)
    ax = fig.add_subplot(gs[1, 2])
    ref = fl(xr.load_dataset(S2 / 'retrieval_s2_fused_B0611f0610iops.nc'))
    cases = {'EnMAP 11 June (same day)': ref, **{('PRISMA 2 June' if i == 0 else k): O[k] for i, k in enumerate(O)}}
    colors = ['0.4', 'tab:orange', 'tab:blue', 'tab:red']
    err = {}
    for k, o in cases.items():
        v = at.station_validation(stz, at.joint_best(o, black_bottom='low', bright_bottom='low'))
        e = (v['H best (m)'] - v['field (m)']).where(v['field (m)'] < 3)
        err[k] = pd.Series(e.values, index=stz.STATION_ID.values)
    err = pd.DataFrame(err).dropna(how='all')
    x = np.arange(len(err))
    w = 0.8 / err.shape[1]
    for j, (k, c) in enumerate(zip(err, colors)):
        ax.bar(x + (j - (err.shape[1] - 1) / 2) * w, err[k].values, w, color=c, label=k)
    ax.axhline(0, color='k', lw=0.8)
    ax.set_xticks(x, [f'{s}\n{z:.1f} m' for s, z in zip(err.index, stz.set_index('STATION_ID').z_field[err.index])])
    ax.set_ylabel('$H - H_{field}$ (m)')
    ax.set_title('stations (no bar: not retrieved)', fontsize=15)
    ax.set_ylim(min(-0.8, np.nanmin(err.values) - 0.05), max(0.6, np.nanmax(err.values) + 0.3))
    ax.legend(fontsize=11, frameon=False, loc='upper right', ncol=2)
    save(fig, 'actium_s2_no_hyper')


#: research notebook of OSOAA_profile on finite-depth columns (768 runs over Lambertian bottoms)
FINITE_DEPTH_NB = Path('/home/harmel/Dropbox/Dropbox/work/VRTC/OSOAA_profile/docs/source/tutorials/research/'
                       'finite_depth.ipynb')


def osoaa_du():
    """D_u of the column and bottom terms against OSOAA, and the K ratios Lee / OSOAA.

    Runs the computation cells of the OSOAA_profile notebook research/finite_depth (reading of the LUTs, Lee model
    of GRSshallowat at the geometry of each run, fits of K_C, K_B and D_u) without its figures, then draws them in
    the style of this roadmap.
    """
    import json
    nb = json.load(open(FINITE_DEPTH_NB))
    cells = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
    ns = {'display': lambda *a, **k: None}
    cwd = Path.cwd()
    import os
    os.chdir(FINITE_DEPTH_NB.parent)
    try:
        for i in (0, 3, 4, 5, 7, 10):   # setup, LUTs, Lee model, column fit, bottom fit, D_u fits
            exec(cells[i], ns)
    finally:
        os.chdir(cwd)
    plt.rcParams.update({'axes.grid': False})   # the notebook setup turns the grid on
    sza, form = ns['SZA'], ns['DU_FORMS']
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.6))
    sc = None
    for ax, (name, (d, f, d_ref)), lab in zip(axs[:2], ns['du_data'].items(), ['(a) column', '(b) bottom']):
        s = d[d.sza == sza]
        sc = ax.scatter(s.u, s.Du, c=s.wl, cmap='Spectral_r', vmin=400, vmax=700, s=55, edgecolor='k', lw=0.4)
        u = np.linspace(0, d.u.max() * 1.05, 200)
        ax.plot(u, form['sqrt'][0](d_ref, u), 'k--', lw=1.5, label='Lee et al. (1999)')
        p = ns['tabs'][name].loc['all', ['D0', 'D1']].values
        lbl = (r'$%.2f\,e^{-%.1f\,u}$' if f == 'exp' else r'$%.2f\,(1+%.1f\,u)^{0.5}$') % tuple(p)
        ax.plot(u, form[f][0](p, u), 'k-', lw=2, label='OSOAA refit ' + lbl)
        ax.set_xlabel('$u = b_b/(a+b_b)$')
        ax.set_ylabel('$D_u^{C}$' if f == 'exp' else '$D_u^{B}$')
        ax.set_title(f'{lab}, $\\theta_s$ = {sza:g}°', fontsize=16)
        ax.legend(fontsize=12, frameon=False, loc='lower left' if f == 'exp' else 'upper left')
        ax.minorticks_on()
    cb = fig.colorbar(sc, ax=axs[:2], pad=0.01, aspect=30)
    cb.set_label('wavelength (nm)')
    colfit, botfit = ns['colfit'], ns['botfit']
    c = colfit[colfit.n >= 4].xs(sza, level='sza').ratio_K_C.unstack('chl')
    b = botfit[botfit.n >= 4].xs((sza, ns['RHO']), level=('sza', 'alb')).ratio_K_B.unstack('chl')
    for i, chl in enumerate(c.columns):
        col = plt.cm.viridis(i / max(len(c.columns) - 1, 1))
        axs[2].plot(c.index, c[chl], 'o-', c=col, ms=5, label=f'Chl {chl:g}')
        if chl in b:
            axs[2].plot(b.index, b[chl], 's--', c=col, ms=5, mfc='white')
    axs[2].axhline(1, c='0.5', lw=1)
    axs[2].set_xlabel('wavelength (nm)')
    axs[2].set_ylabel('Lee / OSOAA')
    axs[2].set_title(r'(c) $K_C$ (solid), $K_B$ (dashed, $\rho$ = %g)' % ns['RHO'], fontsize=16)
    axs[2].legend(fontsize=12, frameon=False, title='mg m$^{-3}$', title_fontsize=12)
    axs[2].minorticks_on()
    save(fig, 'osoaa_du_refit')


if __name__ == '__main__':
    todo = sys.argv[1:] or ['activity', 'collect', 's2_iops', 's2_no_hyper', 'osoaa_du']
    for name in todo:
        globals()[name]()
