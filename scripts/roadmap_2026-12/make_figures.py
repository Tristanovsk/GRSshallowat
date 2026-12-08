"""
Figures of the roadmap 2027 of GRSshallowat (reports/roadmap_2026-12, Overleaf project 6b187f65472be9f16246cb89),
built after the roadmap of radcalnet_oc (Overleaf 6b1877b7ce219711a3ef2910). Style of the author: Times, large fonts.

    python make_figures.py [activity] [collect]

activity: commits per month and release tags in 2026 of GRSshallowat and of the packages it consumes or feeds
          (git history of ~/Dropbox/Dropbox/work/git)
collect:  figures of the ACTIUM study (notebook/actium/report/fig) copied into figures/ (prefix actium_)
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


if __name__ == '__main__':
    todo = sys.argv[1:] or ['activity', 'collect']
    for name in todo:
        globals()[name]()
