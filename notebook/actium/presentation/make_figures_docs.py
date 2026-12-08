"""
Figures of the ACTIUM case study of the documentation (docs/source/tutorials/actium.rst).

    python make_figures_docs.py

- actium_jointB.png: joint fit B of PRISMA 2 June + EnMAP 10 and 11 June 2026 (hGRS 2.1.0,
  data/actium/fusion_v2.1.0/retrieval_joint3_B0_step4.nc): depth of medium and high confidence,
  uncertainty, confidence class and habitat class, with the stations;
  actium_jointB_stations.csv: the station validation of joint_best.
- copies (downsized) of the figures of the report (notebook/actium/report/fig): data overview, fusion,
  habitats, Sentinel-2.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from PIL import Image

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import actium_tools as at  # noqa: E402
import fusion_tools as ft  # noqa: E402

OUT = HERE.parents[2] / 'docs/source/tutorials/actium_fig'
OUT.mkdir(parents=True, exist_ok=True)
REPORT = HERE.parent / 'report/fig'
COPY = {'gulf_scenes.png': 'scenes.png', 'band_offset.png': 'band_offset.png',
        'fusion_depth_confidence.png': 'fusion_depth_confidence.png', 'fusion_habitats.png': 'fusion_habitats.png',
        's2_vs_hyper_scatter.png': 's2_vs_hyper_scatter.png', 's2_depth_confidence.png': 's2_depth_confidence.png'}
WIDTH = 1800   # px, docs figures


def joint_b():
    f = at.DATA / 'fusion_v2.1.0' / 'retrieval_joint3_B0_step4.nc'
    o = xr.load_dataset(f)
    o = o.assign(flags_shallowat=o.flags_shallowat.fillna(0).astype('uint32'))
    best = at.joint_best(o)
    st = at.stations()
    val = at.station_validation(st, best)
    val.to_csv(OUT / 'actium_jointB_stations.csv')
    print(val.to_string())
    hab = ft.habitat(o)
    ext = at.extent(o)
    conf = best.confidence
    fig, axs = plt.subplots(2, 2, figsize=(16, 10.5), constrained_layout=True)
    panels = [
        (best.depth.where(conf >= 2), at.cmocean.cm.deep, 0, 6, 'depth $H$ (m), medium and high confidence', None),
        (best.depth_u, at.cmocean.cm.amp, 0, 2, 'uncertainty $u$ (m)', None),
        (conf, at.CONFIDENCE_CMAP, -0.5, 3.5, 'confidence', at.CONFIDENCE_LABELS),
        (hab, ft.HABITAT_CMAP, -0.5, 4.5, 'habitat (bottom fractions)', ft.HABITAT_LABELS)]
    for ax, (v, cm, lo, hi, title, labels) in zip(axs.flat, panels):
        im = ax.imshow(v, extent=ext, cmap=cm, vmin=lo, vmax=hi, interpolation='nearest')
        cb = fig.colorbar(im, ax=ax, shrink=0.8)
        if labels:
            cb.set_ticks(range(len(labels)))
            cb.set_ticklabels(labels)
        ax.set_title(title)
        at.show_stations(ax, st[st.z_field.notna()], labels=False)
        at.draw_regions(ax, fontsize=9)
    fig.suptitle('ACTIUM, joint fit of PRISMA (2 June) and EnMAP (10, 11 June 2026), hGRS 2.1.0')
    fig.savefig(OUT / 'actium_jointB.png', dpi=110)
    plt.close(fig)
    area = float((o.x[1] - o.x[0]) ** 2) / 1e6
    for k, lab in enumerate(at.CONFIDENCE_LABELS):
        print(f'{lab}: {float((conf == k).sum()) * area:.1f} km2')
    for k, lab in enumerate(ft.HABITAT_LABELS):
        print(f'{lab}: {float((hab == k).sum()) * area:.1f} km2')


def copies():
    for src, dst in COPY.items():
        im = Image.open(REPORT / src)
        if im.width > WIDTH:
            im = im.resize((WIDTH, round(im.height * WIDTH / im.width)), Image.LANCZOS)
        im.convert('RGB').save(OUT / dst, optimize=True)
        print('written', OUT / dst)


if __name__ == '__main__':
    joint_b()
    copies()
