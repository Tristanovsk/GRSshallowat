'''
Simulations of the bottom impact on the remote sensing reflectance of the
Thau lagoon (France), compared with in situ (TriOS) and Sentinel-2 Rrs.

Run from the repository root:

    python examples/thau_bottom_simulations.py

Figures are written to ./fig.
'''

import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from mpl_toolkits.axes_grid1 import make_axes_locatable

import GRSshallowat as sw

opj = os.path.join
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
insitu_dir = opj(root, 'GRSshallowat', 'insitu', 'data')
odir = opj(root, 'fig')
os.makedirs(odir, exist_ok=True)

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'stix', 'font.size': 16, 'axes.labelsize': 18})

wl = np.linspace(350, 950, 601)
sza, vza, azi = 30, 10, 135
depths = [0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9]
# ratio bbp/bp used to get the particulate backscattering from the AC-S data
bbp_ratio = 0.015

# deep water reflectance from invRrs (grow_pow relationship of bb/a, above water)
model = sw.ShallowWater(sza=sza, vza=vza, azi=azi)
bottom = sw.load_bottom(wl=wl)

# in situ IOPs (AC-S) and Rrs (TriOS), June 2023
iops = xr.open_dataset(opj(insitu_dir, 'iop_l2_TH_jun2023.nc'))
iops['bp'] = iops.c_tot - iops.a_tot
trios = xr.open_dataset(opj(insitu_dir, 'surfwater_trios.nc'))

cmap = plt.cm.Spectral_r
norm = mpl.colors.Normalize(vmin=0, vmax=9)


def plot_panel(ax, name, a, bb, Rrs_obs=None):
    rho = bottom.reflectance.sel(name=name)
    ax.minorticks_on()
    axtop = make_axes_locatable(ax).append_axes('top', size=0.8, pad=0)
    rho.plot(ax=axtop, color='gray')
    axtop.set(ylabel='', xlabel='', title=name, xticklabels=[])
    axtop.text(0.01, 0.96, '$R_{bottom}$', ha='left', va='top', transform=axtop.transAxes)
    for depth in depths:
        model.Rrs(a, bb, rho, depth).plot(ax=ax, color=cmap(norm(depth)), label='{} m'.format(depth))
    if Rrs_obs is not None:
        Rrs_obs.plot(ax=ax, c='black', label='in situ', lw=2.5)
    ax.legend(fontsize=12)
    ax.set(xlabel=r'$Wavelength\ (nm)$', ylabel='', title='')


# ----------------------------------
# per station, three bottom types
# ----------------------------------
types = ['Average White Sand', 'Average Zostera muelleri', 'Brown mud']
for ID in trios.ID.values:
    a, bb = sw.water_iops(wl, a_nw=iops.sel(ID=ID).a_tot.interp(wl=wl),
                          bb_p=iops.sel(ID=ID).bp.interp(wl=wl) * bbp_ratio)
    fig, axs = plt.subplots(1, 3, figsize=(22, 7.65), sharey=True, sharex=True)
    fig.subplots_adjust(bottom=0.15, top=0.86, left=0.06, right=0.95, wspace=0.1)
    for ax, name in zip(axs, types):
        plot_panel(ax, name, a, bb, trios.sel(ID=ID).Rrs)
    axs[0].set_ylabel(r'$R_{rs}\ (sr^{-1})$')
    plt.suptitle('Station ID {}'.format(ID))
    plt.savefig(opj(odir, 'Rrs_simu_bottom_ID{}.png'.format(ID)), dpi=300)
    plt.close(fig)

# ----------------------------------
# all bottom types (last station IOPs)
# ----------------------------------
names = bottom.name.values
Ncols = 4
Nrows = int(np.ceil(len(names) / Ncols))
fig, axs_ = plt.subplots(Nrows, Ncols, figsize=(Ncols * 6, Nrows * 7.5), sharey=True)
fig.subplots_adjust(bottom=0.1, top=0.95, left=0.06, right=0.95, hspace=0.2, wspace=0.1)
for ax, name in zip(axs_.ravel(), names):
    plot_panel(ax, name, a, bb)
for ax in axs_.ravel()[len(names):]:
    ax.set_visible(False)
for i in range(Nrows):
    axs_[i, 0].set_ylabel(r'$R_{rs}\ (sr^{-1})$')
plt.savefig(opj(odir, 'Rrs_simu_bottom_all_examples.png'), dpi=300)
plt.close(fig)

# ----------------------------------
# comparison with Sentinel-2 over sandy bottom
# ----------------------------------
s2 = xr.open_dataset(opj(root, 'GRSshallowat', 'data', 's2_thau_Rrs_sand.nc'))
iop_avg = iops.mean('ID')
# replace the measured CDOM absorption by a_cdom(440) = 0.19 m-1, S = 0.017 nm-1
a_cdom_avg = iop_avg.a_cdom_440.values * np.exp(-iop_avg.S_cdom.values * (wl - 440))
a_cdom_s2 = 0.19 * np.exp(-0.017 * (wl - 440))
a, bb = sw.water_iops(wl, a_nw=iop_avg.a_tot.interp(wl=wl) - a_cdom_avg + a_cdom_s2,
                      bb_p=iop_avg.bp.interp(wl=wl) * bbp_ratio)
depth = 2.5
types = ['Average Calerpa taxifolia', 'Average White Sand', 'Average Zostera muelleri',
         'Brown mud', 'Dark brown mud', 'flat - seagrass', 'wet white sand']

fig, axs = plt.subplots(1, 3, figsize=(18, 5), sharex=True, sharey=True)
fig.subplots_adjust(bottom=0.15, top=0.95, left=0.1, right=0.95, wspace=0.1)
for _, group in s2.groupby('time'):
    axs[0].plot(group.wl, group['median'].squeeze(), label=str(group.time.dt.date.values.squeeze()))
Rrs_mean = s2['median'].mean('time')
axs[1].fill_between(Rrs_mean.wl, s2['median'].quantile(0.25, 'time'), s2['median'].quantile(0.75, 'time'),
                    alpha=0.3, color='grey')
axs[1].plot(Rrs_mean.wl, Rrs_mean, c='k', lw=2)
for name in types:
    model.Rrs(a, bb, bottom.reflectance.sel(name=name), depth).plot(ax=axs[2], label=name)
axs[2].plot(Rrs_mean.wl, Rrs_mean, c='k', marker='o', lw=2, label='S2')
for ax in axs:
    ax.axhline(y=0, color='gray', lw=1)
    ax.set_xlabel(r'$Wavelength\ (nm)$')
axs[2].set_title('')
axs[0].set_ylabel(r'$R_{rs}\ (sr^{-1})$')
axs[2].legend(fontsize=10)
axs[0].legend(fontsize=10)
plt.savefig(opj(odir, 'Rrs_S2_simu_examples.png'), dpi=300)
