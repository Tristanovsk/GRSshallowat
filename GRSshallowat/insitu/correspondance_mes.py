#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jun 15 11:22:03 2023

@author: arserr
"""

import os, glob

import numpy as np
import pandas as pd
import xarray as xr

import matplotlib.pyplot as plt
import matplotlib as mpl
from mpl_toolkits.axes_grid1 import make_axes_locatable

rc = {"font.family": "serif", "mathtext.fontset": "stix", 'font.size': 16, 'axes.labelsize': 18}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]

opj = os.path.join

idir = './'
datadir = opj(idir, 'GRSshallowat', 'insitu', 'data')

info = pd.read_csv(opj(datadir, 'info_thau34_nov2022.csv'), sep=',')
info = info.rename(columns={'Station ID':'ID'})
info['ID']=info.ID.str.replace('PR','').astype(int)
info =info.set_index('ID')
info_xr = info.to_xarray()
#info = info.to_numpy()

#dff = pd.read_csv('/home/arserr/Documents/MALAIGUE/info_thau34_nov2022.csv', sep=',')
Rrs_files = glob.glob(opj(datadir,'trios_novembre_2022', 'TH_PR*Rrs.xlsx'))
ed_files = glob.glob(opj(datadir,'trios_novembre_2022', 'TH_PR*ed.xlsx'))
Ls_files = glob.glob(opj(datadir,'trios_novembre_2022', 'TH_PR*Ls.xlsx'))
Lt_files = glob.glob(opj(datadir,'trios_novembre_2022', 'TH_PR*Lt.xlsx'))


def trios_reader(file, full=False):
    df = pd.read_excel(file,index_col=0).dropna()
    # remove last columns with mean and std
    df=df.iloc[:, :-2].stack()
    df.index.names = ('wl', 'date')
    #df = df.to_numpy()
    return df.to_xarray()

#----------------------------------
# Load and reshape data_
#----------------------------------


Rrs_tot = []
for file in Rrs_files:
    basename = os.path.basename(file)
    args = basename.split('_')
    ID=int(args[1].replace('PR', ''))
    Rrs = trios_reader(file).assign_coords({'ID':ID})
    Rrs_tot.append(Rrs)
Rrs_tot=xr.concat(Rrs_tot,'ID').sortby('ID')

#----------------------------------
# Plot Rrs
#----------------------------------
# easy plot
Rrs_tot.plot(col='ID',hue='date',col_wrap=4,add_legend=False)


# with color from auxiliary data
params = ['MES (mg/L)','MES algal (mg/L)','Profondeur (m)']
vmax=[10,3,12]
cmap = plt.cm.nipy_spectral_r

fig, axs = plt.subplots(1, 3, figsize=(20, 5.5), sharey=True, sharex=True)
fig.subplots_adjust(bottom=0.15, top=0.9, left=0.08, right=0.95, hspace=0.2, wspace=0.15)
axs_ = axs.ravel()
for ii, param in enumerate(params):
    axs_[ii].minorticks_on()
    for ID,Rrs in Rrs_tot.groupby('ID'):

        print(ID)
        # compute stats
        Rrs_ = Rrs.median(dim='date')

        # set color value
        norm = mpl.colors.Normalize(vmin=0, vmax=vmax[ii])
        sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
        sm.set_array([])
        color = info_xr[param].sel(ID=ID)
        stitle = '_'.join(param)

        Rrs_.plot(ax=axs[ii], color=cmap(norm(color)), lw=2, alpha=0.75)

    divider = make_axes_locatable(axs_[ii])
    cax = divider.append_axes('right', size='5%', pad=0.05)
    cbar = fig.colorbar(sm, cax=cax, format=mpl.ticker.ScalarFormatter(),
                        shrink=1.0, fraction=0.1, pad=0)
    axs_[ii].set_title(param)
    axs_[ii].set_xlabel('$Wavelength\ (nm)$')
axs[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
plt.savefig('./GRSshallowat/insitu/fig/Rrs_thau2022_mes.png',dpi=300)


fig, axs = plt.subplots(1,1, figsize=(7.5, 5.5), sharey=True, sharex=True)
fig.subplots_adjust(bottom=0.15, top=0.9, left=0.18, right=0.95, hspace=0.2, wspace=0.15)
# set color value
norm = mpl.colors.Normalize(vmin=0, vmax=11)
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])
axs.minorticks_on()
for ID,Rrs in Rrs_tot.groupby('ID'):

    print(ID)
    # compute stats
    Rrs_ = Rrs.median(dim='date')
    color = ID

    Rrs_.plot(ax=axs, color=cmap(norm(color)), lw=2, alpha=0.75,label=str(ID))
plt.legend(fontsize=12)

axs.set_title('ID')
axs.set_xlabel('$Wavelength\ (nm)$')
axs.set_ylabel('$R_{rs}\ (sr^{-1})$')
plt.savefig('./GRSshallowat/insitu/fig/Rrs_thau2022_ID.png',dpi=300)