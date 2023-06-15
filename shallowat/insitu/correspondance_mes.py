#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jun 15 11:22:03 2023

@author: arserr
"""

import os,glob
import matplotlib.pyplot as plt
import matplotlib as mpl

import pandas as pd

from mpl_toolkits.axes_grid1 import make_axes_locatable

info=pd.read_csv('/home/arserr/Documents/MALAIGUE/info_thau34_nov2022.csv', sep=',')
info=info.to_numpy()

dff=pd.read_csv('/home/arserr/Documents/MALAIGUE/info_thau34_nov2022.csv', sep=',')


opj =os.path.join

idir = '/home/arserr/Documents/MALAIGUE/Data/trios_novembre_2022'

Rrs_files=glob.glob(opj(idir,'TH_PR*Rrs.xlsx'))
ed_files=glob.glob(opj(idir,'TH_PR*ed.xlsx'))
Ls_files=glob.glob(opj(idir,'TH_PR*Ls.xlsx'))
Lt_files=glob.glob(opj(idir,'TH_PR*Lt.xlsx'))

def trios_reader(file, full=False) :
    
    df=pd.read_excel(file).dropna()
    df=df.to_numpy()
    return (df)


# Rrs_____________________________________________________________________________________________________________________

ID=[]
Rrs_tot=[]
for file in Rrs_files :
    basename=os.path.basename(file)
    args=basename.split('_')
    ID.append(int(args[1].replace('PR','')))
    Rrs=trios_reader(file)
    Rrs_tot.append(Rrs)

wl=Rrs[:,0]

fig,axs=plt.subplots(2,5,figsize=(20,10),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.1, top=1.0, left=0.08, right=0.95,hspace=0.2,wspace=0.05)
axs_=axs.ravel()
for ii,Rrs in enumerate(Rrs_tot) :
    wl=Rrs[:,0]
    param='MES (mg/L)'
    cmap='nipy_spectral_r'
    norm = mpl.colors.Normalize(vmin=0, vmax=10)
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    for i, group in dff.iterrows():
        y = group[param].values
    if isinstance(param, str):
        color = group[param].values[0]
        stitle = param
    else:
        color = group[param]
        stitle = '_'.join(param)

    axs.plot(wl, y, color=cmap(norm(color)), lw=2.5, alpha=0.75)
    divider = make_axes_locatable(axs)
    cax = divider.append_axes('right', size='5%', pad=0.05)
    cbar = fig.colorbar(sm, cax=cax, format=mpl.ticker.ScalarFormatter(),
                    shrink=1.0, fraction=0.1, pad=0)

    axs.tick_params(which='major', length=7)
    
    if info[ii+1,9]=='oui' : 
        axs_[ii].set_title('ID='+str(ii+2)+', '+'Heure : '+info[ii+1,4],color='green')
    elif info[ii+1,9]=='non': 
        axs_[ii].set_title('ID='+str(ii+2)+', '+'Heure : '+info[ii+1,4],color='red')
    else :
        axs_[ii].set_title('ID='+str(ii+2)+', '+'Heure : '+info[ii+1,4],color='black')
    
    axs_[ii].plot(wl, Rrs[:,2:-2])
    axs[0,0].set_ylabel('Calculated Rrs')
    axs[1,0].set_ylabel('Calculated Rrs')
    
        
plt.show()
