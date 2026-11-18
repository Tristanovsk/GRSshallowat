#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun  6 10:26:02 2023

@author: arserr
"""

import os
import glob
import matplotlib.pyplot as plt
import xarray as xr
import pandas as pd
import numpy as np
from datetime import datetime

opj = os.path.join

print('Choix de la mission : \n 1 : Mission de Novembre \n 2 : Mission de Juin')
choix=input()

if choix == '1' :
    idir='/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/exo_novembre_2022'
    odir='/home/arserr/shallowat/shallowat/insitu/fig/NOV_2022'
elif choix == '2' :
    idir='/home/arserr/shallowat/shallowat/insitu/data/juin_2023/exo_juin_2023'
    odir='/home/arserr/shallowat/shallowat/insitu/fig/JUN_2023'
else: 
    print('Erreur de choix, veuillez recommencer et choisir 1 ou 2')


EXOfiles_excel = glob.glob(opj(idir, 'EXOSD_*.xlsx'))
EXOfiles = glob.glob(opj(idir, 'EXOSD_*.csv'))



if choix == '1' :
    def read_EXO(file):
        df = pd.read_csv(file, skiprows=23,sep=',').dropna(axis=1)
        df['datetime'] = pd.to_datetime(df.iloc[:,0]+" "+df.iloc[:,1].astype(str))
        df = df.set_index(['datetime'])
        df = df.drop(['Date (MM/DD/YYYY)', 'Time (HH:MM:SS)', 'Time (Fract. Sec)'],axis=1)
        return df.to_xarray()
    
    info=pd.read_csv('/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/info_thau34_nov2022.csv')
    info = info.rename(columns={'Station ID':'ID'})
    info = info.rename(columns={'Profondeur (m)':'depth'})
    info = info.rename(columns={'Visibilité fond' : 'visi_fond'})
    info['ID']=info.ID.str.replace('PR','').astype(int)
    info =info.set_index('ID')
    info_xr = info.to_xarray()
    
elif choix == '2' :
    def read_EXO(file):
        df = pd.read_csv(file, skiprows=24,sep=',').dropna(axis=1)
        df['datetime'] = pd.to_datetime(df.iloc[:,0]+" "+df.iloc[:,1].astype(str))
        df = df.set_index(['datetime'])
        df = df.drop(['Date (MM/DD/YYYY)', 'Time (HH:MM:SS)', 'Time(Fract. Sec)'],axis=1)
        return df.to_xarray()
    info=pd.read_csv('/home/arserr/shallowat/shallowat/insitu/data/juin_2023/info_thau34_jun2023.csv')
    info = info.rename(columns={'Station ID':'ID'})
    info = info.rename(columns={'Profondeur (m)':'depth'})
    info = info.rename(columns={'Visibilité fond' : 'visi_fond'})
    info['ID']=info.ID.str.replace('PR','').astype(int)
    info =info.set_index('ID')
    info_xr = info.to_xarray()

else: 
    print('Erreur de choix, veuillez recommencer et choisir 1 ou 2')



xarr_tot = []
IDlist = []
for file in EXOfiles :
    basename = os.path.basename(file)
    args = basename.split('_')
    ID = int(args[3].replace('.csv', ''))
    IDlist.append(ID)
    xarr = read_EXO(file).assign_coords({'ID':ID})
    xarr_tot.append(xarr)
xarr_tot=xr.concat(xarr_tot,'ID').sortby('ID')

depth_min = 0.6
depth_max=3


if choix=='2' :
    TU_med=xarr_tot.where(xarr_tot.Depth_m>depth_min).where(xarr_tot.Depth_m<depth_max).Turbidity_FNU.median('datetime')
    plt.figure()
    plt.scatter(info_xr.TU_mean_FNU.values,TU_med)
    plt.xlabel('Turbidity LOV')
    plt.ylabel('Turbidity EXO2')
    plt.show()


plt.figure()
for id in xarr_tot.ID.values :
    partial=xarr_tot.where(xarr_tot.Depth_m>depth_min).sel(ID=id)
    plt.plot(partial.Depth_m.values,partial.Turbidity_raw.values,label=str(id))
    plt.xlabel('Depth(m)')
    plt.ylabel('Turbidity raw')
    plt.legend()
plt.show()

# plt.figure()
# for id in xarr_tot.ID.values :
#     plt.plot(xarr_tot.sel(ID=id).Turbidity_FNU.values,label=str(id))
#     plt.xlabel('')
#     plt.ylabel('Turbidity FNU')
#     plt.legend()
# plt.show()
# for ii, table in enumerate(arr):
#     plt.plot(table[:,1],table[:,9],label=("ID=" +str(ii+2)))
#     plt.title('Turbidity')
#     # plt.ylim(-1,0)
#     plt.ylabel('Tu(FNU)')
#     plt.legend(loc='upper right',fontsize=(11))
# plt.show()
