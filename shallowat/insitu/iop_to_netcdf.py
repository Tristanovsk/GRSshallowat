#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May  5 08:37:06 2023

@author: Arthur Serres
"""

import os,glob
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import xarray as xr
import csv
import scipy.optimize as sc

opj =os.path.join
idir = '/DATA/projet/magellium/malaigue/data/thau_jun2023/L2-iop'

# Importation des différents de jeux de données des échantillons filtrés récoltés sur l'étang de Thau en Novembre 2022
# idir = '/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/acdom_novembre_2022'

bbp_files=glob.glob(opj(idir, 'IDpr*_bbp.l2.csv'))
l2_files_tot = glob.glob(opj(idir, 'IDpr*_acs.l2.csv'))
l2_files_cdom = glob.glob(opj(idir, 'IDpr*_acs_cdom.l2.csv'))

wl_common = [400.3, 403.9, 407.5, 410.7, 413.9, 417.4, 421.5, 425.6, 429.9,
       433.8, 437.7, 441.4, 446., 450.4, 455., 459.4, 463.6, 468.2,
       472.7, 477.6, 482.5, 487.1, 491.4, 495.8, 500., 504.7, 509.4,
       514.2, 518.9, 523.7, 528.2, 532.3, 536.8, 541.1, 545.4, 549.3,
       553.8, 558.4, 562.8, 567.1, 571.2, 575.1, 578.8, 582.5, 586.1,
       590.8, 595., 599.4, 603.6, 608.2, 612.5, 616.9, 621.4, 625.4,
       629.4, 633.2, 637., 641., 645.3, 649.8, 653.9, 658.5, 663.1,
       666.9, 671.1, 675., 679.1, 683.2, 687.4, 691.1, 694.7, 698.6,
       702.3, 705.8, 709.5, 713.2, 717.1, 720.5, 724., 727.5, 731.,
       734.2, 737.3, 741.2]

'_____________________________________________________________________________________________________'

# PARTIE TOTAL
# define function to read and load data into xarray
def acs_readertot(file, full=True, wl_common=np.linspace(401, 741, 80)):
    '''
    Open .csv file, load into pandas dataframe and export into xarray
    :param file: full path of the data file (.csv)
    :param full: if True return all data, return mean, median and std otherwise
    :param wl_common: wavelength to reproject spectral data on
    :return: xarray with data loaded
    '''


    df = pd.read_csv(file, sep='\s+', skiprows=1)#, index_col=0)
    idx_a_tot = df.columns.str.contains('a')
    idx_c_tot = df.columns.str.contains('c')

    # construct absorption coefficient array
    atot = df.loc[:, idx_a_tot]
    atot.columns = atot.columns.str.replace('a', '').astype(float)
    atot = atot.stack()
    atot.index.rename(['index', 'wl'], inplace=True)
    atot = atot.to_xarray()
    atot = atot.interp(wl=wl_common)
    atot.name = 'a_tot'

    # idem for attenuation coefficient array
    ctot = df.loc[:, idx_c_tot]
    ctot.columns = ctot.columns.str.replace('c', '').astype('float')
    ctot = ctot.stack()
    ctot.index.rename(['index', 'wl'], inplace=True)
    ctot = ctot.to_xarray()
    ctot = ctot.interp(wl=wl_common)
    ctot.name = 'c_tot'


    # get temperature
    Tmes = df.Tmes.to_xarray()

    if full:
        return xr.merge([atot, ctot, Tmes]).dropna('index')
    else:
        # get mean, median and std
        atot_mean = atot.mean('index')
        atot_median = atot.median('index')
        atot_median.name = 'a_tot_median'
        atot_std = atot.std('index')
        atot_std.name = 'a_tot_std'
        # get mean, median and std
        ctot_mean = ctot.mean('index')
        ctot_median = ctot.median('index')
        ctot_median.name = 'c_tot_median'
        ctot_std = ctot.std('index')
        ctot_std.name = 'c_tot_std'
        return xr.merge([atot_mean, atot_median, atot_std, ctot_mean, ctot_median, ctot_std, Tmes.mean('index')])

def acs_readercdom(file, full=True, wl_common=np.linspace(401,741,80)) :
    '''
    Open .csv file, load into pandas dataframe and export into xarray
    :param file: full path of the data file (.csv)
    :param full: if True return all data, return mean, median and std otherwise
    :param wl_common: wavelength to reproject spectral data on
    :return: xarray with data loaded
    '''


    df = pd.read_csv(file, sep='\s+', skiprows=1)#, index_col=0)
    idx_a = df.columns.str.contains('A')
    idx_c = df.columns.str.contains('C')

    # construct absorption coefficient array
    acdom = df.loc[:, idx_a]
    acdom.columns = acdom.columns.str.replace('A', '').astype(float)
    acdom = acdom.stack()
    acdom.index.rename(['index', 'wl'], inplace=True)
    acdom = acdom.to_xarray()
    acdom = acdom.interp(wl=wl_common)
    acdom.name = 'a_cdom'

    # idem for attenuation coefficient array
    ccdom = df.loc[:, idx_c]
    ccdom.columns = ccdom.columns.str.replace('C', '').astype('float')
    ccdom = ccdom.stack()
    ccdom.index.rename(['index', 'wl'], inplace=True)
    ccdom = ccdom.to_xarray()
    ccdom = ccdom.interp(wl=wl_common)
    ccdom.name = 'c_cdom'


    # Get temperature

    Topt = df.Topt.to_xarray()

    if full:
        return xr.merge([acdom, ccdom, Topt]).dropna('index')
    else:
        # get mean, median and std
        a_mean = acdom.mean('index')
        a_median = acdom.median('index')
        a_median.name = 'a_cdom_median'
        a_std = acdom.mean('index')
        a_std.name = 'a_cdom_std'
        # get mean, median and std
        c_mean = ccdom.mean('index')
        c_median = ccdom.median('index')
        c_median.name = 'c_cdom_median'
        c_std = ccdom.mean('index')
        c_std.name = 'c_cdom_std'
        return xr.merge([a_mean, a_median, a_std, c_mean, c_median, c_std, Topt.mean('index')])


def bbp_reader(file,full=True) :
    df=pd.read_csv(file,sep='\s+')
    idx_bbp=df.columns.str.contains('bbP')
    
    bbp=df.loc[:,idx_bbp]
    bbp.columns=bbp.columns.str.replace('bbP.', '',regex=True).astype(float)
    bbp=bbp.stack()
    bbp.index.rename(['index','wl'],inplace=True)
    bbp=bbp.to_xarray()
    bbp.name='bbp'
    
    if full :
        return bbp.dropna('index')
    else :
        bbp_mean=bbp.mean('index')
        bbp_mean.name = 'bbp'
        bbp_median=bbp.median('index')
        bbp_median.name = 'bbp_median'
        bbp_std=bbp.std('index')
        bbp_std.name = 'bbp_std'
        return xr.merge([bbp_mean,bbp_median,bbp_std])


def func(x,a,b,c) :
    return a*np.exp(-b*(x-440))+c


xarrtot = []
for file in l2_files_tot:
    basename = os.path.basename(file)

    args = basename.split('_')

    ID = int(args[0].replace('IDprTHPR', ''))

    arrtot = acs_readertot(file, full=False, wl_common=wl_common)
    # add coord for ID for concatenation
    arrtot = arrtot.assign_coords({'ID': ID})
    xarrtot.append(arrtot)

xarrtot = xr.concat(xarrtot, dim='ID').sortby('ID')
xarrtot

xarrcdom = []
for file in l2_files_cdom:
    basename = os.path.basename(file)

    args = basename.split('_')

    ID = int(args[0].replace('IDprTHPR', ''))

    # print(basename,ID)
    arrcdom = acs_readercdom(file, full=False, wl_common=wl_common)
    x=arrcdom.wl.values
    y=arrcdom.a_cdom
    popt, pcov = sc.curve_fit(func, x, y, p0=[0.1, 0.015, 0])
    a_cdom440, Scdom, offset = popt
    cdom = xr.Dataset(dict(a_cdom_440=(["ID"], [a_cdom440]),
                           S_cdom=(["ID"], [Scdom])),
                 coords=dict(ID=[ID]),
                attrs = dict(
        description="Fitted CDOM absorption parameters: coef. absorption at 440 nm in m-1, spectral slope",
        ))

    xarrcdom.append(cdom)

xarrcdom = xr.concat(xarrcdom, dim='ID').sortby('ID')

xarrbbp=[]

for file in bbp_files :
    basename = os.path.basename(file)
    args = basename.split('_')

    ID = int(args[0].replace('IDprTHPR',''))
        
    arr = bbp_reader(file,full=False)
    arr=arr.interp(wl=wl_common, kwargs={"fill_value": "extrapolate"})
    arr=arr.assign_coords({'ID' : ID})
    xarrbbp.append(arr)

xarrbbp=xr.concat(xarrbbp,dim='ID').sortby('ID')

xarr = xr.merge([xarrtot,xarrcdom,xarrbbp])

xarr.to_netcdf(opj(idir,'iop_l2.nc'))