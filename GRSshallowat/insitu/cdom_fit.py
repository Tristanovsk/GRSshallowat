#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 18 09:38:06 2023

@author: Tristan Harmel
"""

import os, glob
import matplotlib as mpl

import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import xarray as xr

import scipy.optimize as sc

import csv

opj = os.path.join

# Importation des différents de jeux de données des échantillons filtrés récoltés sur l'étang de Thau en Novembre 2022
idir = '/home/arserr/Documents/MALAIGUE/Data/acdom_novembre_2022'

l2_files = glob.glob(opj(idir, 'IDpr*_acs_cdom.l2.csv'))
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

# define function to read and load data into xarray
def acs_reader(file, full=True, wl_common=np.linspace(401,741,80)) :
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
    acoef = df.loc[:, idx_a]
    acoef.columns = acoef.columns.str.replace('A', '').astype(float)
    acoef = acoef.stack()
    acoef.index.rename(['index', 'wl'], inplace=True)
    acoef = acoef.to_xarray()
    acoef = acoef.interp(wl=wl_common)
    acoef.name = 'a_coef'

    # idem for attenuation coefficient array
    ccoef = df.loc[:, idx_c]
    ccoef.columns = ccoef.columns.str.replace('C', '').astype('float')
    ccoef = ccoef.stack()
    ccoef.index.rename(['index', 'wl'], inplace=True)
    ccoef = ccoef.to_xarray()
    ccoef = ccoef.interp(wl=wl_common)
    ccoef.name = 'c_coef'


    # Get temperature

    Topt = df.Topt.to_xarray()

    if full:
        return xr.merge([acoef, ccoef, Topt]).dropna('index')
    else:
        # get mean, median and std
        a_mean = acoef.mean('index')
        a_median = acoef.median('index')
        a_median.name = 'a_coef_median'
        a_std = acoef.std('index')
        a_std.name = 'a_coef_std'
        # get mean, median and std
        c_mean = ccoef.mean('index')
        c_median = ccoef.median('index')
        c_median.name = 'c_coef_median'
        c_std = ccoef.std('index')
        c_std.name = 'c_coef_std'
        return xr.merge([a_mean, a_median, a_std, c_mean, c_median, c_std, Topt.mean('index')])

xarr =[]
for file in l2_files:
    basename = os.path.basename(file)

    args = basename.split('_')
    ID = int(args[0].replace('IDpr',''))
    # print(basename,ID)
    arr = acs_reader(file, full=False, wl_common=wl_common)
    # add coord for ID for concatenation
    arr = arr.assign_coords({'ID': ID})
    xarr.append(arr)

xarr = xr.concat(xarr, dim='ID').sortby('ID')


plt.figure()
xarr.a_coef.plot(hue='ID', col_wrap=3)
plt.show()

# proceed with data fitting
def func(x,a,b,c) :
    return a*np.exp(-b*(x-440))+c

# # simple example
# example = xarr.sel(ID=1) #sel=selection isel=selection par index
# # take the mean
# x = example.a_coef.wl.values
# y = example.a_coef

# popt, pcov = sc.curve_fit(func, x, y,p0=[0.1,0.015,0])
# a_cdom440, Scdom, offset = popt
# plt.figure()
# plt.plot(x,y,c='black',label='data')
# plt.plot(x,func(x,*popt),c='red',label='a_cdom:{:.3f}\n S_cdom {:.4f}'.format(a_cdom440, Scdom))
# plt.legend()


with open('cdom_fit_param.csv', 'w+') as fichier:
    wrt = csv.writer(fichier)
    wrt.writerow(['ID', 'a_cdom440', 'Scdom'])
    for id, xarr_ in xarr.groupby('ID'):
        example = xarr_
        # take the mean
        x = example.a_coef.wl.values
        y = example.a_coef
        popt, pcov = sc.curve_fit(func, x, y, p0=[0.1, 0.015, 0])
        a_cdom440, Scdom, offset = popt

        wrt.writerow([xarr_.ID.values,a_cdom440,Scdom])
        
        plt.figure()
        plt.plot(x, y,'+', c='black', label='data')
        plt.plot(x, func(x, *popt), c='red', label='a_cdom:{:.3f}\n S_cdom {:.4f}'.format(a_cdom440, Scdom))
        plt.legend()
        plt.suptitle('ID:'+str(id))
        plt.savefig('/home/arserr/shallowat/shallowat/plots/S_cdom_fit_ID'+str(id))
        plt.show()

        
pente=pd.read_csv('/home/arserr/shallowat/shallowat/cdom_fit_param.csv', sep=',')
pente.astype(float)
a440 = pente.loc[:, 'a_cdom440']
S = pente.loc[:, 'Scdom']
numero = pente.loc[:, 'ID']

plt.scatter(a440, S, marker='+')
plt.xlabel('a_cdom(440)')
plt.ylabel('Scdom')




    



