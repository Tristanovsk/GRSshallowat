#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May  5 08:37:06 2023

@author: Arthur Serres
"""

import os,glob
import matplotlib as mpl
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import xarray as xr



opj =os.path.join

# Importation des différents de jeux de données des échantillons filtrés récoltés sur l'étang de Thau en Novembre 2022
idir = '/home/arserr/Documents/MALAIGUE/Data/acdom_novembre_2022'
odir=''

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
    # print(atot)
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
        atot_std = atot.mean('index')
        atot_std.name = 'a_tot_std'
        # get mean, median and std
        ctot_mean = ctot.mean('index')
        ctot_median = ctot.median('index')
        ctot_median.name = 'c_tot_median'
        ctot_std = ctot.mean('index')
        ctot_std.name = 'c_tot_std'
        return xr.merge([atot_mean, atot_median, atot_std, ctot_mean, ctot_median, ctot_std, Tmes.mean('index')])

xarrtot = []
for file in l2_files_tot:
    basename = os.path.basename(file)

    args = basename.split('_')
    ID = int(args[0].replace('IDpr', ''))
    arrtot = acs_readertot(file, full=False, wl_common=wl_common)
    # add coord for ID for concatenation
    arrtot = arrtot.assign_coords({'ID': ID})
    xarrtot.append(arrtot)

xarrtot = xr.concat(xarrtot, dim='ID').sortby('ID')


# PARTIE CDOM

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

xarrcdom =[]
for file in l2_files_cdom:
    basename = os.path.basename(file)

    args = basename.split('_')
    ID = int(args[0].replace('IDpr',''))
    # print(basename,ID)
    arrcdom = acs_readercdom(file, full=False, wl_common=wl_common)
    # add coord for ID for concatenation
    arrcdom = arrcdom.assign_coords({'ID': ID})
    xarrcdom.append(arrcdom)

xarrcdom = xr.concat(xarrcdom, dim='ID').sortby('ID')



# On lit le fichier contenant acdom(440) et Scdom obtenus par le fit exponentiels du code cdom_fit et on le convertit
# en xarray avec ID pour coordonnées
fit = pd.read_csv('/home/arserr/shallowat/shallowat/results.csv',sep=',')
fit = fit.set_index('ID')
fit = fit.astype(float)
fit = fit.to_xarray()


# Merging the 2 xarrays into 1 on common ID
xarr = xr.merge([xarrtot, xarrcdom,fit],join="inner")

# Création et ajout de la diffusion b_tot au tableau général
b_tot=xarr.c_tot-xarr.a_tot
b_tot=b_tot.to_dataset(name='b_tot')
xarr=xr.merge([xarr,b_tot])


# # Tracé des figures absorption, atténuation et diffusion pour l'ensemble des échantillons

xarr.a_tot.plot(hue='ID')
plt.savefig('/home/arserr/shallowat/shallowat/plots/absoprtion')
plt.show()
xarr.c_tot.plot(hue='ID')
plt.savefig('/home/arserr/shallowat/shallowat/plots/attenuation')
plt.show()
xarr.b_tot.plot(hue='ID')
plt.savefig('/home/arserr/shallowat/shallowat/plots/diffusion')
plt.show()


# Tracé des figures absorption, atténuation et diffusion pour chaque échantillon séparément

for id in xarr.ID.values :
    partial=xarr.sel(ID=id)
    aref = partial.a_cdom440.values
    S = partial.Scdom.values
    apart=(partial.a_tot)-(aref*np.exp(-S*(xarr.wl.values-440)))
    b_tot=(partial.c_tot)-(partial.a_tot)
    
    fig=plt.figure(str(id))
    plt.subplot(311)
    plt.plot(wl_common,partial.a_tot,label="a_tot")
    plt.plot(wl_common,partial.a_cdom,label="a_cdom")
    plt.plot(wl_common,apart,label="a_part")
    plt.tick_params('x', labelbottom=False)
    plt.ylabel("Absoprtion")
    plt.legend(loc='upper right',fontsize=8)
    
    plt.subplot(312)
    plt.plot(wl_common,partial.c_tot,label="c_tot",color='purple')
    plt.ylabel("Attenuation")
    plt.tick_params('x', labelbottom=False)
    plt.legend(loc='upper right',fontsize=8)
    
    plt.subplot(313)
    plt.plot(wl_common,partial.b_tot,label="b_tot",color='r')
    plt.ylabel("Diffusion")
    plt.xlabel("Wavelength (nm)")
    plt.legend(loc='lower right',fontsize=8)
    
    plt.suptitle('ID='+str(id))
    plt.savefig('/home/arserr/shallowat/shallowat/plots/a_b_c_ID'+str(id))
    plt.show()



