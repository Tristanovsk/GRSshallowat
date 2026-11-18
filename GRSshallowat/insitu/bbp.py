#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 12 13:33:18 2023

@author: arserr
"""

import os,glob
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import xarray as xr



opj =os.path.join

idir = '/home/arserr/Documents/MALAIGUE/Data/acdom_novembre_2022'

bbp_files=glob.glob(opj(idir, 'IDpr*_bbp.l2.csv'))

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
  
xarrbbp=[]
for file in bbp_files :
    basename = os.path.basename(file)
    args = basename.split('_')
    ID = int(args[0].replace('IDpr', ''))
    arr = bbp_reader(file,full=False)
    arr=arr.assign_coords({'ID' : ID})
    xarrbbp.append(arr)

xarrbbp=xr.concat(xarrbbp,dim='ID').sortby('ID')

xarrbbp.bbp.plot(hue='ID',marker='+')
plt.show()