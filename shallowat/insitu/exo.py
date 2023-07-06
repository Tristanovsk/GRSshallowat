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

idir = '/home/arserr/shallowat/shallowat/insitu/data/exo_novembre_2022'

EXOfiles = glob.glob(opj(idir, 'EXOSD_*.xlsx'))


def read_EXO(file):
    df = pd.read_excel(file, skiprows=23)
    df = df.to_numpy()
    return(df)


arr = []
IDlist = []
for file in EXOfiles:
    basename = os.path.basename(file)

    args = basename.split('_')
    ID = args[3]
    IDlist.append(ID)

    EXO = read_EXO(file)
    arr.append(EXO)

def conversion_datetime_to_str (table) :
    for elt in table :
        elt=datetime.strftime(elt)

for ii, table in enumerate(arr):
    plt.plot(table[:,7],label=("ID=" +str(ii+2)))
    plt.title('Conductivité')
    # plt.ylim(-1,0)
    plt.ylabel('Cond µS/cm')
    plt.legend(loc='upper right',fontsize=(11))
plt.show()
