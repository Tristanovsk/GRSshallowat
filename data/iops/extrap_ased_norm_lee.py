import os

import numpy as np
import pandas as pd
import xarray as xr
import scipy.optimize
import matplotlib.pyplot as plt

wl = np.arange(300, 1200, 1)
ased_norm = pd.read_csv('./data/iops/ased_normalized_lee2016_raw.csv',skiprows=3,index_col=0).to_xarray()

wl_,a_ = ased_norm.wavelength.values, ased_norm.a_sed_norm.values

def monoExp(x, m, t, b):
    return m * np.exp(-t * (x-440.)) + b
p0 = (1,0.01, 0) # start with values near those we expect
params, cv = scipy.optimize.curve_fit(monoExp, wl_,a_ , p0)
plt.figure()
plt.plot(wl_,a_,'-o')
plt.plot(wl,monoExp(wl,*params),'--r')

wl_extrap = np.arange(300, 400, 10)
extrap = pd.DataFrame({'wl':wl_extrap,'values':monoExp(wl_extrap,*params)}).set_index('wl')
