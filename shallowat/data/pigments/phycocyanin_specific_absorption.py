import os

import numpy as np
import pandas as pd
import xarray as xr


import matplotlib.pyplot as plt
import matplotlib as mpl

plt.rcParams.update({'font.family': 'Times New Roman',
                     'font.size': 18, 'axes.labelsize': 20,
                     })
rc = {"font.family": "serif",
      "mathtext.fontset": "stix"}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]


opj = os.path.join

file = './data/pigments/phycocyanin_abs.csv'
ofile='./data/pigments/phycocyanin_spec_abs.csv'
ds = pd.read_csv(file,skiprows=4,index_col=0).to_xarray()

def gauss(x, a, x0, sigma):
    return a*np.exp(-(x-x0)**2/(2*sigma**2))

wl = np.arange(350, 1200)
# norm_dst = gauss(wl,1.03,615,31)
# for i,wl_ in enumerate(wl):
#     print(wl_,',',norm_dst[i])

ds_= ds.interp(wl=wl,method='cubic',kwargs={"fill_value": 0})
ds.absorbance.plot()
ds_.absorbance.plot()

# create specific absorption coef. specific to phycocyanin concentration (mg PC / m2)
# from Simis and Kauko, 2012: at 620nm --> a* = 0.007 mg/m2
max_abs = ds_.absorbance.max()
conv = 0.007 / max_abs
aspec = ds_ *conv
aspec = aspec.rename({'absorbance':'a_spec'})

aspec.a_spec.plot()
aspec.to_dataframe().to_csv(ofile)
