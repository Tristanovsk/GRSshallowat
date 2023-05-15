import os
import numpy as np
import xarray as xr
import pandas as pd

import matplotlib.pyplot as plt
import matplotlib as mpl
rc = {"font.family": "serif",
      "mathtext.fontset": "stix"}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]

import invRrs.auxdata.auxdata as ad
import data.water_refractive_index.auxdata as water


water_data =  pd.read_csv('data/iops/purewater_abs_coefficients_v3.dat',skiprows=4,sep='\t')
water_data = water_data.set_index('wl').to_xarray()
temp_corr = pd.read_csv('data/iops/Rottgers_etal_2014_temperature_water_abs_corr.csv',skiprows=5,sep=';')
sal_corr = pd.read_csv('data/iops/Rottgers_etal_2014_salinity_water_abs_corr.csv',skiprows=5,sep=';')

temp_corr= temp_corr.set_index('wavelength').to_xarray()

wl = np.arange(350, 1100, 1)
PsiT = temp_corr.PsiT.interp(wavelength=wl)
# water abs. coef. for T=22 deg C
aw, bbw = ad.iopw().get_iopw(wl)

# PsiT in m-1 K-1
Tmin,Tmax= -20,10
temp_diff = np.arange(Tmin,Tmax,5)


cmap = plt.cm.Spectral_r
norm = mpl.colors.Normalize(vmin=Tmin, vmax=Tmax)
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])

fig, axs = plt.subplots( figsize=(7, 4))
axs.plot(wl,aw,'k-',lw=2,zorder=6)
axs.plot(water_data.wl,water_data.a_coef,'r-',lw=2,zorder=6)
for Tdiff in temp_diff:
    axs.plot(water_data.wl,water_data.a_coef+Tdiff*water_data.PsiT,color=cmap(norm(Tdiff)))
axs.semilogy()
axs.set_xlim(300,2700)
fig.colorbar(sm, ax=axs,  pad=0.15,  format=mpl.ticker.ScalarFormatter(), )
plt.show()

Tdiff=0
wl = water_data.wl.astype(float)
fig, axs = plt.subplots( figsize=(7, 4))
# plot extinction coefficient, i.e., imaginary part of refractive index
aw = water_data.a_coef+Tdiff*water_data.PsiT

k = wl * 1e-9 * aw/(4 *np.pi)
axs.plot(wl,k)
axs.semilogy()

plt.show()
wri = water.water_refractive_index()
water_temp,water_sal = 20,0
nw_r=wri.n_harmel(wl, water_temp, water_sal)

nw=nw_r - 1j *k
nsed=1.65-0.001j
nsed_rel = nsed/nw
plt.figure()
plt.plot(wl,np.imag(nsed_rel))
plt.show()