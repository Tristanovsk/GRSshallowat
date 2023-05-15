import os
import matplotlib as mpl
mpl.use('tkagg')
import numpy as np
import xarray as xr
import pandas as pd

import matplotlib.pyplot as plt


rc = {"font.family": "serif", "mathtext.fontset": "stix", 'font.size': 16, 'axes.labelsize': 18}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]

import shallowat.auxdata as ad

opj = os.path.join


def Rrs2rrs( Rrs,eta=0.52,gamma=1.7):
    return Rrs / (eta + gamma * Rrs)

def rrs2Rrs( rrs,eta=0.52,gamma=1.7):
    return eta * rrs / (1 - gamma * rrs)

iopw = ad.iopw()

#---------------------
# plot correction factor absorption coef. with salinity and temperature
#---------------------
fig,ax=plt.subplots(1,1,figsize=(10,5))

wl_range = slice(350,800)

iopw.PsiS.PsiS.sel(wl=wl_range).plot(x='wl',ax=ax,label='$Corr. Salinity\ (m^{-1}\cdot psu^{-1})$')
iopw.PsiT.PsiT.sel(wl=wl_range).plot(x='wl',ax=ax,label='$Corr.\ Temperature\ (m^{-1}\cdot K^{-1})$')
plt.legend()
ax.minorticks_on()
ax.set_xlabel('Wavelength (nm)')
ax.set_ylabel('Correction factor')
plt.tight_layout()


#---------------------
# plot pure water absorption/backscattering
# Here you can see that there is no big impact of salinity onto absorption (but need to implement for backscattering)
#---------------------
Twaters = [2,8,12,16,20,24,28]
salinities = [0,10,20,30,40,120]
wl=np.linspace(300,1000,1000)

cmap = plt.cm.Spectral_r
norm = mpl.colors.Normalize(vmin=np.min(Twaters), vmax=np.max(Twaters))
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])

fig,axs=plt.subplots(2,3,figsize=(20,10),sharey=True)
fig.subplots_adjust(bottom=0.1, top=1.0, left=0.08, right=0.95,hspace=0.2,wspace=0.05)

axs_=axs.ravel()
for ii, salinity in enumerate(salinities):
    axs_[ii].set_title('PSU={:.1f}'.format(salinity))
    for Twater in Twaters:
        aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater,salinity=salinity)
        axs_[ii].plot(wl,aw, color=cmap(norm(Twater)))
axs[0,0].set_ylabel('$Absorption\ coef.\ (m^{-1})$')
axs[1,0].set_ylabel('$Absorption\ coef.\ (m^{-1})$')
for i in range(3):
    axs[1, i].set_xlabel('$Wavelength\ (nm)$')
fig.colorbar(sm, ax=axs,shrink=0.5,label='$Temperature\ (degC)$' , anchor=(0.5,0),location='top')

# same figure but in log scale
plt.semilogy()