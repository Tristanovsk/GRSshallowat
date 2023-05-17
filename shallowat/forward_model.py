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

plt.figure()
Twater=15

norm = mpl.colors.Normalize(vmin=0, vmax=80)
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
for ii, salinity in enumerate(salinities):

    aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater,salinity=salinity)
    plt.plot(wl,aw, color=cmap(norm(salinity)))

#-----------------------------------------------------
# function for Lee et al 1999 model
#-----------------------------------------------------
datadir = './data'

# parameters back_ssa model
g1 = 0.045
g2 = 0.08
g1sq = g1 ** 2

  
def Rrs2rrs(Rrs, eta=0.52, gamma=1.7):
    return Rrs / (eta + gamma * Rrs)

def rrs2Rrs(rrs, eta=0.52, gamma=1.7):
    return eta * rrs / (1 - gamma * rrs)

def inv_gordon88(rrs):
    deltas = g1 ** 2 + 4 * g2 * rrs
    return (-g1 + np.sqrt(deltas)) / (2 * g2)

def Rrs_to_iops(Rrs, wl_nir_threshold=715):
    '''

    :param Rrs: Remote sensing reflectance above water
    :return:
    '''
    rrs = Rrs2rrs(Rrs)

    u = inv_gordon88(rrs)

    idx = wl > wl_nir_threshold
    bbp = aw[idx] * u[idx] / (1. - u[idx]) - bbw[idx]

    # '_' for retrieved parameters
    bbp_ = bbp.mean()
    bb_ = bbp_ + bbw
    a_ = bb_ / u - bb_

    return a_, bb_


def Rrs_to_u(Rrs):
    deltas = g1sq + 4 * g2 * Rrs
    # simplification first root is the positive one
    return (-g1 + np.sqrt(deltas)) / (2 * g2)

def u_to_Rrs(u):
    return g1 * u + g2 * u ** 2



def abg(a_bg_ref, S_bg, wl_ref=440):
    '''

    :param a_bg_ref:
    :param S_bg:
    :param wl_ref:
    :return:
    '''
    return a_bg_ref * np.exp(-S_bg * (wl - wl_ref))

aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater,salinity=salinity)
bb_tot = bbw +0.2
a_tot= aw + abg(0.1,0.02)



# root = os.path.dirname(os.path.abspath(__file__))
dir = '/DATA/git/insitu_app/shallowat/data/bottom'  # '../data/bottom'

# file from https://doi.pangaea.de/10.1594/PANGAEA.864310
file = opj(dir, 'MoretonBay_Spectra.nc')
refl = xr.open_dataset(file)
kappa = a_tot + bb_tot
u = bb_tot / kappa
Rrs = u_to_Rrs(u)

Rbottom = refl.reflectance.isel(name=14).interp(wl=wl)/np.pi

plt.figure()
Rrs.plot(label='Rrs_dp')
Rbottom.plot(label='Rrs_bottom')

(Rrs +Rbottom * np.exp(-(a_tot + bb_tot))).plot(label='Rrs')
plt.legend()

