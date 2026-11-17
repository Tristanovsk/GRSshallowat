# Legacy script (Arthur, 2023): Thau 2022-2023 in situ data vs. Lee et al. (1999) model.
# Paths point to the original author machine; see GRSshallowat.ShallowWater for the packaged model.
import os
import matplotlib as mpl

mpl.use('tkagg')
import numpy as np
import GRSshallowat.auxdata as ad
from invRrs.data.water_refractive_index.auxdata import WaterRefractiveIndex as water_refrac

import os,glob
import matplotlib.pyplot as plt
import xarray as xr
import pandas as pd
import matplotlib as mpl
from mpl_toolkits.axes_grid1 import make_axes_locatable

rc = {"font.family": "serif", "mathtext.fontset": "stix", 'font.size': 16, 'axes.labelsize': 18}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]


opj =os.path.join

print('Choix de la mission : \n 1 : Mission de Novembre \n 2 : Mission de Juin')
choix=input()

if choix == '1' :
    idir='/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/trios_novembre_2022'
    odir='/home/arserr/shallowat/fig/novembre_2022'
elif choix == '2' :
    idir='/home/arserr/shallowat/shallowat/insitu/data/juin_2023/trios_juin_2023'
    odir='/home/arserr/shallowat/fig/juin_2023'
else:
    print('Erreur de choix, veuillez recommencer et choisir 1 ou 2')

if choix == '1':

    info = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/info_thau34_nov2022.csv')
    info = info.rename(columns={'Station ID': 'ID'})
    info = info.rename(columns={'Profondeur (m)': 'depth'})
    info = info.rename(columns={'Visibilité fond': 'visi_fond'})
    info['ID'] = info.ID.str.replace('PR', '').astype(int)
    info = info.set_index('ID')
    info_xr = info.to_xarray()

elif choix == '2':

    info = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/data/juin_2023/info_thau34_jun2023.csv')
    info = info.rename(columns={'Station ID': 'ID'})
    info = info.rename(columns={'Profondeur (m)': 'depth'})
    info = info.rename(columns={'Visibilité fond': 'visi_fond'})
    info['ID'] = info.ID.str.replace('PR', '').astype(int)
    info = info.set_index('ID')
    info_xr = info.to_xarray()
    surfwater_trios = xr.open_dataset('/home/arserr/shallowat/shallowat/insitu/data/juin_2023/surfwater_trios.nc')
else:
    print('Erreur de choix, veuillez recommencer et choisir 1 ou 2')


iopw = ad.iopw()



# ---------------------
# plot correction factor absorption coef. with salinity and temperature
# ---------------------
fig, ax = plt.subplots(1, 1, figsize=(10, 5))

wl_range = slice(350, 800)

# iopw.PsiS.PsiS.sel(wl=wl_range).plot(x='wl',ax=ax,label='$Corr. Salinity\ (m^{-1}\cdot psu^{-1})$')
# iopw.PsiT.PsiT.sel(wl=wl_range).plot(x='wl',ax=ax,label='$Corr.\ Temperature\ (m^{-1}\cdot K^{-1})$')
# plt.legend()
# ax.minorticks_on()
# ax.set_xlabel('Wavelength (nm)')
# ax.set_ylabel('Correction factor')
# plt.tight_layout()


# ---------------------
# plot pure water absorption/backscattering
# Here you can see that there is no big impact of salinity onto absorption (but need to implement for backscattering)
# ---------------------
Twaters = [2, 8, 12, 16, 20, 24, 28]
salinities = [0, 10, 20, 30, 40, 120]
wl = np.linspace(300, 1000, 1000)

cmap = plt.cm.Spectral_r
norm = mpl.colors.Normalize(vmin=np.min(Twaters), vmax=np.max(Twaters))
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])

# fig,axs=plt.subplots(2,3,figsize=(20,10),sharey=True)
# fig.subplots_adjust(bottom=0.1, top=1.0, left=0.08, right=0.95,hspace=0.2,wspace=0.05)
#
# axs_=axs.ravel()
# for ii, salinity in enumerate(salinities):
#     axs_[ii].set_title('PSU={:.1f}'.format(salinity))
#     for Twater in Twaters:
#         aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater,salinity=salinity)
#         axs_[ii].plot(wl,aw, color=cmap(norm(Twater)))
# axs[0,0].set_ylabel('$Absorption\ coef.\ (m^{-1})$')
# axs[1,0].set_ylabel('$Absorption\ coef.\ (m^{-1})$')
# for i in range(3):
#     axs[1, i].set_xlabel('$Wavelength\ (nm)$')
# fig.colorbar(sm, ax=axs,shrink=0.5,label='$Temperature\ (degC)$' , anchor=(0.5,0),location='top')
#
# # same figure but in log scale
# plt.semilogy()
#
# plt.figure()
Twater = 25

norm = mpl.colors.Normalize(vmin=0, vmax=80)
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
for ii, salinity in enumerate(salinities):
    aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
    plt.plot(wl, aw, color=cmap(norm(salinity)))

# -----------------------------------------------------
# function for Lee et al 1999 model
# -----------------------------------------------------
datadir = './data'

# parameters back_ssa model
g1 = 0.045
g2 = 0.08
g1sq = g1 ** 2


def Rrs2rrs(Rrs, eta=0.52, gamma=1.7):
    return Rrs / (eta + gamma * Rrs)


def rrs2Rrs(rrs, eta=0.52, gamma=1.7):
    return eta * rrs / (1 - gamma * rrs)


def Rrs_to_iops(Rrs, wl_nir_threshold=715):
    '''

    :param Rrs: Remote sensing reflectance above water
    :return:
    '''
    rrs = Rrs2rrs(Rrs)

    u = Rrs_to_u(rrs)

    idx = wl > wl_nir_threshold
    bbp = aw[idx] * u[idx] / (1. - u[idx]) - bbw[idx]

    # '_' for retrieved parameters
    bbp_ = bbp.mean()
    bb_ = bbp_ + bbw
    a_ = bb_ / u - bb_

    return a_, bb_


def Rrs_to_u(Rrs):
    deltas = g1sq - 4 * g2 * Rrs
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


def theta_air2water(theta, nw=1.333):
    '''

    :param theta: incident angle in degree
    :param nw: water refractive index
    :return:
    '''
    sin_sza_w = np.sin(np.radians(theta)) / nw
    return np.degrees(np.arcsin(sin_sza_w))


def DuC(u_ratio, a_coef=[1.03, 2.4]):
    return a_coef[0] * (1 + a_coef[1] * u_ratio) ** 0.5


def DuB(u_ratio, a_coef=[1.04, 5.4]):
    return a_coef[0] * (1 + a_coef[1] * u_ratio) ** 0.5


def lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=0, Rrs_deep_only=False):
    wl = a_tot.wl.values
    nw = water_refrac().n_harmel(wl)
    # spectrally dependent
    # sza_w = theta_air2water(sza,nw=nw)
    # set constant for convenience
    sza_w = theta_air2water(sza, nw=np.mean(nw))  # solar zenith angle underwater
    vza_w = theta_air2water(vza)  # view zenith angle underwater

    cos_sza_w = np.cos(np.radians(sza_w))
    cos_vza_w = np.cos(np.radians(vza_w))

    kappa = a_tot + bb_tot
    u = bb_tot / kappa
    rrs_dp = u_to_Rrs(u)

    if Rrs_deep_only:
        return rrs2Rrs(rrs_dp)

    # Lee et al. 1999, Eq. 9
    rrs_tot = rrs_dp * (1 - np.exp(
        -(1 / cos_sza_w + DuC(bb_tot / kappa) / cos_vza_w) * kappa * depth)) + Rbottom / np.pi * np.exp(
        -(1 / cos_sza_w + DuB(bb_tot / kappa) / cos_vza_w) * kappa * depth)

    # get above water Rrs:
    return rrs2Rrs(rrs_tot)


Rrs_files=glob.glob(opj(idir,'TH_PR*Rrs.xlsx'))


def Rrs_reader(file, full=False):
    df = pd.read_excel(file, index_col=0).dropna()
    df = df.iloc[:, :-2].stack()
    df.index.names = ('wl', 'date')
    return df.to_xarray()


# Import des valuers insitu de Rrs_____________________________________________________________________________________________________________________

if choix=='1' :
    Rrs_tot = []
    for file in Rrs_files:
        basename = os.path.basename(file)
        args = basename.split('_')
        ID = (int(args[1].replace('PR', '')))
        Rrs = Rrs_reader(file).assign_coords({'ID': ID})
        Rrs_tot.append(Rrs)
    Rrs_tot = xr.concat(Rrs_tot, 'ID').sortby('ID')

# root = os.path.dirname(os.path.abspath(__file__))
dir = '/home/arserr/shallowat/data/bottom'  #
dir = './shallowat/data/bottom'

# file from https://doi.pangaea.de/10.1594/PANGAEA.864310
file = opj(dir, 'MoretonBay_Spectra.nc')
refl = xr.open_dataset(file)

Rbottom = refl.reflectance.isel(name=-1).interp(wl=wl)

depth_bathy = [2.5,1.5,8.5,4.5,9.0,6.5,4.5,3.0,2.0,1.5]
sza = 30
vza = 10

# -------------------------------------
# -------------------------------------
# add in situ data here for a_t and bbp

fit = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/cdom_fit_param'+choix+'.csv', sep=',')
fit = fit.set_index('ID')
fit = fit.astype(float)
fit = fit.to_xarray()

bbp_insitu = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/bbp_mean'+choix+'.csv', sep=',')
bbp_insitu = bbp_insitu.set_index('ID')
bbp_insitu = bbp_insitu.astype(float)
bbp_insitu = bbp_insitu.to_xarray()

# ratio_bbp = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/param_interp_bbp'+choix+'.csv', sep=',')
# ratio_bbp = ratio_bbp.set_index('ID')
# ratio_bbp = ratio_bbp.astype(float)
# ratio_bbp = ratio_bbp.to_xarray()

plt.figure()
for id in fit.ID.values:
    a_ref = fit.sel(ID=id).a_cdom440.values
    S_ref = fit.sel(ID=id).Scdom.values
    bbp_ref = bbp_insitu.sel(ID=id).bbp_mean.values
    aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
    bb_tot = bbw + bbp_ref
    a_tot = aw + abg(a_ref, S_ref)
    plt.figure(str(id))
    Rrs_dp = lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza, Rrs_deep_only=True)
    Rrs_dp.plot(label='Rrs_dp ID=' + str(id))
    Rbottom.plot(label='Rrs_bottom ID=' + str(id))
    Rrs = lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza)
    Rrs.plot(label='Rrs ID=' + str(id))
    plt.legend()
aw, bbw = ad.iopw().get_iopw(wl)  # , Twater=Twater,salinity=salinity)

# -----------------------------
# final plots
# -----------------------------
# # Utilisation des valeurs bbp mesurées puis moyennées par ID
# bbpref1=[]
# for id in fit.ID.values:
#     size = 0.8
#     types = ['Average White Sand', 'Average Zostera muelleri', 'Brown mud']
#     fig, axs = plt.subplots(1, 3, figsize=(22, 7.5), sharey=True, sharex=True)
#     fig.subplots_adjust(bottom=0.15, top=0.9, left=0.06, right=0.95, hspace=0.12, wspace=0.1)
# # set color value
#     cmap = plt.cm.Spectral_r
#     norm = mpl.colors.Normalize(vmin=0, vmax=9)
#     sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
#     sm.set_array([])
#
#     for i_ax, type in enumerate(types):
#         Rbottom = refl.reflectance.sel(name=type).interp(wl=wl)
#         axs[i_ax].minorticks_on()
#
#         divider = make_axes_locatable(axs[i_ax])
#         axtop = divider.append_axes("top", size=size, pad=0)  # , sharex=axs[i_ax])
#         Rbottom.plot(ax=axtop, color='gray')
#         axtop.set_ylabel('')
#         axtop.text(0.01, 0.96, '$R_{bottom}$',
#                horizontalalignment='left',
#                verticalalignment='top',
#                transform=axtop.transAxes)
#         axtop.set_title(type)
#         axtop.set_xticklabels([])
#         axtop.set_xlabel('')
#         axtop.minorticks_on()
#
#         a_ref = fit.sel(ID=id).a_cdom440.values
#         S_ref = fit.sel(ID=id).Scdom.values
#         bbp_ref1 = bbp_insitu.sel(ID=id).bbp_mean.values
#         aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
#         bb_tot = bbw + bbp_ref1
#         a_tot = aw + abg(a_ref, S_ref)
#         for depth in [0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9]:
#             lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza).plot(ax=axs[i_ax], color=cmap(norm(depth)),
#                                                                   label=str(depth) + ' m')
#         axs[i_ax].set_xlabel('$Wavelength\ (nm)$')
#         axs[i_ax].legend(fontsize=12)
#         plt.suptitle('PR_ID='+str(id))
#     bbpref1.append(bbp_ref1)
#     axs[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
#     plt.savefig('./fig/Rrs_simu_bottom_bbp_real_values'+str(id)+'.png', dpi=300)

# -----------------------------
# # Utilisation des valeurs bbp obtenues par moyenne de diffusion multipliée par le pourcentage de bbp/b-tot
#     bbpref2=[]
#     for id in ratio_bbp.ID.values:
#         size = 0.8
#         types = ['Average White Sand', 'Average Zostera muelleri', 'Brown mud']
#         fig, axs = plt.subplots(1, 3, figsize=(22, 7.5), sharey=True, sharex=True)
#         fig.subplots_adjust(bottom=0.15, top=0.9, left=0.06, right=0.95, hspace=0.12, wspace=0.1)
#     # set color value
#         cmap = plt.cm.Spectral_r
#         norm = mpl.colors.Normalize(vmin=0, vmax=9)
#         sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
#         sm.set_array([])
#
#         for i_ax, type in enumerate(types):
#             Rbottom = refl.reflectance.sel(name=type).interp(wl=wl)
#             axs[i_ax].minorticks_on()
#
#             divider = make_axes_locatable(axs[i_ax])
#             axtop = divider.append_axes("top", size=size, pad=0)  # , sharex=axs[i_ax])
#             Rbottom.plot(ax=axtop, color='gray')
#             axtop.set_ylabel('')
#             axtop.text(0.01, 0.96, '$R_{bottom}$',
#                    horizontalalignment='left',
#                    verticalalignment='top',
#                    transform=axtop.transAxes)
#             axtop.set_title(type)
#             axtop.set_xticklabels([])
#             axtop.set_xlabel('')
#             axtop.minorticks_on()
#
#             a_ref = fit.sel(ID=id).a_cdom440.values
#             S_ref = fit.sel(ID=id).Scdom.values
#             bbp_ref2 = ratio_bbp.sel(ID=id).b_tot_mean.values * (0.01 * ratio_bbp.sel(ID=id).ratio_mean_percent.values)
#             aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
#             bb_tot = bbw + bbp_ref2
#             a_tot = aw + abg(a_ref, S_ref)
#             for depth in [0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9]:
#                 lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza).plot(ax=axs[i_ax], color=cmap(norm(depth)),
#                                                                       label=str(depth) + ' m')
#             axs[i_ax].set_xlabel('$Wavelength\ (nm)$')
#             axs[i_ax].legend(fontsize=12)
#             plt.suptitle('PR_ID='+str(id))
#         bbpref2.append(bbp_ref2)
#         axs[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
#         plt.savefig('./fig/Rrs_simu_bottom_bbp_interp'+str(id)+'.png', dpi=300)
# #
# -----------------------------
# for all bottom reflectances
# -----------------------------

plt.ioff()
types = refl.name.values[:-1]
Ntype = len(types)
Ncols = 4
Nrows = int(np.ceil(Ntype / Ncols))

# set color value
cmap = plt.cm.Spectral_r
norm = mpl.colors.Normalize(vmin=0, vmax=9)
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])
for id in surfwater_trios.ID.values :
    fig, axs_ = plt.subplots(Nrows, Ncols, figsize=(Ncols * 6, Nrows * 7.5), sharey=True)
    fig.subplots_adjust(bottom=0.1, top=0.95, left=0.06, right=0.95, hspace=0.2, wspace=0.1)
    axs = axs_.ravel()
    if info_xr.visi_fond.sel(ID=id).values=='Oui' :
        for i_ax, type in enumerate(types):
            size = 0.8
            Rbottom = refl.reflectance.sel(name=type).interp(wl=wl)
            axs[i_ax].minorticks_on()

            divider = make_axes_locatable(axs[i_ax])
            axtop = divider.append_axes("top", size=size, pad=0)  # , sharex=axs[i_ax])
            Rbottom.plot(ax=axtop, color='gray')
            axtop.set_ylabel('')
            axtop.text(0.01, 0.96, '$R_{bottom}$',
                       horizontalalignment='left',
                       verticalalignment='top',
                       transform=axtop.transAxes)
            axtop.set_title(type)
            axtop.set_xticklabels([])
            axtop.set_xlabel('')
            axtop.minorticks_on()
            for depth in [0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9]:
                lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza).plot(ax=axs[i_ax], color=cmap(norm(depth)),
                                                                          label=str(depth) + ' m')
            surfwater_trios.Rrs.sel(ID=id).plot(ax=axs[i_ax], color='black',label = 'In_Situ '+str(info_xr.sel(ID=id).depth.values))

            axs[i_ax].legend(fontsize=12)
            axs[i_ax].set_xlabel('$Wavelength\ (nm)$')
            axs[i_ax].set_title('')
        for i in range(Nrows):
            axs_[i, 0].set_ylabel('$R_{rs}\ (sr^{-1})$')
        plt.savefig('./fig/Rrs_simu_bottom_all_examples2_ID'+str(id)+'png', dpi=300)
        plt.close()

# Comparaison Rrs modèle de Lee et InSitu pour les points ou le disque de Secchi touche le fond

# if choix=='1' :
#     for id,Rrs in Rrs_tot.groupby('ID') :
#         if id != 11 :
#             # compute stats
#             Rrs_ = Rrs.median(dim='date')
#             depth=info_xr['depth'].sel(ID=id).values
#             size = 0.8
#             types = ['Average White Sand', 'Average Zostera muelleri', 'Brown mud']
#             fig, axs = plt.subplots(1, 3, figsize=(22, 7.5), sharey=True, sharex=True)
#             fig.subplots_adjust(bottom=0.15, top=0.9, left=0.06, right=0.95, hspace=0.12, wspace=0.1)
#         # set color value
#             cmap = plt.cm.Spectral_r
#             norm = mpl.colors.Normalize(vmin=0, vmax=9)
#             sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
#             sm.set_array([])
#
#             for i_ax, type in enumerate(types):
#                 Rbottom = refl.reflectance.sel(name=type).interp(wl=wl)
#                 axs[i_ax].minorticks_on()
#                 divider = make_axes_locatable(axs[i_ax])
#                 axtop = divider.append_axes("top", size=size, pad=0)  # , sharex=axs[i_ax])
#                 Rbottom.plot(ax=axtop, color='gray')
#                 axtop.set_ylabel('')
#                 axtop.text(0.01, 0.96, '$R_{bottom}$',
#                        horizontalalignment='left',
#                        verticalalignment='top',
#                        transform=axtop.transAxes)
#                 axtop.set_title(type)
#                 axtop.set_xticklabels([])
#                 axtop.set_xlabel('')
#                 axtop.minorticks_on()
#
#                 # depth=5
#                 a_ref = fit.sel(ID=id).a_cdom440.values
#                 S_ref = fit.sel(ID=id).Scdom.values
#                 bbp_ref = bbp_insitu.sel(ID=id).bbp_mean.values
#                 aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
#                 bb_tot = bbw + bbp_ref
#                 a_tot = aw + abg(a_ref, S_ref)
#                 # lee1999(a_tot, bb_tot, Rbottom, depth-1.0, sza, vza=vza).plot(ax=axs[i_ax], color='green',
#                 #                                                           label='Lee_1999 '+str(depth-1)+'m')
#                 lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza).plot(ax=axs[i_ax], color='black',
#                                                                              label='Lee_1999 ' + str(depth) + 'm')
#                 # lee1999(a_tot, bb_tot, Rbottom, depth +1.0, sza, vza=vza).plot(ax=axs[i_ax], color='red',
#                 #                                                           label='Lee_1999 ' + str(depth +1) + 'm')
#                 Rrs_.plot(ax=axs[i_ax], color=cmap(norm(info_xr['depth'].sel(ID=id)))),
#                                                                            label='In_Situ '+str(depth)+'m'
#                 axs[i_ax].set_xlabel('$Wavelength\ (nm)$')
#                 axs[i_ax].legend(fontsize=12)
#                 plt.suptitle('PR_ID='+str(id))
#             axs[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
#             plt.savefig('./fig/comparaison_Rrs_insitu_modele'+str(id)+'.png', dpi=300)
#
# if choix == '2':

#     for id,Rrs in surfwater_trios.groupby('ID'):
#         # compute stats
#         Rrs_ = Rrs.median
#         depth = info_xr['depth'].sel(ID=id).values
#         size = 0.8
#         types = ['Average White Sand', 'Average Zostera muelleri', 'Brown mud']
#         fig, axs = plt.subplots(1, 3, figsize=(22, 7.5), sharey=True, sharex=True)
#         fig.subplots_adjust(bottom=0.15, top=0.9, left=0.06, right=0.95, hspace=0.12, wspace=0.1)
#         # set color value
#         cmap = plt.cm.Spectral_r
#         norm = mpl.colors.Normalize(vmin=0, vmax=9)
#         sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
#         sm.set_array([])
#
#         for i_ax, type in enumerate(types):
#             Rbottom = refl.reflectance.sel(name=type).interp(wl=wl)
#             axs[i_ax].minorticks_on()
#             divider = make_axes_locatable(axs[i_ax])
#             axtop = divider.append_axes("top", size=size, pad=0)  # , sharex=axs[i_ax])
#             Rbottom.plot(ax=axtop, color='gray')
#             axtop.set_ylabel('')
#             axtop.text(0.01, 0.96, '$R_{bottom}$',
#                         horizontalalignment='left',
#                         verticalalignment='top',
#                         transform=axtop.transAxes)
#             axtop.set_title(type)
#             axtop.set_xticklabels([])
#             axtop.set_xlabel('')
#             axtop.minorticks_on()
#
#             # depth=5
#             a_ref = fit.sel(ID=id).a_cdom440.values
#             S_ref = fit.sel(ID=id).Scdom.values
#             bbp_ref = bbp_insitu.sel(ID=id).bbp_mean.values
#             aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
#             bb_tot = bbw + bbp_ref
#             a_tot = aw + abg(a_ref, S_ref)
#             lee1999(a_tot, bb_tot, Rbottom, depth - 1.0, sza, vza=vza).plot(ax=axs[i_ax], color='green',
#                                                                             label='Lee_1999 ' + str(
#                                                                                 depth - 1) + 'm')
#             lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza).plot(ax=axs[i_ax], color='black',
#                                                                        label='Lee_1999 ' + str(depth) + 'm')
#             lee1999(a_tot, bb_tot, Rbottom, depth + 1.0, sza, vza=vza).plot(ax=axs[i_ax], color='blue',
#                                                                                label='Lee_1999 ' + str(
#                                                                                    depth + 1) + 'm')
#             surfwater_trios.Rrs.sel(ID=id).plot(ax=axs[i_ax], color=cmap(norm(info_xr['depth'].sel(ID=id)))),
#                                                                        label='In_Situ '+str(depth)+'m'
#             axs[i_ax].set_xlabel('$Wavelength\ (nm)$')
#             axs[i_ax].legend(fontsize=12)
#             plt.suptitle('PR_ID=' + str(id))
#         axs[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
#         plt.savefig('./fig/comparaison_Rrs_insitu_modele' + str(id) + '.png', dpi=300)


#


# # Obtention des Rrs attendus avant exploitation des données trios
# for id in bbp_insitu.ID.values:
#     if id != 11 :
#         # compute stats
#         depth=info_xr['depth'].sel(ID=id).values
#         size = 0.8
#         types = ['Average White Sand', 'Average Zostera muelleri', 'Brown mud']
#         fig, axs = plt.subplots(1, 3, figsize=(22, 7.5), sharey=True, sharex=True)
#         fig.subplots_adjust(bottom=0.15, top=0.9, left=0.06, right=0.95, hspace=0.12, wspace=0.1)
#     # set color value
#         cmap = plt.cm.Spectral_r
#         norm = mpl.colors.Normalize(vmin=0, vmax=9)
#         sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
#         sm.set_array([])
#
#         for i_ax, type in enumerate(types):
#             Rbottom = refl.reflectance.sel(name=type).interp(wl=wl)
#             axs[i_ax].minorticks_on()
#             divider = make_axes_locatable(axs[i_ax])
#             axtop = divider.append_axes("top", size=size, pad=0)  # , sharex=axs[i_ax])
#             Rbottom.plot(ax=axtop, color='gray')
#             axtop.set_ylabel('')
#             axtop.text(0.01, 0.96, '$R_{bottom}$',
#                    horizontalalignment='left',
#                    verticalalignment='top',
#                    transform=axtop.transAxes)
#             axtop.set_title(type)
#             axtop.set_xticklabels([])
#             axtop.set_xlabel('')
#             axtop.minorticks_on()
#
#             # depth=5
#             a_ref = fit.sel(ID=id).a_cdom440.values
#             S_ref = fit.sel(ID=id).Scdom.values
#             bbp_ref = bbp_insitu.sel(ID=id).bbp_mean.values
#             aw, bbw = ad.iopw().get_iopw(wl, Twater=Twater, Salinity=salinity)
#             bb_tot = bbw + bbp_ref
#             a_tot = aw + abg(a_ref, S_ref)
#             lee1999(a_tot, bb_tot, Rbottom, depth-1.0, sza, vza=vza).plot(ax=axs[i_ax], color='green',
#                                                                       label='Lee_1999 '+str(depth-1)+'m')
#             lee1999(a_tot, bb_tot, Rbottom, depth, sza, vza=vza).plot(ax=axs[i_ax], color='black',
#                                                                          label='Lee_1999 ' + str(depth) + 'm')
#             lee1999(a_tot, bb_tot, Rbottom, depth +1.0, sza, vza=vza).plot(ax=axs[i_ax], color='red',
#                                                                       label='Lee_1999 ' + str(depth +1) + 'm')
#             # Rrs_.plot(ax=axs[i_ax], color=cmap(norm(info_xr['Profondeur (m)'].sel(ID=id))),
#             #                                                           label='In_Situ '+str(depth_b)+'m')
#             axs[i_ax].set_xlabel('$Wavelength\ (nm)$')
#             axs[i_ax].legend(fontsize=12)
#             plt.suptitle('PR_ID='+str(id))
#         axs[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
#         plt.savefig(odir+'/comparaison_Rrs_3depth'+str(id)+'.png', dpi=300)