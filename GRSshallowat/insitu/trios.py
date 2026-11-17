#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun  6 10:26:02 2023

@author: arserr
"""

import os,glob
import matplotlib.pyplot as plt
import xarray as xr
import pandas as pd
import matplotlib as mpl
from mpl_toolkits.axes_grid1 import make_axes_locatable

rc = {"font.family": "serif", "mathtext.fontset": "stix", 'font.size': 16, 'axes.labelsize': 18}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]
plt.rcParams['axes.facecolor']='white'


opj =os.path.join

print('Choix de la mission : \n 1 : Mission de Novembre \n 2 : Mission de Juin')
choix=input()

if choix == '1' :
    idir='/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/trios_novembre_2022'
    odir='/home/arserr/shallowat/shallowat/insitu/fig/NOV_2022'
elif choix == '2' :
    idir='/home/arserr/shallowat/shallowat/insitu/data/juin_2023/trios_juin_2023'
    odir='/home/arserr/shallowat/shallowat/insitu/fig/JUN_2023'
else: 
    print('Erreur de choix, veuillez recommencer et choisir 1 ou 2')

if choix=='1' : 
    info = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/data/novembre_2022/info_thau34_nov2022.csv', sep=',')
elif choix=='2' :
    info = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/data/juin_2023/info_thau34_jun2023.csv', sep=',')
    
info = info.rename(columns={'Station ID':'ID'})
info = info.rename(columns={'Visibilité fond' : 'visi_fond'})
info['ID']=info.ID.str.replace('PR','').astype(int)
info =info.set_index('ID')
info_xr = info.to_xarray()


Rrs_files=glob.glob(opj(idir,'TH_PR*Rrs.xlsx'))
ed_files=glob.glob(opj(idir,'TH_PR*ed.xlsx'))
Ls_files=glob.glob(opj(idir,'TH_PR*Ls.xlsx'))
Lt_files=glob.glob(opj(idir,'TH_PR*Lt.xlsx'))

def trios_reader(file, full=False) :
    
    df=pd.read_excel(file,index_col=0).dropna()
    df=df.iloc[:, :-2].stack()
    df.index.names = ('wl', 'date')
    return df.to_xarray()


# Rrs_____________________________________________________________________________________________________________________

Rrs_tot=[]
for file in Rrs_files :
    basename=os.path.basename(file)
    args=basename.split('_')
    ID=(int(args[1].replace('PR','')))
    Rrs=trios_reader(file).assign_coords({'ID':ID})
    Rrs_tot.append(Rrs)
Rrs_tot=xr.concat(Rrs_tot,'ID').sortby('ID')


fig,axs=plt.subplots(2,5,figsize=(25,10),sharey=True,sharex=True)
axs_=axs.ravel()
fig.subplots_adjust(bottom=0.11, top=0.9, left=0.08, right=0.95,hspace=0.2,wspace=0.05)
for ID,Rrs in Rrs_tot.groupby('ID') :
    
    visi=info_xr.sel(ID=ID).visi_fond
    heure=info_xr.sel(ID=ID).Heure
    
    if visi.values=='oui' : 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='green')
    elif visi.values=='non': 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='red')
    else :
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='black')

    axs_[ID-2].plot(Rrs_tot.wl.values, Rrs)
    axs[0,0].set_ylabel('$Calculated R_{rs}\ (sr^{-1})$',fontsize=20)
    axs[1,0].set_ylabel('$Calculated R_{rs}\ (sr^{-1})$',fontsize=20)
    axs[1,2].set_xlabel('$Wavelength\ (nm)$',fontsize=20) 

plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Rrs_all_IDs_thau2022.png')    
plt.show()

fig,axs=plt.subplots(1,1,figsize=(7.5,5.5),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.13, top=0.9, left=0.18, right=0.9,hspace=0.2,wspace=0.05)
for ID,Rrs in Rrs_tot.groupby('ID') :
    
    Rrs_med=Rrs.median('date')
    Rrs_med.plot(ax=axs, lw=3, alpha=0.75,label=str(ID))

axs.set_title('Rrs median')
axs.set_xlabel('$Wavelength\ (nm)$')
axs.set_ylabel('$R_{rs}\ (sr^{-1})$')
plt.legend(fontsize=13)
plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Rrs_med_thau2022_ID.png')
plt.show()    


# ed_____________________________________________________________________________________________________________________

ed_tot=[]
for file in ed_files :
    basename=os.path.basename(file)
    args=basename.split('_')
    ID=(int(args[1].replace('PR','')))
    ed=trios_reader(file).assign_coords({'ID':ID})
    ed_tot.append(ed)
ed_tot=xr.concat(ed_tot,'ID').sortby('ID')


fig,axs=plt.subplots(2,5,figsize=(25,10),sharey=True,sharex=True)
axs_=axs.ravel()
fig.subplots_adjust(bottom=0.11, top=0.9, left=0.08, right=0.95,hspace=0.2,wspace=0.05)
for ID,ed in ed_tot.groupby('ID') :
    
    visi=info_xr.sel(ID=ID).visi_fond
    heure=info_xr.sel(ID=ID).Heure
    
    if visi.values=='oui' : 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='green')
    elif visi.values=='non': 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='red')
    else :
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='black')
    
    axs_[ID-2].plot(ed_tot.wl.values, ed)
    axs[0,0].set_ylabel('$Ed\ (mW.m^{-2}.nm^{-1})$',fontsize=20)
    axs[1,0].set_ylabel('$Ed\ (mW.m^{-2}.nm^{-1})$',fontsize=20)
    axs[1,2].set_xlabel('$Wavelength\ (nm)$',fontsize=20)  

plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Ed_all_IDs_thau2022.png')    
plt.show()

fig,axs=plt.subplots(1,1,figsize=(7.5,5.5),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.13, top=0.9, left=0.18, right=0.9,hspace=0.2,wspace=0.05)
for ID,ed in ed_tot.groupby('ID') :
    
    ed_med=ed.median('date')
    ed_med.plot(ax=axs, lw=3, alpha=0.75,label=str(ID))

axs.set_title('Ed median')
axs.set_xlabel('$Wavelength\ (nm)$')
axs.set_ylabel('$Ed\ (mW.m^{-2}.nm^{-1})$')
plt.legend(fontsize=13)
plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/ed_med_thau2022_ID.png')
plt.show()


# Ls_____________________________________________________________________________________________________________________

Ls_tot=[]
for file in Ls_files :
    basename=os.path.basename(file)
    args=basename.split('_')
    ID=(int(args[1].replace('PR','')))
    Ls=trios_reader(file).assign_coords({'ID':ID})
    Ls_tot.append(Ls)
Ls_tot=xr.concat(Ls_tot,'ID').sortby('ID')


fig,axs=plt.subplots(2,5,figsize=(25,10),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.11, top=0.9, left=0.08, right=0.95,hspace=0.2,wspace=0.05)
axs_=axs.ravel()
for ID,Ls in Ls_tot.groupby('ID') :
    
    visi=info_xr.sel(ID=ID).visi_fond
    heure=info_xr.sel(ID=ID).Heure
    
    if visi.values=='oui' : 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='green')
    elif visi.values=='non': 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='red')
    else :
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='black')
    
    axs_[ID-2].plot(Ls_tot.wl.values, Ls)
    axs[0,0].set_ylabel('$Ls\ (mW.m^{-2}.nm^{-1}.sr^{-1})$',fontsize=20)
    axs[1,0].set_ylabel('$Ls\ (mW.m^{-2}.nm^{-1}.sr^{-1})$',fontsize=20)
    axs[1,2].set_xlabel('$Wavelength\ (nm)$',fontsize=20) 
    
plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Ls_all_IDs_thau2022.png')    
plt.show()

fig,axs=plt.subplots(1,1,figsize=(7.5,5.5),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.13, top=0.9, left=0.18, right=0.9,hspace=0.2,wspace=0.05)
for ID,Ls in Ls_tot.groupby('ID') :
    
    Ls_med=Ls.median('date')
    Ls_med.plot(ax=axs, lw=3, alpha=0.75,label=str(ID))

axs.set_title('Ls median')
axs.set_xlabel('$Wavelength\ (nm)$')
axs.set_ylabel('$L_{sky}\ (mW.m^{-2}.nm^{-1}.sr^{-1})$')
plt.legend(fontsize=13)
plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Ls_med_thau2022_ID.png')
plt.show()    



# Lt_____________________________________________________________________________________________________________________

Lt_tot=[]
for file in Lt_files :
    basename=os.path.basename(file)
    args=basename.split('_')
    ID=(int(args[1].replace('PR','')))
    Lt=trios_reader(file).assign_coords({'ID':ID})
    Lt_tot.append(Lt)
Lt_tot=xr.concat(Lt_tot,'ID').sortby('ID')


fig,axs=plt.subplots(2,5,figsize=(25,10),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.11, top=0.9, left=0.08, right=0.95,hspace=0.2,wspace=0.05)
axs_=axs.ravel()
for ID,Lt in Lt_tot.groupby('ID') :
    
    visi=info_xr.sel(ID=ID).visi_fond
    heure=info_xr.sel(ID=ID).Heure
    
    if visi.values=='oui' : 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='green')
    elif visi.values=='non': 
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='red')
    else :
        axs_[ID-2].set_title('ID='+str(ID)+', '+'Heure : '+str(heure.values),color='black')
    
    axs_[ID-2].plot(Lt_tot.wl.values, Lt)
    axs[0,0].set_ylabel('$Lt\ (mW.m^{-2}.nm^{-1}.sr^{-1})$',fontsize=20)
    axs[1,0].set_ylabel('$Lt\ (mW.m^{-2}.nm^{-1}.sr^{-1})$',fontsize=20)
    axs[1,2].set_xlabel('$Wavelength\ (nm)$',fontsize=20) 

plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Lt_all_IDs_thau2022.png')  
plt.show()

fig,axs=plt.subplots(1,1,figsize=(7.5,5.5),sharey=True,sharex=True)
fig.subplots_adjust(bottom=0.13, top=0.9, left=0.18, right=0.9,hspace=0.2,wspace=0.05)
for ID,Lt in Lt_tot.groupby('ID') :
    
    Lt_med=Lt.median('date')
    Lt_med.plot(ax=axs, lw=3, alpha=0.75,label=str(ID))

axs.set_title('Lt median')
axs.set_xlabel('$Wavelength\ (nm)$')
axs.set_ylabel('$L_{tot}\ (mW.m^{-2}.nm^{-1}.sr^{-1})$')
plt.legend(fontsize=13)
plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Lt_med_thau2022_ID.png')
plt.show()    

# Rrs with color from auxiliary data (done only for Rrs)
params = ['MES (mg/L)','MES_algal(%)','MES_mineral(%)','Profondeur (m)']
vmin=[0,25,50,0]
vmax=[10,50,75,12]
cmap = plt.cm.Spectral_r


plt.rcParams['axes.facecolor']='black'
fig, axs = plt.subplots(2, 2, figsize=(20, 5.5), sharey=True, sharex=True)
fig.subplots_adjust(bottom=0.15, top=0.9, left=0.08, right=0.95, hspace=0.2, wspace=0.15)
axs_ = axs.ravel()

for ii, param in enumerate(params):
    axs_[ii].minorticks_on()
    for ID,Rrs in Rrs_tot.groupby('ID'):
        if ID!=11 :

        # print(ID)
        # compute stats
            Rrs_ = Rrs.median(dim='date')

        # set color value
            norm = mpl.colors.Normalize(vmin=vmin[ii], vmax=vmax[ii])
            sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
            sm.set_array([])
            color = info_xr[param].sel(ID=ID)
            stitle = '_'.join(param)

            Rrs_.plot(ax=axs_[ii], color=cmap(norm(color)), lw=2, alpha=0.75,label=ID)

    divider = make_axes_locatable(axs_[ii])
    cax = divider.append_axes('right', size='5%', pad=0.05)
    cbar = fig.colorbar(sm, cax=cax, format=mpl.ticker.ScalarFormatter(),
                        shrink=1.0, fraction=0.1, pad=0)
    axs_[ii].set_title(param)
axs_[0].set_xlabel(' ')
axs_[1].set_xlabel(' ')
axs_[2].set_xlabel('$Wavelength\ (nm)$')
axs_[3].set_xlabel('$Wavelength\ (nm)$')
axs_[0].set_ylabel('$R_{rs}\ (sr^{-1})$')
axs_[2].set_ylabel('$R_{rs}\ (sr^{-1})$')
plt.savefig('/home/arserr/shallowat/shallowat/insitu/fig/Rrs_thau2022_mes.png',dpi=300)
plt.show()