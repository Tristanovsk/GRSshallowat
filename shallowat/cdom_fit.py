#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 18 09:38:06 2023

@author: Arthur Serres
"""

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import math 
from numpy import exp
import scipy.optimize as sc

# Importation des différents de jeux de données récoltés sur l'étang de Thau en Novembre 2022

wl=pd.read_csv('wl.csv',delimiter= ',', parse_dates=True, header=None)
wl=wl.astype(float)
wl=wl.to_numpy()

a1=pd.read_csv('IDpr001_runNA_date20221129_time162345_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a1=a1.astype(float)
a1=a1.to_numpy()

a2=pd.read_csv('IDpr002_runNA_date20221129_time163958_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a2=a2.astype(float)
a2=a2.to_numpy()

a3=pd.read_csv('IDpr003_runNA_date20221129_time165957_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a3=a3.astype(float)
a3=a3.to_numpy()

a4=pd.read_csv('IDpr004_runNA_date20221129_time171658_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a4=a4.astype(float)
a4=a4.to_numpy()

a5=pd.read_csv('IDpr005_runNA_date20221130_time160438_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a5=a5.astype(float)
a5=a5.to_numpy()

a6=pd.read_csv('IDpr006_runNA_date20221130_time160904_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a6=a6.astype(float)
a6=a6.to_numpy()

a7=pd.read_csv('IDpr007_runNA_date20221130_time161611_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a7=a7.astype(float)
a7=a7.to_numpy()

a8=pd.read_csv('IDpr008_runNA_date20221130_time162243_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a8=a8.astype(float)
a8=a8.to_numpy()

a9=pd.read_csv('IDpr009_runNA_date20221130_time162858_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a9=a9.astype(float)
a9=a9.to_numpy()

a10=pd.read_csv('IDpr010_runNA_date20221130_time164131_acs_cdom.l2.csv', delimiter= ' ', parse_dates=True)
a10=a10.astype(float)
a10=a10.to_numpy()

a11=pd.read_csv('IDpr448_run448_date20222911_time110207_acs.l2.csv', delimiter= ' ', parse_dates=True)
a11=a11.astype(float)
a11=a11.to_numpy()

a12=pd.read_csv('IDpr449_run449_date20222911_time113024_acs.l2.csv', delimiter= ' ', parse_dates=True)
a12=a12.astype(float)
a12=a12.to_numpy()

a13=pd.read_csv('IDpr451_run451_date20222911_time131834_acs.l2.csv', delimiter= ' ', parse_dates=True)
a13=a13.astype(float)
a13=a13.to_numpy()

a14=pd.read_csv('IDpr455_run455_date20222911_time132852_acs.l2.csv', delimiter= ' ', parse_dates=True)
a14=a14.astype(float)
a14=a14.to_numpy()

a15=pd.read_csv('IDpr456_run456_date20222911_time141325_acs.l2.csv', delimiter= ' ', parse_dates=True)
a15=a15.astype(float)
a15=a15.to_numpy()

a16=pd.read_csv('IDpr457_run457_date20223011_time102607_acs.l2.csv', delimiter= ' ', parse_dates=True,header=1)
a16=a16.astype(float)
a16=a16.to_numpy()

a17=pd.read_csv('IDpr458_run458_date20223011_time105924_acs.l2.csv', delimiter= ' ', parse_dates=True,header=1)
a17=a17.astype(float)
a17=a17.to_numpy()

a18=pd.read_csv('IDpr459_run459_date20223011_time115056_acs.l2.csv', delimiter= ' ', parse_dates=True,header=1)
a18=a18.astype(float)
a18=a18.to_numpy()

a19=pd.read_csv('IDpr460_run460_date20223011_time121030_acs.l2.csv', delimiter= ' ', parse_dates=True,header=1)
a19=a19.astype(float)
a19=a19.to_numpy()

a20=pd.read_csv('IDpr461_run461_date20223011_time133731_acs.l2.csv', delimiter= ' ', parse_dates=True,header=1)
a20=a20.astype(float)
a20=a20.to_numpy()

a21=pd.read_csv('IDpr462_run462_date20223011_time135800_acs.l2.csv', delimiter= ' ', parse_dates=True,header=1)
a21=a21.astype(float)
a21=a21.to_numpy()



liste_données=[a1,a2,a3,a4,a5,a6,a7,a8,a9,a10,a11,a12,a13,a14,a15,a16,a17,a18,a19,a20,a21]
liste_wl=list(wl[0,:])


# Ecriture de foncitons de calcul de moyennes

def mean(list) :
    s=0
    for elt in list :
        if not math.isnan(elt) :
            s+=elt

    moy=s/len(list)
    return(moy)

# La fonction suivante permet de calculer la moyenne temporelle de a_cdom à chauqe longueur d'onde disponible dans le jeu de données

def moyenne_colonne(table) :
    liste_moyennes=[]
    for i in range(1,85):
        liste_moyennes.append(mean(table[:,i]))
    return(liste_moyennes)


# Création et plot des spectres d'absorption moyens pour chaque échantillon

spectres_moy=np.zeros((21,84))
for i in range(spectres_moy.shape[0]) :
    spectres_moy[i]=moyenne_colonne(liste_données[i])

for i in range(21) :
    plt.plot(liste_wl,spectres_moy[i],label=i)
    plt.xlabel('Wavelength (nm)')
    plt.ylabel('Temporal mean of a_CDOM')
    
# Mise en évidence des deux spectres présentant des valeurs de pente significativement plus faibles
# plt.plot(liste_wl,spectres_moy[10],color='red',linewidth=2)
# plt.plot(liste_wl,spectres_moy[14],color='black',linewidth=2)    

# Régression exponentielle sur les longueurs d'ondes et les spectres moyens pour obtenir les pentes 

def func(x,a,b) :
    return(a*exp(-b*x))

    
# Pour le jeu de donées original

x=np.array(liste_wl)
x2=10**-9*(x)
s=[]

for i in range(len(spectres_moy)):
    y=spectres_moy[i]
    popt,pcov=sc.curve_fit(func,x2,y)
    a,b=popt
    s.append(b*10**9)
    
    plt.plot(x,y,'+')
    plt.plot(x,func(x2,a,b))
    plt.xlabel('wl')
    plt.ylabel('a_CDOM')
    plt.show()



# Décalalge entre 300 et 400 nm pour comparaison avec la littérature

# test=np.linspace(300,400,84)
# test2=10**-9*(test)
# s=[]

# for i in range(len(spectres_moy)):
#     y=spectres_moy[i]
#     popt,pcov=sc.curve_fit(func,test2,y)
#     a,b=popt
#     s.append(b*10**-9)

#     plt.plot(test,y,'+')
#     plt.plot(test,func(test2,a,b))
#     plt.xlabel('wl')
#     plt.ylabel('a_CDOM')
#     plt.show()   


# Traçage de la pente en fonction de a_cdom
plt.scatter(spectres_moy[:,3],s,marker='+')
plt.xlabel('a_CDOM(412)')
plt.ylabel('Pente')
plt.show()



























# def pente(absorption) :

#     S=(0.0425+0.1061*mean(absorption[:,4]))/(1+9.238*mean(absorption[:,4]))
#     # print(S)
#     # print(min(absorption[:,4]),max(absorption[:,4]))
#     print('La moyenne des valeurs pour ce jeu de données est de',mean(absorption[:,4]))
#     print('La valeur de pente est',S)
#     plt.xlabel("a_cdom(412) (m⁻1)")
#     plt.ylabel("S_{275-295}nm⁻1)")
#     plt.scatter(mean(absorption[:,4]),S, color='black',marker=('+') )
#     return(S)
    
    
# pente(a1)
# pente(a2)
# pente(a3)
# pente(a4)
# pente(a5)
# pente(a6)
# pente(a7)
# pente(a8)
# pente(a9)
# pente(a10)
# pente(a11)
# pente(a12)
# pente(a13)
# pente(a14)
# pente(a15)
# pente(a16)
# pente(a17)
# pente(a18)
# pente(a19)
# pente(a20)
# pente(a21)
