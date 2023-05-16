import os
import matplotlib as mpl

mpl.use('tkagg')
import matplotlib.pyplot as plt

import numpy as np
import xarray as xr
import pandas as pd

opj = os.path.join

# root = os.path.dirname(os.path.abspath(__file__))
dir = '/DATA/git/insitu_app/shallowat/data/bottom'  # '../data/bottom'

# file from https://doi.pangaea.de/10.1594/PANGAEA.864310
file_xlsx = opj(dir, 'MoretonBay_Spectra.xlsx')
file_nc = file_xlsx.replace('xlsx','nc')

df = pd.read_excel(file_xlsx, skiprows=16,index_col=0)
df = df.dropna(how='all').dropna(how='all', axis=1)
df.index.name='wl'
df.columns
# TODO check type for each sample (False here, did it to start with something)
types = {'Average Lyngbya 120101': 'cyanobacteria',
         'Lyngbya - Black 220301': 'cyanobacteria',
         'Lyngbya - Brown 220302': 'cyanobacteria',
         'Lyngbya - Green 220302': 'cyanobacteria',
         'Average Halophila spinulosa': 'algae',
         'Average Syringodium isoetifolium': 'algae',
         'Average Halophila Ovalis': 'algae',
         'Average Zostera muelleri': 'seagrass',
         'Average Halodue univervis': 'algae',
         'Average Cymadosea serrulata': 'algae',
         'Average White Sand': 'sand',
         'Average Udotea spp.': 'algae',
         'Average Hydroclalthure spp.': 'algae',
         'Average Calerpa taxifolia': 'seagrass',
         'Average Hydroclathrus spp.': 'algae',
         'Average Rhizoclonium spp.': 'algae',
         'Average Calerpa Cupressoides': 'seagrass',
         'Average White sand': 'sand',
         'white sand': 'sand',
         'wet white sand': 'sand',
         'Brown mud': 'mud',
         'flat - seagrass': 'seagrass',
         'Light brown mud': 'mud',
         'Mud shelve': 'mud',
         'Dark brown mud': 'mud'}

# convert dataframe into xarray
df.columns.name='name'
dff = df.stack().sort_index(level=1).swaplevel()
dff =dff.to_frame('reflectance')
dff['type']=''
#construct slicers to update type value
idx = pd.IndexSlice


for name in df.columns:
    print(name)
    dff.loc[idx[name], idx['type']]=types[name]
xarr = dff.to_xarray()
#xarr.to_netcdf(file_nc)

# put type as index for xarray conversion
dff= dff.set_index('type', append=True)


# plot data
xarr = dff.to_xarray()
xarr =xarr.set_coords('type')
p = xarr.reflectance.plot(hue='name',col='type',col_wrap=3,add_legend=False,figsize=(18,8))
p.add_legend(fontsize=8)
plt.savefig('fig/bottom_reflectance_MoretonBay.png')