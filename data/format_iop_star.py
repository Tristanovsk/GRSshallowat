import os

import numpy as np
import pandas as pd
import xarray as xr
import glob

import matplotlib.pyplot as plt
import matplotlib as mpl

rc = {"font.family": "serif",
      "mathtext.fontset": "stix"}
plt.rcParams.update(rc)
plt.rcParams["font.serif"] = ["Times New Roman"] + plt.rcParams["font.serif"]

opj = os.path.join
odir = "./fig/"
iops_file = './data/full_iops_seds.csv'

# ======================
# IOP_star for algae data
# =====================
df = []
iop_files = glob.glob(opj('data', 'iops', '*aphy*'))  # Ciotti_et_al_2002_aphy_star_Chl_18_34_41_Sf01.txt')
for iop_file in iop_files:
    # load iop_star values
    basename = os.path.basename(iop_file)
    print(basename)
    iops = pd.read_csv(iop_file, sep=' ', index_col=0)
    if 'Ciotti' in iop_file:
        iops.columns = ['aphy_star_GH', 'aphy_star']
        dataset = 'Ciotti2002_' + basename.replace('.txt', '').split('_')[-1]
    elif 'Bricaud' in iop_file:
        iops.columns = ['aphy_star', 'aphy_star_sd']
        dataset = 'Bricaud1995'
    elif 'gernez' in iop_file:
        dataset = 'Gernez_Mesodinium'

    iops.index.name = 'wl'
    iops = pd.DataFrame(iops['aphy_star'])
    iops['dataset'] = dataset

    df.append(iops)

df_ = pd.concat(df)
xdata = df_.set_index('dataset', append=True).to_xarray()
filename = './data/iops/aphy_star.nc'
xdata.to_netcdf(filename)

# ------------
# # plot data
# xdata = xr.open_dataset(filename)
#
# xdata.aphy_star.plot.line(x='wl')
# plt.xlabel('Wavelength (nm)')
# #plt.savefig(opj('data', 'aphy_star.png'), dpi=300)
# plt.show()
