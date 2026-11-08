'''
Spectral library of bottom reflectances.

The library shipped with the package contains the reflectance spectra of
benthic substrates (sand, mud, seagrass, macro-algae, cyanobacteria) measured
in Moreton Bay, Australia (Roelfsema and Phinn, 2017,
https://doi.pangaea.de/10.1594/PANGAEA.864310).
'''

import os

import numpy as np
import pandas as pd
import xarray as xr

opj = os.path.join

root = os.path.dirname(os.path.abspath(__file__))
#: netCDF file of the Moreton Bay spectral library
MORETON_BAY_FILE = opj(root, 'data', 'bottom', 'MoretonBay_Spectra.nc')

#: Substrate type of each spectrum of the Moreton Bay library
MORETON_BAY_TYPES = {
    'Average Lyngbya 120101': 'cyanobacteria',
    'Lyngbya - Black 220301': 'cyanobacteria',
    'Lyngbya - Brown 220302': 'cyanobacteria',
    'Lyngbya - Green 220302': 'cyanobacteria',
    'Average Halophila spinulosa': 'seagrass',
    'Average Syringodium isoetifolium': 'seagrass',
    'Average Halophila Ovalis': 'seagrass',
    'Average Zostera muelleri': 'seagrass',
    'Average Halodue univervis': 'seagrass',
    'Average Cymadosea serrulata': 'seagrass',
    'flat - seagrass': 'seagrass',
    'Average White Sand': 'sand',
    'Average White sand': 'sand',
    'white sand': 'sand',
    'wet white sand': 'sand',
    'Average Udotea spp.': 'algae',
    'Average Hydroclalthure spp.': 'algae',
    'Average Calerpa taxifolia': 'algae',
    'Average Hydroclathrus spp.': 'algae',
    'Average Rhizoclonium spp.': 'algae',
    'Average Calerpa Cupressoides': 'algae',
    'Brown mud': 'mud',
    'Light brown mud': 'mud',
    'Mud shelve': 'mud',
    'Dark brown mud': 'mud',
}


def load_bottom(file=MORETON_BAY_FILE, wl=None):
    '''
    Load the spectral library of bottom reflectances.

    :param file: netCDF file with a `reflectance` variable of dimensions (name, wl)
    :param wl: wavelengths (nm) to interpolate the spectra on; native
        wavelengths if None
    :return: xarray.Dataset with `reflectance` (name, wl) and the coordinate
        `type` (name) of the substrate
    '''
    ds = xr.open_dataset(file)
    refl = ds[['reflectance']].load()
    ds.close()
    names = refl.name.values
    refl = refl.assign_coords(type=('name', [MORETON_BAY_TYPES.get(str(n), '') for n in names]))
    refl.reflectance.attrs.update(long_name='bottom irradiance reflectance', units='1')
    refl.wl.attrs.update(long_name='wavelength', units='nm')
    if wl is not None:
        refl = refl.interp(wl=np.asarray(wl, dtype=float))
    return refl


def moreton_bay_xlsx_to_netcdf(file_xlsx, file_nc=None):
    '''
    Convert the original Excel file of the Moreton Bay spectral library
    (PANGAEA, doi:10.1594/PANGAEA.864310) into the netCDF format read by
    :func:`load_bottom`.

    :param file_xlsx: path to `MoretonBay_Spectra.xlsx`
    :param file_nc: output netCDF file (same name as `file_xlsx` with the
        `.nc` extension if None)
    :return: xarray.Dataset
    '''
    if file_nc is None:
        file_nc = os.path.splitext(file_xlsx)[0] + '.nc'
    df = pd.read_excel(file_xlsx, skiprows=16, index_col=0)
    df = df.dropna(how='all').dropna(how='all', axis=1)
    df.index.name = 'wl'
    df.columns.name = 'name'
    xarr = df.T.stack().to_xarray().to_dataset(name='reflectance')
    xarr = xarr.assign_coords(type=('name', [MORETON_BAY_TYPES.get(str(n), '') for n in xarr.name.values]))
    xarr.to_netcdf(file_nc)
    return xarr
