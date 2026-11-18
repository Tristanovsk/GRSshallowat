r'''
Spectral library of bottom reflectances.

The library shipped with the package contains the reflectance spectra of
benthic substrates (sand, mud, seagrass, macro-algae, cyanobacteria) of
Moreton Bay, Australia, measured with an ASD spectroradiometer
(Roelfsema and Phinn, 2017, https://doi.org/10.1594/PANGAEA.864310).

Two netCDF files are built from the original Excel file with
:func:`build_moreton_bay_library`:

- ``MoretonBay_Spectra_raw.nc``: original spectra (341-1047 nm, 0.69 nm
  sampling) with the metadata of each measurement;
- ``MoretonBay_Spectra.nc`` (default of :func:`load_bottom`): spectrally
  smoothed spectra on a regular 1 nm grid (350-950 nm), with an estimate of
  the measurement noise, see :func:`smooth_spectra`.
'''

import os

import numpy as np
import pandas as pd
import xarray as xr

opj = os.path.join

root = os.path.dirname(os.path.abspath(__file__))
bottom_dir = opj(root, 'data', 'bottom')
#: Smoothed Moreton Bay spectral library (default of :func:`load_bottom`)
MORETON_BAY_FILE = opj(bottom_dir, 'MoretonBay_Spectra.nc')
#: Original (raw) Moreton Bay spectral library
MORETON_BAY_RAW_FILE = opj(bottom_dir, 'MoretonBay_Spectra_raw.nc')
#: Original Excel file of the Moreton Bay spectral library (PANGAEA)
MORETON_BAY_XLSX = opj(bottom_dir, 'MoretonBay_Spectra.xlsx')

#: Substrate type and taxon (corrected spelling) of each spectrum of the
#: Moreton Bay library, keyed by the original spectrum name
MORETON_BAY_TYPES = {
    'Average Lyngbya 120101': ('cyanobacteria', 'Lyngbya majuscula'),
    'Lyngbya - Black 220301': ('cyanobacteria', 'Lyngbya majuscula (black)'),
    'Lyngbya - Brown 220302': ('cyanobacteria', 'Lyngbya majuscula (brown)'),
    'Lyngbya - Green 220302': ('cyanobacteria', 'Lyngbya majuscula (green)'),
    'Average Halophila spinulosa': ('seagrass', 'Halophila spinulosa'),
    'Average Syringodium isoetifolium': ('seagrass', 'Syringodium isoetifolium'),
    'Average Halophila Ovalis': ('seagrass', 'Halophila ovalis'),
    'Average Zostera muelleri': ('seagrass', 'Zostera muelleri'),
    'Average Halodue univervis': ('seagrass', 'Halodule uninervis'),
    'Average Cymadosea serrulata': ('seagrass', 'Cymodocea serrulata'),
    'flat - seagrass': ('seagrass', 'seagrass flat'),
    'Average White Sand': ('sand', 'white sand'),
    'Average White sand': ('sand', 'white sand'),
    'white sand': ('sand', 'white sand'),
    'wet white sand': ('sand', 'wet white sand'),
    'Average Udotea spp.': ('algae', 'Udotea spp.'),
    'Average Hydroclalthure spp.': ('algae', 'Hydroclathrus spp.'),
    'Average Calerpa taxifolia': ('algae', 'Caulerpa taxifolia'),
    'Average Hydroclathrus spp.': ('algae', 'Hydroclathrus spp.'),
    'Average Rhizoclonium spp.': ('algae', 'Rhizoclonium spp.'),
    'Average Calerpa Cupressoides': ('algae', 'Caulerpa cupressoides'),
    'Brown mud': ('mud', 'brown mud'),
    'Light brown mud': ('mud', 'light brown mud'),
    'Mud shelve': ('mud', 'mud shelf'),
    'Dark brown mud': ('mud', 'dark brown mud'),
}

#: Spectra removed from the smoothed library (exact duplicates)
MORETON_BAY_DUPLICATES = ['Average White sand']

# metadata rows of the Excel header -> coordinate names
_XLSX_METADATA = {
    'Measurment location': 'measurement_location',
    'Sample location': 'sample_location',
    'Samplers': 'samplers',
    'Date': 'date',
    'Spectrometer': 'spectrometer',
    'FOV': 'fov',
    'Angle Nadir': 'nadir_angle',
    'Distance from subject': 'distance',
    'Sample size': 'sample_size',
    'Integration time': 'integration_time',
    'Sample storage': 'sample_storage',
    'Remarks': 'remarks',
    'Clouds': 'clouds',
    'Wind': 'wind',
}

_SOURCE_ATTRS = {
    'source': 'Roelfsema, C. M. and Phinn, S. R. (2017): Spectral reflectance library of '
              'selected biotic and abiotic coral reef features in Heron Reef and Moreton Bay. '
              'PANGAEA, https://doi.org/10.1594/PANGAEA.864310',
    'references': 'https://doi.org/10.1594/PANGAEA.864310',
    'instrument': 'ASD field spectroradiometer',
    'Conventions': 'CF-1.8',
}


def fwhm_default(wl):
    '''
    Default full width at half maximum (nm) of the smoothing kernel, adapted
    to the noise of the ASD spectra of the library: 6 nm from 450 to 850 nm
    (keeps the pigment absorption bands and the red edge), increasing to 25 nm
    at 380 nm and below and to 30 nm at 920 nm and above, where the signal to
    noise ratio is low.

    :param wl: wavelength (nm)
    :return: FWHM (nm)
    '''
    return np.interp(wl, [380, 450, 850, 920], [25, 6, 6, 30])


def smooth_spectra(wl, refl, wl_out, fwhm=fwhm_default, degree=2):
    r'''
    Smooth spectra by Gaussian-weighted local polynomial regression with a
    wavelength-dependent kernel width.

    At each output wavelength :math:`\lambda_0`, a polynomial of degree
    `degree` in :math:`(\lambda - \lambda_0)` is fitted to the spectrum with
    weights :math:`w = \exp[-(\lambda - \lambda_0)^2 / (2\sigma^2)]`,
    :math:`\sigma = \mathrm{FWHM}(\lambda_0) / 2.3548`, truncated at
    :math:`3\sigma`; the smoothed value is the constant term. Unlike a moving
    average, the local polynomial preserves the position and depth of the
    absorption bands and is not biased at the ends of the spectral range.

    The noise of the original spectrum is estimated as the weighted root mean
    square of the residuals (original - smoothed) within the same kernel.

    :param wl: input wavelengths (nm), 1D array
    :param refl: spectra, array (..., n_wl); NaN values get a zero weight
    :param wl_out: output wavelengths (nm)
    :param fwhm: function of the wavelength returning the FWHM (nm), or scalar
    :param degree: degree of the local polynomial
    :return: smoothed spectra (..., n_wl_out), noise estimate (..., n_wl_out)
    '''
    wl = np.asarray(wl, dtype=float)
    wl_out = np.asarray(wl_out, dtype=float)
    refl = np.asarray(refl, dtype=float)
    shape = refl.shape[:-1]
    R = refl.reshape(-1, wl.size)
    valid = np.isfinite(R)
    R0 = np.where(valid, R, 0.)
    sigma = (fwhm(wl_out) if callable(fwhm) else np.full(wl_out.shape, float(fwhm))) / 2.3548

    def local_fit(x0, sig, R0, valid):
        dx = wl - x0
        w = np.exp(-0.5 * (dx / sig) ** 2) * (np.abs(dx) <= 3 * sig)
        X = np.vander(dx / sig, degree + 1, increasing=True)  # scaled for conditioning
        W = w * valid  # (n_spec, n_wl)
        # normal equations per spectrum: (X^T W X) c = X^T W r
        A = np.einsum('sk,ki,kj->sij', W, X, X)
        b = np.einsum('sk,ki,sk->si', W, X, R0)
        c = np.linalg.solve(A, b[..., None])[..., 0]
        return c, X, W

    out = np.empty((R.shape[0], wl_out.size))
    noise = np.empty_like(out)
    for i, (x0, sig) in enumerate(zip(wl_out, sigma)):
        c, X, W = local_fit(x0, sig, R0, valid)
        out[:, i] = c[:, 0]
        resid = np.where(valid, R0 - c @ X.T, 0.)
        # weighted variance, corrected for the fitted parameters with the
        # effective number of points of the kernel
        n_eff = W.sum(1) ** 2 / (W ** 2).sum(1)
        var = (W * resid ** 2).sum(1) / W.sum(1) * n_eff / np.maximum(n_eff - (degree + 1), 1.)
        noise[:, i] = np.sqrt(var)
    return out.reshape(shape + (wl_out.size,)), noise.reshape(shape + (wl_out.size,))


def read_moreton_bay_xlsx(file_xlsx=MORETON_BAY_XLSX):
    '''
    Read the original Excel file of the Moreton Bay spectral library
    (PANGAEA, doi:10.1594/PANGAEA.864310), with the metadata of each
    measurement (location, date, field of view, sample storage...).

    :param file_xlsx: path to `MoretonBay_Spectra.xlsx`
    :return: xarray.Dataset with `reflectance` (name, wl)
    '''
    header = pd.read_excel(file_xlsx, header=None, nrows=17)
    df = pd.read_excel(file_xlsx, skiprows=16, index_col=0)
    df = df.dropna(how='all').dropna(how='all', axis=1)
    df.index.name = 'wl'
    df.columns.name = 'name'
    names = [str(n) for n in df.columns]

    # the metadata columns are aligned with the spectra columns
    meta_cols = header.iloc[16].astype(str)
    coords = {}
    for _, row in header.iloc[:14].iterrows():
        key = _XLSX_METADATA.get(str(row.iloc[0]).strip())
        if key is None:
            continue
        values = {meta_cols.iloc[j]: row.iloc[j] for j in range(2, header.shape[1])}
        vals = []
        for n in names:
            v = values.get(n)
            if key == 'date':
                v = pd.to_datetime(v, errors='coerce', dayfirst=True)
                vals.append('' if pd.isna(v) else v.strftime('%Y-%m-%d'))
            else:
                vals.append('' if v is None or pd.isna(v) else str(v).strip())
        coords[key] = ('name', vals)

    ds = xr.Dataset({'reflectance': (('name', 'wl'), df.T.values.astype(float))},
                    coords={'name': names, 'wl': df.index.values.astype(float)})
    ds = ds.assign_coords(coords)
    return _add_metadata(ds)


def _add_metadata(ds):
    names = [str(n) for n in ds.name.values]
    ds = ds.assign_coords(type=('name', [MORETON_BAY_TYPES.get(n, ('', ''))[0] for n in names]),
                          taxon=('name', [MORETON_BAY_TYPES.get(n, ('', n))[1] for n in names]))
    ds.name.attrs.update(long_name='spectrum name of the original library')
    ds.type.attrs.update(long_name='substrate type')
    ds.taxon.attrs.update(long_name='substrate or taxon (corrected spelling)')
    ds.wl.attrs.update(standard_name='radiation_wavelength', long_name='wavelength', units='nm')
    ds.reflectance.attrs.update(long_name='bottom reflectance', units='1')
    for key, long_name in [('measurement_location', 'place of the measurement'),
                           ('sample_location', 'place of the sampling'),
                           ('fov', 'field of view of the spectroradiometer (deg)'),
                           ('nadir_angle', 'viewing angle from nadir (deg)'),
                           ('distance', 'distance between sensor and sample'),
                           ('integration_time', 'integration time'),
                           ('clouds', 'cloud cover')]:
        if key in ds.coords:
            ds[key].attrs.update(long_name=long_name)
    return ds


#: Spectral bands (nm) replaced by a linear interpolation of the original
#: spectra before smoothing: oxygen A-band absorption of the sunlit measurements
MASKED_BANDS = ((753., 771.),)


def build_moreton_bay_library(file_xlsx=MORETON_BAY_XLSX, odir=bottom_dir,
                              wl_out=np.arange(350, 951, 1.), fwhm=fwhm_default,
                              masked_bands=MASKED_BANDS):
    '''
    Build the netCDF files of the Moreton Bay spectral library from the
    original Excel file:

    - ``MoretonBay_Spectra_raw.nc``: original spectra and metadata;
    - ``MoretonBay_Spectra.nc``: spectra smoothed with :func:`smooth_spectra`
      on `wl_out`, exact duplicates removed (:data:`MORETON_BAY_DUPLICATES`),
      with the variable `reflectance_noise` (noise estimate of the original
      spectra).

    :param file_xlsx: path to `MoretonBay_Spectra.xlsx`
    :param odir: output directory
    :param wl_out: wavelengths of the smoothed spectra (nm)
    :param fwhm: FWHM of the smoothing kernel (nm), function of the wavelength or scalar
    :param masked_bands: spectral bands (nm) replaced by a linear
        interpolation before smoothing (atmospheric absorption artifacts),
        see :data:`MASKED_BANDS`
    :return: raw, smoothed (xarray.Dataset)
    '''
    raw = read_moreton_bay_xlsx(file_xlsx)
    raw.attrs.update(title='Moreton Bay spectral library of bottom reflectances (original spectra)',
                     history='converted from {} with GRSshallowat.bottom.build_moreton_bay_library'.format(
                         os.path.basename(file_xlsx)),
                     **_SOURCE_ATTRS)

    lib = raw.drop_sel(name=[n for n in MORETON_BAY_DUPLICATES if n in raw.name.values])
    wl_in = lib.wl.values
    refl = lib.reflectance.values.copy()
    for lo, hi in masked_bands:
        gap = (wl_in >= lo) & (wl_in <= hi)
        for spec in refl:
            ok = ~gap & np.isfinite(spec)
            spec[gap] = np.interp(wl_in[gap], wl_in[ok], spec[ok])
    smoothed, noise = smooth_spectra(lib.wl.values, refl, wl_out, fwhm=fwhm)
    fwhm_out = fwhm(wl_out) if callable(fwhm) else np.full(wl_out.shape, float(fwhm))
    ds = xr.Dataset(
        {'reflectance': (('name', 'wl'), np.clip(smoothed, 0, None)),
         'reflectance_noise': (('name', 'wl'), noise),
         'smoothing_fwhm': ('wl', fwhm_out)},
        coords={'name': lib.name.values, 'wl': wl_out})
    ds = ds.assign_coords({k: v for k, v in lib.coords.items() if k not in ('wl', 'name')})
    ds = _add_metadata(ds)
    ds.reflectance.attrs.update(long_name='bottom reflectance (spectrally smoothed)', units='1')
    ds.reflectance_noise.attrs.update(
        long_name='noise of the original spectrum',
        comment='weighted root mean square of the residuals (original - smoothed) within the smoothing kernel',
        units='1')
    ds.smoothing_fwhm.attrs.update(long_name='full width at half maximum of the Gaussian smoothing kernel',
                                   units='nm')
    ds.attrs.update(
        title='Moreton Bay spectral library of bottom reflectances (spectrally smoothed)',
        history='built from {} with GRSshallowat.bottom.build_moreton_bay_library: Gaussian-weighted local '
                'polynomial regression (degree 2, wavelength-dependent FWHM, see smoothing_fwhm), '
                'bands linearly interpolated before smoothing (nm): {}; resampled at 1 nm; exact duplicates removed: {}'.format(
                    os.path.basename(file_xlsx), ', '.join('{:g}-{:g}'.format(*b) for b in masked_bands),
                    ', '.join(MORETON_BAY_DUPLICATES)),
        comment='Samples spread on black cloth and measured in sunlight (roof, beach) or under '
                'artificial light (laboratory), see the coordinates of each spectrum. The original '
                'spectra have a low signal to noise ratio below 420 nm and above 880 nm, and a step '
                'near 930-940 nm (water vapour absorption) that the smoothing spreads over ~30 nm.',
        **_SOURCE_ATTRS)

    encoding = {v: {'zlib': True, 'complevel': 4} for v in ('reflectance', 'reflectance_noise')}
    raw.to_netcdf(opj(odir, 'MoretonBay_Spectra_raw.nc'),
                  encoding={'reflectance': {'zlib': True, 'complevel': 4}})
    ds.to_netcdf(opj(odir, 'MoretonBay_Spectra.nc'), encoding=encoding)
    return raw, ds


def load_bottom(file=None, wl=None, raw=False):
    '''
    Load the spectral library of bottom reflectances.

    :param file: netCDF file with a `reflectance` variable of dimensions
        (name, wl); smoothed Moreton Bay library if None
    :param wl: wavelengths (nm) to interpolate the spectra on; native
        wavelengths if None
    :param raw: if True (and `file` is None), load the original, noisy spectra
    :return: xarray.Dataset with `reflectance` (name, wl) and the coordinates
        `type` (substrate type) and `taxon` along `name`
    '''
    if file is None:
        file = MORETON_BAY_RAW_FILE if raw else MORETON_BAY_FILE
    with xr.open_dataset(file) as ds:
        ds = ds.load()
    if 'type' not in ds.coords or ds['type'].dims != ('name',):
        ds = _add_metadata(ds.drop_vars(['type', 'taxon'], errors='ignore'))
    if wl is not None:
        ds = ds.interp(wl=np.asarray(wl, dtype=float))
    return ds
