r'''
Retrieval of the depth, the bottom and the IOPs on L2A images.

The L2A products are used as they are; what they lack is read from the
sensor metadata:

- :func:`read_enmap_metadata`: band centres and FWHM, and the sun and viewing
  angles at the corners of an EnMAP L1C scene (METADATA.XML);
- :func:`open_hgrs_enmap`: hGRS L2A of EnMAP (above-water :math:`R_{rs}`) with
  the band FWHM and the angles per pixel, in the convention of invRrs;
- :class:`Bands`: band integration of the model, computed on a fine grid,
  with Gaussian spectral responses;
- :class:`PixelInversion`: fit of the IOPs, the depth and the bottom fractions
  on band-integrated spectra (several initial depths, uncertainties from the
  Jacobian);
- :func:`invert_image`: the same over the water pixels of an image, in
  parallel, with one model per bin of the geometry.
'''
import collections
import multiprocessing
import os
import re
import xml.etree.ElementTree as ET
import threading
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
import warnings

import numpy as np
import xarray as xr

from . import _kernels, _lm, _lm_multi, flags
from .model import ShallowWater, _BottomMixture, _pure_water, phyto_absorption

FWHM_TO_SIGMA = 1 / (2 * np.sqrt(2 * np.log(2)))


# ---------------------------------------------------------------------------
# spectral bands


class Bands:
    r'''
    Gaussian spectral responses of the bands of a sensor, to integrate a
    spectrum computed on a fine grid :attr:`wl_hr`.

    Above 690 nm the steep absorption of water makes the reflectance at the
    band centre differ from the band-integrated one by up to 20-30 % over a
    shallow bottom (EnMAP, FWHM 6-9 nm): the model is integrated over the
    bands.

    Optionally, the integration is weighted by the downwelling irradiance,
    :math:`R_k = \int R\, E_d S_k\, d\lambda / \int E_d S_k\, d\lambda`, as
    the band reflectance of a sensor is (and as in
    :py:meth:`invRrs.forward.ForwardModel.band_integrate`): `irradiance` on
    :attr:`wl_hr`, or `sza` for the spectrally smooth irradiance of invRrs
    (:py:func:`invRrs.forward.smooth_downwelling_irradiance`, extraterrestrial
    TSIS-1 irradiance smoothed over 10 nm times the Rayleigh transmittance).
    The weighting matters for wide bands (Sentinel-2: up to 1 % at 490 nm in
    invRrs), little for the 6-12 nm bands of EnMAP and PRISMA. Only
    reflectances are integrated, never IOPs.

    :param center: central wavelengths of the bands (nm)
    :param fwhm: full widths at half maximum (nm)
    :param step: step of the fine grid (nm)
    :param n_sigma: truncation of the Gaussian responses (standard deviations)
    :param sza: sun zenith angle (deg) of the irradiance weighting (smooth
        irradiance of invRrs); None: no weighting unless `irradiance` is given
    :param irradiance: downwelling irradiance on :attr:`wl_hr` (any unit),
        or a function of the wavelength (nm); overrides `sza`
    '''

    def __init__(self, center, fwhm, step=1., n_sigma=3., sza=None, irradiance=None):
        self.center = np.asarray(center, dtype=float)
        self.fwhm = np.broadcast_to(np.asarray(fwhm, dtype=float), self.center.shape).copy()
        self.step, self.n_sigma, self.sza = step, n_sigma, sza
        s = self.fwhm * FWHM_TO_SIGMA
        lo = np.floor((self.center - n_sigma * s).min())
        hi = np.ceil((self.center + n_sigma * s).max())
        self.wl_hr = np.arange(lo, hi + step / 2, step)
        d = (self.wl_hr[None] - self.center[:, None]) / s[:, None]
        w = np.where(np.abs(d) <= n_sigma, np.exp(-0.5 * d ** 2), 0.)
        self.srf_names = None
        self._set_matrix(w, sza, irradiance)

    def _set_matrix(self, w, sza, irradiance):
        # band weights on wl_hr from the responses `w` (band, wl_hr), optionally weighted by the irradiance
        self._response = w
        if irradiance is None and sza is not None:
            from invRrs.forward import smooth_downwelling_irradiance
            irradiance = smooth_downwelling_irradiance(self.wl_hr, sza)
        elif callable(irradiance):
            irradiance = irradiance(self.wl_hr)
        if irradiance is not None:
            irradiance = np.asarray(irradiance, dtype=float)
            if irradiance.shape != self.wl_hr.shape:
                raise ValueError('irradiance must be given on wl_hr ({} values), got shape {}'.format(
                    self.wl_hr.size, irradiance.shape))
            w = w * irradiance[None]
        self.irradiance = irradiance
        self.matrix = w / w.sum(axis=1, keepdims=True)
        # columns of the non-zero weights of each band (compiled band integration)
        nz = self.matrix > 0
        self.lo = nz.argmax(axis=1)
        self.hi = nz.shape[1] - nz[:, ::-1].argmax(axis=1)

    @classmethod
    def from_srf(cls, srf, bands=None, step=1., threshold=1e-3, sza=None, irradiance=None):
        r'''
        Bands from tabulated relative spectral responses (multispectral
        sensors: the responses of Sentinel-2 and Landsat are far from
        Gaussian, B2 of MSI is 66 nm wide).

        :param srf: ``xarray.DataArray`` (band, wl) of the responses, e.g.
            :func:`load_srf`; a coordinate `center` (band) gives the band
            centres, else the response-weighted mean wavelength is used
        :param bands: names (coordinate `band`) or approximate centres (nm)
            of the bands kept, in the order of the spectra; None: all
        :param step: step of the fine grid (nm)
        :param threshold: responses below `threshold` x their maximum are
            set to zero (support of the band)
        :param sza, irradiance: irradiance weighting, as in :class:`Bands`
        '''
        srf = srf.transpose('band', 'wl')
        if bands is not None:
            idx = []
            for b in bands:
                if isinstance(b, str):
                    idx.append(int(np.flatnonzero(srf['band'].values.astype(str) == b)[0]))
                else:
                    c = srf['center'].values if 'center' in srf.coords else (srf.wl * srf).sum('wl') / srf.sum('wl')
                    idx.append(int(np.abs(np.asarray(c, float) - float(b)).argmin()))
            srf = srf.isel(band=idx)
        r = np.clip(np.nan_to_num(srf.values.astype(float)), 0., None)
        r = np.where(r >= threshold * r.max(axis=1, keepdims=True), r, 0.)
        wl = srf.wl.values.astype(float)
        support = wl[(r > 0).any(axis=0)]
        self = cls.__new__(cls)
        self.step, self.n_sigma, self.sza = step, None, sza
        self.wl_hr = np.arange(np.floor(support.min()), np.ceil(support.max()) + step / 2, step)
        w = np.array([np.interp(self.wl_hr, wl, ri, left=0., right=0.) for ri in r])
        if 'center' in srf.coords:
            self.center = srf['center'].values.astype(float)
        else:
            self.center = (w * self.wl_hr).sum(axis=1) / w.sum(axis=1)
        #: equivalent width (nm): integral of the response over its maximum
        self.fwhm = w.sum(axis=1) * step / w.max(axis=1)
        self.srf_names = [str(n) for n in srf['band'].values]
        self._set_matrix(w, sza, irradiance)
        return self

    def __len__(self):
        return len(self.center)

    def integrate(self, spectra):
        '''
        Band-integrate spectra on :attr:`wl_hr` (last axis).
        '''
        return np.asarray(spectra) @ self.matrix.T

    def sel(self, wl):
        '''
        Bands nearest to the wavelengths `wl`.
        '''
        idx = np.abs(self.center[None] - np.atleast_1d(wl)[:, None]).argmin(axis=1)
        if self.srf_names is not None:
            # tabulated responses: same fine grid, rows of the selected bands
            b = Bands.__new__(Bands)
            b.step, b.n_sigma, b.sza, b.wl_hr = self.step, None, self.sza, self.wl_hr
            b.center, b.fwhm = self.center[idx], self.fwhm[idx]
            b.srf_names = [self.srf_names[i] for i in idx]
            b._set_matrix(self._response[idx], None, self.irradiance)
            return b
        b = Bands(self.center[idx], self.fwhm[idx], step=self.step, n_sigma=self.n_sigma, sza=self.sza)
        if self.irradiance is not None and self.sza is None:
            # same irradiance on the fine grid of the selected bands
            b = Bands(b.center, b.fwhm, step=self.step, n_sigma=self.n_sigma,
                      irradiance=np.interp(b.wl_hr, self.wl_hr, self.irradiance))
        return b


#: sensors of the bundled response table (data/srf_multispectral.nc) and their names in it
SRF_SENSORS = {'S2A': 'S2A_MSI', 'S2B': 'S2B_MSI', 'S2C': 'S2A_MSI', 'L8': 'L8_OLI', 'L9': 'L9_OLI',
               'S3A': 'S3A_OLCI', 'S3B': 'S3B_OLCI'}


def load_srf(sensor):
    '''
    Relative spectral responses of the bands of a multispectral sensor,
    340-1000 nm every 1 nm, normalized to a maximum of 1: Sentinel-2A/2B MSI
    (ESA, COPE-GSEG-EOPG-TN-15-0007), Landsat 8 OLI and 9 OLI-2 (USGS Ball
    RSR), Sentinel-3A/3B OLCI (6SV); table of aqua3cs
    (``scripts/make_srf_table.py``). Sentinel-2C is not in the ESA table:
    the responses of S2A are used, with a warning.

    :param sensor: 'S2A', 'S2B', 'S2C', 'L8', 'L9', 'S3A' or 'S3B'
    :return: ``xarray.DataArray`` (band, wl) with the coordinates `band`
        (band names) and `center` (nm), for :meth:`Bands.from_srf`
    '''
    if sensor not in SRF_SENSORS:
        raise ValueError('sensor must be one of {}, got {!r}'.format(list(SRF_SENSORS), sensor))
    if sensor == 'S2C':
        warnings.warn('no spectral responses of Sentinel-2C in the table: those of Sentinel-2A are used',
                      stacklevel=2)
    key = SRF_SENSORS[sensor]
    with xr.open_dataset(Path(__file__).parent / 'data' / 'srf_multispectral.nc') as ds:
        dim = 'band_' + key
        out = xr.DataArray(ds['rsr_' + key].values, dims=('band', 'wl'),
                           coords={'band': [str(n) for n in ds['name_' + key].values],
                                   'center': ('band', ds['centre_' + key].values.astype(float)),
                                   'wl': ds.wl.values}, name='srf')
        out.attrs.update({'sensor': sensor, 'source': 'aqua3cs srf_multispectral.nc ({})'.format(dim)})
    return out


# ---------------------------------------------------------------------------
# EnMAP, hGRS


def _corners(elem):
    return {k: float(elem.findtext(k)) for k in ('upper_left', 'upper_right', 'lower_left', 'lower_right', 'center')}


def read_enmap_metadata(file):
    '''
    Band centres and FWHM, and angles at the corners of the scene, from the
    METADATA.XML of an EnMAP L1B/L1C/L2A product.

    :return: dict with `center`, `fwhm` (nm, sorted by wavelength) and, for
        `sza`, `saa`, `vza`, `vaa` (deg), dicts of the corner and centre
        values (`upper_left`, `upper_right`, `lower_left`, `lower_right`,
        `center`)
    '''
    root = ET.parse(file).getroot()
    bands = {}
    for b in root.iter('bandID'):
        c, f = b.findtext('wavelengthCenterOfBand'), b.findtext('FWHMOfBand')
        if c is not None and f is not None:
            bands[float(c)] = float(f)
    center = np.array(sorted(bands))
    out = {'center': center, 'fwhm': np.array([bands[c] for c in center])}
    sun_el = _corners(next(root.iter('sunElevationAngle')))
    out['sza'] = {k: 90. - v for k, v in sun_el.items()}
    out['saa'] = _corners(next(root.iter('sunAzimuthAngle')))
    out['vza'] = _corners(next(root.iter('viewingZenithAngle')))
    out['vaa'] = _corners(next(root.iter('viewingAzimuthAngle')))
    return out


def relative_azimuth(saa, vaa):
    r'''
    Relative azimuth (deg, 0-180) in the convention of invRrs (azi = 180° in
    the backscattering direction), from the sun and viewing azimuths of the
    metadata (azimuths of the sun and of the sensor seen from the pixel), as
    in hGRS: :math:`\Delta\phi = 180° - (\phi_s - \phi_v)`, folded on 0-180°.
    '''
    azi = (180. - (np.asarray(saa) - np.asarray(vaa))) % 360.
    return np.where(azi > 180., 360. - azi, azi)


def _bilinear_corners(corners, ny, nx):
    # bilinear interpolation of the corner values on the (y, x) grid of the scene
    ty = np.linspace(0., 1., ny)[:, None]
    tx = np.linspace(0., 1., nx)[None]
    top = corners['upper_left'] * (1 - tx) + corners['upper_right'] * tx
    bottom = corners['lower_left'] * (1 - tx) + corners['lower_right'] * tx
    return top * (1 - ty) + bottom * ty


def find_enmap_metadata(l2a_file, product_name=None):
    '''
    Find the METADATA.XML of the L1C product of an hGRS L2A file: in the
    folders ``l1c`` of the parents of the file (``l1c/<product>/``,
    ``l1c/YYYY/MM/DD/<product>/``).
    '''
    if product_name is None:
        with xr.open_dataset(l2a_file) as ds:
            product_name = ds.attrs['L1C_product_name']
    name = '{0}/{0}-METADATA.XML'.format(product_name)
    for parent in Path(l2a_file).resolve().parents:
        for pattern in ('l1c/' + name, 'l1c/*/*/*/' + name):
            found = sorted(parent.glob(pattern))
            if found:
                return found[0]
    raise FileNotFoundError('METADATA.XML of {} not found next to {}; give `metadata`'.format(
        product_name, l2a_file))


#: wavelengths (nm) left out by :func:`open_hgrs_enmap`: oxygen A-band (EnMAP gain error at 763.7 nm)
EXCLUDED_RANGES = ((755., 775.),)


def open_hgrs_enmap(l2a_file, metadata=None, wl_range=(400., 750.), bbox=None, masks=True,
                    wl_exclude=EXCLUDED_RANGES):
    r'''
    Open an hGRS L2A product of EnMAP with what the retrieval needs.

    The L2A gives the above-water remote sensing reflectance in the
    observation geometry (sr-1, NaN outside the water mask); the band FWHM
    and the angles come from the METADATA.XML of the L1C product
    (:func:`find_enmap_metadata` if not given), interpolated bilinearly from
    the corners of the scene.

    :param l2a_file: hGRS L2A netCDF file
    :param metadata: METADATA.XML of the L1C product (searched if None)
    :param wl_range: (min, max) wavelengths kept (nm); (400, 880) adds the near
        infrared (give these bands a larger `sigma_band` and fit the `offset`)
    :param wl_exclude: (min, max) ranges left out within `wl_range` (nm),
        default :data:`EXCLUDED_RANGES`; None or (): nothing left out
    :param bbox: (xmin, ymin, xmax, ymax) subset in the CRS of the product
    :param masks: apply the masks of hGRS >= 1.2, `water_mask` (True on
        water) and `cloud_mask` (True on clouds): `Rrs` set to NaN outside
        the water or on clouds, so that :func:`invert_image` skips these
        pixels. Products of hGRS 1.1.x have no mask (non-water pixels are
        already NaN).
    :return: ``xarray.Dataset`` with `Rrs` (wl, y, x), the coordinate `fwhm`
        (wl) and `sza`, `vza`, `azi` (y, x; azi in the convention of invRrs,
        :func:`relative_azimuth`), the masks of the product if any, and the
        attributes of the L2A (among them `hgrs_version`: do not mix
        versions in a multi-date retrieval, the reflectance of hGRS changed
        between them, e.g. -7 % at 418 nm from 1.1.2 to 1.2.0)
    '''
    if metadata is None:
        metadata = find_enmap_metadata(l2a_file)
    meta = read_enmap_metadata(metadata)
    ds = xr.open_dataset(l2a_file)
    ny, nx = ds.sizes['y'], ds.sizes['x']
    angles = {k: _bilinear_corners(meta[k], ny, nx) for k in ('sza', 'saa', 'vza', 'vaa')}
    azi = relative_azimuth(angles['saa'], angles['vaa'])
    fwhm = np.interp(ds.wl.values, meta['center'], meta['fwhm'])
    out = xr.Dataset(
        {'Rrs': ds.Rrs,
         'sza': (('y', 'x'), angles['sza'], {'units': 'deg', 'description': 'sun zenith angle'}),
         'vza': (('y', 'x'), angles['vza'], {'units': 'deg', 'description': 'viewing zenith angle'}),
         'azi': (('y', 'x'), azi, {'units': 'deg', 'description':
                                   'relative azimuth, 180 deg in the backscattering direction (invRrs)'})},
        coords={'fwhm': ('wl', fwhm, {'units': 'nm'})}, attrs=dict(ds.attrs))
    mask_names = [k for k in ('water_mask', 'cloud_mask') if k in ds]
    for k in mask_names:
        out[k] = ds[k].astype(bool)
    if masks and mask_names:
        keep = xr.ones_like(out.sza, dtype=bool)
        if 'water_mask' in out:
            keep = keep & out.water_mask
        if 'cloud_mask' in out:
            keep = keep & ~out.cloud_mask
        out['Rrs'] = out.Rrs.where(keep)
    if 'spatial_ref' in ds.coords:
        out = out.assign_coords(spatial_ref=ds.spatial_ref)
    out = out.sel(wl=slice(*wl_range))
    for lo, hi in wl_exclude or ():
        out = out.isel(wl=np.flatnonzero((out.wl.values < lo) | (out.wl.values > hi)))
    if bbox is not None:
        xmin, ymin, xmax, ymax = bbox
        ysl = slice(ymax, ymin) if ds.y[0] > ds.y[-1] else slice(ymin, ymax)
        out = out.sel(x=slice(xmin, xmax), y=ysl)
    out.attrs['metadata'] = str(metadata)
    return out


# ---------------------------------------------------------------------------
# GRS (Sentinel-2, Landsat)

#: bands of the GRS L2A of Sentinel-2 that reach the bottom (nm): B1-B5
S2_SHALLOW_BANDS = (443, 490, 560, 665, 705)
#: near-infrared bands of Sentinel-2 (nm, B6, B7, B8A) that can be added: ``bands=S2_SHALLOW_BANDS + S2_NIR_BANDS``.
#: They see the bottom above about 1 m only, and constrain the offset (residual glint) and the backscattering
#: elsewhere. Leave 865 nm out if the atmospheric or glint correction uses it (not independent).
S2_NIR_BANDS = (740, 783, 865)


def grs_sensor(attrs):
    '''
    Sensor of a GRS product for :func:`load_srf` ('S2A', 'S2B', 'S2C',
    'L8', 'L9') from its attributes (`satellite`, `platform`, `mission`,
    `sensor`), e.g. 'S2B', 'Sentinel-2B', 'LANDSAT_9'; None if not found.
    '''
    for key in ('satellite', 'platform', 'mission', 'sensor'):
        v = str(attrs.get(key, '')).upper().replace('-', '').replace('_', '').replace(' ', '')
        m = re.search(r'(?:S|SENTINEL)2([ABC])', v)
        if m:
            return 'S2' + m.group(1)
        m = re.search(r'(?:L|LANDSAT)([89])', v)
        if m:
            return 'L' + m.group(1)
    return None


def open_grs_l2a(source, bbox=None, bands=S2_SHALLOW_BANDS, level=0, glint_max=None, nir=865., swir=1610.,
                 sensor=None):
    r'''
    Open a GRS L2A product (Sentinel-2, Landsat) with what the retrieval
    needs, in the same layout as :func:`open_hgrs_enmap`.

    - `Rrs` (wl, y, x) of `bands`, NaN where the GRS `mask` is not 0 (land,
      cloud, shadow, ...) or where `BRDFg` > `glint_max`;
    - `sza`, `vza` and `azi` (y, x; `azi` in the invRrs convention from the
      GRS `raa`, :func:`relative_azimuth`), NaN filled with the scene mean;
    - `Rrs_nir`, `Rrs_swir`: Rrs at `nir` and `swir` nm (None: not read),
      masked as `Rrs`, the residual of the correction over black water, e.g.
      for `offset_prior` of :class:`PixelInversion`;
    - `BRDFg` and `aot550` if present; the coordinate `fwhm` (equivalent
      width of the tabulated responses) and the attribute `srf_sensor`, with
      which :func:`invert_image` integrates the model on the responses of
      :func:`load_srf` instead of Gaussians.

    Use GRS >= 3.1.1 for Sentinel-2: earlier versions removed only 0.89 of
    the sunglint (about 2e-3 sr-1 left in the green).

    :param source: path of the product (Zarr store, local or s3://, read
        with :py:func:`grstbx.driver.open_zarr_image`; or netCDF) or an
        ``xarray.Dataset`` already open
    :param bbox: (xmin, ymin, xmax, ymax) subset in the CRS of the product
    :param bands: nominal wavelengths (nm) of the bands kept
    :param level: pyramid level of a Zarr store (0: full resolution)
    :param glint_max: maximum `BRDFg`; None: no threshold
    :param nir, swir: wavelengths (nm) of the residual variables, or None
    :param sensor: sensor of the responses (:func:`load_srf`); None: from
        the attributes (:func:`grs_sensor`)
    :return: ``xarray.Dataset``
    '''
    if isinstance(source, xr.Dataset):
        ds = source
    elif str(source).rstrip('/').endswith('.zarr') or str(source).startswith('s3://'):
        from grstbx.driver import open_zarr_image
        ds = open_zarr_image(source, level=level)
    else:
        ds = xr.open_dataset(source)
    if bbox is not None:
        xmin, ymin, xmax, ymax = bbox
        ysl = slice(ymax, ymin) if ds.y[0] > ds.y[-1] else slice(ymin, ymax)
        ds = ds.sel(x=slice(xmin, xmax), y=ysl)
    extra = [w for w in (nir, swir) if w is not None]
    names = [v for v in ('Rrs', 'mask', 'sza', 'vza', 'raa', 'BRDFg', 'aot550') if v in ds]
    ds = ds[names].sel(wl=list(bands) + extra, method='nearest').load()
    ok = ds['mask'] == 0 if 'mask' in ds else xr.ones_like(ds.sza, dtype=bool)
    if glint_max is not None and 'BRDFg' in ds:
        ok = ok & (ds.BRDFg <= glint_max)

    def fill(v):
        # angles NaN outside the swath or on no-data
        return v.fillna(float(v.mean()))

    out = xr.Dataset({'Rrs': ds.Rrs.isel(wl=slice(0, len(bands))).where(ok),
                      'sza': fill(ds.sza), 'vza': fill(ds.vza),
                      'azi': (('y', 'x'), relative_azimuth(0., fill(ds.raa).values),
                              {'units': 'deg', 'description':
                               'relative azimuth, 180 deg in the backscattering direction (invRrs)'})},
                     attrs=dict(ds.attrs))
    for name, i in (('Rrs_nir', nir), ('Rrs_swir', swir)):
        if i is not None:
            out[name] = ds.Rrs.isel(wl=len(bands) + extra.index(i), drop=True).where(ok)
    for v in ('BRDFg', 'aot550'):
        if v in ds:
            out[v] = ds[v]
    sensor = sensor or grs_sensor(ds.attrs)
    if sensor is None:
        raise ValueError('sensor of the product not found in its attributes: give `sensor`')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        b = Bands.from_srf(load_srf(sensor), bands=list(bands))
    out = out.assign_coords(wl=np.asarray(bands, dtype=float),
                            fwhm=('wl', b.fwhm, {'units': 'nm', 'description': 'equivalent width of the response'}))
    out = out.drop_vars([c for c in out.coords if c not in ('wl', 'x', 'y', 'fwhm', 'spatial_ref')])
    out.attrs['srf_sensor'] = sensor
    return out


def bands_of(ds):
    '''
    :class:`Bands` of a dataset of the readers: the tabulated responses of
    its `srf_sensor` (:func:`open_grs_l2a`) if any, else Gaussians of its
    `fwhm` (hyperspectral sensors).
    '''
    sensor = ds.attrs.get('srf_sensor')
    if sensor:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return Bands.from_srf(load_srf(sensor), bands=ds['wl'].values)
    return Bands(ds['wl'].values, ds['fwhm'].values)


# ---------------------------------------------------------------------------
# inversion


PARAMS_IOP = ('chl', 'ag440', 'bbp550')


def band_correlation(center, spec):
    r'''
    Correlation matrix of the errors of Rrs between bands.

    :param center: central wavelengths of the bands (nm)
    :param spec: None (independent errors: returns None); a correlation
        length :math:`L` (nm), :math:`R_{ij} = e^{-|\lambda_i - \lambda_j| / L}`;
        a pair :math:`(L, f)`, share :math:`f` of the variance correlated,
        :math:`R_{ij} = f\, e^{-|\lambda_i - \lambda_j| / L} + (1 - f)\,
        \delta_{ij}` (e.g. from :func:`GRSshallowat.fusion.fit_band_correlation`);
        or a matrix (n_band, n_band), symmetric, unit diagonal, positive
        definite (e.g. :func:`GRSshallowat.fusion.repeatability_correlation`)
    :return: array (n_band, n_band) or None
    '''
    if spec is None:
        return None
    c = np.asarray(center, dtype=float)
    n = len(c)
    if np.ndim(spec) == 2:
        R = np.array(spec, dtype=float)
        if R.shape != (n, n):
            raise ValueError('band_corr: matrix of shape {} for {} bands'.format(R.shape, n))
        if not np.allclose(R, R.T, atol=1e-10) or not np.allclose(np.diag(R), 1., atol=1e-10):
            raise ValueError('band_corr: the matrix must be symmetric with a unit diagonal')
    else:
        L, f = (float(spec), 1.) if np.ndim(spec) == 0 else (float(spec[0]), float(spec[1]))
        if not L > 0 or not 0 <= f <= 1:
            raise ValueError('band_corr: length > 0 and share in [0, 1] expected, got {!r}'.format(spec))
        R = f * np.exp(-np.abs(c[:, None] - c[None]) / L) + (1 - f) * np.eye(n)
    try:
        np.linalg.cholesky(R)
    except np.linalg.LinAlgError:
        raise ValueError('band_corr: the correlation matrix is not positive definite') from None
    return R


def _whitening_matrix(R, valid):
    # W (n_band, n_band): inverse of the Cholesky factor of R on the valid bands, 0 elsewhere
    from scipy.linalg import solve_triangular
    n = len(valid)
    W = np.zeros((n, n))
    sel = np.flatnonzero(valid)
    if sel.size:
        L = np.linalg.cholesky(R[np.ix_(sel, sel)])
        W[np.ix_(sel, sel)] = solve_triangular(L, np.eye(sel.size), lower=True)
    return W


def _whitening(R, valid):
    # whitening matrices of the patterns of valid bands (n_pattern, n_band, n_band) and the pattern of each pixel;
    # R None: no whitening, ((1, 0, 0), zeros)
    valid = np.asarray(valid, dtype=bool)
    if R is None:
        return np.zeros((1, 0, 0)), np.zeros(len(valid), dtype=np.int64)
    patterns, idx = np.unique(valid, axis=0, return_inverse=True)
    W = np.ascontiguousarray(np.array([_whitening_matrix(R, v) for v in patterns]))
    return W, np.ascontiguousarray(np.ravel(idx).astype(np.int64))


class PixelInversion:
    r'''
    Retrieval of the IOPs (Chl-a, :math:`a_g(440)`, :math:`b_{bp}(550)`,
    model :func:`GRSshallowat.model.iop_model`, and optionally the absorption
    of non-algal particles :math:`a_{nap}(440)`), the depth and the bottom
    fractions from band-integrated above-water spectra, as
    :meth:`GRSshallowat.model.ShallowWater.fit_iops_depth_bottom` but with the
    model computed on the fine grid of `bands` and integrated over the bands.

    **Non-algal particles** (`nap=True`): a fourth IOP parameter adds
    :math:`a_{nap}(\lambda) = a_{nap}(440)\, e^{-S_{nap}(\lambda - 440)}` to
    the absorption, for the mineral particles of turbid (river plume) waters,
    whose absorption is not tied to Chl-a.

    The fit starts from each of `depth_starts` and keeps the lowest cost
    (local minima between a dark shallow bottom and a deep turbid water).

    **Optically deep or shallow.** The IOPs are also fitted without bottom
    (optically deep water, three parameters). The bottom is kept only if it
    lowers the :math:`\chi^2` by more than the Akaike penalty of its
    :math:`1 + n_{em}` parameters, the :math:`\chi^2` being scaled by the
    reduced :math:`\chi^2` of the fit with bottom when it exceeds one (the
    uncertainty of :math:`R_{rs}` is approximate; when :math:`\sigma` is
    overestimated, :math:`\chi^2_\nu < 1`, the scaling would inflate the
    gain of the bottom):
    :math:`(\chi^2_{deep} - \chi^2_{shallow}) / \max(\chi^2_{\nu, shallow}, 1) <
    2 (1 + n_{em}) + ` `deep_margin` gives an optically deep pixel, with the
    IOPs of the fit without bottom and no depth nor fractions.
    **Fixed IOPs** (`fixed_iops`): some of the IOP parameters held at given
    values instead of fitted, e.g. taken from the optically deep water around
    a shallow area or from a joint fit of several dates. A multispectral
    sensor needs it: with 3 IOPs, the depth and 2 fractions, the 5 bands of
    Sentinel-2 below the water surface are not more than the 6 parameters. The
    fixed IOPs do not count in the degrees of freedom (validity of a pixel,
    reduced :math:`\chi^2`), and the fit without bottom (optically deep
    test) fits the remaining free IOPs, if any. Their uncertainty
    (`fixed_iops_sd`, standard deviation of :math:`\log_{10}`) is propagated
    to first order into the uncertainties of the fitted parameters (depth,
    fractions, free IOPs): with :math:`J_f`, :math:`J_t` the columns of the
    Jacobian of the free and the fixed parameters,
    :math:`C_f = (J_f^T J_f)^{-1} + S\,\mathrm{diag}(\sigma_t^2)\,S^T`,
    :math:`S = -(J_f^T J_f)^{-1} J_f^T J_t`; their own standard deviation
    is the one given (0 without `fixed_iops_sd`: the IOPs taken as exact).

    **Offset** (`offset`, ``solver='lm'``): a spectrally flat term
    :math:`\delta` (sr-1) added to the band-integrated :math:`R_{rs}` of the
    model and fitted with the IOPs (also in the fit without bottom), for the
    residual of the atmospheric and glint corrections that the L2A leaves
    over the water (e.g. :math:`R_{rs}` of 1-1.5 :math:`10^{-3}` sr-1 at
    1000-1100 nm over deep water with EnMAP and PRISMA). Left in the
    spectrum, the residual is fitted as a bright bottom (false bottoms in
    deep water); subtracted beforehand, its error passes into the spectrum
    without uncertainty. With `offset_sd`, the offset has a Gaussian prior
    :math:`\mathcal{N}(\delta_0, \sigma_\delta)` (`offset_prior`, e.g.
    :math:`R_{rs}` in the SWIR), one more residual
    :math:`(\delta - \delta_0)/\sigma_\delta` counted as an observation;
    without, it is free within `offset_bounds`. The fitted `Rrs` includes
    the offset.

    Uncertainties come from the Jacobian at the solution,
    :math:`(J^T J)^{-1}` with residuals normalized by :math:`\sigma`, so that
    they are meaningful only if :math:`\sigma` describes the error of
    :math:`R_{rs}` (reduced :math:`\chi^2` near 1).

    **Correlated residuals.** The misfit of the model is smooth along the
    wavelength, so that the residuals of a hyperspectral fit are correlated
    and :math:`(J^T J)^{-1}` treats them as more independent observations
    than they are. Every fit returns `tau`, the integrated autocorrelation
    time of its weighted residuals along the bands
    (:func:`GRSshallowat._lm.autocorr_time`, as
    ``invRrs.inverse.residual_autocorr_time``): about :math:`n / \tau` of
    the :math:`n` bands are independent. ``sd_scale='tau'`` multiplies the
    standard deviations (`depth_sd`, `log10_sd`, `offset_sd`) by
    :math:`\sqrt{\tau}`.

    Without `band_corr`, this is a lower bound, not a calibrated uncertainty. The residuals after
    the fit miss the part of a correlated error that the parameters absorbed,
    so that :math:`\tau` stays small: Monte Carlo with errors of Rrs of 2 %
    correlated over 10-30 nm (AR(1)), 2.5 and 6 m over sand and seagrass,
    420-750 nm: :math:`\tau` = 1 with 51 bands and 1.5-2.1 with 111, the
    standard deviation of the retrieved depths is 1.6-3.7 times `depth_sd`,
    :math:`\sqrt{\tau}` recovers at most a factor 1.4 of it, and
    :math:`\sqrt{\tau\,\chi^2_\nu}` (`information_scale` of invRrs) is worse
    than no scaling (:math:`\chi^2_\nu` 0.4-0.7 as the fit absorbs the
    error). With white errors `depth_sd` matches the scatter. A calibrated
    uncertainty needs the covariance of the errors between the bands:

    **Correlated errors** (`band_corr`): the errors of Rrs are given the
    correlation :math:`R` between the bands (:func:`band_correlation`: a
    correlation length, a correlated share, or a matrix), the covariance
    being :math:`C = D R D` with :math:`D = \mathrm{diag}(\sigma)`. The
    residuals divided by :math:`\sigma` are whitened by :math:`L^{-1}`,
    :math:`R = L L^T` (on the valid bands of each pixel): the fit minimizes
    :math:`r^T C^{-1} r` (generalized least squares) and the uncertainties
    are :math:`(J^T C^{-1} J)^{-1}`; `chi2`, `chi2_deep`, the Akaike test and
    `tau` (then close to 1 if :math:`R` is right) use the whitened residuals.
    The correlated part of the error is then no longer taken for signal: the
    bottom has to explain more than a smooth departure of the spectrum. Estimate
    :math:`R` from the scatter of the dates over the optically deep water
    (:func:`GRSshallowat.fusion.repeatability_correlation`,
    :func:`GRSshallowat.fusion.fit_band_correlation`).

    :param bands: :class:`Bands` of the spectra
    :param endmembers: bottom reflectances, ``xarray.DataArray`` (name, wl),
        interpolated on the fine grid
    :param sza: sun zenith angle (deg)
    :param vza: viewing zenith angle (deg)
    :param azi: relative azimuth (deg, invRrs convention)
    :param sigma_abs: absolute uncertainty of Rrs (sr-1)
    :param sigma_rel: relative uncertainty of Rrs; :math:`\sigma =
        \sqrt{\sigma_{abs}^2 + (\sigma_{rel} R_{rs})^2}`
    :param sigma_band: additional uncertainty per band (sr-1, array on the
        bands), added in quadrature, e.g. to down-weight bands with
        systematic errors of the atmospheric correction
    :param sigma_model: relative error of the forward model, added in
        quadrature to `sigma_rel`: a number, or 'invRrs' for the error of the
        deep water relationship at the geometry (`model.deep.rmse_rel`, rmse
        of :math:`\ln R_{rs}`, about 0.07; models '\*_fd' only). Applied to
        the whole :math:`R_{rs}`, it is conservative over a bright shallow
        bottom, where the water column term is small. None: 0
    :param band_bias: relative bias per band of the L2A (array on the
        bands); the spectra are divided by ``1 + band_bias`` before the fit
    :param sum_to_one: constrain the bottom fractions to sum to one
    :param albedo_bounds: (min, max) of the sum of the bottom fractions, the
        albedo of the bottom relative to the end-members: the fractions are
        an albedo within these bounds times a composition summing to one
        (as many parameters as the independent fractions). None
        (default): independent fractions between 0 and 1, whose sum can go
        from 0 (a black bottom, flag `black_bottom`) to the number of
        end-members (all of them at 1, a bottom brighter than any of them).
        Exclusive with `sum_to_one` ((1, 1))
    :param species: phytoplankton absorption (:func:`GRSshallowat.model.phyto_absorption`);
        'B98' (Bricaud et al., 1998) is evaluated at `chl_ref`, as the
        model is linear in Chl here: a fixed shape that suits the expected
        concentration of the site, unlike Bricaud1995 (Chl about 17)
    :param chl_ref: Chl-a (mg m-3) of the 'B98' specific absorption
    :param depth_starts: initial depths (m)
    :param deep_test: test the optically deep water (fit without bottom)
    :param deep_margin: added to the Akaike penalty of the bottom
    :param nap: fit the absorption of non-algal particles
        :math:`a_{nap}(440)` (fourth IOP parameter)
    :param S_nap: spectral slope of :math:`a_{nap}` (nm-1)
    :param anap440_bounds: bounds of :math:`a_{nap}(440)` (m-1)
    :param anap_init: initial value of :math:`a_{nap}(440)` (m-1)
    :param jac: Jacobian of the fit: 'analytic' (default, exact, computed
        with the model by :mod:`GRSshallowat._kernels`) or '2-point' (finite
        differences of scipy, as in GRSshallowat <= 0.4)
    :param use_numba: compute the model and its Jacobian with numba; None
        (default): if numba is installed. Same results as the numpy
        implementation.
    :param solver: 'scipy' (default, :py:func:`scipy.optimize.least_squares`,
        trust region reflective) or 'lm' (needs numba: the whole fit of a
        pixel compiled, bounded Levenberg-Marquardt of
        :mod:`GRSshallowat._lm`, ~20x faster; same solutions within the
        tolerances where the fit is well posed, possibly another of close
        minima elsewhere)
    :param fixed_iops: IOPs held fixed, {name: value} with names of
        :attr:`iop_names` ('chl' in mg m-3, 'ag440', 'bbp550', 'anap440' in
        m-1); a value None is given per pixel (`iops` of :meth:`fit` and
        :meth:`fit_many`, maps of :func:`invert_image`)
    :param fixed_iops_sd: standard deviations of :math:`\log_{10}` of the
        fixed IOPs, {name: value} (e.g. the `*_log10_sd` of the retrieval
        that gave them); None or missing: 0, or given per pixel (`iops_sd`).
        Capped at the standard deviation of a uniform distribution over the
        bounds of the IOP, :math:`(\log_{10} b_{max} - \log_{10} b_{min}) /
        \sqrt{12}` (1.15 for chl in 0.01-100): an IOP that the retrieval
        giving it did not constrain (e.g. Chl-a over a bright shallow bottom)
        can come with a meaningless standard deviation
    :param offset: fit the spectrally flat offset :math:`\delta` (sr-1);
        needs ``solver='lm'``
    :param offset_prior: prior value :math:`\delta_0` of the offset (sr-1),
        or per pixel (`offset_prior` of :meth:`fit_many`, maps or a variable
        of the dataset for :func:`invert_image`)
    :param offset_sd: standard deviation :math:`\sigma_\delta` of the prior
        (sr-1, > 0); None: no prior, the offset is free within
        `offset_bounds`
    :param offset_bounds: bounds of the offset (sr-1)
    :param band_corr: correlation of the errors of Rrs between the bands,
        `spec` of :func:`band_correlation` (length in nm, (length, share) or
        matrix); None (default): independent errors
    :param sd_scale: scaling of the standard deviations for the correlation
        of the residuals: None (default, :math:`(J^T J)^{-1}` as is) or 'tau'
        (:math:`\sqrt{\tau}`, a lower bound); `tau` is returned in all cases
    :param model_kw: arguments of :class:`GRSshallowat.model.ShallowWater`
        (level, model, Twater, salinity, ...)
    '''

    def __init__(self, bands, endmembers, sza=30., vza=0., azi=135., sigma_abs=3e-4, sigma_rel=0.05,
                 sigma_band=None, band_bias=None, sum_to_one=False, albedo_bounds=None, depth_starts=(1., 8.), deep_test=True, deep_margin=0.,
                 depth_bounds=(0.1, 30.), chl_bounds=(0.01, 100.),
                 ag440_bounds=(1e-3, 5.), bbp550_bounds=(1e-4, 1.), iop_init=(1., 0.1, 0.01), S_g=0.015, Y=1.,
                 species='Bricaud1995', chl_ref=1., sigma_model=None, nap=False, S_nap=0.0123, anap440_bounds=(1e-4, 5.), anap_init=0.01,
                 jac='analytic', use_numba=None, solver='scipy', fixed_iops=None, fixed_iops_sd=None,
                 offset=False, offset_prior=0., offset_sd=None, offset_bounds=(-5e-3, 5e-3), sd_scale=None,
                 band_corr=None, **model_kw):
        self.bands = bands
        self.model = ShallowWater(sza=sza, vza=vza, azi=azi, **model_kw)
        hr = bands.wl_hr
        if isinstance(endmembers, xr.DataArray):
            self.endmember_names = [str(n) for n in endmembers['name'].values]
            rho = endmembers.interp(wl=hr).transpose('name', 'wl').values
        else:
            rho = np.atleast_2d(np.asarray(endmembers, dtype=float))
            self.endmember_names = ['em{}'.format(i) for i in range(len(rho))]
        if not np.all(np.isfinite(rho)):
            raise ValueError('end-members must cover {:g}-{:g} nm'.format(hr[0], hr[-1]))
        self.mix = _BottomMixture(rho, sum_to_one, albedo_bounds)
        self.rho_pi = self.mix.rho / np.pi
        aw, bbw = _pure_water(hr, self.model.Twater, self.model.salinity)
        self.aw, self.bbw = np.asarray(aw, dtype=float), np.asarray(bbw, dtype=float)
        self.aphy = np.asarray(phyto_absorption(hr, species, chl=chl_ref), dtype=float)
        self.species, self.chl_ref = species, chl_ref
        self.ag = np.exp(-S_g * (hr - 440))
        self.bbp = (550 / hr) ** Y
        self.nap = bool(nap)
        self.anap = np.exp(-S_nap * (hr - 440))
        self.iop_names = PARAMS_IOP + (('anap440',) if self.nap else ())
        self.n_iop = len(self.iop_names)
        #: 1 if the offset is fitted (parameter after the IOPs), else 0
        self.n_off = int(bool(offset))
        self.i_depth = self.n_iop + self.n_off
        if not all(np.all(np.isfinite(v)) for v in (self.aw, self.bbw, self.aphy)):
            raise ValueError('IOP spectra not defined on {:g}-{:g} nm (bands with their responses)'.format(
                hr[0], hr[-1]))
        self.sigma_abs, self.sigma_rel = sigma_abs, sigma_rel
        if sigma_model == 'invRrs':
            sigma_model = self.model.deep.rmse_rel
            if not np.isfinite(sigma_model):
                raise ValueError("sigma_model='invRrs' needs a deep water model '*_fd' (no rmse_ln for {!r}): "
                                 "give a number".format(self.model.deep.model))
        self.sigma_model = 0. if sigma_model is None else float(sigma_model)
        nb = len(bands)
        self.sigma_band = np.zeros(nb) if sigma_band is None else np.broadcast_to(sigma_band, (nb,)).astype(float)
        self.band_bias = np.zeros(nb) if band_bias is None else np.broadcast_to(band_bias, (nb,)).astype(float)
        self.depth_starts = tuple(depth_starts)
        self.deep_test, self.deep_margin = deep_test, deep_margin
        log = np.log10
        bounds = [chl_bounds, ag440_bounds, bbp550_bounds] + ([anap440_bounds] if self.nap else [])
        init = list(iop_init) + ([anap_init] if self.nap else [])
        off_lo, off_hi, off_x0 = ([offset_bounds[0]], [offset_bounds[1]], [0.]) if self.n_off else ([], [], [])
        self.lower = np.concatenate([log([b[0] for b in bounds]), off_lo, [depth_bounds[0]], self.mix.lower])
        self.upper = np.concatenate([log([b[1] for b in bounds]), off_hi, [depth_bounds[1]], self.mix.upper])
        self.x0 = np.concatenate([log(init), off_x0, [np.nan], self.mix.x0])
        if offset_sd is not None and not float(offset_sd) > 0:
            raise ValueError('offset_sd must be > 0 (None: no prior)')
        self._off0_default = float(offset_prior)
        self._offsd_default = np.nan if offset_sd is None else float(offset_sd)
        self.n_param = len(self.x0)
        fixed_iops = dict(fixed_iops or {})
        unknown = set(fixed_iops) - set(self.iop_names)
        if unknown:
            raise ValueError('fixed_iops: unknown IOP(s) {}, expected among {}'.format(sorted(unknown),
                                                                                    list(self.iop_names)))
        #: names of the fixed IOPs, in the order of iop_names
        self.fixed_iops = tuple(n for n in self.iop_names if n in fixed_iops)
        self.fixed = np.zeros(self.n_param, dtype=bool)
        self.fixed[[self.iop_names.index(n) for n in self.fixed_iops]] = True
        self._fixed_default = np.array([np.nan if fixed_iops[n] is None else self._log_iop(n, fixed_iops[n])
                                        for n in self.fixed_iops], dtype=float)
        fixed_iops_sd = dict(fixed_iops_sd or {})
        unknown = set(fixed_iops_sd) - set(self.fixed_iops)
        if unknown:
            raise ValueError('fixed_iops_sd: {} not in fixed_iops'.format(sorted(unknown)))
        self._fixed_sd_default = np.array([np.nan if fixed_iops_sd.get(n) is None else float(fixed_iops_sd[n])
                                           for n in self.fixed_iops], dtype=float)
        if np.any(self._fixed_sd_default < 0):
            raise ValueError('fixed_iops_sd must be >= 0')
        # cap of the standard deviations: that of a uniform distribution over the bounds of the IOP (log10)
        self._fixed_sd_cap = (self.upper - self.lower)[self.fixed] / np.sqrt(12.)
        #: number of fitted parameters (fixed IOPs excluded)
        self.n_free = int(self.n_param - self.fixed.sum())
        self.i560 = int(np.abs(bands.center - 560.).argmin())
        if jac not in ('analytic', '2-point'):
            raise ValueError("jac must be 'analytic' or '2-point', got {!r}".format(jac))
        self.jac = jac
        if sd_scale not in (None, 'tau'):
            raise ValueError("sd_scale must be None or 'tau', got {!r}".format(sd_scale))
        self.sd_scale = sd_scale
        #: correlation of the errors between the bands (n_band, n_band), or None
        self.band_corr = band_correlation(bands.center, band_corr)
        if solver not in ('scipy', 'lm'):
            raise ValueError("solver must be 'scipy' or 'lm', got {!r}".format(solver))
        if solver == 'lm' and not _kernels.HAS_NUMBA:
            raise ImportError("solver='lm' needs numba (pip install GRSshallowat[fast])")
        if self.n_off and solver != 'lm':
            raise NotImplementedError("offset needs solver='lm'")
        self.solver = solver
        if use_numba and not _kernels.HAS_NUMBA:
            raise ImportError('use_numba=True needs numba (pip install GRSshallowat[fast])')
        self.use_numba = _kernels.HAS_NUMBA if use_numba is None else bool(use_numba)
        # IOPs linear in the concentrations (chl, ag440, bbp550[, anap440]): a = aw + C @ A, bb = bbw + C @ Bs
        zero = np.zeros_like(hr)
        self._A = np.array([self.aphy, self.ag, zero] + ([self.anap] if self.nap else []))
        self._Bs = np.array([zero, zero, self.bbp] + ([zero] if self.nap else []))
        self._no_bottom = np.zeros((0, len(hr)))
        self._zero = zero

    @staticmethod
    def _log_iop(name, value):
        value = float(value)
        if not value > 0:
            raise ValueError('fixed_iops: {} must be > 0, got {}'.format(name, value))
        return np.log10(value)

    def _fixed_values(self, iops, n):
        # log10 of the fixed IOPs (n, n_fixed): defaults, replaced by the values given per pixel (NaN: no fit)
        nf = len(self.fixed_iops)
        v = np.broadcast_to(self._fixed_default, (n, nf)).copy()
        if iops is not None:
            if isinstance(iops, dict):
                iops = np.column_stack([np.broadcast_to(np.asarray(iops[k], dtype=float), (n,))
                                        if k in iops else np.full(n, np.nan) for k in self.fixed_iops])
            a = np.asarray(iops, dtype=float).reshape(n, nf) if nf else np.zeros((n, 0))
            with np.errstate(divide='ignore', invalid='ignore'):
                la = np.where(a > 0, np.log10(np.where(a > 0, a, 1.)), np.nan)
            v = np.where(np.isfinite(a), la, v)
        elif nf and not np.all(np.isfinite(self._fixed_default)):
            missing = [k for k, d in zip(self.fixed_iops, self._fixed_default) if not np.isfinite(d)]
            raise ValueError('fixed_iops {} have no default value: give `iops`'.format(missing))
        return v

    def _sfix(self, iops_sd, n):
        # standard deviations of the fixed parameters (n, n_param), log10 for the IOPs: defaults, replaced by
        # the finite values given per pixel; 0 where none (exact) and for the free parameters
        nf = len(self.fixed_iops)
        v = np.broadcast_to(self._fixed_sd_default, (n, nf)).copy()
        if iops_sd is not None and nf:
            if isinstance(iops_sd, dict):
                iops_sd = np.column_stack([np.broadcast_to(np.asarray(iops_sd[k], dtype=float), (n,))
                                           if k in iops_sd else np.full(n, np.nan) for k in self.fixed_iops])
            a = np.asarray(iops_sd, dtype=float).reshape(n, nf)
            v = np.where(np.isfinite(a) & (a >= 0), a, v)
        x = np.zeros((n, self.n_param))
        x[:, self.fixed] = np.minimum(np.nan_to_num(v, nan=0.), self._fixed_sd_cap)
        return x

    def _xfix(self, iops, n):
        # values of the fixed parameters (n, n_param), NaN for the free ones
        x = np.full((n, self.n_param), np.nan)
        x[:, self.fixed] = self._fixed_values(iops, n)
        return x

    def iops(self, x):
        chl, ag440, bbp550 = 10 ** np.asarray(x[:3])
        a = self.aw + chl * self.aphy + ag440 * self.ag
        if self.nap:
            a = a + 10 ** x[3] * self.anap
        return a, self.bbw + bbp550 * self.bbp

    def components(self, x):
        '''
        Subsurface reflectance of the column and of the bottom on the fine grid.
        '''
        x = np.asarray(x, dtype=float)
        m, d = self.model, self.model.deep
        k = self.n_iop
        rhob = self.mix.fractions(x[self.i_depth + 1:]) @ self.rho_pi
        relation = _kernels.POLY2 if d.model == 'poly2_fd' else _kernels.GROW_POW
        illum = np.broadcast_to(np.asarray(d.illumination(self.bands.wl_hr), dtype=float), self.bands.wl_hr.shape)
        return _kernels.column_bottom_np(10. ** x[:k], float(x[self.i_depth]), rhob, self.aw, self.bbw, self._A,
                                         self._Bs, relation, np.asarray(d.B, dtype=float), illum, int(m.level),
                                         float(m.eta), float(m.gamma), float(m.mu_s), float(m.mu_v),
                                         *self._shape_ext())

    def evaluate(self, x, jac=False):
        '''
        Above-water Rrs (sr-1) on the fine grid :attr:`Bands.wl_hr` and, with
        `jac`, its Jacobian with respect to `x` (see :meth:`forward`), of
        shape (n_wl, n_param), or (n_wl, n_iop) for optically deep water
        (depth = inf); without the offset (and its column), which is added
        to the band-integrated Rrs.
        '''
        x = np.asarray(x, dtype=float)
        if self.n_off:
            # the offset is added after the band integration (forward)
            x = np.r_[x[:self.n_iop], x[self.n_iop + 1:]]
        m, d = self.model, self.model.deep
        k = self.n_iop
        depth = x[k] if len(x) > k else np.inf
        deep = bool(np.isinf(depth))
        if deep:
            rhob, drhob, depth = self._zero, self._no_bottom, 0.
        else:
            v = x[k + 1:]
            rhob = self.mix.fractions(v) @ self.rho_pi
            drhob = self.mix.fractions_jac(v).T @ self.rho_pi if jac else self._no_bottom
        relation = _kernels.POLY2 if d.model == 'poly2_fd' else _kernels.GROW_POW
        illum = np.broadcast_to(np.asarray(d.illumination(self.bands.wl_hr), dtype=float),
                                self.bands.wl_hr.shape)
        kernel = _kernels.shallow_rrs_nb if self.use_numba else _kernels.shallow_rrs_np
        return kernel(10. ** x[:k], float(depth), deep, np.ascontiguousarray(rhob), drhob, self.aw, self.bbw,
                      self._A, self._Bs, relation, np.asarray(d.B, dtype=float), np.ascontiguousarray(illum),
                      int(m.level), float(m.eta), float(m.gamma), float(m.mu_s), float(m.mu_v),
                      *self._shape_ext(), bool(jac))

    def _shape_ext(self):
        # form and coefficients of the shallow water terms, and the inputs per wavelength of the form
        # 'osoaa2026' (GRSshallowat._kernels), at the current geometry of the model
        # (concentrations: chl, ag440, bbp550[, anap440])
        m = self.model
        return m.kernel_shape(i_chl=0, i_bbp=2), m.kernel_ext(self.bands.wl_hr, self._Bs, self.bbw, i_bbp=2)

    def forward(self, x):
        '''
        Band-integrated above-water Rrs (sr-1) for the parameters
        `x` = (log10 chl, log10 ag440, log10 bbp550, [log10 anap440 if `nap`],
        [offset if `offset`], depth, bottom parameters); depth = inf for
        optically deep water.
        '''
        R = self.bands.integrate(self.evaluate(x)[0])
        return R + x[self.n_iop] if self.n_off else R

    def sigma(self, Rrs, valid=None):
        sb = self.sigma_band if valid is None else self.sigma_band[valid]
        return np.sqrt(self.sigma_abs ** 2 + (self.sigma_rel ** 2 + self.sigma_model ** 2) * Rrs ** 2 + sb ** 2)

    def fit(self, Rrs, iops=None, iops_sd=None, offset_prior=None, offset_sd=None):
        '''
        Fit one spectrum (on the bands, NaN for missing bands).

        :param iops: values of the fixed IOPs for this spectrum (sequence in
            the order of :attr:`fixed_iops`, or dict), replacing the values of
            `fixed_iops`; NaN or missing: the default (none: status -3)
        :param iops_sd: standard deviations of log10 of the fixed IOPs for
            this spectrum, as `iops`, replacing those of `fixed_iops_sd`
        :param offset_prior, offset_sd: prior of the offset for this
            spectrum, replacing those of the constructor (NaN: those)

        :return: dict with `chl`, `ag440`, `bbp550`, `depth`, `fractions`,
            `depth_sd` (m), `log10_sd` (of the three IOPs), `chi2` (reduced),
            `chi2_deep` (reduced, fit without bottom), `optically_deep` (1 or
            0; then no depth nor fractions, IOPs of the fit without bottom),
            `bottom_share` (share of the bottom in the subsurface reflectance
            at 560 nm), `nfev`, `status` (of scipy, negative if no valid fit)
            and the fitted `Rrs`; status -1: not more valid bands than
            fitted parameters, -3: a fixed IOP without value
        '''
        from scipy.optimize import least_squares

        def one(v):
            # values of one pixel, as for fit_many
            if v is None:
                return None
            if isinstance(v, dict):
                return {k: np.atleast_1d(np.asarray(u, dtype=float)) for k, u in v.items()}
            return np.reshape(np.asarray(v, dtype=float), (1, -1))

        iops, iops_sd = one(iops), one(iops_sd)
        if self.solver == 'lm':
            pix = lambda v: None if v is None else np.atleast_1d(np.asarray(v, dtype=float))
            out, x = self._fit_lm(np.atleast_2d(Rrs), parallel=False, iops=iops, iops_sd=iops_sd,
                                  offset_prior=pix(offset_prior), offset_sd=pix(offset_sd))
            out = {k: v[0] for k, v in out.items()}
            if out['status'] >= 0:
                x = x[0]
                out['Rrs'] = self.forward(np.r_[x[:self.i_depth], np.inf] if out['optically_deep'] else x)
            else:
                out['Rrs'] = np.full(len(self.bands), np.nan)
            return out
        xfix = self._xfix(iops, 1)[0]
        if not np.all(np.isfinite(xfix[self.fixed])):
            return self._empty(status=-3)
        free = ~self.fixed
        Rrs = np.asarray(Rrs, dtype=float) / (1 + self.band_bias)
        valid = np.isfinite(Rrs)
        n_valid = int(valid.sum())
        if n_valid <= self.n_free:
            return self._empty(status=-1)
        R = Rrs[valid]
        sig = self.sigma(R, valid)
        # band integration of the valid bands, divided by sigma, whitened with the correlation of the errors
        Ms = self.bands.matrix[valid] / sig[:, None]
        Rs = R / sig
        if self.band_corr is not None:
            Wv = _whitening_matrix(self.band_corr, valid)[np.ix_(valid, valid)]
            Ms, Rs = Wv @ Ms, Wv @ Rs
        analytic = self.jac == 'analytic'
        last = {}

        def full(xf):
            # all the parameters from the free ones (xf of the fit with bottom, or of the IOPs only)
            n = self.n_param if len(xf) == free.sum() else self.n_iop
            x = xfix[:n].copy()
            x[free[:n]] = xf
            return x

        def evaluate(xf):
            # model and Jacobian at xf, computed once for the residual and the Jacobian of scipy
            key = xf.tobytes() + bytes([len(xf)])
            if last.get('key') != key:
                x = full(xf)
                Rhr, Jhr = self.evaluate(x, jac=analytic)
                last.update(key=key, res=Ms @ Rhr - Rs,
                            jac=(Ms @ Jhr)[:, free[:len(x)]] if analytic else None)
            return last

        def residual(xf):
            return evaluate(xf)['res']

        def jacobian(xf):
            return evaluate(xf)['jac']

        jac = jacobian if analytic else '2-point'
        best, nfev = None, 0
        for d0 in self.depth_starts:
            x0 = self.x0.copy()
            x0[self.i_depth] = d0
            x0 = np.clip(x0, self.lower, self.upper)[free]
            try:
                res = least_squares(residual, x0, jac=jac, bounds=(self.lower[free], self.upper[free]),
                                    x_scale='jac')
            except (ValueError, np.linalg.LinAlgError):
                continue
            nfev += res.nfev
            if best is None or res.cost < best.cost:
                best = res
        if best is None:
            return self._empty(status=-2)
        chi2 = 2 * best.cost / max(n_valid - self.n_free, 1)
        x_best = full(best.x)
        k = self.n_iop
        kf = free[:k]
        deep, chi2_deep = None, np.nan
        if self.deep_test:
            # x of the IOPs only: optically deep water (see evaluate)
            try:
                if kf.any():
                    deep = least_squares(residual, best.x[:kf.sum()], jac=jac,
                                         bounds=(self.lower[:k][kf], self.upper[:k][kf]), x_scale='jac')
                    nfev += deep.nfev
                    deep_x, deep_cost, deep_jac, deep_status = full(deep.x), deep.cost, deep.jac, deep.status
                else:
                    # all the IOPs fixed: the water without bottom is not fitted, only evaluated
                    r = Ms @ self.evaluate(xfix[:k])[0] - Rs
                    deep_x, deep_cost, deep_jac, deep_status = xfix[:k].copy(), 0.5 * r @ r, np.zeros((len(r), 0)), 1
                    nfev += 1
                    deep = True
                chi2_deep = 2 * deep_cost / max(n_valid - int(kf.sum()), 1)
            except (ValueError, np.linalg.LinAlgError):
                deep = None
        n_bottom = self.n_param - self.n_iop
        is_deep = deep is not None and (
            2 * (deep_cost - best.cost) / max(chi2, 1.) < 2 * n_bottom + self.deep_margin)
        if is_deep:
            x_res, J, status, fr = deep_x, deep_jac, deep_status, free[:k]
        else:
            x_res, J, status, fr = x_best, best.jac, best.status, free
        # residuals of the retained fit along the bands: correlation time
        tau = _lm.autocorr_time_numpy(Ms @ self.evaluate(x_res)[0] - Rs)
        sd = np.zeros(len(x_res))
        if self.fixed.any():
            # Jacobian of all the parameters at the solution (fixed included), uncertainties of the fixed
            # IOPs propagated
            Jall = Ms @ self.evaluate(x_res, jac=True)[1]
            sd = _lm.sd_free_numpy(Jall, self.fixed[:len(x_res)], self._sfix(iops_sd, 1)[0][:len(x_res)])
        elif J.shape[1]:
            sd[fr] = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)), 0, None))
        chl, ag440, bbp550 = 10 ** x_res[:3]
        sd = sd * self._sd_factor(tau)
        out = {'chl': chl, 'ag440': ag440, 'bbp550': bbp550, 'log10_sd': sd[:self.n_iop], 'chi2': chi2,
               'chi2_deep': chi2_deep, 'optically_deep': float(is_deep), 'nfev': nfev, 'status': status,
               'tau': tau}
        if is_deep:
            out.update({'depth': np.nan, 'fractions': np.full(self.mix.n_em, np.nan), 'depth_sd': np.nan,
                        'bottom_share': 0., 'Rrs': self.forward(np.r_[x_res, np.inf])})
        else:
            x = x_best
            col, bot = self.components(x)
            i = self.i_depth
            out.update({'depth': x[i], 'fractions': self.mix.fractions(x[i + 1:]), 'depth_sd': sd[i],
                        'bottom_share': self.bands.integrate(bot / (col + bot))[self.i560],
                        'Rrs': self.forward(x)})
        if self.nap:
            out['anap440'] = 10 ** x_res[3]
        return out

    def _sd_factor(self, tau):
        # factor of the standard deviations for the correlation of the residuals (see sd_scale)
        if self.sd_scale is None:
            return np.ones_like(np.asarray(tau, dtype=float))
        return np.sqrt(tau)

    def _empty(self, status):
        n = len(self.endmember_names)
        out = {'chl': np.nan, 'ag440': np.nan, 'bbp550': np.nan, 'depth': np.nan,
                'fractions': np.full(n, np.nan), 'depth_sd': np.nan, 'log10_sd': np.full(self.n_iop, np.nan),
                'chi2': np.nan, 'chi2_deep': np.nan, 'optically_deep': np.nan, 'bottom_share': np.nan,
                'nfev': 0, 'status': status, 'tau': np.nan,
                'Rrs': np.full(len(self.bands), np.nan)}
        if self.nap:
            out['anap440'] = np.nan
        if self.n_off:
            out['offset'] = out['offset_sd'] = np.nan
        return out

    def fit_many(self, Rrs, parallel=False, iops=None, iops_sd=None, offset_prior=None, offset_sd=None):
        '''
        Fit spectra of shape (n_pixel, n_band).

        :param parallel: with ``solver='lm'``, fit the pixels in parallel
            threads (numba); they do not scale yet (allocations in the
            kernels): prefer the processes of :func:`invert_image`
        :param iops: values of the fixed IOPs per pixel, (n_pixel,
            n_fixed) in the order of :attr:`fixed_iops`, or dict of
            (n_pixel,) arrays; NaN: the default of `fixed_iops` (none: status
            -3)
        :param iops_sd: standard deviations of log10 of the fixed IOPs per
            pixel, as `iops`; NaN: the default of `fixed_iops_sd` (none: 0)
        :param offset_prior, offset_sd: prior of the offset per pixel
            (n_pixel,); NaN: those of the constructor
        :return: dict of arrays (n_pixel, ...) with the keys of :meth:`fit`
            except `Rrs`
        '''
        Rrs = np.atleast_2d(Rrs)
        if self.solver == 'lm':
            return self._fit_lm(Rrs, parallel=parallel, iops=iops, iops_sd=iops_sd, offset_prior=offset_prior,
                                offset_sd=offset_sd)[0]
        n = len(Rrs)
        v = 10 ** self._fixed_values(iops, n) if iops is not None else [None] * n
        sd = self._sfix(iops_sd, n)[:, self.fixed] if iops_sd is not None else [None] * n
        fits = [self.fit(r, iops=vi, iops_sd=si) for r, vi, si in zip(Rrs, v, sd)]
        return {k: np.array([f[k] for f in fits]) for k in fits[0] if k != 'Rrs'}

    def _weights(self, Rrs):
        # spectra divided by sigma and weights 1 / sigma (0 for the missing bands), on the bands
        R = np.asarray(Rrs, dtype=float) / (1 + self.band_bias)
        valid = np.isfinite(R)
        sb = np.broadcast_to(self.sigma_band, R.shape)
        sig = np.sqrt(self.sigma_abs ** 2 + (self.sigma_rel ** 2 + self.sigma_model ** 2) * R ** 2 + sb ** 2)
        return np.where(valid, R / sig, 0.), np.where(valid, 1 / sig, 0.), valid

    def _model_arrays(self):
        # arrays and scalars of the compiled model (GRSshallowat._lm)
        m, d = self.model, self.model.deep
        hr = self.bands.wl_hr
        illum = np.ascontiguousarray(np.broadcast_to(np.asarray(d.illumination(hr), dtype=float), hr.shape))
        model = (self.aw, self.bbw, self._A, self._Bs, np.ascontiguousarray(self.rho_pi), illum,
                 np.asarray(d.B, dtype=float), *self._shape_ext())
        scal = (_kernels.POLY2 if d.model == 'poly2_fd' else _kernels.GROW_POW, int(m.level), float(m.eta),
                float(m.gamma), float(m.mu_s), float(m.mu_v))
        return model, scal

    def _offset_prior(self, offset_prior, offset_sd, n):
        # prior value and weight (1 / sd, 0: no prior) of the offset per pixel; NaN: the defaults
        def per_pixel(v, default):
            d = np.full(n, default)
            if v is None:
                return d
            v = np.broadcast_to(np.asarray(v, dtype=float), (n,))
            return np.where(np.isfinite(v), v, d)
        off0 = per_pixel(offset_prior, self._off0_default)
        sd = per_pixel(offset_sd, self._offsd_default)
        if np.any(sd <= 0):
            raise ValueError('offset_sd must be > 0')
        offw = np.where(np.isfinite(sd), 1. / np.where(np.isfinite(sd), sd, 1.), 0.)
        return np.ascontiguousarray(off0), np.ascontiguousarray(offw)

    def _fit_lm(self, Rrs, parallel, iops=None, iops_sd=None, offset_prior=None, offset_sd=None):
        # compiled fit of the spectra (n_pixel, n_band): dict of the results and fitted parameters
        Rs, w, valid = self._weights(Rrs)
        off0, offw = self._offset_prior(offset_prior, offset_sd, len(Rs))
        model, scal = self._model_arrays()
        x0 = np.clip(np.nan_to_num(self.x0, nan=self.depth_starts[0]), self.lower, self.upper)
        xfix = np.ascontiguousarray(self._xfix(iops, len(Rs)))
        sfix = np.ascontiguousarray(self._sfix(iops_sd, len(Rs)))
        # the fixed parameters are not bounded (their values are given)
        lower = np.where(self.fixed, -np.inf, self.lower)
        upper = np.where(self.fixed, np.inf, self.upper)
        fit = _lm.fit_batch_parallel if parallel else _lm.fit_batch
        W, widx = _whitening(self.band_corr, valid)
        k, n_em = self.n_iop, self.mix.n_em
        out = fit(np.ascontiguousarray(Rs), np.ascontiguousarray(w), valid.sum(axis=1).astype(np.int64), x0,
                  np.asarray(self.depth_starts, dtype=float), lower, upper, self.bands.matrix,
                  self.bands.lo, self.bands.hi, model, scal, self.mix.mode, n_em, k, self.n_off, off0,
                  offw, bool(self.deep_test), float(self.deep_margin), self.i560, self.fixed, xfix, sfix, W, widx)
        res = {name: out[:, i] for i, name in enumerate(_lm.FIXED_COLUMNS)}
        if not self.n_off:
            del res['offset'], res['offset_sd']
        nf = len(_lm.FIXED_COLUMNS)
        for i, name in enumerate(self.iop_names):
            res[name] = out[:, nf + i]
        res['log10_sd'] = out[:, nf + k:nf + 2 * k]
        res['fractions'] = out[:, nf + 2 * k:nf + 2 * k + n_em]
        if self.sd_scale is not None:
            f = self._sd_factor(res['tau'])
            res['depth_sd'] = res['depth_sd'] * f
            res['log10_sd'] = res['log10_sd'] * f[:, None]
            if self.n_off:
                res['offset_sd'] = res['offset_sd'] * f
        return res, out[:, nf + 2 * k + n_em:]


class MultiDateInversion:
    r'''
    Joint retrieval of several dates (sensors) of a pixel: the depth and the
    bottom fractions are common to all the dates, the IOPs are fitted per date
    (:mod:`GRSshallowat._lm_multi`, compiled, needs numba).

    Across dates the water column changes while the depth and the bottom stay:
    the bottom signal is separated from that of the water column, which a
    single spectrum leaves ambiguous (dark shallow bottom or deep turbid
    water). The depth of date :math:`d` is :math:`H_0 + \eta_d`, with the
    tide :math:`\eta_d` given (m, e.g. from a tide model; 0 by default).

    Each date keeps its own :class:`PixelInversion` (bands, geometry,
    uncertainties `sigma_*`, `band_bias`); they must share the end-members, the
    model options (deep water relationship, level, `nap`, `sum_to_one`, `albedo_bounds`), the
    bounds, the initial values and `depth_starts`. A date with too few valid
    bands for a pixel (not more than the IOP parameters) is left out of its
    fit, its IOPs are NaN.

    The deep/shallow decision is that of :class:`PixelInversion` on the joint
    fit (Akaike penalty of the depth and bottom parameters, against the IOPs
    of all the dates without bottom).

    **Offset** (`offset` of the inversions, all or none): one spectrally flat
    offset per date, fitted with its IOPs, with the prior of each date
    (`offset_prior`, `offset_sd` of its :class:`PixelInversion`, or per pixel
    in :meth:`fit_many`).

    :param inversions: :class:`PixelInversion` of each date
    :param tide: tide of each date (m), added to the common depth
    :param names: names of the dates (e.g. 'EnMAP 2026-06-10')
    :param date_test: keep the bottom only if it also lowers the chi-square
        of each date (fitted with at least one other) by more than its Akaike
        penalty (2 `n_shared`): a bottom that only the sum of the dates
        supports, e.g. a model error common to the dates, gives an optically
        deep pixel. Off by default: the gain of each date (`chi2_gain_date`)
        is returned, and :func:`invert_image_multi` flags the pixels of a weak
        date (`weak_date`) instead of rejecting them; as a hard rule, the test
        also rejects real shallow pixels where one date barely sees the
        bottom (ACTIUM, EnMAP and PRISMA: stations at 0.7-0.8 m lost)
    '''

    def __init__(self, inversions, tide=None, names=None, date_test=False):
        if not _kernels.HAS_NUMBA:
            raise ImportError('MultiDateInversion needs numba (pip install GRSshallowat[fast])')
        inv = list(inversions)
        ref = inv[0]
        if any(o.fixed.any() for o in inv):
            raise NotImplementedError('fixed_iops is not supported by MultiDateInversion')
        if any(o.sd_scale is not None for o in inv):
            raise NotImplementedError('sd_scale is not supported by MultiDateInversion yet')
        for o in inv[1:]:
            same = (o.endmember_names == ref.endmember_names and o.iop_names == ref.iop_names
                    and o.mix.mode == ref.mix.mode and o.model.deep.model == ref.model.deep.model
                    and o.model.level == ref.model.level and o.depth_starts == ref.depth_starts
                    and o.deep_test == ref.deep_test and o.deep_margin == ref.deep_margin and o.n_off == ref.n_off
                    and np.array_equal(o.lower, ref.lower) and np.array_equal(o.upper, ref.upper)
                    and np.array_equal(np.nan_to_num(o.x0), np.nan_to_num(ref.x0)))
            if not same:
                raise ValueError('the inversions of the dates must share the end-members, the model options, '
                                 'the bounds, the initial values, depth_starts and the offset option')
        self.inversions = inv
        self.date_test = bool(date_test)
        D = self.n_dates = len(inv)
        self.names = [str(n) for n in names] if names is not None else ['date{}'.format(d) for d in range(D)]
        self.tide = np.zeros(D) if tide is None else np.broadcast_to(np.asarray(tide, dtype=float), (D,)).copy()
        k = self.n_iop = ref.n_iop
        self.n_off = ref.n_off
        #: parameters of each date: the IOPs and the offset
        self.n_block = kb = ref.i_depth
        self.iop_names = ref.iop_names
        self.endmember_names = ref.endmember_names
        self.n_em = ref.mix.n_em
        self.sum_to_one = ref.mix.sum_to_one
        self.mix_mode = ref.mix.mode
        self.depth_starts = ref.depth_starts
        self.deep_test, self.deep_margin = ref.deep_test, ref.deep_margin
        self.n_shared = 1 + len(ref.mix.lower)
        i = ref.i_depth
        self.lower = np.r_[ref.lower[i:], np.tile(ref.lower[:kb], D)]
        self.upper = np.r_[ref.upper[i:], np.tile(ref.upper[:kb], D)]
        self.x0 = np.clip(np.r_[ref.depth_starts[0], ref.x0[i + 1:], np.tile(ref.x0[:kb], D)], self.lower, self.upper)
        # model of the dates, concatenated along the fine grids (h0) and the bands (b0)
        self.h0 = np.r_[0, np.cumsum([len(o.bands.wl_hr) for o in inv])].astype(np.int64)
        self.b0 = np.r_[0, np.cumsum([len(o.bands) for o in inv])].astype(np.int64)
        arrays = [o._model_arrays() for o in inv]
        cat = lambda j, axis=-1: np.ascontiguousarray(np.concatenate([a[0][j] for a in arrays], axis=axis))
        B = np.zeros((D, 3))
        for d, a in enumerate(arrays):
            B[d, :len(a[0][6])] = a[0][6]
        shapes = [a[0][7] for a in arrays]
        if any(not np.array_equal(sh, shapes[0]) for sh in shapes[1:]):
            raise ValueError('the dates must have the same shallow water form and coefficients (shallow, '
                             'minnaert_k, transfer)')
        # ext: inputs of the form F4 per wavelength, (0, n) for lee1999, concatenated like the fine grids
        self._model = (cat(0), cat(1), cat(2), cat(3), cat(4), cat(5), B, shapes[0], cat(8))
        sc = [a[1] for a in arrays]
        self._scal = (sc[0][0], sc[0][1], *(np.array([c[j] for c in sc], dtype=float) for j in range(2, 6)))
        M = np.zeros((self.b0[-1], self.h0[-1]))
        for d, o in enumerate(inv):
            M[self.b0[d]:self.b0[d + 1], self.h0[d]:self.h0[d + 1]] = o.bands.matrix
        self._M = M
        self._lo = np.concatenate([o.bands.lo + self.h0[d] for d, o in enumerate(inv)]).astype(np.int64)
        self._hi = np.concatenate([o.bands.hi + self.h0[d] for d, o in enumerate(inv)]).astype(np.int64)
        self._i560 = np.array([o.i560 for o in inv], dtype=np.int64)
        # correlation of the errors: block-diagonal over the dates (identity for a date without band_corr)
        if all(o.band_corr is None for o in inv):
            self._corr = None
        else:
            from scipy.linalg import block_diag
            self._corr = block_diag(*[np.eye(len(o.bands)) if o.band_corr is None else o.band_corr for o in inv])

    def fit_many(self, spectra, offset_prior=None, offset_sd=None):
        '''
        Fit pixels seen on all the dates.

        :param spectra: Rrs of each date, arrays (n_pixel, n_band of the date)
        :param offset_prior, offset_sd: priors of the offsets per date and
            pixel, sequences of (n_pixel,) arrays or None (per date); NaN:
            those of the inversion of the date
        :return: dict of arrays: `depth`, `depth_sd`, `fractions` (n_pixel,
            n_em), `chi2` (joint, reduced), `chi2_deep`, `optically_deep`,
            `nfev`, `status`, `n_dates` (dates fitted) and, per date (n_pixel,
            n_date), the IOPs, `log10_sd` (n_pixel, n_date, n_iop),
            `chi2_date` (mean squared normalized residual of the date),
            `offset`, `offset_sd` (with the offset),
            `chi2_gain_date` (chi-square gain of the bottom on the date,
            scaled as the deep/shallow test) and `bottom_share` (share of the
            bottom at 560 nm)
        '''
        spectra = [np.atleast_2d(np.asarray(r, dtype=float)) for r in spectra]
        if len(spectra) != self.n_dates:
            raise ValueError('{} dates expected, got {}'.format(self.n_dates, len(spectra)))
        w8 = [o._weights(r) for o, r in zip(self.inversions, spectra)]
        Rs = np.ascontiguousarray(np.concatenate([a[0] for a in w8], axis=1))
        w = np.ascontiguousarray(np.concatenate([a[1] for a in w8], axis=1))
        n_valid = np.ascontiguousarray(np.column_stack([a[2].sum(axis=1) for a in w8]).astype(np.int64))
        k, D, n_em = self.n_iop, self.n_dates, self.n_em
        n = len(Rs)
        per_date = lambda v: [None] * D if v is None else list(v)
        priors = [o._offset_prior(a, b, n) for o, a, b in zip(self.inversions, per_date(offset_prior),
                                                               per_date(offset_sd))]
        off0 = np.ascontiguousarray(np.column_stack([a for a, _ in priors]))
        offw = np.ascontiguousarray(np.column_stack([b for _, b in priors]))
        W, widx = _whitening(self._corr, w > 0)
        out = _lm_multi.fit_batch(Rs, w, n_valid, self.x0, np.asarray(self.depth_starts, dtype=float), self.lower,
                                  self.upper, self._M, self._lo, self._hi, self._model, self._scal,
                                  self.mix_mode, n_em, k, self.h0, self.b0, self.tide, bool(self.deep_test),
                                  float(self.deep_margin), self.date_test, self._i560, self.n_off, off0, offw, W,
                                  widx)
        res = {name: out[:, i] for i, name in enumerate(_lm_multi.FIXED_COLUMNS)}
        c = len(_lm_multi.FIXED_COLUMNS)
        for name in _lm_multi.DATE_COLUMNS:
            res[name] = out[:, c:c + D]
            c += D
        if not self.n_off:
            del res['offset'], res['offset_sd']
        iops = out[:, c:c + D * k].reshape(-1, D, k)
        for i, name in enumerate(self.iop_names):
            res[name] = iops[:, :, i]
        res['log10_sd'] = out[:, c + D * k:c + 2 * D * k].reshape(-1, D, k)
        c += 2 * D * k
        res['fractions'] = out[:, c:c + n_em]
        res['x'] = out[:, c + n_em:]
        return res

    def fit(self, spectra, offset_prior=None, offset_sd=None):
        '''
        Fit one pixel: dict of :meth:`fit_many` for this pixel, with `Rrs`,
        the fitted spectrum of each date (list, NaN if the date is not fitted).

        :param offset_prior, offset_sd: priors of the offsets of the dates
            (sequences of floats or None)
        '''
        one = lambda v: None if v is None else [None if u is None else np.atleast_1d(float(u)) for u in v]
        res = {key: v[0] for key, v in self.fit_many([np.atleast_2d(r) for r in spectra],
                                                      offset_prior=one(offset_prior),
                                                      offset_sd=one(offset_sd)).items()}
        x, ns, kb = res.pop('x'), self.n_shared, self.n_block
        res['Rrs'] = []
        for d, o in enumerate(self.inversions):
            xi = x[ns + d * kb:ns + (d + 1) * kb]
            if res['status'] < 0 or not np.all(np.isfinite(res[self.iop_names[0]][d])):
                res['Rrs'].append(np.full(len(o.bands), np.nan))
            elif res['optically_deep']:
                res['Rrs'].append(o.forward(np.r_[xi, np.inf]))
            else:
                res['Rrs'].append(o.forward(np.r_[xi, x[0] + self.tide[d], x[1:ns]]))
        return res


# ---------------------------------------------------------------------------
# image


_WORKER = {}
#: models of the geometry bins built once when the workers are threads sharing `_WORKER`
_WORKER_LOCK = threading.Lock()


def _worker_init(config):
    _WORKER.clear()
    _WORKER['config'] = config


def _cached_model(geometry, build):
    # model of a geometry bin, built once per process (and once for all the threads of a process)
    cache = _WORKER.setdefault('inversions', {})
    model = cache.get(geometry)
    if model is None:
        with _WORKER_LOCK:
            model = cache.get(geometry)
            if model is None:
                model = cache[geometry] = build()
    return model


def _fit_chunk(task):
    # fit a chunk of pixels sharing a bin of the geometry; one PixelInversion per bin and per worker
    geometry, Rrs, iops, iops_sd, off0, offsd = task
    cfg = _WORKER['config']
    sza, vza, azi = geometry
    model = _cached_model(geometry, lambda: PixelInversion(cfg['bands'], cfg['endmembers'], sza=sza, vza=vza, azi=azi,
                                                           **cfg['kw']))
    return model.fit_many(Rrs, parallel=False, iops=iops, iops_sd=iops_sd, offset_prior=off0, offset_sd=offsd)


def _fit_chunk_multi(task):
    # fit a chunk of pixels sharing a bin of the geometry of all the dates; one model per bin and per worker
    geometry, spectra, off0, offsd = task
    cfg = _WORKER['config']

    def build():
        inv = [PixelInversion(b, cfg['endmembers'], sza=geometry[3 * d], vza=geometry[3 * d + 1],
                              azi=geometry[3 * d + 2], **{**cfg['kw'], **dkw})
               for d, (b, dkw) in enumerate(zip(cfg['bands'], cfg['date_kw']))]
        return MultiDateInversion(inv, tide=cfg['tide'], date_test=cfg['date_test'])

    res = _cached_model(geometry, build).fit_many(spectra, offset_prior=off0, offset_sd=offsd)
    res.pop('x')
    return res


def _chunks(idx, geometry, chunk_size):
    # (geometry, flat pixel positions) of the chunks of pixels sharing a bin of the geometry, sorted by geometry
    keys, inverse = np.unique(geometry, axis=0, return_inverse=True)
    inverse = np.ravel(inverse)
    order = np.argsort(inverse, kind='stable')
    bounds = np.r_[0, np.cumsum(np.bincount(inverse, minlength=len(keys)))]
    chunks = []
    for k, key in enumerate(keys):
        sel = idx[order[bounds[k]:bounds[k + 1]]]
        key = tuple(float(v) for v in key)
        chunks.extend((key, sel[start:start + chunk_size]) for start in range(0, len(sel), chunk_size))
    return chunks


def _mp_context():
    # fork is unsafe in a multi-threaded parent (numba, BLAS): forkserver where available, with the package
    # preloaded in the server so that the workers do not import it again, else spawn
    if 'forkserver' in multiprocessing.get_all_start_methods():
        ctx = multiprocessing.get_context('forkserver')
        ctx.set_forkserver_preload([__name__])
        return ctx
    return multiprocessing.get_context('spawn')


def _run_chunks(chunks, task, worker, config, store, n_jobs, progress, backend='processes'):
    # fit the chunks in parallel processes or threads (at most 4 * n_jobs pending) and store the results in order
    n_done = [0, 0]  # chunks, pixels

    def done(pos, res):
        store(pos, res)
        n_done[0] += 1
        n_done[1] += len(pos)
        if progress and n_done[0] % max(len(chunks) // 20, 1) == 0:
            print('{:.0f} % ({} pixels)'.format(100 * n_done[0] / len(chunks), n_done[1]), flush=True)

    if n_jobs == 1:
        _worker_init(config)
        for chunk in chunks:
            done(chunk[1], worker(task(chunk)))
        return
    n_workers = n_jobs or os.cpu_count()
    pending = collections.deque()
    if backend == 'threads':
        _worker_init(config)
        executor = ThreadPoolExecutor(max_workers=n_workers)
    elif backend == 'processes':
        executor = ProcessPoolExecutor(max_workers=n_workers, mp_context=_mp_context(), initializer=_worker_init,
                                       initargs=(config,))
    else:
        raise ValueError("backend must be 'processes' or 'threads', got {!r}".format(backend))
    with executor:
        try:
            for chunk in chunks:
                pending.append((chunk[1], executor.submit(worker, task(chunk))))
                if len(pending) >= 4 * n_workers:
                    pos, future = pending.popleft()
                    done(pos, future.result())
            while pending:
                pos, future = pending.popleft()
                done(pos, future.result())
        except BaseException:
            for _, future in pending:
                future.cancel()
            raise


def invert_image(ds, endmembers, bands=None, n_jobs=None, angle_step=1., chunk_size=200, progress=False,
                 dtype=np.float32, flag_kw=None, backend='processes', **kw):
    r'''
    Retrieve the IOPs, the depth and the bottom fractions over the water
    pixels of an image (:class:`PixelInversion` per pixel).

    The pixels are grouped by bins of the geometry (`angle_step`, deg; one
    model per bin) and fitted in parallel processes. The spectra of a chunk
    of pixels are copied from `ds` only when the chunk is sent to a process,
    and at most ``4 * n_jobs`` chunks are pending: the memory needed beyond
    the reflectance of `ds` (loaded once if lazy) is that of the results.

    :param ds: ``xarray.Dataset`` with `Rrs` (wl, y, x) and `sza`, `vza`,
        `azi` (y, x) or scalars (e.g. :func:`open_hgrs_enmap`); the pixels with
        NaN at all bands are skipped
    :param endmembers: bottom reflectances, ``xarray.DataArray`` (name, wl)
    :param bands: :class:`Bands`; default :func:`bands_of` (tabulated responses of the `srf_sensor` of `ds`, else Gaussians of its `fwhm`)
    :param n_jobs: number of processes or threads (default: number of CPUs;
        1: none, in the calling thread)
    :param backend: 'processes' (default; started with ``forkserver``: in a
        script, call this function under ``if __name__ == '__main__':``) or
        'threads': with ``solver='lm'`` the compiled fit releases the GIL, so
        that threads share the reflectance and the models without copies nor
        start-up (ACTIUM joint fit of 3 dates, 4 / 8 workers on a loaded
        40-core machine: 96 / 76 % parallel efficiency against 61 / 51 % for
        the processes, same results). With ``solver='scipy'`` the fit holds
        the GIL: keep the processes
    :param angle_step: bin of the angles (deg)
    :param chunk_size: number of pixels per task
    :param progress: print the progress
    :param dtype: floating type of the results (float32 by default: 7
        significant digits, half the memory and file size of float64)
    :param flag_kw: thresholds of the flags (arguments of
        :func:`GRSshallowat.flags.retrieval_flags`); `depth_sd_max` of
        `high_depth_sd` (attribute ``depth_sd_max``) is (0.8 m, 0.4) by
        default with `band_corr`, whose `depth_sd` is conservative, (0.4 m,
        0.25) otherwise (:func:`GRSshallowat.flags.default_depth_sd_max`)
    :param kw: arguments of :class:`PixelInversion`; the values of
        `fixed_iops` can also be maps: (y, x) arrays or ``DataArray``, or the
        name of a variable of `ds` (e.g. IOPs interpolated from the optically
        deep water around); a pixel where a map is NaN is not fitted
        (status -3); the values of `fixed_iops_sd` (standard deviations of
        log10, propagated into the uncertainties) likewise, NaN: 0;
        `offset_prior` and `offset_sd` (with ``offset=True``) also, e.g.
        ``offset_prior='Rrs_swir'``; NaN: the scalar of the constructor
    :return: ``xarray.Dataset`` (y, x) with `depth`, `depth_sd`, `chl`,
        `ag440`, `bbp550` (and `anap440` if `nap`), their `*_log10_sd`, `fraction` (endmember, y, x),
        `chi2`, `chi2_deep`, `optically_deep`, `bottom_share`, `nfev`,
        `status`, the bitmask flags `flags_shallowat`
        (:mod:`GRSshallowat.flags`, convention of GRS) and the L2A `flags` of
        `ds` if any; attributes: the bounds of the fit (``bounds_<parameter>``)
        and the fraction of the pixels raising each flag (``flag_<name>``)
    '''
    # (y, x, wl) view of the reflectance (no copy for data in memory); spectra gathered per chunk
    cube = np.asarray(ds['Rrs'].transpose('y', 'x', 'wl').values)
    if bands is None:
        bands = bands_of(ds)
    ny, nx = ds.sizes['y'], ds.sizes['x']
    water = np.zeros((ny, nx), dtype=bool)
    for i in range(cube.shape[-1]):
        water |= np.isfinite(cube[..., i])
    idx = np.flatnonzero(water)
    del water

    def angle(name):
        v = np.broadcast_to(np.asarray(ds[name].values if name in ds else kw.pop(name), dtype=float), (ny, nx))
        return np.round(v.reshape(-1)[idx] / angle_step) * angle_step

    chunks = _chunks(idx, np.column_stack([angle('sza'), angle('vza'), angle('azi')]), chunk_size)

    # fixed IOPs: scalars go to PixelInversion, maps are gathered per pixel (NaN columns: the scalar values)
    iop_names = PARAMS_IOP + (('anap440',) if kw.get('nap', False) else ())
    fixed_in = dict(kw.pop('fixed_iops', None) or {})
    fixed_names = [n for n in iop_names if n in fixed_in]
    maps = {}
    for n in fixed_names:
        v = fixed_in[n]
        if isinstance(v, str):
            v = ds[v]
        if isinstance(v, xr.DataArray):
            v = v.transpose('y', 'x').values
        if v is not None and np.ndim(v) > 0:
            maps[n] = np.broadcast_to(np.asarray(v, dtype=float), (ny, nx)).reshape(-1)
            fixed_in[n] = None
    if fixed_names:
        kw['fixed_iops'] = {n: fixed_in[n] for n in fixed_names}
    sd_in = dict(kw.pop('fixed_iops_sd', None) or {})
    sd_maps = {}
    for n in list(sd_in):
        v = sd_in[n]
        if isinstance(v, str):
            v = ds[v]
        if isinstance(v, xr.DataArray):
            v = v.transpose('y', 'x').values
        if v is not None and np.ndim(v) > 0:
            sd_maps[n] = np.broadcast_to(np.asarray(v, dtype=float), (ny, nx)).reshape(-1)
            sd_in[n] = None
    if sd_in:
        kw['fixed_iops_sd'] = sd_in
    # prior of the offset: maps gathered per pixel (NaN: the scalars of PixelInversion)
    off_maps = {}
    for n in ('offset_prior', 'offset_sd'):
        v = kw.get(n)
        if isinstance(v, str):
            v = ds[v]
        if isinstance(v, xr.DataArray):
            v = v.transpose('y', 'x').values
        if v is not None and np.ndim(v) > 0:
            off_maps[n] = np.broadcast_to(np.asarray(v, dtype=float), (ny, nx)).reshape(-1)
            kw.pop(n)
    with_offset = bool(kw.get('offset', False))

    def task(chunk):
        geometry, pos = chunk
        iy, ix = np.unravel_index(pos, (ny, nx))
        iops = iops_sd = None
        if maps:
            iops = np.column_stack([maps[n][pos] if n in maps else np.full(len(pos), np.nan) for n in fixed_names])
        if sd_maps:
            iops_sd = np.column_stack([sd_maps[n][pos] if n in sd_maps else np.full(len(pos), np.nan)
                                       for n in fixed_names])
        off = [off_maps[n][pos] if n in off_maps else None for n in ('offset_prior', 'offset_sd')]
        return (geometry, np.asarray(cube[iy, ix], dtype=float), iops, iops_sd) + tuple(off)

    config = {'bands': bands, 'endmembers': endmembers, 'kw': kw}
    names = [str(n) for n in endmembers['name'].values]
    n_em = len(names)
    npix = ny * nx
    out = {k: np.full(npix, np.nan, dtype=dtype) for k in ('depth', 'depth_sd', 'chl', 'ag440', 'bbp550', 'chi2',
                                                         'chi2_deep', 'optically_deep', 'bottom_share', 'nfev',
                                                         'status', 'tau')}
    if 'anap440' in iop_names:
        out['anap440'] = np.full(npix, np.nan, dtype=dtype)
    if with_offset:
        out['offset'] = np.full(npix, np.nan, dtype=dtype)
        out['offset_sd'] = np.full(npix, np.nan, dtype=dtype)
    out['log10_sd'] = np.full((npix, len(iop_names)), np.nan, dtype=dtype)
    out['fractions'] = np.full((npix, n_em), np.nan, dtype=dtype)

    def store(pos, res):
        for k, v in res.items():
            out[k][pos] = v

    _run_chunks(chunks, task, _fit_chunk, config, store, n_jobs, progress, backend)

    def img(v):
        return v.reshape((ny, nx) + v.shape[1:])

    coords = {'y': ds['y'], 'x': ds['x']}
    res = xr.Dataset(coords=coords)
    attrs = {
        'depth': ('m', 'bottom depth'),
        'depth_sd': ('m', 'standard deviation of the depth from the Jacobian'),
        'chl': ('mg m-3', 'chlorophyll-a concentration'),
        'ag440': ('m-1', 'absorption of CDOM and detritus at 440 nm'),
        'bbp550': ('m-1', 'particulate backscattering at 550 nm'),
        'anap440': ('m-1', 'absorption of non-algal particles at 440 nm'),
        'chi2': ('1', 'reduced chi-square of the fit with bottom'),
        'chi2_deep': ('1', 'reduced chi-square of the fit without bottom (optically deep water)'),
        'optically_deep': ('1', '1: the bottom does not improve the fit (Akaike test), no depth retrieved'),
        'bottom_share': ('1', 'share of the bottom in the subsurface reflectance at 560 nm'),
        'nfev': ('1', 'number of model evaluations'),
        'status': ('1', 'status of the solver (negative: not fitted; -1: too few bands, -2: no valid fit, '
                        '-3: a fixed IOP or the prior of the offset without value)'),
        'offset': ('sr-1', 'spectrally flat offset of Rrs (residual of the atmospheric and glint corrections)'),
        'offset_sd': ('sr-1', 'standard deviation of the offset'),
        'tau': ('1', 'integrated autocorrelation time of the residuals along the bands (n / tau independent bands)'),
    }
    for k, (units, desc) in attrs.items():
        if k not in out:
            continue
        res[k] = (('y', 'x'), img(out[k]), {'units': units, 'description': desc})
        if k in fixed_names:
            res[k].attrs.update({'fixed_iop': 1, 'description': desc + ', fixed (not fitted)'})
    for i, p in enumerate(iop_names):
        res[p + '_log10_sd'] = (('y', 'x'), img(out['log10_sd'][:, i]),
                                {'units': '1', 'description': 'standard deviation of log10 ' + p})
    res['fraction'] = (('endmember', 'y', 'x'), np.moveaxis(img(out['fractions']), -1, 0),
                       {'units': '1', 'description': 'fraction of the bottom end-member'})
    res = res.assign_coords(endmember=names)
    if 'spatial_ref' in ds.coords:
        res = res.assign_coords(spatial_ref=ds.spatial_ref)
    res.attrs.update({'sigma_abs': kw.get('sigma_abs', 3e-4), 'sigma_rel': kw.get('sigma_rel', 0.05),
                      'sigma_model': str(kw.get('sigma_model', None)), 'species': str(kw.get('species', 'Bricaud1995')),
                      'angle_step': angle_step, 'wl_min': float(bands.center.min()),
                      'wl_max': float(bands.center.max()), 'solver': kw.get('solver', 'scipy'),
                      'fixed_iops': ', '.join(fixed_names) if fixed_names else 'none',
                      'offset': int(with_offset), 'sd_scale': str(kw.get('sd_scale', None)),
                      'band_corr': _corr_attr(kw.get('band_corr')),
                      'albedo_bounds': _albedo_attr(kw.get('albedo_bounds')),
                      'sum_to_one': int(bool(kw.get('sum_to_one', False))),
                      'depth_sd_max': _depth_sd_max_attr(flag_kw, kw.get('band_corr') is not None)})
    if with_offset:
        res.attrs.update({'offset_prior': 'map' if 'offset_prior' in off_maps else kw.get('offset_prior', 0.),
                          'offset_sd': 'map' if 'offset_sd' in off_maps else
                          ('none' if kw.get('offset_sd') is None else kw['offset_sd'])})
    bounds = flags.default_bounds(**kw)
    res.attrs.update({'bounds_' + p: list(b) for p, b in bounds.items()})
    if 'flags' in ds:
        res['flags'] = ds['flags']
    res[flags.FLAG_NAME] = flags.retrieval_flags(res, bounds, **(flag_kw or {}))
    res.attrs.update(flags.flag_stats(res[flags.FLAG_NAME]))
    return res


def _depth_sd_max_attr(flag_kw, whitened):
    # threshold of high_depth_sd for the attributes: given in flag_kw, else the default of the fit
    dsm = (flag_kw or {}).get('depth_sd_max')
    return [float(v) for v in np.ravel(dsm if dsm is not None else flags.default_depth_sd_max(None, whitened))]


def _albedo_attr(bounds):
    # albedo_bounds for the attributes of the results
    return 'none' if bounds is None else [float(b) for b in bounds]


def _corr_attr(spec):
    # band_corr for the attributes of the results
    if spec is None:
        return 'none'
    if np.ndim(spec) == 2:
        return 'matrix'
    return str(tuple(np.atleast_1d(spec).tolist()) if np.ndim(spec) else float(spec))


def invert_image_multi(datasets, endmembers, names=None, tide=None, bands=None, date_kw=None, date_test=False,
                       n_jobs=None, angle_step=1., chunk_size=200, progress=False, dtype=np.float32, flag_kw=None,
                       backend='processes', **kw):
    r'''
    Joint retrieval over several dates (sensors) on the same grid
    (:class:`MultiDateInversion` per pixel): one depth and one bottom per
    pixel, the IOPs per date.

    The pixels with water on at least one date are fitted (the dates where a
    pixel has too few valid bands are left out of its fit), grouped by bins of
    the geometry of all the dates and fitted in parallel processes, as
    :func:`invert_image`.

    :param datasets: ``xarray.Dataset`` of each date, as for
        :func:`invert_image`, on the same (y, x) grid (e.g. PRISMA regridded
        on EnMAP); offsets of the L2A applied beforehand
    :param endmembers: bottom reflectances, ``xarray.DataArray`` (name, wl)
    :param names: names of the dates (coordinate `date` of the results)
    :param tide: tide of each date (m), added to the common depth
    :param bands: :class:`Bands` of each date (default :func:`bands_of`
        each dataset)
    :param date_kw: arguments of :class:`PixelInversion` of each date (list of
        dicts), e.g. ``sigma_band`` or ``band_bias``; with ``offset=True``,
        `offset_prior` and `offset_sd` of a date can be maps or the name of a
        variable of its dataset (e.g. ``'Rrs_swir'``), NaN: the scalars
    :param date_test: bottom kept only if it improves each date
        (:class:`MultiDateInversion`); off by default, such pixels are kept
        with the flag `weak_date` (low confidence)
    :param n_jobs, angle_step, chunk_size, progress, dtype, flag_kw, backend: as
        :func:`invert_image` (the joint fit is always compiled: 'threads' suits it)
    :param kw: arguments of :class:`PixelInversion` shared by the dates;
        `deep_margin` 24 by default when no date has `band_corr` (0 for
        :class:`PixelInversion`): with independent errors, the errors of the
        model and of the L2A common to the dates are absorbed by the shared
        bottom, and the joint fit with the Akaike test alone finds a bottom
        in most of the optically deep water (ACTIUM, EnMAP and PRISMA: 62 %
        of the clearly deep water with margin 0, 7 % with 24, 12 % for the
        pixels shallow in both separate retrievals). 0 by default when a date
        has `band_corr` (in `kw` or `date_kw`): the whitened fit no longer
        takes these errors for a bottom, and the margin rejects real ones
        (ACTIUM, offset per date and `band_corr` (20, 0.9): margin 0, 0.6 %
        false bottoms and 10/10 shallow stations; margin 24, 0 % and 4/10).
        The threshold of the flag `weak_date` (attribute `date_gain_min`) is
        likewise 2 when a date has `band_corr`, twice the number of shared
        parameters otherwise: with the whitened fit the false bottoms of the
        clearly deep water gain at most 0.2 on their weakest date (99th
        percentile, ACTIUM) and are all flagged with 2, while the threshold of
        6 also flagged half of the real bottoms (stations of 0.7-1.7 m at
        gains of 2.5-4.8). The threshold of `high_depth_sd` (attribute
        `depth_sd_max`) is (0.8 m, 0.4) when a date has `band_corr`: (0.4 m,
        0.25) flagged 6/9 of the ACTIUM shallow stations within 2u for false
        bottoms already flagged `weak_date`; `flag_kw` overrides both
    :return: ``xarray.Dataset`` with, on (y, x): `depth`, `depth_sd`,
        `fraction` (endmember, y, x), `chi2` (joint), `chi2_deep`,
        `optically_deep`, `nfev`, `status`, `n_dates`, and on (date, y, x):
        the IOPs, their `*_log10_sd`, `chi2_date`, `bottom_share`; the flags
        `flags_shallowat` (IOP at a bound on any date, low bottom share on
        all the dates, `weak_date` below the attribute `date_gain_min`, twice
        the number of parameters shared by the dates)
    '''
    D = len(datasets)
    if kw.get('offset'):
        kw.setdefault('solver', 'lm')   # the joint fit is always the compiled LM; the dates must accept the offset
    names = [str(n) for n in names] if names is not None else ['date{}'.format(d) for d in range(D)]
    date_kw = [dict(d) for d in date_kw] if date_kw is not None else [{} for _ in range(D)]
    # Akaike margin of the bottom: 24 for independent errors, 0 for the whitened fit (see kw)
    whitened = any({**kw, **dkw}.get('band_corr') is not None for dkw in date_kw)
    kw.setdefault('deep_margin', 0. if whitened else 24.)
    ref = datasets[0]
    ny, nx = ref.sizes['y'], ref.sizes['x']
    for ds in datasets[1:]:
        if ds.sizes['y'] != ny or ds.sizes['x'] != nx or not (np.allclose(ds.x, ref.x) and np.allclose(ds.y, ref.y)):
            raise ValueError('the datasets must be on the same (y, x) grid')
    versions = {ds.attrs['hgrs_version'] for ds in datasets if 'hgrs_version' in ds.attrs}
    if len(versions) > 1:
        warnings.warn('datasets processed with different hGRS versions {}: their reflectances differ '
                      '(e.g. -7 % at 418 nm from 1.1.2 to 1.2.0); reprocess them with one version'.format(
                          sorted(versions)), stacklevel=2)
    if bands is None:
        bands = [bands_of(ds) for ds in datasets]
    cubes = [np.asarray(ds['Rrs'].transpose('y', 'x', 'wl').values) for ds in datasets]
    water = np.zeros((ny, nx), dtype=bool)
    for cube in cubes:
        for i in range(cube.shape[-1]):
            water |= np.isfinite(cube[..., i])
    idx = np.flatnonzero(water)
    del water

    def angle(ds, name):
        v = np.broadcast_to(np.asarray(ds[name].values, dtype=float), (ny, nx))
        return np.round(v.reshape(-1)[idx] / angle_step) * angle_step

    geometry = np.column_stack([angle(ds, a) for ds in datasets for a in ('sza', 'vza', 'azi')])
    chunks = _chunks(idx, geometry, chunk_size)
    del geometry

    # priors of the offsets: maps of each date gathered per pixel
    off_maps = []
    for d, dkw in enumerate(date_kw):
        m = {}
        for n in ('offset_prior', 'offset_sd'):
            v = dkw.get(n)
            if isinstance(v, str):
                v = datasets[d][v]
            if isinstance(v, xr.DataArray):
                v = v.transpose('y', 'x').values
            if v is not None and np.ndim(v) > 0:
                m[n] = np.broadcast_to(np.asarray(v, dtype=float), (ny, nx)).reshape(-1)
                dkw.pop(n)
        off_maps.append(m)
    with_offset = bool(kw.get('offset', False))

    def task(chunk):
        key, pos = chunk
        iy, ix = np.unravel_index(pos, (ny, nx))
        off = [[m[n][pos] if n in m else None for m in off_maps] for n in ('offset_prior', 'offset_sd')]
        return key, [np.asarray(cube[iy, ix], dtype=float) for cube in cubes], off[0], off[1]

    config = {'bands': bands, 'endmembers': endmembers, 'kw': kw, 'date_kw': date_kw, 'tide': tide,
              'date_test': date_test}
    em_names = [str(n) for n in endmembers['name'].values]
    iop_names = PARAMS_IOP + (('anap440',) if kw.get('nap', False) else ())
    npix = ny * nx
    out = {k: np.full(npix, np.nan, dtype=dtype) for k in _lm_multi.FIXED_COLUMNS}
    for k in iop_names + ('chi2_date', 'chi2_gain_date', 'bottom_share') + (('offset', 'offset_sd') if with_offset
                                                                             else ()):
        out[k] = np.full((npix, D), np.nan, dtype=dtype)
    out['log10_sd'] = np.full((npix, D, len(iop_names)), np.nan, dtype=dtype)
    out['fractions'] = np.full((npix, len(em_names)), np.nan, dtype=dtype)

    def store(pos, res):
        for k, v in res.items():
            out[k][pos] = v

    _run_chunks(chunks, task, _fit_chunk_multi, config, store, n_jobs, progress, backend)

    def img(v):
        return v.reshape((ny, nx) + v.shape[1:])

    res = xr.Dataset(coords={'y': ref['y'], 'x': ref['x'], 'date': names, 'endmember': em_names})
    attrs = {
        'depth': ('m', 'bottom depth, common to the dates (without tide)'),
        'depth_sd': ('m', 'standard deviation of the depth from the Jacobian of the joint fit'),
        'chi2': ('1', 'reduced chi-square of the joint fit with bottom'),
        'chi2_deep': ('1', 'reduced chi-square of the joint fit without bottom (optically deep water)'),
        'optically_deep': ('1', '1: the bottom does not improve the joint fit (Akaike test), no depth retrieved'),
        'nfev': ('1', 'number of model evaluations'),
        'status': ('1', 'status of the solver (negative: not fitted)'),
        'n_dates': ('1', 'number of dates in the fit'),
    }
    for k, (units, desc) in attrs.items():
        res[k] = (('y', 'x'), img(out[k]), {'units': units, 'description': desc})
    iop_attrs = {'chl': ('mg m-3', 'chlorophyll-a concentration'),
                 'ag440': ('m-1', 'absorption of CDOM and detritus at 440 nm'),
                 'bbp550': ('m-1', 'particulate backscattering at 550 nm'),
                 'anap440': ('m-1', 'absorption of non-algal particles at 440 nm')}
    for i, p in enumerate(iop_names):
        res[p] = (('date', 'y', 'x'), np.moveaxis(img(out[p]), -1, 0),
                  {'units': iop_attrs[p][0], 'description': iop_attrs[p][1]})
        res[p + '_log10_sd'] = (('date', 'y', 'x'), np.moveaxis(img(out['log10_sd'][:, :, i]), -1, 0),
                                {'units': '1', 'description': 'standard deviation of log10 ' + p})
    res['chi2_date'] = (('date', 'y', 'x'), np.moveaxis(img(out['chi2_date']), -1, 0),
                        {'units': '1', 'description': 'mean squared normalized residual of the date'})
    res['chi2_gain_date'] = (('date', 'y', 'x'), np.moveaxis(img(out['chi2_gain_date']), -1, 0),
                             {'units': '1', 'description': 'chi-square gain of the bottom on the date (joint fits '
                                                           'with and without bottom, scaled as the deep/shallow test)'})
    res['bottom_share'] = (('date', 'y', 'x'), np.moveaxis(img(out['bottom_share']), -1, 0),
                           {'units': '1', 'description': 'share of the bottom in the subsurface reflectance at 560 nm'})
    if with_offset:
        res['offset'] = (('date', 'y', 'x'), np.moveaxis(img(out['offset']), -1, 0),
                         {'units': 'sr-1', 'description': 'spectrally flat offset of Rrs of the date'})
        res['offset_sd'] = (('date', 'y', 'x'), np.moveaxis(img(out['offset_sd']), -1, 0),
                            {'units': 'sr-1', 'description': 'standard deviation of the offset'})
    res['fraction'] = (('endmember', 'y', 'x'), np.moveaxis(img(out['fractions']), -1, 0),
                       {'units': '1', 'description': 'fraction of the bottom end-member'})
    if 'spatial_ref' in ref.coords:
        res = res.assign_coords(spatial_ref=ref.spatial_ref)
    res.attrs.update({'angle_step': angle_step, 'solver': 'lm (multi-date)', 'date_test': int(bool(date_test)),
                      'offset': int(with_offset),
                      'deep_margin': float(kw['deep_margin']),
                      'date_gain_min': 2. if whitened else 2. * (1 + len(em_names) - int(bool(kw.get('sum_to_one', False)))),
                      'depth_sd_max': _depth_sd_max_attr(flag_kw, whitened),
                      'albedo_bounds': _albedo_attr(kw.get('albedo_bounds')),
                      'sum_to_one': int(bool(kw.get('sum_to_one', False))),
                      'tide': list(np.zeros(D) if tide is None else np.broadcast_to(tide, (D,)).astype(float))})
    bounds = flags.default_bounds(**kw)
    res.attrs.update({'bounds_' + p: list(b) for p, b in bounds.items()})
    res[flags.FLAG_NAME] = flags.retrieval_flags(res, bounds, **(flag_kw or {}))
    res.attrs.update(flags.flag_stats(res[flags.FLAG_NAME]))
    return res
