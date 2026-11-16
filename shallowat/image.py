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
import os
import re
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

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

    :param center: central wavelengths of the bands (nm)
    :param fwhm: full widths at half maximum (nm)
    :param step: step of the fine grid (nm)
    :param n_sigma: truncation of the Gaussian responses (standard deviations)
    '''

    def __init__(self, center, fwhm, step=1., n_sigma=3.):
        self.center = np.asarray(center, dtype=float)
        self.fwhm = np.broadcast_to(np.asarray(fwhm, dtype=float), self.center.shape).copy()
        s = self.fwhm * FWHM_TO_SIGMA
        lo = np.floor((self.center - n_sigma * s).min())
        hi = np.ceil((self.center + n_sigma * s).max())
        self.wl_hr = np.arange(lo, hi + step / 2, step)
        d = (self.wl_hr[None] - self.center[:, None]) / s[:, None]
        w = np.where(np.abs(d) <= n_sigma, np.exp(-0.5 * d ** 2), 0.)
        self.matrix = w / w.sum(axis=1, keepdims=True)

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
        return Bands(self.center[idx], self.fwhm[idx], step=np.diff(self.wl_hr[:2])[0])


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


def open_hgrs_enmap(l2a_file, metadata=None, wl_range=(400., 750.), bbox=None):
    r'''
    Open an hGRS L2A product of EnMAP with what the retrieval needs.

    The L2A gives the above-water remote sensing reflectance in the
    observation geometry (sr-1, NaN outside the water mask); the band FWHM
    and the angles come from the METADATA.XML of the L1C product
    (:func:`find_enmap_metadata` if not given), interpolated bilinearly from
    the corners of the scene.

    :param l2a_file: hGRS L2A netCDF file
    :param metadata: METADATA.XML of the L1C product (searched if None)
    :param wl_range: (min, max) wavelengths kept (nm)
    :param bbox: (xmin, ymin, xmax, ymax) subset in the CRS of the product
    :return: ``xarray.Dataset`` with `Rrs` (wl, y, x), the coordinate `fwhm`
        (wl) and `sza`, `vza`, `azi` (y, x; azi in the convention of invRrs,
        :func:`relative_azimuth`)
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
    if 'spatial_ref' in ds.coords:
        out = out.assign_coords(spatial_ref=ds.spatial_ref)
    out = out.sel(wl=slice(*wl_range))
    if bbox is not None:
        xmin, ymin, xmax, ymax = bbox
        ysl = slice(ymax, ymin) if ds.y[0] > ds.y[-1] else slice(ymin, ymax)
        out = out.sel(x=slice(xmin, xmax), y=ysl)
    out.attrs['metadata'] = str(metadata)
    return out


# ---------------------------------------------------------------------------
# inversion


PARAMS_IOP = ('chl', 'ag440', 'bbp550')


class PixelInversion:
    r'''
    Retrieval of the IOPs (Chl-a, :math:`a_g(440)`, :math:`b_{bp}(550)`,
    model :func:`shallowat.model.iop_model`, and optionally the absorption
    of non-algal particles :math:`a_{nap}(440)`), the depth and the bottom
    fractions from band-integrated above-water spectra, as
    :meth:`shallowat.model.ShallowWater.fit_iops_depth_bottom` but with the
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
    Uncertainties come from the Jacobian at the solution,
    :math:`(J^T J)^{-1}` with residuals normalized by :math:`\sigma`, so that
    they are meaningful only if :math:`\sigma` describes the error of
    :math:`R_{rs}` (reduced :math:`\chi^2` near 1).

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
    :param band_bias: relative bias per band of the L2A (array on the
        bands); the spectra are divided by ``1 + band_bias`` before the fit
    :param sum_to_one: constrain the bottom fractions to sum to one
    :param depth_starts: initial depths (m)
    :param deep_test: test the optically deep water (fit without bottom)
    :param deep_margin: added to the Akaike penalty of the bottom
    :param nap: fit the absorption of non-algal particles
        :math:`a_{nap}(440)` (fourth IOP parameter)
    :param S_nap: spectral slope of :math:`a_{nap}` (nm-1)
    :param anap440_bounds: bounds of :math:`a_{nap}(440)` (m-1)
    :param anap_init: initial value of :math:`a_{nap}(440)` (m-1)
    :param model_kw: arguments of :class:`shallowat.model.ShallowWater`
        (level, model, Twater, salinity, ...)
    '''

    def __init__(self, bands, endmembers, sza=30., vza=0., azi=135., sigma_abs=3e-4, sigma_rel=0.05,
                 sigma_band=None, band_bias=None, sum_to_one=False, depth_starts=(1., 8.), deep_test=True, deep_margin=0.,
                 depth_bounds=(0.1, 30.), chl_bounds=(0.01, 100.),
                 ag440_bounds=(1e-3, 5.), bbp550_bounds=(1e-4, 1.), iop_init=(1., 0.1, 0.01), S_g=0.015, Y=1.,
                 species='Bricaud1995', nap=False, S_nap=0.0123, anap440_bounds=(1e-4, 5.), anap_init=0.01,
                 **model_kw):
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
        self.mix = _BottomMixture(rho, sum_to_one)
        self.rho_pi = self.mix.rho / np.pi
        aw, bbw = _pure_water(hr, self.model.Twater, self.model.salinity)
        self.aw, self.bbw = np.asarray(aw, dtype=float), np.asarray(bbw, dtype=float)
        self.aphy = np.asarray(phyto_absorption(hr, species), dtype=float)
        self.ag = np.exp(-S_g * (hr - 440))
        self.bbp = (550 / hr) ** Y
        self.nap = bool(nap)
        self.anap = np.exp(-S_nap * (hr - 440))
        self.iop_names = PARAMS_IOP + (('anap440',) if self.nap else ())
        self.n_iop = len(self.iop_names)
        self.i_depth = self.n_iop
        if not all(np.all(np.isfinite(v)) for v in (self.aw, self.bbw, self.aphy)):
            raise ValueError('IOP spectra not defined on {:g}-{:g} nm (bands with their responses)'.format(
                hr[0], hr[-1]))
        self.sigma_abs, self.sigma_rel = sigma_abs, sigma_rel
        nb = len(bands)
        self.sigma_band = np.zeros(nb) if sigma_band is None else np.broadcast_to(sigma_band, (nb,)).astype(float)
        self.band_bias = np.zeros(nb) if band_bias is None else np.broadcast_to(band_bias, (nb,)).astype(float)
        self.depth_starts = tuple(depth_starts)
        self.deep_test, self.deep_margin = deep_test, deep_margin
        log = np.log10
        bounds = [chl_bounds, ag440_bounds, bbp550_bounds] + ([anap440_bounds] if self.nap else [])
        init = list(iop_init) + ([anap_init] if self.nap else [])
        self.lower = np.concatenate([log([b[0] for b in bounds]), [depth_bounds[0]], self.mix.lower])
        self.upper = np.concatenate([log([b[1] for b in bounds]), [depth_bounds[1]], self.mix.upper])
        self.x0 = np.concatenate([log(init), [np.nan], self.mix.x0])
        self.n_param = len(self.x0)
        self.i560 = int(np.abs(bands.center - 560.).argmin())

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
        a, bb = self.iops(x)
        m = self.model
        K_C, K_B = m.attenuation(a, bb)
        H = x[self.i_depth]
        rrs_column = m.rrs_deep(a, bb) * (1 - np.exp(-K_C * H))
        rrs_bottom = (self.mix.fractions(x[self.i_depth + 1:]) @ self.rho_pi) * np.exp(-K_B * H)
        return rrs_column, rrs_bottom

    def forward(self, x):
        '''
        Band-integrated above-water Rrs (sr-1) for the parameters
        `x` = (log10 chl, log10 ag440, log10 bbp550, [log10 anap440 if `nap`],
        depth, bottom parameters); depth = inf for optically deep water.
        '''
        m = self.model
        if np.isinf(x[self.i_depth]):
            a, bb = self.iops(x)
            return self.bands.integrate(m.Rrs_deep(a, bb))
        rrs = sum(self.components(x))
        return self.bands.integrate(m.eta * rrs / (1 - m.gamma * rrs))

    def sigma(self, Rrs, valid=None):
        sb = self.sigma_band if valid is None else self.sigma_band[valid]
        return np.sqrt(self.sigma_abs ** 2 + (self.sigma_rel * np.abs(Rrs)) ** 2 + sb ** 2)

    def fit(self, Rrs):
        '''
        Fit one spectrum (on the bands, NaN for missing bands).

        :return: dict with `chl`, `ag440`, `bbp550`, `depth`, `fractions`,
            `depth_sd` (m), `log10_sd` (of the three IOPs), `chi2` (reduced),
            `chi2_deep` (reduced, fit without bottom), `optically_deep` (1 or
            0; then no depth nor fractions, IOPs of the fit without bottom),
            `bottom_share` (share of the bottom in the subsurface reflectance
            at 560 nm), `nfev`, `status` (of scipy, negative if no valid fit)
            and the fitted `Rrs`
        '''
        from scipy.optimize import least_squares

        Rrs = np.asarray(Rrs, dtype=float) / (1 + self.band_bias)
        valid = np.isfinite(Rrs)
        n_valid = int(valid.sum())
        if n_valid <= self.n_param:
            return self._empty(status=-1)
        R = Rrs[valid]
        sig = self.sigma(R, valid)

        def residual(x):
            return (self.forward(x)[valid] - R) / sig

        best, nfev = None, 0
        for d0 in self.depth_starts:
            x0 = self.x0.copy()
            x0[self.i_depth] = d0
            x0 = np.clip(x0, self.lower, self.upper)
            try:
                res = least_squares(residual, x0, bounds=(self.lower, self.upper), x_scale='jac')
            except (ValueError, np.linalg.LinAlgError):
                continue
            nfev += res.nfev
            if best is None or res.cost < best.cost:
                best = res
        if best is None:
            return self._empty(status=-2)
        chi2 = 2 * best.cost / max(n_valid - self.n_param, 1)
        deep, chi2_deep = None, np.nan
        if self.deep_test:
            def residual_deep(x3):
                return (self.forward(np.r_[x3, np.inf])[valid] - R) / sig
            try:
                k = self.n_iop
                deep = least_squares(residual_deep, best.x[:k], bounds=(self.lower[:k], self.upper[:k]),
                                     x_scale='jac')
                nfev += deep.nfev
                chi2_deep = 2 * deep.cost / max(n_valid - k, 1)
            except (ValueError, np.linalg.LinAlgError):
                deep = None
        n_bottom = self.n_param - self.n_iop
        is_deep = deep is not None and (
            2 * (deep.cost - best.cost) / max(chi2, 1.) < 2 * n_bottom + self.deep_margin)
        res = best if not is_deep else deep
        J = res.jac
        sd = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)), 0, None))
        chl, ag440, bbp550 = 10 ** res.x[:3]
        out = {'chl': chl, 'ag440': ag440, 'bbp550': bbp550, 'log10_sd': sd[:self.n_iop], 'chi2': chi2,
               'chi2_deep': chi2_deep, 'optically_deep': float(is_deep), 'nfev': nfev, 'status': res.status}
        if is_deep:
            out.update({'depth': np.nan, 'fractions': np.full(self.mix.n_em, np.nan), 'depth_sd': np.nan,
                        'bottom_share': 0., 'Rrs': self.forward(np.r_[res.x, np.inf])})
        else:
            x = best.x
            col, bot = self.components(x)
            i = self.i_depth
            out.update({'depth': x[i], 'fractions': self.mix.fractions(x[i + 1:]), 'depth_sd': sd[i],
                        'bottom_share': self.bands.integrate(bot / (col + bot))[self.i560],
                        'Rrs': self.forward(x)})
        if self.nap:
            out['anap440'] = 10 ** res.x[3]
        return out

    def _empty(self, status):
        n = len(self.endmember_names)
        out = {'chl': np.nan, 'ag440': np.nan, 'bbp550': np.nan, 'depth': np.nan,
                'fractions': np.full(n, np.nan), 'depth_sd': np.nan, 'log10_sd': np.full(self.n_iop, np.nan),
                'chi2': np.nan, 'chi2_deep': np.nan, 'optically_deep': np.nan, 'bottom_share': np.nan,
                'nfev': 0, 'status': status,
                'Rrs': np.full(len(self.bands), np.nan)}
        if self.nap:
            out['anap440'] = np.nan
        return out

    def fit_many(self, Rrs):
        '''
        Fit spectra of shape (n_pixel, n_band).

        :return: dict of arrays (n_pixel, ...) with the keys of :meth:`fit`
            except `Rrs`
        '''
        fits = [self.fit(r) for r in np.atleast_2d(Rrs)]
        return {k: np.array([f[k] for f in fits]) for k in fits[0] if k != 'Rrs'}


# ---------------------------------------------------------------------------
# image


_WORKER = {}


def _worker_init(config):
    _WORKER.clear()
    _WORKER['config'] = config


def _fit_chunk(task):
    # fit a chunk of pixels sharing a bin of the geometry; one PixelInversion per bin and per worker
    geometry, Rrs = task
    cache = _WORKER.setdefault('inversions', {})
    if geometry not in cache:
        cfg = _WORKER['config']
        sza, vza, azi = geometry
        cache[geometry] = PixelInversion(cfg['bands'], cfg['endmembers'], sza=sza, vza=vza, azi=azi, **cfg['kw'])
    return cache[geometry].fit_many(Rrs)


def invert_image(ds, endmembers, bands=None, n_jobs=None, angle_step=1., chunk_size=200, progress=False,
                 **kw):
    r'''
    Retrieve the IOPs, the depth and the bottom fractions over the water
    pixels of an image (:class:`PixelInversion` per pixel).

    The pixels are grouped by bins of the geometry (`angle_step`, deg; one
    model per bin) and fitted in parallel processes.

    :param ds: ``xarray.Dataset`` with `Rrs` (wl, y, x) and `sza`, `vza`,
        `azi` (y, x) or scalars (e.g. :func:`open_hgrs_enmap`); the pixels with
        NaN at all bands are skipped
    :param endmembers: bottom reflectances, ``xarray.DataArray`` (name, wl)
    :param bands: :class:`Bands`; default from the coordinate `fwhm` of `ds`
    :param n_jobs: number of processes (default: number of CPUs; 1: no
        subprocess)
    :param angle_step: bin of the angles (deg)
    :param chunk_size: number of pixels per task
    :param progress: print the progress
    :param kw: arguments of :class:`PixelInversion`
    :return: ``xarray.Dataset`` (y, x) with `depth`, `depth_sd`, `chl`,
        `ag440`, `bbp550` (and `anap440` if `nap`), their `*_log10_sd`, `fraction` (endmember, y, x),
        `chi2`, `chi2_deep`, `optically_deep`, `bottom_share`, `nfev`,
        `status`
    '''
    Rrs = ds['Rrs'].transpose('y', 'x', 'wl')
    if bands is None:
        bands = Bands(ds['wl'].values, ds['fwhm'].values)
    ny, nx = ds.sizes['y'], ds.sizes['x']
    R = Rrs.values.reshape(-1, Rrs.sizes['wl']).astype(float)
    idx = np.flatnonzero(np.isfinite(R).any(axis=1))

    def angle(name):
        v = np.broadcast_to(np.asarray(ds[name].values if name in ds else kw.pop(name), dtype=float), (ny, nx))
        return np.round(v.reshape(-1)[idx] / angle_step) * angle_step

    geom = np.column_stack([angle('sza'), angle('vza'), angle('azi')])
    keys, inverse = np.unique(geom, axis=0, return_inverse=True)
    inverse = np.ravel(inverse)
    tasks, positions = [], []
    for k, key in enumerate(keys):
        sel = idx[inverse == k]
        for start in range(0, len(sel), chunk_size):
            pos = sel[start:start + chunk_size]
            tasks.append((tuple(float(v) for v in key), R[pos]))
            positions.append(pos)

    config = {'bands': bands, 'endmembers': endmembers, 'kw': kw}
    names = [str(n) for n in endmembers['name'].values]
    n_em = len(names)
    out = {k: np.full(ny * nx, np.nan) for k in ('depth', 'depth_sd', 'chl', 'ag440', 'bbp550', 'chi2',
                                               'chi2_deep', 'optically_deep', 'bottom_share', 'nfev',
                                               'status')}
    iop_names = PARAMS_IOP + (('anap440',) if kw.get('nap', False) else ())
    if 'anap440' in iop_names:
        out['anap440'] = np.full(ny * nx, np.nan)
    out['log10_sd'] = np.full((ny * nx, len(iop_names)), np.nan)
    out['fractions'] = np.full((ny * nx, n_em), np.nan)

    def store(pos, res):
        for k, v in res.items():
            out[k][pos] = v

    if n_jobs == 1:
        _worker_init(config)
        results = map(_fit_chunk, tasks)
        executor = None
    else:
        executor = ProcessPoolExecutor(max_workers=n_jobs or os.cpu_count(), initializer=_worker_init,
                                       initargs=(config,))
        results = executor.map(_fit_chunk, tasks)
    try:
        for i, (pos, res) in enumerate(zip(positions, results)):
            store(pos, res)
            if progress and (i + 1) % max(len(tasks) // 20, 1) == 0:
                print('{:.0f} % ({} pixels)'.format(100 * (i + 1) / len(tasks), sum(map(len, positions[:i + 1]))),
                      flush=True)
    finally:
        if executor is not None:
            executor.shutdown()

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
        'status': ('1', 'status of scipy least_squares (negative: not fitted)'),
    }
    for k, (units, desc) in attrs.items():
        if k not in out:
            continue
        res[k] = (('y', 'x'), img(out[k]), {'units': units, 'description': desc})
    for i, p in enumerate(iop_names):
        res[p + '_log10_sd'] = (('y', 'x'), img(out['log10_sd'][:, i]),
                                {'units': '1', 'description': 'standard deviation of log10 ' + p})
    res['fraction'] = (('endmember', 'y', 'x'), np.moveaxis(img(out['fractions']), -1, 0),
                       {'units': '1', 'description': 'fraction of the bottom end-member'})
    res = res.assign_coords(endmember=names)
    if 'spatial_ref' in ds.coords:
        res = res.assign_coords(spatial_ref=ds.spatial_ref)
    res.attrs.update({'sigma_abs': kw.get('sigma_abs', 3e-4), 'sigma_rel': kw.get('sigma_rel', 0.05),
                      'angle_step': angle_step, 'wl_min': float(bands.center.min()),
                      'wl_max': float(bands.center.max())})
    return res
