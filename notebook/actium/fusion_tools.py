'''
Helpers of the ACTIUM fusion notebooks: several L2A scenes (EnMAP, PRISMA,
Sentinel-2) on a common grid and a common band set, per-pixel statistics of
the fused Rrs (mean, median, spread), retrieval inputs built from them,
habitat classes from the bottom fractions, and readers of the GRS
Sentinel-2 L2A of the grstbx-s3 bucket.

Used by `actium_fusion_hyper.ipynb` (EnMAP + PRISMA) and
`actium_fusion_s2.ipynb` (Sentinel-2 from the bucket). The ACTIUM paths and
the plots are in `actium_tools`.
'''
import numpy as np
import pandas as pd
import xarray as xr
import rioxarray  # noqa: F401 (rio accessor)
from matplotlib.colors import ListedColormap
import cmocean

from GRSshallowat.image import open_hgrs_enmap, relative_azimuth

from actium_tools import CRS, ENDMEMBERS

FWHM_TO_SIGMA = 1. / (2. * np.sqrt(2. * np.log(2.)))


# ---------------------------------------------------------------------------
# scenes on a common grid

def regrid(ds, grid, crs=CRS, resampling='nearest'):
    '''
    `ds` (y, x[, wl]) reprojected on `grid` (template of `actium_tools.grid_of`),
    the non-spatial coordinates (e.g. `fwhm`) kept.
    '''
    from rasterio.enums import Resampling
    keep = {k: v for k, v in ds.coords.items() if k not in ('x', 'y', 'spatial_ref') and 'x' not in v.dims
            and 'y' not in v.dims}
    src = ds.drop_vars([k for k in ds.coords if k == 'spatial_ref'], errors='ignore')
    src = src.rio.write_crs(crs).rio.set_spatial_dims('x', 'y')
    out = src.rio.reproject_match(grid, resampling=getattr(Resampling, resampling))
    out = out.assign_coords(x=grid.x.values, y=grid.y.values).drop_vars('spatial_ref', errors='ignore')
    out = out.where(np.abs(out) < 1e30)
    return out.assign_coords(keep).assign_attrs(ds.attrs)


def fill_angles(ds, names=('sza', 'vza', 'azi')):
    '''
    Angles NaN (outside the footprint of a scene regridded on a larger grid)
    filled with their mean: the joint fit of several scenes needs the
    geometry of every scene at every pixel, even where one has no data.
    '''
    return ds.assign(**{a: ds[a].fillna(float(ds[a].mean())) for a in names if a in ds})


def open_enmap_on(grid, file, metadata, wl_range=(400., 720.)):
    '''hGRS L2A of EnMAP (angles and FWHM of the L1C METADATA.XML) on `grid`.'''
    ds = open_hgrs_enmap(file, metadata=metadata, wl_range=wl_range).load()
    return fill_angles(regrid(ds[['Rrs', 'sza', 'vza', 'azi']], grid))


def enmap_swir_on(grid, file, metadata, wl_swir=(990., 1110.)):
    '''Median Rrs of the EnMAP L2A over `wl_swir` on `grid` (water black: residual of the correction).'''
    ds = open_hgrs_enmap(file, metadata=metadata, wl_range=wl_swir)[['Rrs']].load()
    return regrid(ds.Rrs.median('wl').to_dataset(name='Rrs_swir'), grid).Rrs_swir


# ---------------------------------------------------------------------------
# spectral harmonization

def band_matrix(src_center, src_fwhm, dst_center, dst_fwhm):
    r'''
    Weights (dst, src) that bring spectra of the source bands to the target
    bands:

    - target band broader than the source bands (by more than the source
      sampling): Gaussian of width :math:`\sqrt{\sigma_{dst}^2 -
      \sigma_{src}^2}` on the source centres (convolution of Gaussian source
      responses to the target ones);
    - otherwise (same sensor, or a target narrower than the source): linear
      interpolation between the two nearest source bands, the source is not
      sharpened.

    Target bands outside the source range get no weight (NaN).
    '''
    o = np.argsort(src_center)
    cs = np.asarray(src_center, float)[o]
    ss = np.asarray(src_fwhm, float)[o] * FWHM_TO_SIGMA
    cd = np.asarray(dst_center, float)
    sd = np.asarray(dst_fwhm, float) * FWHM_TO_SIGMA
    step = np.gradient(cs)
    fs = np.asarray(src_fwhm, float)[o]
    fd = np.asarray(dst_fwhm, float)
    W = np.zeros((len(cd), len(cs)))
    for t, (c, s) in enumerate(zip(cd, sd)):
        # same band (e.g. S2A/S2B/S2C, centres 1-3 nm apart): taken as is
        j = int(np.abs(cs - c).argmin())
        if abs(cs[j] - c) <= 0.25 * min(fs[j], fd[t]) and 0.8 <= fs[j] / fd[t] <= 1.25:
            W[t, j] = 1.
            continue
        if c < cs[0] or c > cs[-1]:
            continue
        s_src, st_src = np.interp(c, cs, ss), np.interp(c, cs, step)
        se2 = s ** 2 - s_src ** 2
        if se2 > st_src ** 2:
            w = np.exp(-0.5 * (cs - c) ** 2 / se2)
            w[w < 1e-3] = 0.
        else:
            j = min(max(np.searchsorted(cs, c), 1), len(cs) - 1)
            u = (c - cs[j - 1]) / (cs[j] - cs[j - 1])
            w = np.zeros(len(cs))
            w[j - 1], w[j] = 1 - u, u
        W[t] = w
    out = np.zeros_like(W)
    out[:, o] = W
    return out


def harmonize(ds, center, fwhm):
    '''
    Rrs of `ds` (wl, y, x, with the coordinate `fwhm`) on the bands
    (`center`, `fwhm`), with the NaN of the source bands left out of the
    weights. The other variables (angles) are kept.

    Only for apparent optical properties (reflectance, transmittance): never
    convolve IOPs (a, bb), the model is not linear in them; compute the AOP on
    a fine grid from the IOPs, then convolve the AOP (as `Bands.integrate`).
    '''
    W = band_matrix(ds.wl.values, ds.fwhm.values, center, fwhm)
    R = ds.Rrs.transpose('wl', 'y', 'x').values
    ok = np.isfinite(R)
    num = np.einsum('ts,syx->tyx', W, np.where(ok, R, 0.))
    den = np.einsum('ts,syx->tyx', W, ok.astype(float))
    full = W.sum(axis=1)[:, None, None]
    out = np.where(den > 0.8 * full, num / np.where(den > 0, den, 1.), np.nan).astype('float32')
    rrs = xr.DataArray(out, dims=('wl', 'y', 'x'), coords={'wl': np.asarray(center, float), 'y': ds.y, 'x': ds.x})
    res = ds.drop_vars(['Rrs', 'fwhm', 'wl'], errors='ignore').assign(Rrs=rrs)
    return res.assign_coords(fwhm=('wl', np.asarray(fwhm, float), {'units': 'nm'}))


def common_bands(scenes, target=None, wl_range=(432., 713.)):
    '''
    Band set of the fusion: that of the scene `target` (default: the scene
    with the broadest median FWHM, so that no scene is sharpened), within
    `wl_range`, keeping only the bands whose half-maximum interval
    (centre ± FWHM / 2) is covered by the band centres of every scene.
    '''
    if target is None:
        target = max(scenes, key=lambda k: float(np.median(scenes[k].fwhm)))
    d = scenes[target].sel(wl=slice(*wl_range))
    lo = max(float(s.wl.min()) for k, s in scenes.items() if k != target)
    hi = min(float(s.wl.max()) for k, s in scenes.items() if k != target)
    c, f = d.wl.values, d.fwhm.values
    keep = (c - f / 2 >= lo) & (c + f / 2 <= hi) if len(scenes) > 1 else np.ones(len(c), bool)
    return target, c[keep], f[keep]


# ---------------------------------------------------------------------------
# statistics of the fused Rrs

def stack(scenes):
    '''Rrs of the harmonized scenes, (scene, wl, y, x).'''
    names = list(scenes)
    return xr.concat([scenes[k].Rrs.transpose('wl', 'y', 'x').reset_coords(drop=True) for k in names],
                     dim='scene').assign_coords(scene=names)


def fusion_stats(S, min_n=2):
    r'''
    Per-pixel and per-band statistics over the scenes of the stack `S`
    (scene, wl, y, x), on the pixels seen by at least `min_n` scenes at all
    bands:

    - `Rrs_mean`, `Rrs_median`, `Rrs_std` (ddof 1), `Rrs_mad` (1.4826 x median
      absolute deviation), `Rrs_min`, `Rrs_max` (wl, y, x);
    - `n_scenes` (y, x): scenes with a full spectrum;
    - `spread` (y, x): median over the bands of `Rrs_std / Rrs_median`;
    - `dev` (scene, wl, y, x): deviation of each scene to the median, in units
      of the MAD (floored at 1e-4 sr-1), to find an outlier scene.
    '''
    full = np.isfinite(S).all('wl')
    n = full.sum('scene')
    S = S.where(full & (n >= min_n))
    med = S.median('scene')
    mad = 1.4826 * np.abs(S - med).median('scene')
    out = xr.Dataset({
        'Rrs_mean': S.mean('scene'), 'Rrs_median': med,
        'Rrs_std': S.std('scene', ddof=1), 'Rrs_mad': mad,
        'Rrs_min': S.min('scene'), 'Rrs_max': S.max('scene'),
        'n_scenes': n.where(n > 0).astype('float32'),
    })
    out['spread'] = (out.Rrs_std / out.Rrs_median).where(out.Rrs_median > 1e-4).median('wl')
    out['dev'] = (S - med) / np.maximum(mad, 1e-4)
    for v in out.data_vars:
        out[v].attrs['units'] = 'sr-1' if v.startswith('Rrs') else '1'
    return out


def repeatability(stats, mask):
    '''
    Per-band repeatability of the scenes (sr-1) over `mask` (e.g. the
    clearly deep water): median of `Rrs_std` and of `Rrs_mad`, and median
    Rrs, as a DataFrame on the bands.
    '''
    m = np.asarray(mask) & (stats.n_scenes.values >= 2)
    return pd.DataFrame({'Rrs median': np.nanmedian(stats.Rrs_median.values[:, m], axis=1),
                         'std': np.nanmedian(stats.Rrs_std.values[:, m], axis=1),
                         'MAD': np.nanmedian(stats.Rrs_mad.values[:, m], axis=1)},
                        index=pd.Index(stats.wl.values.round(1), name='wl (nm)'))


def fused_input(stats, scenes, fwhm, stat='median', min_n=2):
    '''
    Dataset for `invert_image` from the statistic `stat` ('median' or
    'mean') of the fusion: Rrs where at least `min_n` scenes are valid, the
    angles averaged over the valid scenes, the FWHM of the common bands.
    '''
    R = stats['Rrs_' + stat].where(stats.n_scenes >= min_n)
    geo = {}
    for a in ('sza', 'vza', 'azi'):
        v = xr.concat([s[a].where(np.isfinite(s.Rrs).all('wl')) for s in scenes.values()], dim='scene')
        geo[a] = v.mean('scene').fillna(float(v.mean()))
    return xr.Dataset({'Rrs': R, **geo}).assign_coords(fwhm=('wl', np.asarray(fwhm, float)))


def outlier_scenes(stats, k=3., share=0.5):
    '''
    Per scene, the share of the pixels where more than `share` of the bands
    deviate from the median by more than `k` MAD (glint, cloud edge, a scene
    shifted in level).
    '''
    bad = (np.abs(stats.dev) > k).mean('wl') > share
    valid = np.isfinite(stats.dev).all('wl')
    return (100 * bad.where(valid).mean(('y', 'x'))).to_series().rename('outlier pixels (%)')


# ---------------------------------------------------------------------------
# habitats

HABITAT_LABELS = ['optically deep / unknown', 'bare sediment', 'sparse seagrass', 'dense seagrass',
                  'macroalgae']
HABITAT_CMAP = ListedColormap([cmocean.cm.deep(0.85), cmocean.cm.turbid(0.25), cmocean.cm.algae(0.35),
                               cmocean.cm.algae(0.8), cmocean.cm.matter(0.55)])


def habitat(o, seagrass=(ENDMEMBERS[1],), macroalgae=(), sparse=0.3, dense=0.6, share_min=0.1):
    '''
    Habitat class from the bottom fractions of a retrieval, normalized to
    their sum (the fit leaves the sum free: it carries the brightness of the
    bottom): seagrass cover c = sum of the `seagrass` fractions; macroalgae
    if their share is the largest of the vegetation and above `sparse`;
    dense seagrass if c >= `dense`, sparse if c >= `sparse`, bare sediment
    otherwise. Class 0 for the optically deep pixels and those whose bottom
    contributes less than `share_min` of the signal (`bottom_share`).

    :return: (y, x) classes 0-4 (HABITAT_LABELS), NaN outside the water
    '''
    f = o.fraction
    tot = f.sum('endmember')
    fn = f / tot.where(tot > 0)
    sg = fn.sel(endmember=list(seagrass)).sum('endmember')
    ma = fn.sel(endmember=list(macroalgae)).sum('endmember') if macroalgae else xr.zeros_like(sg)
    share = o.bottom_share if 'date' not in o.bottom_share.dims else o.bottom_share.max('date')
    shallow = (o.optically_deep == 0) & np.isfinite(o.depth) & (share >= share_min)
    cls = xr.where(sg >= dense, 3, xr.where(sg >= sparse, 2, 1))
    cls = xr.where((ma > sg) & (ma >= sparse), 4, cls)
    cls = xr.where(shallow, cls, 0)
    return cls.where(np.isfinite(o.status)).astype('float32').rename('habitat')


def station_habitat(st):
    '''
    Field habitat class of the stations from their bottom type (field sheet,
    free text): 'Deep water' -> 0, sand or mud -> 1 (AW5 'Optically deep
    sandy bottom', 2.3 m, included), seagrass -> 3 (2 if sparse or patchy),
    algae -> 4. Only 9 stations are labelled: the photo-quadrats are needed
    for a real validation of the habitats.
    '''
    t = st['BOTTOM TYP'].fillna('').astype(str).str.lower()
    cls = pd.Series(np.nan, index=st.index)
    cls[t.str.contains('deep water')] = 0
    cls[t.str.contains('sand|mud|bare|sediment')] = 1
    cls[t.str.contains('sparse|patch')] = 2
    cls[t.str.contains('seagrass|zostera|noltii|cymodocea|posidonia') & ~t.str.contains('sparse|patch')] = 3
    cls[t.str.contains('alga|caulerpa|ulva')] = 4
    return cls


def kappa(a, b, n_class=5):
    '''Overall accuracy and Cohen's kappa of two class arrays (NaN left out).'''
    a, b = np.asarray(a, float).ravel(), np.asarray(b, float).ravel()
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m].astype(int), b[m].astype(int)
    if a.size == 0:
        return np.nan, np.nan, 0
    C = np.zeros((n_class, n_class))
    np.add.at(C, (a, b), 1)
    po = np.trace(C) / C.sum()
    pe = (C.sum(0) * C.sum(1)).sum() / C.sum() ** 2
    return po, (po - pe) / (1 - pe) if pe < 1 else np.nan, int(a.size)


def confusion(a, b, labels=HABITAT_LABELS, names=('a', 'b')):
    a, b = np.asarray(a, float).ravel(), np.asarray(b, float).ravel()
    m = np.isfinite(a) & np.isfinite(b)
    lab = np.asarray(labels)
    return pd.crosstab(pd.Series(lab[a[m].astype(int)], name=names[0]),
                       pd.Series(lab[b[m].astype(int)], name=names[1]))


# ---------------------------------------------------------------------------
# Sentinel-2 (GRS L2A in the grstbx-s3 bucket)

#: nominal FWHM of the MSI bands B1-B5 (nm), S2A/S2B (ESA SRF v3.0); the
#: band centres are read in the L2A (`central_wavelength`)
S2_FWHM = {443: 21., 490: 66., 560: 36., 665: 31., 705: 15.}


def lonlat_bbox(bbox, crs=CRS):
    '''(xmin, ymin, xmax, ymax) in `crs` -> (lon_min, lat_min, lon_max, lat_max).'''
    from pyproj import Transformer
    t = Transformer.from_crs(crs, 4326, always_xy=True)
    xs, ys = [bbox[0], bbox[2], bbox[0], bbox[2]], [bbox[1], bbox[1], bbox[3], bbox[3]]
    lon, lat = t.transform(xs, ys)
    return min(lon), min(lat), max(lon), max(lat)


def open_s2(path, bbox, crs=CRS, bands=tuple(S2_FWHM), level=0, glint_max=None, nir=865, swir=1610):
    '''
    GRS L2A of Sentinel-2 (Zarr, local or s3://) over `bbox` (in `crs`), for
    `invert_image`:

    - Rrs of the bands `bands` (B1-B5 by default), NaN where `mask` != 0
      (land, cloud, shadow, ...) or BRDFg > `glint_max`;
    - `fwhm` coordinate from S2_FWHM, the band centres of `central_wavelength`;
    - `sza`, `vza` and `azi` (invRrs convention, from the GRS `raa` =
      (vaa - saa) mod 360, as `relative_azimuth(0, raa)`);
    - `Rrs_nir` and `Rrs_swir`, the Rrs at `nir` and `swir` nm (None: not
      read), masked as Rrs: residual of the correction where the water is
      black.

    The tile must be in the UTM zone of `crs` (else reproject the result).
    '''
    from grstbx.driver import open_zarr_image
    ds = open_zarr_image(path, level=level)
    epsg = ds.rio.crs.to_epsg() if ds.rio.crs is not None else None
    if epsg is not None and epsg != crs:
        raise ValueError('tile in EPSG:{}, expected {}'.format(epsg, crs))
    ds = ds.rio.clip_box(*bbox)
    extra = [w for w in (nir, swir) if w is not None]
    ds = ds[['Rrs', 'mask', 'sza', 'vza', 'raa', 'BRDFg', 'aot550']].sel(wl=list(bands) + extra).load()
    ok = ds['mask'] == 0
    if glint_max is not None:
        ok &= ds.BRDFg <= glint_max
    fill = lambda v: v.fillna(float(v.mean()))   # angles NaN outside the swath / on no-data
    azi = relative_azimuth(0., fill(ds.raa).values)
    for name, w in (('Rrs_nir', nir), ('Rrs_swir', swir)):
        if w is not None:
            extra_vars = {name: ds.Rrs.sel(wl=w, drop=True).where(ok)}
            ds = ds.assign(**extra_vars)
    ds = ds.sel(wl=list(bands))
    center = ds.central_wavelength.values if 'central_wavelength' in ds.coords else ds.wl.values
    out = xr.Dataset({'Rrs': ds.Rrs.where(ok), **{v: ds[v] for v in ('Rrs_nir', 'Rrs_swir') if v in ds},
                      'sza': fill(ds.sza), 'vza': fill(ds.vza),
                      'azi': (('y', 'x'), azi),
                      'BRDFg': ds.BRDFg, 'aot550': ds.aot550},
                     attrs={k: ds.attrs.get(k) for k in ('satellite', 'tile', 'acquisition_date', 'version',
                                                          'cloud_cover') if k in ds.attrs})
    out = out.assign_coords(wl=np.asarray(center, float), fwhm=('wl', [S2_FWHM[int(b)] for b in bands]))
    out = out.drop_vars(['band', 'forecast_period', 'forecast_reference_time', 'time'], errors='ignore')
    return _netcdf_attrs(out)


def _netcdf_attrs(ds):
    '''Attributes writable in netCDF: booleans as int, None and dicts dropped (GRS attributes of the Zarr).'''
    def clean(attrs):
        out = {}
        for k, a in attrs.items():
            if a is None or isinstance(a, dict):
                continue
            out[k] = int(a) if isinstance(a, (bool, np.bool_)) else a
        return out
    ds.attrs = clean(ds.attrs)
    for v in ds.variables:
        ds[v].attrs = clean(ds[v].attrs)
    return ds


def stumpf(R, wl_blue=490, wl_green=560, n=1000.):
    '''Ratio of Stumpf et al. (2003), ln(n Rrs_blue) / ln(n Rrs_green).'''
    b = R.sel(wl=wl_blue, method='nearest')
    g = R.sel(wl=wl_green, method='nearest')
    return np.log(n * b.where(b > 0)) / np.log(n * g.where(g > 0))


def fit_stumpf(ratio, h_ref, h_max=6.):
    '''Linear calibration H = m1 ratio - m0 on the pixels with a reference depth <= `h_max`.'''
    r, h = np.asarray(ratio).ravel(), np.asarray(h_ref).ravel()
    m = np.isfinite(r) & np.isfinite(h) & (h <= h_max)
    if m.sum() < 10:
        return np.nan, np.nan, int(m.sum())
    m1, m0 = np.polyfit(r[m], h[m], 1)
    return m1, -m0, int(m.sum())
