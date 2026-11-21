'''
Fusion of several L2A scenes (sensors, dates) on a common grid: spectral
harmonization to a common band set, per-pixel statistics of the fused
reflectance (mean, median, spread, outlier scenes), the repeatability of
the scenes per band and a retrieval input built from the fused spectrum.

The statistics measure how reproducible the L2A reflectance is between
scenes; over the clearly deep water, the repeatability per band is an
empirical uncertainty of Rrs for the retrieval (:func:`repeatability_sigma`,
`sigma_band` of :class:`GRSshallowat.image.PixelInversion`). The joint fit
of the scenes (:func:`GRSshallowat.image.invert_image_multi`) remains the
physically consistent use of several scenes: a fused spectrum mixes their
geometries, tides and waters.

Only apparent optical properties (reflectance) are harmonized here, never
IOPs: the model is computed on a fine grid from the IOPs and the
reflectance is band-integrated (:class:`GRSshallowat.image.Bands`).

From the ACTIUM fusion study (``notebook/actium/fusion_tools.py``).
'''
import numpy as np
import pandas as pd
import xarray as xr

from .image import FWHM_TO_SIGMA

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


def repeatability_sigma(stats, mask, stat='std', floor=1e-4):
    '''
    Empirical uncertainty of Rrs per band (sr-1) from the spread of the
    scenes over `mask` (e.g. the clearly deep water): median of `Rrs_std`
    (or of `Rrs_mad` with ``stat='mad'``), floored at `floor`; for
    `sigma_band` of :class:`GRSshallowat.image.PixelInversion`, which adds
    it in quadrature to the other terms.

    :return: ``xarray.DataArray`` on the bands (wl)
    '''
    m = np.asarray(mask) & (stats.n_scenes.values >= 2)
    v = stats['Rrs_' + stat].values[:, m]
    out = np.maximum(np.nanmedian(v, axis=1), floor)
    return xr.DataArray(out, dims='wl', coords={'wl': stats.wl.values}, name='sigma_band',
                        attrs={'units': 'sr-1', 'description': 'median spread of the scenes ({})'.format(stat)})

