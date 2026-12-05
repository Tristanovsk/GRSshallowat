r'''
Bitmask flags of the retrieval of :func:`GRSshallowat.image.invert_image`, in
the convention of GRS and GRSl2bgen: a ``uint32`` bit field
``flags_shallowat`` (the L2A ``flags`` of the input, if any, are copied
unchanged as ``flags``) with the attributes ``long_name``, ``flag_names``
and ``flag_descriptions`` (tables of 32 entries indexed by the bit number,
'None' for the unused bits) and, as attributes of the dataset, the fraction
of the pixels raising each flag (``flag_<name>``).

======  ====================  ==================================================
bit     name                  set where
======  ====================  ==================================================
0       nodata                no valid Rrs (pixel not fitted)
1       too_few_bands         not more valid bands than fitted parameters
                              (not fitted)
2       fit_failed            no valid fit from the initial values
                              or a fixed IOP without value
3       not_converged         the fit stopped at the maximum number of model
                              evaluations
4       optically_deep        the bottom does not improve the fit (Akaike
                              test): optically deep water, no depth
5       depth_at_min          depth at the lower bound of the fit
6       depth_at_max          depth at the upper bound of the fit
7       chl_at_bound          Chl-a at a bound of the fit (at its minimum: no
                              phytoplankton absorption needed)
8       ag440_at_bound        :math:`a_g(440)` at a bound of the fit
9       bbp550_at_bound       :math:`b_{bp}(550)` at a bound of the fit
10      anap440_at_bound      :math:`a_{nap}(440)` at a bound of the fit
                              (``nap=True``)
11      high_chi2             reduced chi-square of the retained fit above
                              `chi2_max`
12      high_depth_sd         depth standard deviation above
                              max(`depth_sd_max`), absolute and relative:
                              (0.4 m, 25 %), (0.8 m, 40 %) for the whitened
                              fits (`band_corr`), whose `depth_sd` is
                              conservative
13      low_bottom_share      share of the bottom in the subsurface reflectance
                              at 560 nm below `bottom_share_min`
14      weak_date             joint fit of several dates
                              (:func:`~GRSshallowat.image.invert_image_multi`):
                              shallow, but the bottom lowers the chi-square of
                              one of the dates by less than `date_gain_min`
                              (twice the number of shared parameters by
                              default): the bottom is mostly supported by the
                              other dates, depth of low confidence
15      black_bottom          shallow, but the bottom fractions sum to less
                              than `black_bottom_max`: a black bottom that only
                              darkens a turbid water column, with no bottom
                              signal at 560 nm. Either a real dark bottom
                              (ACTIUM AR2, 1.4 m, retrieved at 2.1 m) or a
                              false one (AW1, 20 m, at 4.5 m, the fit without
                              bottom about as good): depth of low confidence
16      bright_bottom         shallow, but the sum of the bottom fractions is at
                              its upper bound (every fraction at 1, or the
                              albedo at the maximum of `albedo_bounds`): a
                              bottom brighter than any end-member, which a
                              clear deep water column can mimic (ACTIUM: 1.5 %
                              of the shallow water, at 5-17 m, about 3 m
                              deeper than EMODnet): depth of low confidence.
                              Never set with `sum_to_one`
======  ====================  ==================================================

Good-quality depths, e.g.: ``create_mask(res.flags_shallowat,
tomask=['nodata', 'too_few_bands', 'fit_failed', 'not_converged',
'optically_deep', 'depth_at_min', 'depth_at_max', 'high_chi2',
'high_depth_sd']) == 0``; ``'weak_date'``, ``'black_bottom'`` and ``'bright_bottom'`` added to
`tomask` keep the depths supported by each date and by a bottom signal.
'''
import inspect

import numpy as np
import xarray as xr

#: Name of the bit field of the retrieval
FLAG_NAME = 'flags_shallowat'

#: Flags of the retrieval, name: (bit, description); descriptions completed with the thresholds used
FLAGS = {
    'nodata': (0, 'no valid Rrs, pixel not fitted'),
    'too_few_bands': (1, 'not more valid bands than fitted parameters, pixel not fitted'),
    'fit_failed': (2, 'no valid fit from the initial values, or a fixed IOP without value'),
    'not_converged': (3, 'fit stopped at the maximum number of model evaluations'),
    'optically_deep': (4, 'bottom does not improve the fit (Akaike test): optically deep water, no depth'),
    'depth_at_min': (5, 'depth at the lower bound of the fit ({:g} m)'),
    'depth_at_max': (6, 'depth at the upper bound of the fit ({:g} m)'),
    'chl_at_bound': (7, 'Chl-a at a bound of the fit ({:g}-{:g} mg m-3)'),
    'ag440_at_bound': (8, 'ag440 at a bound of the fit ({:g}-{:g} m-1)'),
    'bbp550_at_bound': (9, 'bbp550 at a bound of the fit ({:g}-{:g} m-1)'),
    'anap440_at_bound': (10, 'anap440 at a bound of the fit ({:g}-{:g} m-1)'),
    'high_chi2': (11, 'reduced chi-square of the retained fit above {:g}'),
    'high_depth_sd': (12, 'standard deviation of the depth above max({:g} m, {:g} x depth)'),
    'low_bottom_share': (13, 'share of the bottom in the subsurface reflectance at 560 nm below {:g}'),
    'weak_date': (14, 'joint fit of several dates: shallow, but the bottom lowers the chi-square of a date by less '
                      'than {:g}'),
    'black_bottom': (15, 'shallow, but the bottom fractions sum to less than {:g} (black bottom darkening a turbid '
                         'water column, no bottom signal): depth of low confidence'),
    'bright_bottom': (16, 'shallow, but the sum of the bottom fractions is at its upper bound ({}): a bottom brighter '
                          'than any end-member, which a clear deep water column can mimic: depth of low confidence'),
}

NUMBER_OF_FLAGS = 32

#: Default thresholds (absolute, m; relative) of `high_depth_sd`, with independent errors of the bands
DEPTH_SD_MAX = (0.4, 0.25)
#: ... and for the whitened fits (`band_corr`): their `depth_sd` is conservative (spread of the depth
#: differences between independent dates 0.26-0.64 of the expected one), and (0.4, 0.25) flagged 6/9 of the
#: ACTIUM shallow stations within 2u (`depth_sd` 0.56-0.68 m at 0.9-2.1 m) for 64 % of the false bottoms
#: (all `weak_date` already); (0.8, 0.4): none of them, AW1 (20 m at 4.5 m) still flagged, 2.6 % of the
#: shallow water flagged, 89 % of it in the low class of the uncertainty u (2026-12-05)
DEPTH_SD_MAX_WHITENED = (0.8, 0.4)

#: Parameters of :class:`GRSshallowat.image.PixelInversion` giving the bounds of the fit
BOUND_PARAMETERS = {'depth': 'depth_bounds', 'chl': 'chl_bounds', 'ag440': 'ag440_bounds',
                    'bbp550': 'bbp550_bounds', 'anap440': 'anap440_bounds'}


def default_bounds(**kw):
    '''
    Bounds of the fit, {parameter: (min, max)}, from the arguments `kw` of
    :class:`GRSshallowat.image.PixelInversion` and its defaults.
    '''
    from .image import PixelInversion
    sig = inspect.signature(PixelInversion.__init__).parameters
    return {p: tuple(float(v) for v in kw.get(arg, sig[arg].default)) for p, arg in BOUND_PARAMETERS.items()}


def _at_bound(v, bounds, log, tol):
    # within `tol` of the range (in log10 for the IOPs) of a bound
    lo, hi = (np.log10(b) for b in bounds) if log else bounds
    x = np.log10(v) if log else v
    eps = tol * (hi - lo)
    return (x <= lo + eps) | (x >= hi - eps), x <= lo + eps, x >= hi - eps


def black_bottom(res, black_bottom_max=1e-3):
    r'''
    Shallow pixels of a retrieval whose bottom fractions sum to less than
    `black_bottom_max` (flag `black_bottom`): the fit uses a black bottom to
    darken a turbid water column, its share of the reflectance is zero and
    the depth rests on that darkening only (a real dark bottom or a false
    one). False where the retrieval has no ``fraction`` variable.

    :param res: ``xarray.Dataset`` of :func:`~GRSshallowat.image.invert_image`
        or :func:`~GRSshallowat.image.invert_image_multi`
    :param black_bottom_max: threshold on the sum of the fractions
    :return: ``xarray.DataArray`` (y, x) of bool
    '''
    shallow = (res['status'] >= 0) & (res['optically_deep'] == 0)
    if 'fraction' not in res:
        return xr.zeros_like(shallow)
    return shallow & (res['fraction'].sum('endmember', min_count=1) < black_bottom_max)


def default_depth_sd_max(res, whitened=None):
    '''
    Default thresholds of `high_depth_sd` of a retrieval: its attribute
    ``depth_sd_max``, else :data:`DEPTH_SD_MAX_WHITENED` for a whitened fit
    (`whitened`, or the attribute ``band_corr`` of `res` other than 'none'),
    else :data:`DEPTH_SD_MAX`.

    :param res: ``xarray.Dataset`` of a retrieval (or None)
    :param whitened: the fit has `band_corr` (None: from the attributes)
    :return: (absolute, m; relative)
    '''
    attrs = getattr(res, 'attrs', {}) or {}
    if whitened is None:
        if 'depth_sd_max' in attrs:
            return tuple(float(v) for v in np.ravel(attrs['depth_sd_max']))
        whitened = str(attrs.get('band_corr', 'none')) != 'none'
    return DEPTH_SD_MAX_WHITENED if whitened else DEPTH_SD_MAX


def bright_bottom(res, bound_tol=1e-3):
    r'''
    Shallow pixels of a retrieval whose sum of the bottom fractions is at its
    upper bound (flag `bright_bottom`): every fraction at 1 with the free
    fractions, the albedo at the maximum of the attribute ``albedo_bounds``
    with :class:`~GRSshallowat.image.PixelInversion` ``albedo_bounds``. The
    fit takes the brightest bottom it is allowed, at a depth that the water
    column alone can explain (a clear deep water column mimics it). Never
    set with the attribute ``sum_to_one``, a fixed albedo, or without a
    ``fraction`` variable.

    :param res: ``xarray.Dataset`` of :func:`~GRSshallowat.image.invert_image`
        or :func:`~GRSshallowat.image.invert_image_multi`
    :param bound_tol: fraction of the range within which a parameter is at
        its bound, as :func:`retrieval_flags`
    :return: ``xarray.DataArray`` (y, x) of bool
    '''
    shallow = (res['status'] >= 0) & (res['optically_deep'] == 0)
    if 'fraction' not in res or int(res.attrs.get('sum_to_one', 0)):
        return xr.zeros_like(shallow)
    ab = res.attrs.get('albedo_bounds', 'none')
    if isinstance(ab, str):
        return shallow & (res['fraction'] >= 1. - bound_tol).all('endmember') & res['fraction'].notnull().all('endmember')
    lo, hi = (float(b) for b in np.ravel(ab))
    if hi <= lo:
        return xr.zeros_like(shallow)
    return shallow & (res['fraction'].sum('endmember', min_count=1) >= hi - bound_tol * (hi - lo))


def _bright_bound(res):
    # upper bound of the sum of the fractions, for the description of bright_bottom
    if int(res.attrs.get('sum_to_one', 0)):
        return 'not set with sum_to_one'
    ab = res.attrs.get('albedo_bounds', 'none')
    if isinstance(ab, str):
        return 'every fraction at 1'
    return 'albedo at {:g}'.format(float(np.ravel(ab)[1]))


def retrieval_flags(res, bounds=None, chi2_max=3., depth_sd_max=None, bottom_share_min=0.1, bound_tol=1e-3,
                    date_gain_min=None, black_bottom_max=1e-3):
    r'''
    Bit field ``flags_shallowat`` of a retrieval of
    :func:`GRSshallowat.image.invert_image` (see :data:`FLAGS`).

    :param res: ``xarray.Dataset`` of :func:`~GRSshallowat.image.invert_image`
    :param bounds: bounds of the fit {parameter: (min, max)} (depth in m,
        IOPs); default: the attributes ``bounds_<parameter>`` of `res`, else
        :func:`default_bounds`
    :param chi2_max: threshold of `high_chi2`
    :param depth_sd_max: (absolute, m; relative) thresholds of `high_depth_sd`:
        flagged above max(absolute, relative x depth); default: the
        attribute ``depth_sd_max`` of `res` (set by
        :func:`~GRSshallowat.image.invert_image` and
        :func:`~GRSshallowat.image.invert_image_multi`), else
        :data:`DEPTH_SD_MAX_WHITENED` when the attribute ``band_corr`` of
        `res` is set, else :data:`DEPTH_SD_MAX`
    :param bottom_share_min: threshold of `low_bottom_share`
    :param bound_tol: fraction of the range of a parameter (in log10 for the
        IOPs) within which it is at a bound (the solvers stay strictly within
        the bounds)
    :param black_bottom_max: threshold of `black_bottom` on the sum of the
        bottom fractions
    :param date_gain_min: threshold of `weak_date` on `chi2_gain_date`
        (joint fit of several dates); default: the attribute
        ``date_gain_min`` of `res` (twice the number of parameters shared by
        the dates)
    :return: ``xarray.DataArray`` (y, x) ``uint32`` with the attributes of the
        convention of GRS
    '''
    if bounds is None:
        bounds = default_bounds()
        for p in bounds:
            if 'bounds_' + p in res.attrs:
                bounds[p] = tuple(float(v) for v in np.ravel(res.attrs['bounds_' + p]))
    status = res['status']
    fitted = status >= 0
    shallow = fitted & (res['optically_deep'] == 0)
    _, depth_min, depth_max = _at_bound(res['depth'], bounds['depth'], False, bound_tol)

    def any_date(c):
        # joint fit of several dates (invert_image_multi): IOPs per date
        return c.any('date') if 'date' in c.dims else c

    bottom_share = res['bottom_share'].max('date') if 'date' in res['bottom_share'].dims else res['bottom_share']
    if depth_sd_max is None:
        depth_sd_max = default_depth_sd_max(res)
    sd_abs, sd_rel = (float(v) for v in np.ravel(depth_sd_max))
    depth_sd_max = (sd_abs, sd_rel)
    if date_gain_min is None:
        date_gain_min = float(res.attrs.get('date_gain_min', np.nan))
    if 'chi2_gain_date' in res and np.isfinite(date_gain_min):
        # dates out of the fit are NaN: the smallest gain over the fitted dates
        weak = shallow & (res['n_dates'] >= 2) & (res['chi2_gain_date'].min('date', skipna=True) < date_gain_min)
    else:
        weak = xr.zeros_like(fitted)
    conditions = {
        'nodata': status.isnull(),
        'too_few_bands': status == -1,
        'fit_failed': status <= -2,
        'not_converged': status == 0,
        'optically_deep': fitted & (res['optically_deep'] == 1),
        'depth_at_min': shallow & depth_min,
        'depth_at_max': shallow & depth_max,
        # IOPs fixed (not fitted, attribute fixed_iop) are never at a bound
        **{p + '_at_bound': fitted & any_date(_at_bound(res[p], bounds[p], True, bound_tol)[0])
           if p in res and not res[p].attrs.get('fixed_iop') else xr.zeros_like(fitted)
           for p in ('chl', 'ag440', 'bbp550', 'anap440')},
        'high_chi2': fitted & (xr.where(res['optically_deep'] == 1, res['chi2_deep'], res['chi2']) > chi2_max),
        'high_depth_sd': shallow & ~(res['depth_sd'] <= np.maximum(sd_abs, sd_rel * res['depth'])),
        'low_bottom_share': shallow & (bottom_share < bottom_share_min),
        'weak_date': weak,
        'black_bottom': black_bottom(res, black_bottom_max),
        'bright_bottom': bright_bottom(res, bound_tol),
    }
    descriptions = {
        'depth_at_min': FLAGS['depth_at_min'][1].format(bounds['depth'][0]),
        'depth_at_max': FLAGS['depth_at_max'][1].format(bounds['depth'][1]),
        **{p + '_at_bound': FLAGS[p + '_at_bound'][1].format(*bounds[p])
           for p in ('chl', 'ag440', 'bbp550', 'anap440')},
        'high_chi2': FLAGS['high_chi2'][1].format(chi2_max),
        'high_depth_sd': FLAGS['high_depth_sd'][1].format(sd_abs, sd_rel),
        'low_bottom_share': FLAGS['low_bottom_share'][1].format(bottom_share_min),
        'weak_date': FLAGS['weak_date'][1].format(date_gain_min),
        'black_bottom': FLAGS['black_bottom'][1].format(black_bottom_max),
        'bright_bottom': FLAGS['bright_bottom'][1].format(_bright_bound(res)),
    }
    names = np.full(NUMBER_OF_FLAGS, 'None', dtype=object)
    flag_descriptions = np.full(NUMBER_OF_FLAGS, 'None', dtype=object)
    flags = xr.zeros_like(status, dtype=np.uint32)
    for name, (bit, description) in FLAGS.items():
        names[bit] = name
        flag_descriptions[bit] = descriptions.get(name, description)
        flags = flags | (conditions[name].astype(np.uint32) * np.uint32(1 << bit))
    flags.attrs = {'long_name': 'flags of the retrieval of GRSshallowat',
                   'flag_names': names.astype(str).tolist(),
                   'flag_descriptions': flag_descriptions.astype(str).tolist(),
                   'chi2_max': chi2_max, 'depth_sd_max': list(depth_sd_max),
                   'bottom_share_min': bottom_share_min, 'bound_tol': bound_tol,
                   'date_gain_min': date_gain_min, 'black_bottom_max': black_bottom_max}
    flags.name = FLAG_NAME
    return flags


def flag_stats(flags):
    '''
    Fraction of the pixels raising each flag, {``flag_<name>``: fraction}
    (attributes of the dataset in GRS).
    '''
    size = flags.size
    return {'flag_' + name: float(((flags & np.uint32(1 << bit)) != 0).sum()) / size
            for bit, name in enumerate(flags.attrs['flag_names']) if name != 'None'}


def create_mask(flags, tomask=(), tokeep=(), mask_name='mask', dtype=np.uint8):
    '''
    Binary mask from the bitmask flags, as ``Masking.create_mask`` of
    GRSl2bgen: 1 (bad) where a bit of `tomask` is set or none of `tokeep` is
    set, 0 (good) elsewhere. Bits by number or by name.

    :param flags: bit field (``xarray.DataArray``)
    :param tomask: bits masking the pixels
    :param tokeep: bits of which one must be set for a pixel to be kept
    :param mask_name: name of the mask
    :param dtype: type of the mask
    :return: ``xarray.DataArray``
    '''
    names = list(flags.attrs.get('flag_names', []))

    def value(bits):
        return sum(1 << (names.index(b) if isinstance(b, str) else int(b)) for b in bits)

    bad = xr.zeros_like(flags, dtype=bool)
    if len(tomask):
        bad = bad | ((flags & value(tomask)) != 0)
    if len(tokeep):
        bad = bad | ((flags & value(tokeep)) == 0)
    mask = bad.astype(dtype)
    mask.attrs = {'long_name': 'binary mask from flags',
                  'description': 'good pixels for mask == 0, bad pixels when mask == 1'}
    mask.name = mask_name
    return mask
