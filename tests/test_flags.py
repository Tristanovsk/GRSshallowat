import numpy as np
import pytest
import xarray as xr

from GRSshallowat import flags


def _res(**v):
    # retrieval of 1 x n pixels with the variables of invert_image
    n = len(next(iter(v.values())))
    base = dict(status=2., optically_deep=0., depth=2., depth_sd=0.1, chi2=1., chi2_deep=1., bottom_share=0.5,
                chl=1., ag440=0.1, bbp550=0.01)
    return xr.Dataset({k: (('y', 'x'), np.broadcast_to(np.asarray(v.get(k, base[k]), dtype=float), (1, n)).copy())
                       for k in base})


def bits(f, name):
    return ((f.values[0] >> flags.FLAGS[name][0]) & 1).astype(bool)


def test_registry():
    numbers = [b for b, _ in flags.FLAGS.values()]
    assert len(set(numbers)) == len(numbers) and max(numbers) < flags.NUMBER_OF_FLAGS


def test_retrieval_flags():
    b = flags.default_bounds()
    res = _res(status=[np.nan, -1, -2, 0, 2, 2, 2, 2, 2, 2, 2],
               optically_deep=[np.nan, np.nan, np.nan, 0, 1, 0, 0, 0, 0, 0, 0],
               depth=[np.nan, np.nan, np.nan, 2, np.nan, b['depth'][0], b['depth'][1], 2, 2, 8, 2],
               chl=[1, 1, 1, 1, 1, 1, 1, b['chl'][1], 1, 1, 1],
               bbp550=[.01, .01, .01, .01, .01, .01, .01, .01, b['bbp550'][0], .01, .01],
               chi2=[1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1],
               depth_sd=[.1, .1, .1, .1, .1, .1, .1, .1, .1, 2.5, .1],
               bottom_share=[.5, .5, .5, .5, .5, .5, .5, .5, .5, .5, .05])
    f = flags.retrieval_flags(res)
    assert f.dtype == np.uint32 and f.name == flags.FLAG_NAME
    expected = {'nodata': 0, 'too_few_bands': 1, 'fit_failed': 2, 'not_converged': 3, 'optically_deep': 4,
                'depth_at_min': 5, 'depth_at_max': 6, 'chl_at_bound': 7, 'bbp550_at_bound': 8, 'high_chi2': 8,
                'high_depth_sd': 9, 'low_bottom_share': 10}
    for name, pixel in expected.items():
        assert np.flatnonzero(bits(f, name)).tolist() == [pixel], name
    assert not bits(f, 'ag440_at_bound').any() and not bits(f, 'anap440_at_bound').any()
    # optically deep pixel: chi2 of the fit without bottom
    res['chi2_deep'][0, 4] = 5.
    assert bits(flags.retrieval_flags(res), 'high_chi2')[4]
    res['chi2_deep'][0, 4] = 1.
    # attributes of the GRS convention
    assert len(f.attrs['flag_names']) == len(f.attrs['flag_descriptions']) == 32
    assert f.attrs['flag_names'][12] == 'high_depth_sd' and f.attrs['flag_names'][31] == 'None'
    assert '3' in f.attrs['flag_descriptions'][11] and '0.01-100' in f.attrs['flag_descriptions'][7]
    stats = flags.flag_stats(f)
    assert stats['flag_nodata'] == pytest.approx(1 / 11)
    # thresholds
    assert not bits(flags.retrieval_flags(res, chi2_max=5.), 'high_chi2').any()
    assert bits(flags.retrieval_flags(res, depth_sd_max=(0.05, 0.)), 'high_depth_sd').sum() == 7  # all the shallow pixels


def test_depth_sd_max_whitened():
    # depth 2 m: depth_sd 0.6 flagged with (0.4, 0.25), not with the whitened default (0.8, 0.4)
    res = _res(depth=[2., 2., 4.], depth_sd=[.6, 1., 1.5])
    assert flags.retrieval_flags(res).attrs['depth_sd_max'] == list(flags.DEPTH_SD_MAX)
    assert bits(flags.retrieval_flags(res), 'high_depth_sd').tolist() == [True, True, True]
    # whitened fit, from the attribute band_corr (single-date retrieval saved before the attribute depth_sd_max)
    res.attrs['band_corr'] = '(20.0, 0.9)'
    f = flags.retrieval_flags(res)
    assert f.attrs['depth_sd_max'] == list(flags.DEPTH_SD_MAX_WHITENED) and '0.8 m' in f.attrs['flag_descriptions'][12]
    assert bits(f, 'high_depth_sd').tolist() == [False, True, False]   # 1.0 > 0.8; 1.5 < 0.4 x 4
    # the attribute depth_sd_max wins over band_corr, an argument over both
    res.attrs['depth_sd_max'] = [0.4, 0.25]
    assert bits(flags.retrieval_flags(res), 'high_depth_sd').tolist() == [True, True, True]
    assert bits(flags.retrieval_flags(res, depth_sd_max=(2., 0.)), 'high_depth_sd').tolist() == [False, False, False]
    res.attrs['band_corr'] = 'none'
    del res.attrs['depth_sd_max']
    assert flags.default_depth_sd_max(res) == flags.DEPTH_SD_MAX
    assert flags.default_depth_sd_max(None, True) == flags.DEPTH_SD_MAX_WHITENED


def test_black_bottom():
    # shallow pixels: bottom fractions summing to 0 (black bottom), 0.016 (dark seagrass, ACTIUM AR1), 0.5; deep pixel
    res = _res(optically_deep=[0, 0, 0, 1], depth=[4.5, 2.1, 1., np.nan])
    res['fraction'] = (('endmember', 'y', 'x'), np.array([[[0., 0., .2, np.nan]], [[0., .016, .3, np.nan]]]))
    f = flags.retrieval_flags(res)
    assert bits(f, 'black_bottom').tolist() == [True, False, False, False]
    assert f.attrs['flag_names'][15] == 'black_bottom' and '0.001' in f.attrs['flag_descriptions'][15]
    assert bits(flags.retrieval_flags(res, black_bottom_max=0.02), 'black_bottom').tolist() == [True, True, False, False]
    assert flags.black_bottom(res).values[0].tolist() == [True, False, False, False]
    # no fraction variable: never set
    assert not bits(flags.retrieval_flags(res.drop_vars('fraction')), 'black_bottom').any()


def test_bright_bottom():
    # shallow pixels: both fractions at 1 (sum 2), one at 1, a mixed bottom; deep pixel
    res = _res(optically_deep=[0, 0, 0, 1], depth=[9., 2., 1., np.nan])
    res['fraction'] = (('endmember', 'y', 'x'), np.array([[[1., 1., .2, np.nan]], [[.9995, .5, .3, np.nan]]]))
    f = flags.retrieval_flags(res)
    assert bits(f, 'bright_bottom').tolist() == [True, False, False, False]
    assert f.attrs['flag_names'][16] == 'bright_bottom' and 'every fraction at 1' in f.attrs['flag_descriptions'][16]
    # albedo_bounds: the sum of the fractions at the maximum of the albedo
    res['fraction'][:] = np.array([[[.6, .5, .2, np.nan]], [[.6, .5, .3, np.nan]]])
    res.attrs['albedo_bounds'] = [0., 1.2]
    f = flags.retrieval_flags(res)
    assert bits(f, 'bright_bottom').tolist() == [True, False, False, False] and 'albedo at 1.2' in f.attrs['flag_descriptions'][16]
    res.attrs['albedo_bounds'] = [1.2, 1.2]   # fixed albedo
    assert not flags.bright_bottom(res).any()
    # sum_to_one, or no fraction variable: never set
    res.attrs.update({'albedo_bounds': 'none', 'sum_to_one': 1})
    res['fraction'][:] = 1.
    assert not bits(flags.retrieval_flags(res), 'bright_bottom').any()
    assert not flags.bright_bottom(res.drop_vars('fraction')).any()


def test_create_mask():
    f = flags.retrieval_flags(_res(status=[np.nan, 2, 2], optically_deep=[np.nan, 1, 0],
                                   depth=[np.nan, np.nan, 2]))
    np.testing.assert_array_equal(flags.create_mask(f, tomask=[0, 4]).values[0], [1, 1, 0])
    np.testing.assert_array_equal(flags.create_mask(f, tomask=['nodata', 'optically_deep']).values[0], [1, 1, 0])
    np.testing.assert_array_equal(flags.create_mask(f, tokeep=['optically_deep']).values[0], [1, 0, 1])
    np.testing.assert_array_equal(flags.create_mask(f).values[0], [0, 0, 0])
