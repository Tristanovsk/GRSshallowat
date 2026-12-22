'''
Shared helpers of the ACTIUM notebooks (Amvrakikos Gulf): readers of the hGRS
L2A of EnMAP and PRISMA on a common UTM grid, corrections of the L2A (PRISMA
residual glint, additive band offset), cached retrievals, field stations,
EMODnet and plots.

The notebooks of a region read the gulf-wide retrievals of actium_gulf.ipynb
(data/actium/gulf/) and zoom in.
'''
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
import rioxarray  # noqa: F401 (rio accessor)
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import cmocean
from cycler import cycler
from pyproj import Transformer
from scipy.ndimage import distance_transform_edt, generic_filter, uniform_filter1d
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

import GRSshallowat as sw
from GRSshallowat.image import Bands, PixelInversion, open_hgrs_enmap, invert_image

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data' / 'actium'
GULF = DATA / 'gulf'
CRS = 32634   # UTM 34N

ENMAP_L2A = Path('/data/satellite/enmap/legacy/L2A/actium/'
                 'ENMAP01-____L2A_hgrs-DT0000197952_20260610T094747Z_004_V010506_20260617T061844Z_V1.1.2.nc')
ENMAP_L1C = 'ENMAP01-____L1C-DT0000197952_20260610T094747Z_004_V010506_20260617T061844Z'
ENMAP_META = Path('/data/satellite/enmap/legacy/EnMAP_L1C/actium') / ENMAP_L1C / (ENMAP_L1C + '-METADATA.XML')
PRS = 'PRS_{}_20260602093219_20260602093223_0001'
PRISMA_L2A = Path('/data/satellite/prisma/legacy/L2A/actium/PRS_L2A_hgrs_20260602093219_20260602093223_0001V1.1.1.nc')
PRISMA_L1 = Path('/data/satellite/prisma/legacy/L1/actium') / (PRS.format('L1_STD_OFFL') + '.he5')
PRISMA_L2C = Path('/data/satellite/prisma/legacy/L1/actium') / (PRS.format('L2C_STD') + '.he5')
#: reprocessing with hGRS e186d8d (2.0.0 + unreleased fixes), 17 November 2026
HGRS_V2 = Path('/data/satellite/hgrs_reprocessing/actium_v2.1dev_e186d8d')
ENMAP_L2A_V2 = HGRS_V2 / 'enmap' / ENMAP_L2A.name.replace('V1.1.2', 'V2.0.0')
ENMAP_L2A_V2_RAMP = HGRS_V2 / 'enmap_vnir_ramp' / ENMAP_L2A_V2.name
PRISMA_L2A_V2 = HGRS_V2 / 'prisma' / 'PRS_L2A_hgrs_20260602093219_20260602093223_0001_V2.0.0.nc'
#: reprocessing with hGRS 2.1.0 (code snapshot of the tag v2.1.0), 22-28 November 2026
HGRS_V21 = Path('/data/satellite/hgrs_reprocessing/actium_v2.1.0')
ENMAP11_L1C = 'ENMAP01-____L1C-DT0000198049_20260611T101251Z_004_V010506_20260617T061732Z'
ENMAP11_META = ENMAP_META.parents[1] / ENMAP11_L1C / (ENMAP11_L1C + '-METADATA.XML')
ENMAP_L2A_V21 = HGRS_V21 / 'enmap' / ENMAP_L2A.name.replace('V1.1.2', 'V2.1.0')
ENMAP_L2A_V21_RAMP = HGRS_V21 / 'enmap_vnir_ramp' / ENMAP_L2A_V21.name
ENMAP11_L2A_V21 = HGRS_V21 / 'enmap' / (ENMAP11_L1C.replace('L1C', 'L2A_hgrs') + '_V2.1.0.nc')
PRISMA_L2A_V21 = HGRS_V21 / 'prisma' / 'PRS_L2A_hgrs_20260602093219_20260602093223_0001_V2.1.0.nc'
STATIONS = '/data/insitu/actium/field_trip/Stations/ACTIUM_stations_WGS84.shp'
EMODNET = '/data/insitu/actium/EMODNET/EMODNET_Gulf.tif'
ENDMEMBERS = ['Average White Sand', 'Average Zostera muelleri']
N_JOBS = 38

#: regions of the gulf (UTM 34N, xmin, ymin, xmax, ymax, m)
REGIONS = {
    'Arachtos delta': (499000, 4313500, 507000, 4321500),
    'Koronisia-Sakkouletsi': (490000, 4313500, 499000, 4322500),
    'Tsoukaliou lagoon': (482000, 4317000, 491000, 4326000),
}

STYLE = {
    'font.size': 12, 'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'STIXGeneral', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'axes.grid': True, 'grid.alpha': 0.3,
    'axes.prop_cycle': cycler(color=[cmocean.cm.dense(0.75), cmocean.cm.haline(0.55), cmocean.cm.matter(0.6),
                                     cmocean.cm.algae(0.7), cmocean.cm.thermal(0.3)]),
}
plt.rcParams.update(STYLE)


# ---------------------------------------------------------------------------
# data

def grid_of(ds):
    '''2-D template (y, x) with the CRS, for reproject_match.'''
    return ds.Rrs.isel(wl=0, drop=True).rio.write_crs(CRS).rio.set_spatial_dims('x', 'y')


def open_enmap(bbox=None, wl_range=(400., 720.), file=ENMAP_L2A):
    return open_hgrs_enmap(file, metadata=ENMAP_META, wl_range=wl_range, bbox=bbox).load()


def open_prisma(grid, wl_range=(400., 720.), wl_swir=(990., 1100.), file=PRISMA_L2A):
    '''
    PRISMA hGRS L2A reprojected (nearest) on `grid`, with the FWHM of the L1
    product, the angles of the L2C product (nearest swath pixel) and
    `Rrs_swir`, the median Rrs over `wl_swir` (residual glint, water black).
    The L2C relative azimuth is taken as |saa - vaa| (invRrs azi = 180 - raa).
    '''
    ds = xr.open_dataset(file)

    def regrid(a):
        a = a.rio.write_crs(4326).rio.set_spatial_dims('x', 'y').rio.reproject_match(grid)
        a = a.assign_coords(x=grid.x.values, y=grid.y.values).drop_vars('spatial_ref', errors='ignore')
        return a.where(a < 1e30)

    rrs = regrid(ds.Rrs.sel(wl=slice(*wl_range)))
    swir = regrid(ds.Rrs.sel(wl=slice(*wl_swir)).median('wl'))
    with h5py.File(PRISMA_L1, 'r') as h:
        cw, fw = h.attrs['List_Cw_Vnir'], h.attrs['List_Fwhm_Vnir']
    ok = cw > 0
    o = np.argsort(cw[ok])
    fwhm = np.interp(rrs.wl.values, cw[ok][o], fw[ok][o])
    with h5py.File(PRISMA_L2C, 'r') as h:
        g = h['HDFEOS/SWATHS/PRS_L2C_HCO']
        lat, lon = g['Geolocation Fields/Latitude'][()], g['Geolocation Fields/Longitude'][()]
        geo = {k: g['Geometric Fields/' + n][()] for k, n in
               [('sza', 'Solar_Zenith_Angle'), ('vza', 'Observing_Angle'), ('raa', 'Rel_Azimuth_Angle')]}
    X, Y = np.meshgrid(grid.x.values, grid.y.values)
    glon, glat = Transformer.from_crs(CRS, 4326, always_xy=True).transform(X, Y)
    _, idx = cKDTree(np.c_[lon.ravel(), lat.ravel()]).query(np.c_[glon.ravel(), glat.ravel()])
    ang = {k: v.ravel()[idx].reshape(X.shape) for k, v in geo.items()}
    return xr.Dataset({'Rrs': rrs, 'Rrs_swir': swir,
                       'sza': (('y', 'x'), ang['sza'], {'units': 'deg'}),
                       'vza': (('y', 'x'), ang['vza'], {'units': 'deg'}),
                       'azi': (('y', 'x'), 180. - ang['raa'], {'units': 'deg', 'description': 'invRrs convention'})},
                      coords={'fwhm': ('wl', fwhm, {'units': 'nm'})}, attrs=dict(ds.attrs))


def remove_glint(ds, size=3):
    '''Rrs minus the SWIR median smoothed over size x size pixels (spectrally flat glint residual).'''
    water = np.isfinite(ds.Rrs).any('wl').values
    base = generic_filter(ds.Rrs_swir.values, np.nanmedian, size=size, mode='nearest')
    base = xr.DataArray(np.where(water, base, np.nan), dims=('y', 'x'), coords={'y': ds.y, 'x': ds.x})
    return ds.assign(Rrs=ds.Rrs - base, glint_base=base)


def subset(ds, bbox):
    xmin, ymin, xmax, ymax = bbox
    ysl = slice(ymax, ymin) if ds.y[0] > ds.y[-1] else slice(ymin, ymax)
    return ds.sel(x=slice(xmin, xmax), y=ysl)


def extent(ds):
    dx = float(abs(ds.x[1] - ds.x[0])) / 2
    return [float(ds.x.min()) - dx, float(ds.x.max()) + dx, float(ds.y.min()) - dx, float(ds.y.max()) + dx]


def stations(bbox=None):
    st = gpd.read_file(STATIONS).to_crs(CRS)
    st['X'], st['Y'] = st.geometry.x, st.geometry.y
    st['z_field'] = pd.to_numeric(st['DEPTH (m)'].str.replace(',', '.'), errors='coerce')
    st['region'] = st['REF_LOCATI'].str.replace(r'\s*\(.*\)', '', regex=True).str.title()
    if bbox is not None:
        xmin, ymin, xmax, ymax = bbox
        st = st[(st.X > xmin) & (st.X < xmax) & (st.Y > ymin) & (st.Y < ymax)]
    return st


def emodnet(grid):
    '''EMODnet depth (m, positive down) on `grid` (nearest).'''
    z = -rioxarray.open_rasterio(EMODNET).squeeze().rio.reproject_match(grid)
    return xr.DataArray(z.values, dims=('y', 'x'), coords={'y': grid.y.values, 'x': grid.x.values})


def clearly_deep(grid, z_min=20., contour=10., distance=1000.):
    '''
    Water that is optically deep whatever the errors of EMODnet: EMODnet
    deeper than `z_min` (m) and farther than `distance` (m) from the
    `contour` (m) isobath, land and missing data (computed on the native
    EMODnet grid, then nearest on `grid`). EMODnet (about 115 m, interpolated
    from sparse surveys) is too rough for finer depth classes; this mask only
    selects the open gulf, away from the slopes of the shallow areas.
    '''
    z = -rioxarray.open_rasterio(EMODNET).squeeze()
    lat = float(z.y.mean())
    dy = abs(float(z.y[1] - z.y[0])) * 111320.
    dx = abs(float(z.x[1] - z.x[0])) * 111320. * np.cos(np.radians(lat))
    zv = z.values
    far = distance_transform_edt(np.isfinite(zv) & (zv > contour), sampling=(dy, dx)) > distance
    m = z.copy(data=((zv > z_min) & far).astype('float32'))
    m = m.rio.reproject_match(grid)
    return xr.DataArray(m.values == 1, dims=('y', 'x'), coords={'y': grid.y.values, 'x': grid.x.values})


# ---------------------------------------------------------------------------
# retrieval

def sample(ds, mask, n=150, seed=0):
    iy, ix = np.nonzero(np.asarray(mask) & np.isfinite(ds.Rrs).all('wl').values)
    k = np.random.default_rng(seed).choice(len(iy), min(n, len(iy)), replace=False)
    return ds.Rrs.transpose('y', 'x', 'wl').values[iy[k], ix[k]]


def mean_geometry(ds):
    return dict(sza=float(ds.sza.mean()), vza=float(ds.vza.mean()), azi=float(ds.azi.mean()))


def estimate_offset(ds, mask, n=300, seed=7, endmembers=None, wl_max=690., iterations=3):
    '''
    Additive band-to-band offset of the L2A (sr-1, on ds.wl): median residual
    of forced-deep fits of `n` pixels of `mask`, minus its 7-band running
    mean, iterated; zero above `wl_max`.
    '''
    em = endmembers if endmembers is not None else sw.load_bottom().reflectance.sel(name=ENDMEMBERS)
    wl = ds.wl.values
    train = sample(ds, mask, n, seed)
    p = PixelInversion(Bands(wl, ds.fwhm.values), em, deep_margin=1e9, **mean_geometry(ds))
    corr = np.zeros(len(wl))
    for _ in range(iterations):
        R = train - corr
        mod = np.array([p.fit(r)['Rrs'] for r in R])
        d = np.nanmedian(R - mod, axis=0)
        hf = d - uniform_filter1d(d, 7, mode='nearest')
        hf[wl > wl_max] = 0.
        corr = corr + hf
    return corr


def band_noise(ds, mask):
    '''
    Per-band white noise of the Rrs (sr-1, on ds.wl) from the band-to-band
    roughness over `mask` (deep water): E_k = R_k - (a R_{k-1} + (1 - a) R_{k+1})
    with a the linear-interpolation weight; for independent noise of equal sd s,
    var(E) = s^2 (1 + a^2 + (1 - a)^2); robust sd = 1.4826 MAD. The end bands
    take the value of their neighbour. Used for PRISMA in the whitened joint fit
    (ROADMAP 3ter, 2026-11-27).
    '''
    wl = ds.wl.values
    C = ds.Rrs.transpose('wl', 'y', 'x').values.astype(float)
    m = np.isfinite(C).all(axis=0) & np.asarray(mask)
    noise = np.full(len(wl), np.nan)
    for j in range(1, len(wl) - 1):
        a = (wl[j + 1] - wl[j]) / (wl[j + 1] - wl[j - 1])
        e = (C[j] - (a * C[j - 1] + (1 - a) * C[j + 1]))[m]
        noise[j] = 1.4826 * np.median(np.abs(e - np.median(e))) / np.sqrt(1 + a ** 2 + (1 - a) ** 2)
    noise[0], noise[-1] = noise[1], noise[-2]
    return noise


def apply_offset(ds, offset):
    return ds.assign(Rrs=ds.Rrs - xr.DataArray(offset, dims='wl', coords={'wl': ds.wl}))


def run(file, ds, endmembers=None, **kw):
    '''invert_image cached in `file`.'''
    file = Path(file)
    if not file.exists():
        em = endmembers if endmembers is not None else sw.load_bottom().reflectance.sel(name=ENDMEMBERS)
        t = time.time()
        invert_image(ds, em, n_jobs=N_JOBS, chunk_size=200, **kw).to_netcdf(file)
        print('{}: {:.0f} s'.format(file.name, time.time() - t))
    return xr.load_dataset(file)


def depth(o, black_bottom_max=None):
    '''
    Depth of the optically shallow pixels, NaN elsewhere. With
    `black_bottom_max`, the black-bottom solutions (bottom fractions summing to
    less than it, flag `black_bottom` of GRSshallowat.flags) are read as
    optically deep; None (default) keeps them.
    '''
    h = o.depth.where((o.optically_deep == 0) & np.isfinite(o.depth))
    if black_bottom_max is not None:
        from GRSshallowat.flags import black_bottom
        h = h.where(~black_bottom(o, black_bottom_max))
    return h


# ---------------------------------------------------------------------------
# tables and plots

def show_stations(ax, st, labels=True, fontsize=8):
    ax.plot(st.X, st.Y, '+', color='r', ms=7)
    if labels:
        for _, s in st.iterrows():
            ax.annotate(s.STATION_ID, (s.X, s.Y), fontsize=fontsize, color='r', xytext=(3, 3),
                        textcoords='offset points')
    ax.set_xticks([]); ax.set_yticks([])


def rgb(R, p=99, gamma=0.8):
    im = R.sel(wl=[650, 560, 480], method='nearest').transpose('y', 'x', 'wl').values
    im = np.clip(im / np.nanpercentile(im, p), 0, 1) ** gamma
    return np.nan_to_num(im, nan=0.88)


def maps(o, title, st=None, hmax=6):
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.8), constrained_layout=True)
    ext = extent(o)
    for ax, (v, cm, lo, hi, t) in zip(axs, [
            (o.depth, cmocean.cm.deep, 0, hmax, '$H$ (m), blank: optically deep'),
            (o.fraction.sel(endmember=ENDMEMBERS[1]), cmocean.cm.algae, 0, 1, '$Zostera$ fraction'),
            (o.fraction.sel(endmember=ENDMEMBERS[0]), cmocean.cm.turbid, 0, 1, 'sand fraction'),
            (np.log10(o.chi2), cmocean.cm.thermal, -1, 1, r'$\log_{10}\,\chi^2_\nu$')]):
        im = ax.imshow(v, extent=ext, cmap=cm, vmin=lo, vmax=hi, interpolation='nearest')
        plt.colorbar(im, ax=ax, shrink=0.85)
        ax.set_title(t)
        if st is not None:
            show_stations(ax, st, labels=False)
        else:
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(title)
    return fig


def station_table(st, runs, zE=None):
    rows = []
    for _, s in st.iterrows():
        r = {'station': s.STATION_ID, 'field (m)': s.z_field, 'bottom': str(s['BOTTOM TYP'])[:30]}
        if zE is not None:
            r['EMODnet (m)'] = round(float(zE.sel(x=s.X, y=s.Y, method='nearest')), 2)
        for k, o in runs.items():
            c = o.sel(x=s.X, y=s.Y, method='nearest')
            if not np.isfinite(c.status):
                r[k] = 'no data'
            elif c.optically_deep == 1:
                r[k] = 'deep'
            else:
                r[k] = '{:.2f} ± {:.2f}'.format(float(c.depth), float(c.depth_sd))
        rows.append(r)
    return pd.DataFrame(rows).set_index('station')


def class_table(runs, clear):
    '''
    Water retrieved with a bottom (%), and false bottoms: share of the clearly
    deep water (`clear`, see `clearly_deep`) retrieved with a bottom (%).
    '''
    clear = np.asarray(clear)
    rows = {}
    for k, o in runs.items():
        v = np.isfinite(o.status.values)
        sh = v & (o.optically_deep.values == 0)
        rows[k] = {'water pixels': int(v.sum()), 'with a bottom (%)': 100 * sh.sum() / v.sum(),
                   'clearly deep pixels': int((clear & v).sum()),
                   'false bottoms, clearly deep (%)': 100 * (clear & sh).sum() / max((clear & v).sum(), 1),
                   'median χ²ν': float(o.chi2.median())}
    return pd.DataFrame(rows).T.round(1)


def compare_sensors(a, b, mask=None):
    '''Agreement of two retrievals on the same grid (flags and depths).'''
    both = np.isfinite(a.status.values) & np.isfinite(b.status.values)
    if mask is not None:
        both &= np.asarray(mask)
    da, db = a.optically_deep.values[both], b.optically_deep.values[both]
    ha, hb = depth(a).values[both], depth(b).values[both]
    m = np.isfinite(ha) & np.isfinite(hb)
    out = {'pixels': int(both.sum()), 'same flag (%)': 100 * np.mean(da == db),
           'shallow both (%)': 100 * np.mean((da == 0) & (db == 0)),
           'shallow 1st only (%)': 100 * np.mean((da == 0) & (db == 1)),
           'shallow 2nd only (%)': 100 * np.mean((da == 1) & (db == 0))}
    if m.sum() > 10:
        out.update({'median H2 − H1 (m)': np.median(hb[m] - ha[m]), 'MdAD (m)': np.median(np.abs(hb[m] - ha[m])),
                    'Spearman r': spearmanr(ha[m], hb[m])[0]})
    return out


FLAG_CMAP = ListedColormap([cmocean.cm.deep(0.85), cmocean.cm.matter(0.5), cmocean.cm.haline(0.6),
                            cmocean.cm.algae(0.6)])
FLAG_LABELS = ['deep both', 'shallow EnMAP only', 'shallow PRISMA only', 'shallow both']


def flag_map(a, b):
    '''0 deep both, 1 shallow a only, 2 shallow b only, 3 shallow both, NaN otherwise.'''
    da, db = a.optically_deep.values, b.optically_deep.values
    f = np.full(da.shape, np.nan)
    f[(da == 1) & (db == 1)] = 0
    f[(da == 0) & (db == 1)] = 1
    f[(da == 1) & (db == 0)] = 2
    f[(da == 0) & (db == 0)] = 3
    return f


def draw_regions(ax, regions=REGIONS, color='crimson', fontsize=11):
    for name, (x0, y0, x1, y1) in regions.items():
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, color=color, lw=1.8))
        ax.text(x0, y1 + 300, name, color=color, fontsize=fontsize,
                bbox=dict(fc='w', ec='none', alpha=0.7, pad=1))


# ---------------------------------------------------------------------------
# best estimate, uncertainty and confidence

CONFIDENCE_LABELS = ['optically deep', 'low', 'medium', 'high']
CONFIDENCE_CMAP = ListedColormap([cmocean.cm.deep(0.85), cmocean.cm.matter(0.45), cmocean.cm.haline(0.75),
                                  cmocean.cm.algae(0.65)])


def combine(a, b, sd_floor=0.05, chi2_max=3., u_sys=(0.3, 0.2), high=(0.4, 0.25), medium=(1.0, 0.5)):
    '''
    Best-estimate depth of two independent retrievals on the same grid (two
    sensors, two dates), with its uncertainty and a confidence class.

    - both shallow: inverse-variance mean of the two depths (Jacobian sd,
      floored at `sd_floor`); uncertainty u = sqrt(1 / sum(w) + (dH / 2)^2),
      i.e. the fit uncertainty plus the spread between the retrievals (which
      also holds the tide and the changes of the water between the dates)
    - shallow in one retrieval only: its depth, u = sqrt(sd^2 + H^2 / 4),
      class `low`
    - deep in both: class `optically deep`, no depth

    A systematic term common to both retrievals, u_sys = sqrt(a^2 + (b H)^2)
    with (a, b) = `u_sys`, is added in quadrature: the spread between the
    sensors misses the errors they share (bottom endmembers, IOP model, tide,
    point station vs 30 m pixel). Default (0.3 m, 20 %), provisional, from
    the differences to the field depths on the Arachtos flat.

    Classes of the pixels shallow in both (chi2 the larger reduced
    chi-square): `high` if u <= max(high[0], high[1] H) and chi2 <=
    `chi2_max`, `medium` if u <= max(medium[0], medium[1] H), `low`
    otherwise.

    :return: xr.Dataset with `depth`, `depth_u` (m), `confidence` (0-3,
        CONFIDENCE_LABELS), `n_shallow` (0-2), `dH` (b - a, m)
    '''
    ha, hb = depth(a), depth(b)
    sa = np.maximum(a.depth_sd.where(np.isfinite(ha)), sd_floor)
    sb = np.maximum(b.depth_sd.where(np.isfinite(hb)), sd_floor)
    valid = np.isfinite(a.status) | np.isfinite(b.status)
    both = np.isfinite(ha) & np.isfinite(hb)
    wa, wb = 1 / sa ** 2, 1 / sb ** 2
    h2 = (wa * ha + wb * hb) / (wa + wb)
    u2 = np.sqrt(1 / (wa + wb) + ((hb - ha) / 2) ** 2)
    one_a = np.isfinite(ha) & ~np.isfinite(hb)
    one_b = np.isfinite(hb) & ~np.isfinite(ha)
    h = xr.where(both, h2, xr.where(one_a, ha, xr.where(one_b, hb, np.nan)))
    u = xr.where(both, u2, xr.where(one_a, np.sqrt(sa ** 2 + ha ** 2 / 4),
                                    xr.where(one_b, np.sqrt(sb ** 2 + hb ** 2 / 4), np.nan)))
    u = np.sqrt(u ** 2 + u_sys[0] ** 2 + (u_sys[1] * h) ** 2)
    chi2 = np.fmax(a.chi2, b.chi2)
    lim_h = np.maximum(high[0], high[1] * h)
    lim_m = np.maximum(medium[0], medium[1] * h)
    conf = xr.full_like(h, np.nan)
    conf = xr.where(valid & ~np.isfinite(h), 0, conf)
    conf = xr.where(one_a | one_b, 1, conf)
    conf = xr.where(both, xr.where((u <= lim_h) & (chi2 <= chi2_max), 3, xr.where(u <= lim_m, 2, 1)), conf)
    n = (np.isfinite(ha).astype(int) + np.isfinite(hb).astype(int)).where(valid)
    return xr.Dataset({'depth': h, 'depth_u': u, 'confidence': conf, 'n_shallow': n, 'dH': hb - ha})


def joint_best(o, sd_floor=0.05, chi2_max=3., u_sys=(0.3, 0.2), high=(0.4, 0.25), medium=(1.0, 0.5),
               black_bottom='low', black_bottom_max=1e-3, bright_bottom='low'):
    '''
    Depth, uncertainty and confidence class of a joint fit of several dates
    (GRSshallowat.image.invert_image_multi), with the rules of `combine`:
    u = sqrt(max(sd, sd_floor)^2 + u_sys^2), classes from u and the chi-square
    of the joint fit. A pixel flagged `weak_date` (shallow, but one date
    barely sees the bottom) is classed `low` with u = sqrt(u^2 + H^2 / 4), as
    a pixel shallow in one retrieval only in `combine`.

    Checked on the whitened joint fit (PRISMA + EnMAP 06-10 + 06-11, offset per
    date, `band_corr` (20, 0.9), `deep_margin` 0, `date_gain_min` 2; 2026-11-27):
    the Jacobian sd alone is conservative for the random part (spread of the
    depth differences between independent dates 0.26-0.64 of the expected one),
    but the stations need the shared term: u_sys (0.3 m, 20 %) puts 9/10
    shallow stations within 2u (0.2 m: 7/10; 0.4 m: no `high` class left), and
    all the false bottoms of the clearly deep water (0.6 %) are `low` through
    `weak_date`.

    Black-bottom solutions (bottom fractions summing to less than
    `black_bottom_max`, flag `black_bottom` of GRSshallowat.flags; 2026-12-05):
    `black_bottom` 'low' (default) keeps their depth in the `low` class,
    'deep' reads them as optically deep, None leaves them as they are. On the
    whitened joint fit they are 4161 pixels (2.3 % of the shallow water, all
    low or medium before), near the slopes and in the turbid Arachtos water,
    with AW1 (20 m, at 4.5 m) but also AR2a/b (1.4 m, at 2.08 m within 2u):
    'deep' fixes AW1 but loses AR2 (shallow stations within 2u 9/10 -> 7/10),
    so the flag only lowers the confidence.

    Bright-bottom solutions (every bottom fraction at 1, flag `bright_bottom`
    of GRSshallowat.flags; 2026-12-06): `bright_bottom` 'low' (default),
    'deep' or None, as `black_bottom`. On the whitened joint fit they are
    1.5 % of the shallow water, at 5-17 m in clear water (2523 of the 2648
    pixels at the west end, x < 479 km, without EMODnet), about 3 m deeper
    than EMODnet where it exists; a bounded albedo (`albedo_bounds`) only
    moves them to the bound at almost the same depth.

    :return: xr.Dataset with `depth`, `depth_u` (m), `confidence` (0-3,
        CONFIDENCE_LABELS), `weak_date` (0/1)
    '''
    from GRSshallowat.flags import create_mask
    from GRSshallowat.flags import bright_bottom as bright
    for name, v in (('black_bottom', black_bottom), ('bright_bottom', bright_bottom)):
        if v not in ('low', 'deep', None):
            raise ValueError("{}: 'low', 'deep' or None, got {!r}".format(name, v))
    h = depth(o, black_bottom_max if black_bottom == 'deep' else None)
    if bright_bottom == 'deep':
        h = h.where(~bright(o))
    u = np.sqrt(np.maximum(o.depth_sd, sd_floor) ** 2 + u_sys[0] ** 2 + (u_sys[1] * h) ** 2).where(np.isfinite(h))
    valid = np.isfinite(o.status) & (o.status >= 0)
    weak = np.isfinite(h) & (create_mask(o.flags_shallowat, tokeep=['weak_date']) == 0)
    u = xr.where(weak, np.sqrt(u ** 2 + h ** 2 / 4), u)
    conf = xr.full_like(h, np.nan)
    conf = xr.where(valid & ~np.isfinite(h), 0, conf)
    conf = xr.where(np.isfinite(h), xr.where((u <= np.maximum(high[0], high[1] * h)) & (o.chi2 <= chi2_max), 3,
                                             xr.where(u <= np.maximum(medium[0], medium[1] * h), 2, 1)), conf)
    conf = xr.where(weak, 1, conf)
    if black_bottom == 'low':
        from GRSshallowat.flags import black_bottom as black
        conf = xr.where(np.isfinite(h) & black(o, black_bottom_max), 1, conf)
    if bright_bottom == 'low':
        conf = xr.where(np.isfinite(h) & bright(o), 1, conf)
    return xr.Dataset({'depth': h, 'depth_u': u, 'confidence': conf, 'weak_date': weak.astype('uint8')})


def station_validation(st, best):
    '''Best estimate ± u at the stations with a field depth, and whether the field depth is within 2u.'''
    rows = []
    for _, s in st[st.z_field.notna()].iterrows():
        c = best.sel(x=s.X, y=s.Y, method='nearest')
        h, u, k = float(c.depth), float(c.depth_u), c.confidence.values
        rows.append({'station': s.STATION_ID, 'field (m)': s.z_field,
                     'H best (m)': round(h, 2) if np.isfinite(h) else np.nan,
                     'u (m)': round(u, 2) if np.isfinite(u) else np.nan,
                     'confidence': CONFIDENCE_LABELS[int(k)] if np.isfinite(k) else 'no data',
                     'within 2u': bool(abs(h - s.z_field) <= 2 * u) if np.isfinite(h) else None})
    if not rows:
        return pd.DataFrame(columns=['field (m)', 'H best (m)', 'u (m)', 'confidence', 'within 2u'])
    return pd.DataFrame(rows).set_index('station')


# ---------------------------------------------------------------------------------------------------------------------
# Bottom library extended beyond 950 nm (notebooks bottom_library_1200nm and very_shallow_water)
# ---------------------------------------------------------------------------------------------------------------------
#: the last 10-15 nm of the raw Moreton Bay spectra rise (edge of the ASD detector): the raw data are used up to here
RAW_MAX = 1030.
#: the smoothed raw spectrum is joined to the model over this range (nm)
JOIN = (1015., 1030.)
#: water vapour band of the sunlit measurements, left out of the fit (nm)
VAPOUR = (925., 950.)


def pure_water_a(wl):
    '''Absorption of pure water (m-1) of GRSshallowat on `wl` (nm).'''
    return sw.iop_model(np.asarray(wl, float), chl=0., ag440=0., bbp550=0.)[0].values


def smoothed_raw(name, raw=None):
    '''Raw Moreton Bay spectrum `name`: wavelengths, raw values, 15-point mean and local noise (31-point rms).'''
    raw = sw.load_bottom(raw=True).reflectance if raw is None else raw
    wl, s = raw.wl.values, raw.sel(name=name).values
    ok = np.isfinite(s)
    wl, s = wl[ok], s[ok]
    sm = uniform_filter1d(s, 15)
    return wl, s, sm, np.sqrt(uniform_filter1d((s - sm) ** 2, 31))


def extended_bottom(name, wl_out=np.arange(350., 1201.), slope=True, film=True, window=(870., RAW_MAX), raw=None,
                    lib=None):
    '''
    Bottom reflectance `name` of the Moreton Bay library extended to 1200 nm: the library of GRSshallowat up to 950 nm,
    the smoothed raw spectrum up to JOIN, then rho = (c0 + c1 (wl - 1000)) exp(-2 a_w d), a continuum times the
    absorption of a film of water of thickness d, fitted on the raw spectrum over `window` (VAPOUR left out,
    weights from the local noise). `slope=False`: constant continuum; `film=False`: no film.

    :return: (rho on wl_out, dict(c0, c1, d (m), chi2))
    '''
    lib = sw.load_bottom().reflectance if lib is None else lib
    wl, s, sm, noise = smoothed_raw(name, raw)
    m = (wl >= window[0]) & (wl <= window[1]) & ~((wl > VAPOUR[0]) & (wl < VAPOUR[1]))
    a, sig = pure_water_a(wl[m]), np.maximum(noise[m], 1e-3)

    def model(p, a_, x):
        c0, c1, d = p[0], (p[1] if slope else 0.), (p[2] if film else 0.)
        return (c0 + c1 * (x - 1000.)) * np.exp(-2 * a_ * d)

    from scipy.optimize import least_squares
    r = least_squares(lambda p: (model(p, a, wl[m]) - sm[m]) / sig, [0.2, 0., 1e-3],
                      bounds=([0, -1e-2, 0], [2, 1e-2, 0.05]))
    wl_out = np.asarray(wl_out, float)
    mod = model(r.x, pure_water_a(wl_out), wl_out)
    rawi = np.interp(wl_out, wl, sm)
    base = lib.sel(name=name).interp(wl=np.minimum(wl_out, 950.)).values
    w = np.clip((wl_out - JOIN[0]) / (JOIN[1] - JOIN[0]), 0, 1)
    rho = np.where(wl_out <= 950, base, (1 - w) * rawi + w * mod)
    return rho, dict(c0=r.x[0], c1=r.x[1] if slope else 0., d=r.x[2] if film else 0.,
                     chi2=2 * r.cost / max(int(m.sum()) - 3, 1))
