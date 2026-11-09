'''
Quantiles of the ratio between the radiative transfer Rrs and the invRrs
fitted relationship (grow_pow of bb/a), per bin of bb/a, at one geometry.

The residuals of the invRrs fit are not shipped with invRrs (2.8 GB); they are
in the data/lut folder of the invRrs repository:

    python make_invRrs_fit_quantiles.py /path/to/invRrs/data/lut/fitting_residuals_bb_aPSDs2_article.nc

writes invRrs_fit_quantiles.csv next to this script.
'''
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

file = sys.argv[1]
sza, vza, azi, level = 30, 10, 135, 1
quantiles = [0.05, 0.25, 0.5, 0.75, 0.95]
nbins = 10

with xr.open_dataset(file) as ds:
    s = ds.sel(var='bb_a', level=level, model='grow_pow').sel(sza=sza, vza=vza, azi=azi, method='nearest').load()

x = s.u.values  # bb/a of the radiative transfer simulations
Rrs = s.Rrs.values
fit = Rrs - s.residual.values
ok = np.isfinite(Rrs) & np.isfinite(fit) & (fit > 0)
x, ratio = x[ok], Rrs[ok] / fit[ok]

edges = np.logspace(np.log10(x.min()), np.log10(x.max()) + 1e-9, nbins + 1)
rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (x >= lo) & (x < hi)
    if m.sum() < 5:
        continue
    rows.append([np.exp(np.mean(np.log(x[m]))), lo, hi, m.sum(), *np.quantile(ratio[m], quantiles)])
df = pd.DataFrame(rows, columns=['bb_a', 'bb_a_min', 'bb_a_max', 'n'] + ['q{:02d}'.format(int(q * 100)) for q in quantiles])

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'invRrs_fit_quantiles.csv')
with open(out, 'w') as f:
    f.write('# Quantiles of Rrs(radiative transfer) / Rrs(invRrs grow_pow fit) per bin of bb/a\n')
    f.write('# geometry node: sza={:g}, vza={:.2f}, azi={:g}, level={} (0+); source: {}\n'.format(
        float(s.sza), float(s.vza), float(s.azi), level, os.path.basename(file)))
    df.to_csv(f, index=False, float_format='%.5g')
print(df.round(3).to_string())
