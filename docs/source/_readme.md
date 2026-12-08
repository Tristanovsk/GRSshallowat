**Remote sensing reflectance (Rrs) of optically shallow waters: forward model,
bottom reflectance library and retrieval of depth and bottom composition.**

GRSshallowat computes the above-water remote sensing reflectance of optically
shallow waters, where light reflected by the bottom reaches the surface, from
the inherent optical properties (IOPs) of the water column, the bottom
reflectance and the depth, with the semi-analytical model of Lee et al.
(1998, 1999). It relies on [invRrs](https://github.com/Tristanovsk/invRrs) for
the optically deep water reflectance (relationship fitted on vector radiative
transfer computations), the optical properties of pure seawater and the
refractive index of water.

It retrieves the depth, the bottom composition and the IOPs from $R_{rs}$ spectra and from L2A images of
hGRS (EnMAP, PRISMA) and GRS (Sentinel-2, Landsat), one date or several dates and sensors jointly, with
uncertainties and quality flags (see {doc}`retrieval`).

```python
import numpy as np
import GRSshallowat as sw

wl = np.arange(400, 801, 5.)
a, bb = sw.water_iops(wl, a_nw=0.3 * np.exp(-0.015 * (wl - 440)), bb_p=0.01)
rho = sw.load_bottom(wl=wl).reflectance.sel(name='Average White Sand')
Rrs = sw.ShallowWater(sza=30, vza=10, azi=135).Rrs(a, bb, rho, depth=2.)
```
