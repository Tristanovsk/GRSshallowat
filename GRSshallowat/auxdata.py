'''
Pure water optical properties and other ancillary data.

Kept for backward compatibility: the data and classes now come from
`invRrs <https://github.com/Tristanovsk/invRrs>`__ (note the keyword ``Salinity`` of
:py:meth:`invRrs.data.auxdata.iopw.get_iopw`).
'''

from invRrs.data.auxdata import iopw, irradiance, cdom  # noqa: F401
from invRrs.data.water_refractive_index.auxdata import WaterRefractiveIndex  # noqa: F401
