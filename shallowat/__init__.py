'''
shallowat: remote sensing reflectance of optically shallow waters.
'''
__version__ = '0.2.0'

from . import model, bottom
from .model import (ShallowWater, water_iops, Rrs2rrs, rrs2Rrs, u_to_rrs, rrs_to_u,
                    theta_air2water, G_COEFS)
from .bottom import load_bottom
