'''
shallowat: remote sensing reflectance of optically shallow waters.
'''
__version__ = '0.3.0'

from . import model, bottom
from .model import ShallowWater, DeepWater, water_iops, Rrs2rrs, rrs2Rrs, theta_air2water
from .bottom import load_bottom
