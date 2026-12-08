'''
GRSshallowat: remote sensing reflectance of optically shallow waters.
'''
__version__ = '0.6.0'

from . import model, bottom
from .model import ShallowWater, DeepWater, water_iops, iop_model, phyto_absorption, Rrs2rrs, rrs2Rrs, theta_air2water, transfer_coefficients
from .bottom import load_bottom
