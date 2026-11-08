.. _bottom-library:

Bottom reflectance library
==========================

The package ships the spectral library of benthic substrates measured in
Moreton Bay, Australia (Roelfsema and Phinn, 2017,
`PANGAEA 864310 <https://doi.pangaea.de/10.1594/PANGAEA.864310>`_): 25
irradiance reflectance spectra from 341 to 1047 nm, grouped by substrate type.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Type
     - Spectra
   * - sand
     - Average White Sand, Average White sand, white sand, wet white sand
   * - mud
     - Brown mud, Light brown mud, Dark brown mud, Mud shelve
   * - seagrass
     - *Zostera muelleri*, *Halophila ovalis*, *Halophila spinulosa*,
       *Syringodium isoetifolium*, *Halodule uninervis*, *Cymodocea serrulata*,
       flat - seagrass
   * - algae
     - *Caulerpa taxifolia*, *Caulerpa cupressoides*, *Udotea* spp.,
       *Hydroclathrus* spp., *Rhizoclonium* spp.
   * - cyanobacteria
     - *Lyngbya* (average, black, brown, green)

Spectra keep the names (and spelling) of the original file.

.. code-block:: python

   import numpy as np
   import shallowat as sw

   bottom = sw.load_bottom(wl=np.arange(400, 901, 5.))
   bottom.reflectance.sel(name='Average White Sand')
   # all the seagrass spectra
   seagrass = bottom.where(bottom.type == 'seagrass', drop=True)

The netCDF file is built from the original Excel file with
:py:func:`shallowat.bottom.moreton_bay_xlsx_to_netcdf`. Any other library with
a ``reflectance`` variable of dimensions ``(name, wl)`` can be loaded with
:py:func:`shallowat.bottom.load_bottom` (``file`` argument).

See the tutorial :doc:`tutorials/forward_model` for plots of the spectra.
