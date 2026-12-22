.. _bottom-library:

Bottom reflectance library
==========================

The package ships the spectral library of benthic substrates of Moreton Bay,
Australia (Roelfsema and Phinn, 2017,
`PANGAEA 864310 <https://doi.org/10.1594/PANGAEA.864310>`_), measured with an
ASD spectroradiometer on samples spread on black cloth, in sunlight or under
artificial light.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Type
     - Spectra (``taxon`` coordinate)
   * - sand
     - white sand, wet white sand
   * - mud
     - brown mud, light brown mud, dark brown mud, mud shelf
   * - seagrass
     - *Zostera muelleri*, *Halophila ovalis*, *Halophila spinulosa*,
       *Syringodium isoetifolium*, *Halodule uninervis*, *Cymodocea serrulata*,
       seagrass flat
   * - algae
     - *Caulerpa taxifolia*, *Caulerpa cupressoides*, *Udotea* spp.,
       *Hydroclathrus* spp. (2 spectra), *Rhizoclonium* spp.
   * - cyanobacteria
     - *Lyngbya majuscula* (average, black, brown, green)

The ``name`` coordinate keeps the names (and spelling) of the original file,
e.g. ``'Average White Sand'``; ``taxon`` gives the corrected spelling.

Files
-----

Both files are in ``GRSshallowat/data/bottom`` and follow the CF conventions,
with the source, reference and processing history in their attributes.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - File
     - Content
   * - ``MoretonBay_Spectra.nc``
     - **Default.** 24 smoothed spectra on a 1 nm grid from 350 to 950 nm:
       ``reflectance`` (name, wl), ``reflectance_noise`` (name, wl, noise
       estimate of the original spectrum), ``smoothing_fwhm`` (wl)
   * - ``MoretonBay_Spectra_raw.nc``
     - 25 original spectra, 341-1047 nm, 0.69 nm sampling
   * - ``MoretonBay_Spectra.xlsx``
     - Original Excel file (PANGAEA)

Each spectrum carries the metadata of its measurement as coordinates along
``name``: ``type``, ``taxon``, ``measurement_location``, ``sample_location``,
``samplers``, ``date``, ``spectrometer``, ``fov``, ``nadir_angle``,
``distance``, ``sample_size``, ``integration_time``, ``sample_storage``,
``remarks``, ``clouds`` and ``wind``.

.. code-block:: python

   import numpy as np
   import GRSshallowat as sw

   bottom = sw.load_bottom(wl=np.arange(400, 901, 5.))
   bottom.reflectance.sel(name='Average White Sand')
   seagrass = bottom.where(bottom.type == 'seagrass', drop=True)

   raw = sw.load_bottom(raw=True)  # original spectra

.. _bottom-smoothing:

Spectral smoothing
------------------

The original spectra are noisy below 420 nm and above 880 nm (the relative
noise reaches 10 % around 350-400 nm), and the sunlit ones show the oxygen
A-band absorption at 760 nm. Used as they are, they put this noise into the
simulated :math:`R_{rs}`, especially in shallow water. The default library is
cleaned up by :py:func:`GRSshallowat.bottom.build_moreton_bay_library`:

1. the exact duplicate ``'Average White sand'`` is removed;
2. the oxygen A-band (753-771 nm, :py:data:`GRSshallowat.bottom.MASKED_BANDS`)
   is replaced by a linear interpolation of the original spectrum;
3. the spectra are smoothed by Gaussian-weighted local quadratic regression
   (:py:func:`GRSshallowat.bottom.smooth_spectra`): at each wavelength
   :math:`\lambda_0`, a second-degree polynomial is fitted with the weights
   :math:`\exp[-(\lambda - \lambda_0)^2 / (2\sigma^2)]`. Unlike a moving
   average, the local polynomial keeps the position and depth of the
   absorption bands, and it is not biased at the ends of the spectral range;
4. the kernel width follows the noise level
   (:py:func:`GRSshallowat.bottom.fwhm_default`): 6 nm FWHM from 450 to 850 nm,
   which preserves the pigment bands (e.g. chlorophyll-a at 675 nm in the
   sand and mud spectra) and the red edge, increasing to 25 nm below 380 nm
   and to 30 nm above 920 nm;
5. the spectra are resampled at 1 nm from 350 to 950 nm, and negative values
   are set to zero.

``reflectance_noise`` is the weighted root mean square of the residuals
(original - smoothed) within the kernel, i.e. an estimate of the noise of the
original spectrum (median 5 × 10\ :sup:`-4` from 450 to 700 nm,
10\ :sup:`-2` from 350 to 400 nm).

At 1 m depth, the smoothing divides the high-frequency noise of the
simulated :math:`R_{rs}` from 400 to 700 nm by about 3 for the noisiest
spectra (e.g. *Halodule uninervis*), and changes little the spectra that
were already clean in the visible (e.g. white sand). The step near 930-940 nm in the original spectra (water vapour
absorption) is spread over about 30 nm. At these wavelengths the bottom does
not contribute to :math:`R_{rs}` beyond a few tens of centimetres of water.

Over very shallow water (a few centimetres), the bands up to 1100 nm still see
the bottom: the tutorial :doc:`tutorials/bottom_library_1200nm` extends the 24
spectra to 1200 nm from the original spectra (measured to 1040 nm) and a model of
a continuum times a film of water, and estimates the uncertainty of that extension.

To rebuild the files, e.g. with another kernel width:

.. code-block:: python

   from GRSshallowat.bottom import build_moreton_bay_library

   raw, smoothed = build_moreton_bay_library(odir='.', fwhm=lambda wl: 8. + 0 * wl)

Any other library with a ``reflectance`` variable of dimensions
``(name, wl)`` can be loaded with :py:func:`GRSshallowat.bottom.load_bottom`
(``file`` argument), and smoothed with
:py:func:`GRSshallowat.bottom.smooth_spectra`.

See the tutorial :doc:`tutorials/forward_model` for plots of the spectra.
