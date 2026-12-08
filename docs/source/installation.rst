Installation
============

Requirements
------------

GRSshallowat requires Python >= 3.9. The core dependencies are listed in
``requirements.txt`` (numpy, scipy, pandas, xarray, netCDF4, matplotlib and
`invRrs <https://github.com/Tristanovsk/invRrs>`_ >= 1.6).

Install invRrs
--------------

invRrs provides the optical properties of pure seawater, the refractive
index of water and the optically deep water reflectance (forward model,
:py:class:`invRrs.forward.ForwardModel`). It is not on PyPI: install it from
its repository first (version 1.6 or later). invRrs 1.6 brings the Bricaud et al. (1998) coefficients
of ``species='B98'`` (:py:func:`invRrs.forward.bricaud1998_aphy_coef`).

.. code-block:: bash

   git clone --branch v1.6.0 https://github.com/Tristanovsk/invRrs.git
   pip install -e invRrs

To update an existing clone: ``git -C invRrs fetch --tags && git -C invRrs checkout v1.6.0``.

.. note::

   invRrs 1.4 split its former ``invRrs.solver`` module into
   ``invRrs.forward`` (forward model) and ``invRrs.inverse`` (retrieval).
   GRSshallowat only uses the forward model: :py:class:`~GRSshallowat.model.DeepWater`
   derives from :py:class:`invRrs.forward.ForwardModel` and gives the same
   deep water reflectance. With an older invRrs, importing GRSshallowat raises an
   ``ImportError`` asking for the update.

Versions of the processing chain
--------------------------------

GRSshallowat 0.6.0 is tested with the following versions of the packages it
depends on or reads the products of:

.. list-table::
   :header-rows: 1
   :widths: 20 15 65

   * - Package
     - Version
     - Use
   * - invRrs
     - 1.6.0
     - pure seawater, refractive index, deep water reflectance (required)
   * - hGRS
     - >= 2.1.0
     - EnMAP / PRISMA L2A (:func:`~GRSshallowat.image.open_hgrs_enmap`); masks from 1.2,
       EnMAP solar irradiance fixed in 2.1.0
   * - GRS
     - >= 3.1.1
     - Sentinel-2 / Landsat L2A (:func:`~GRSshallowat.image.open_grs_l2a`); sunglint fix of 3.1.1
   * - grstbx
     - >= 2.9
     - reading the GRS Zarr products (``grstbx.driver.open_zarr_image``, optional)
   * - numba
     - >= 0.57
     - compiled solver ``solver='lm'`` and joint multi-date fits (optional, ``[fast]``)

Install GRSshallowat
--------------------

Clone `the repository <https://github.com/Tristanovsk/GRSshallowat>`_ and install
the package in editable mode:

.. code-block:: bash

   git clone https://github.com/Tristanovsk/GRSshallowat.git
   cd GRSshallowat
   pip install -e .

The bottom reflectance library (``GRSshallowat/data/bottom``) and the Sentinel-2
spectra of the Thau lagoon (``GRSshallowat/data``) are installed with the package.

Optional dependencies
---------------------

.. list-table::
   :header-rows: 1
   :widths: 20 50 30

   * - Extra
     - Purpose
     - Packages
   * - ``excel``
     - Convert the original ``.xlsx`` spectral library
       (:py:func:`GRSshallowat.bottom.build_moreton_bay_library`)
     - openpyxl
   * - ``notebooks``
     - Run the tutorial notebooks
     - jupyterlab, ipywidgets, openpyxl
   * - ``test``
     - Run the unit tests
     - pytest
   * - ``fast``
     - Compiled model and Jacobian of the image retrieval
       (:py:class:`GRSshallowat.image.PixelInversion`, ~2.5x faster; same
       results without it)
     - numba
   * - ``all``
     - All of the above
     -

.. code-block:: bash

   pip install -e ".[all]"
   pytest

Build this documentation
------------------------

.. code-block:: bash

   pip install -r docs/requirements.txt
   cd docs
   make html

The HTML pages are written to ``docs/build/html``. invRrs is mocked when it
is not installed (as on Read the Docs); the tutorial notebooks are rendered
with their stored outputs.
