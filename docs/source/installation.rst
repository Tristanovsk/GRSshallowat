Installation
============

Requirements
------------

shallowat requires Python >= 3.9. The core dependencies are listed in
``requirements.txt`` (numpy, scipy, pandas, xarray, netCDF4, matplotlib and
`invRrs <https://github.com/Tristanovsk/invRrs>`_ >= 1.4).

Install invRrs
--------------

invRrs provides the optical properties of pure seawater, the refractive
index of water and the optically deep water reflectance (forward model,
:py:class:`invRrs.forward.ForwardModel`). It is not on PyPI: install it from
its repository first (version 1.4 or later).

.. code-block:: bash

   git clone --branch v1.4.0 https://github.com/Tristanovsk/invRrs.git
   pip install -e invRrs

To update an existing clone: ``git -C invRrs pull && git -C invRrs checkout v1.4.0``.

.. note::

   invRrs 1.4 split its former ``invRrs.solver`` module into
   ``invRrs.forward`` (forward model) and ``invRrs.inverse`` (retrieval).
   shallowat only uses the forward model: :py:class:`~shallowat.model.DeepWater`
   derives from :py:class:`invRrs.forward.ForwardModel` and gives the same
   deep water reflectance. With an older invRrs, importing shallowat raises an
   ``ImportError`` asking for the update.

Install shallowat
-----------------

Clone `the repository <https://github.com/Tristanovsk/shallowat>`_ and install
the package in editable mode:

.. code-block:: bash

   git clone https://github.com/Tristanovsk/shallowat.git
   cd shallowat
   pip install -e .

The bottom reflectance library (``shallowat/data/bottom``) and the Sentinel-2
spectra of the Thau lagoon (``shallowat/data``) are installed with the package.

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
       (:py:func:`shallowat.bottom.build_moreton_bay_library`)
     - openpyxl
   * - ``notebooks``
     - Run the tutorial notebooks
     - jupyterlab, ipywidgets, openpyxl
   * - ``test``
     - Run the unit tests
     - pytest
   * - ``fast``
     - Compiled model and Jacobian of the image retrieval
       (:py:class:`shallowat.image.PixelInversion`, ~2.5x faster; same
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
