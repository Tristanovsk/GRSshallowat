Installation
============

Requirements
------------

shallowat requires Python >= 3.9. The core dependencies are listed in
``requirements.txt`` (numpy, scipy, pandas, xarray, netCDF4, matplotlib and
`invRrs <https://github.com/Tristanovsk/invRrs>`_).

Install invRrs
--------------

invRrs provides the optical properties of pure seawater and the refractive
index of water. It is not on PyPI: install it from its repository first.

.. code-block:: bash

   git clone https://github.com/Tristanovsk/invRrs.git
   pip install -e invRrs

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
       (:py:func:`shallowat.bottom.moreton_bay_xlsx_to_netcdf`)
     - openpyxl
   * - ``notebooks``
     - Run the tutorial notebooks
     - jupyterlab, ipywidgets, openpyxl
   * - ``test``
     - Run the unit tests
     - pytest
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
