# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import importlib.util
import os
import sys
from pathlib import Path

# Make the package importable without installation (local builds and
# Read the Docs, where it is not pip-installed, see .readthedocs.yaml).
DOCS_SOURCE = Path(__file__).resolve().parent
REPO_ROOT = DOCS_SOURCE.parents[1]
sys.path.insert(0, str(REPO_ROOT))

# invRrs is not on PyPI: mock it when it is not installed (Read the Docs)
autodoc_mock_imports = []
if importlib.util.find_spec('invRrs') is None:
    autodoc_mock_imports = ['invRrs']
    from sphinx.ext.autodoc.mock import mock

    with mock(autodoc_mock_imports):
        import GRSshallowat  # noqa: E402
else:
    import GRSshallowat  # noqa: E402

on_rtd = os.environ.get('READTHEDOCS') == 'True'

# -- Project information -----------------------------------------------------

project = 'GRSshallowat'
copyright = '2026, Tristan Harmel'
author = 'Tristan Harmel'
release = GRSshallowat.__version__
version = '.'.join(release.split('.')[:2])
today_fmt = '%Y-%m-%d'

# -- General configuration ---------------------------------------------------

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.napoleon',
    'sphinx.ext.intersphinx',
    'sphinx.ext.mathjax',
    'sphinx.ext.todo',
    'sphinx.ext.viewcode',
    'sphinx_copybutton',
    'sphinxcontrib.mermaid',
    'myst_nb',
    'IPython.sphinxext.ipython_console_highlighting',
]

templates_path = ['_templates']

exclude_patterns = ['_build', '_readme.md', '**.ipynb_checkpoints', 'Thumbs.db', '.DS_Store']

# -- Autodoc / autosummary ---------------------------------------------------

autosummary_generate = True
# Rrs2rrs and rrs2Rrs, PHY_BBP550 and phy_bbp550 would share the same stub file on case-insensitive
# file systems (and in Dropbox)
autosummary_filename_map = {'GRSshallowat.model.rrs2Rrs': 'GRSshallowat.model.rrs2Rrs_above',
                            'GRSshallowat.osoaa2026.phy_bbp550': 'GRSshallowat.osoaa2026.phy_bbp550_func'}
autoclass_content = 'both'
autodoc_typehints = 'description'
# 'members' is set in the autosummary templates (_templates/) to avoid
# documenting objects twice
autodoc_default_options = {
    'member-order': 'bysource',
    'show-inheritance': True,
}

# docstrings are written in reST (:param:), napoleon is kept for NumPy-style ones
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_use_rtype = False

todo_include_todos = True

suppress_warnings = ['myst.header']

# -- Math --------------------------------------------------------------------

math_eqref_format = 'Eq. ({number})'
math_numfig = True
numfig = True

mathjax3_config = {
    'tex': {
        'macros': {
            'Rrs': r'R_{\mathrm{rs}}',
            'rrs': r'r_{\mathrm{rs}}',
        },
    },
}
latex_elements = {
    'preamble': r'\newcommand{\Rrs}{R_{\mathrm{rs}}}'
                r'\newcommand{\rrs}{r_{\mathrm{rs}}}',
}

intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
    'numpy': ('https://numpy.org/doc/stable', None),
    'scipy': ('https://docs.scipy.org/doc/scipy', None),
    'pandas': ('https://pandas.pydata.org/docs', None),
    'xarray': ('https://docs.xarray.dev/en/stable', None),
}

# -- Options for HTML output -------------------------------------------------

html_theme = 'sphinx_book_theme'
pygments_style = 'sphinx'

html_theme_options = {
    'repository_url': 'https://github.com/Tristanovsk/GRSshallowat',
    'repository_branch': 'main',
    'path_to_docs': 'docs/source',
    'use_repository_button': True,
    'use_issues_button': True,
    'use_edit_page_button': True,
    'use_download_button': True,
    'navigation_with_keys': True,
    'show_toc_level': 2,
    'secondary_sidebar_items': ['page-toc', 'edit-this-page'],
    # transparent logos switched with the light/dark theme
    'logo': {
        'image_light': '_static/GRSshallowat_light.svg',
        'image_dark': '_static/GRSshallowat_dark.svg',
        'alt_text': 'GRSshallowat - Home',
    },
}

html_title = ''
html_logo = '_static/GRSshallowat_light.svg'
# the favicon follows the light / dark theme of the browser
html_favicon = '_static/GRSshallowat_favicon.svg'

html_static_path = ['_static']
html_css_files = ['custom.css']
html_show_sourcelink = False
html_last_updated_fmt = today_fmt

htmlhelp_basename = 'GRSshallowat_doc'

# -- MyST / notebook rendering -----------------------------------------------

myst_enable_extensions = [
    'amsmath',
    'colon_fence',
    'deflist',
    'dollarmath',
    'html_admonition',
    'html_image',
    'linkify',
    'replacements',
    'smartquotes',
    'substitution',
]

# Notebooks are rendered with their stored outputs: they need invRrs (not
# installable on Read the Docs) and field data, so they are not executed
# during the build. Re-run them locally to refresh the outputs.
nb_execution_mode = 'off'
nb_merge_streams = True
