# Configuration file for the Sphinx documentation builder.
import os
import re
import sys

# Root of the repository, so that oscilate can be imported without being installed
REPOSITORY_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, REPOSITORY_ROOT)

# Project information
project = 'OSCILATE'
copyright = '2025, Vincent MAHE'
author = 'Vincent MAHE'

# Version read from pyproject.toml (written in one place only)
with open(os.path.join(REPOSITORY_ROOT, "pyproject.toml"), encoding="utf-8") as pyproject:
    release = re.search(r'^version = "([^"]+)"', pyproject.read(), flags=re.MULTILINE).group(1)
version = release

# General configuration
extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.mathjax',
    'sphinx.ext.viewcode',
    'sphinx.ext.napoleon',
    'sphinx.ext.autosummary',
    'sphinx.ext.githubpages',
    'sphinx.ext.intersphinx',
    'sphinx_copybutton',
    'sphinx_prompt',
    'myst_parser',
    'sphinxcontrib.bibtex',
]

# Template configuration
templates_path = ['_templates']
exclude_patterns = []

# Generate autosummary
autosummary_generate = True
autosummary_imported_members = True

# Intersphinx configuration
intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
    'sympy': ('https://docs.sympy.org/latest/', None),
}

# Enable math support in MyST
myst_enable_extensions = [
    "amsmath",
    "dollarmath",
]

# Options for HTML output
html_theme = "sphinx_rtd_theme"
html_static_path = ['_static']
html_theme_options = {
    'navigation_depth': 6,  # default is 4
}

# Bibliography configuration
bibtex_bibfiles         = ['refs_oscilate.bib']
bibtex_default_style    = 'unsrt'  
bibtex_reference_style  = 'label'

# Types
autodoc_typehints = "none"  # This hides type hints from the function signature

# Define standalone files
exclude_patterns = [
    'mms/dyn_sys.rst',
    'mms/mms_application.rst',
    'mms/steady_state.rst',
    'mms/stability.rst',
]