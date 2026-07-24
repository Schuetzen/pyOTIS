# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import sys

# Make the package importable by autodoc without installing it.
sys.path.insert(0, os.path.abspath("../../src"))

# -- Project information -----------------------------------------------------

project = "PyOTIS"
author = "Christina Choi"
copyright = "2026, Christina Choi"

version = "2.0.0"
release = "2.0.0"

# -- General configuration ---------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
    "myst_parser",
]

templates_path = ["_templates"]
exclude_patterns = []

source_suffix = {
    ".rst": "restructuredtext",
    ".md": "markdown",
}

# -- Autodoc configuration ---------------------------------------------------

# Heavy or optional third-party dependencies are mocked so the documentation
# builds cleanly in a minimal environment (e.g. Read the Docs).
autodoc_mock_imports = [
    "matplotlib",
    "pandas",
    "yaml",
    "streamlit",
    "SALib",
]

autodoc_default_options = {
    "members": True,
    "undoc-members": True,
    "show-inheritance": True,
}

autodoc_typehints = "description"

# Napoleon (NumPy / Google style docstrings)
napoleon_numpy_docstring = True
napoleon_google_docstring = True

# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
