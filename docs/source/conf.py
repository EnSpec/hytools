# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
# sphinx-apidoc -f -o source/ ../hytools
#
import os
import sys
import sphinx_rtd_theme
from importlib.metadata import version as get_version
sys.path.insert(0, os.path.abspath('..'))


# -- Project information -----------------------------------------------------

project = 'HyTools'
copyright = '2026, Adam Chlus, Zhiwei Ye, Philip Townsend'
author = 'Adam Chlus'

# The full version, including alpha/beta/rc tags
try:
    release = get_version("hy-tools")
    version = ".".join(release.split(".")[:3])
    #print(f"Inside conf.py release {release}, version {version}")
except Exception:
    release = "0.0.0"
    version = "0.0"

html_static_path = ['_static']

html_css_files = [
    'css/slider.css',
]

html_js_files = [
    'js/slider.js',
]


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = ['sphinx.ext.napoleon',
    'sphinx.ext.autodoc',
    'sphinx.ext.viewcode',
    'sphinx.ext.coverage',
    'sphinx_rtd_theme',
    'sphinx.ext.todo',
    'myst_parser',
]

myst_enable_extensions = [
    "html_image",
    "attrs_inline",
]

todo_include_todos=True

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = []

master_doc = 'index'
# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'sphinx_rtd_theme'

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']

# Optional: Tell Sphinx to handle both .rst and .md files
source_suffix = {
    '.rst': 'restructuredtext',
    '.md': 'markdown',
}

html_theme_options = {
    #'display_version': True,
    'version_selector': True,
}

