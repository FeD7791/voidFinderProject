import os
import sys
sys.path.insert(0, os.path.abspath('..'))
# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'voidfindertk'
copyright = '2025, Federico Bustillos'
author = 'Federico Bustillos'
release = '0.0.1'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.autodoc', # Automatically generates documentation from your Python docstrings
    'sphinx.ext.viewcode', # Adds links to the source code of the documented Python objects.
    'sphinx.ext.napoleon', # Supports Google-style and NumPy-style docstrings in your code.
    'nbsphinx', # Enables inclusion of Jupyter Notebooks (.ipynb) in your Sphinx docs.
    'sphinx_mdinclude' # Allows you to include Markdown (.md) files in your Sphinx project using .. mdinclude::.
    ]
autodoc_default_options = {
    'private-members': True,  # Include private members (single underscore)
}

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']

# Others
nitpick_ignore = [('py:class', 'type')]

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
