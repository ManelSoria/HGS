# HGS documentation configuration.
# Last rev: 07/12/2026
from pathlib import Path

project = 'HGS'
author = 'Caleb Fuster, Manel Soria and Arnau Miró'
extensions = ['sphinx.ext.autodoc', 'sphinxcontrib.matlab']
html_theme = 'pydata_sphinx_theme'
html_theme_options = {'github_url': 'https://github.com/ManelSoria/HGS'}
matlab_src_dir = str(Path(__file__).resolve().parents[2])
matlab_show_matlab_modname = False
