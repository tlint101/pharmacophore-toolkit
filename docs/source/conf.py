# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'Pharmacophore-Toolkit'
copyright = '2026, Tony E. Lin'
author = 'Tony E. Lin'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'myst_nb',
    'sphinx.ext.autodoc',
    'sphinx.ext.viewcode',
]

nb_execution_mode = "off"

myst_enable_extensions = [
    "dollarmath",
]

exclude_patterns = [
    '**/.ipynb_checkpoints',
    'README.md',
    'tutorials/data/**',
    'img/**',
]
autoclass_content = 'both'

source_suffix = {
    ".rst": "restructuredtext",
    ".md": "myst-nb",
    ".ipynb": "myst-nb",
}

html_theme_options = {
    "repository_url": "https://github.com/tlint101/Pharmacophore-Toolkit",
    "show_toc_level": 3,
    "path_to_docs": "docs/source",
    "use_source_button": True,
    "use_download_button": True,
    "use_repository_button": True,
    "use_issues_button": True,
    "icon_links": [
        {
            "name": "GitHub",
            "url": "https://github.com/tlint101/Pharmacophore-Toolkit",
            "icon": "fa-brands fa-square-github",
            "type": "fontawesome",
        },
    ],
}

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_book_theme'
