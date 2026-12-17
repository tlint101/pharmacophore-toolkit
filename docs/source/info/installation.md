# Installation

The recommended way to install Pharmacophore-Toolkit is through PyPI using pip:

```bash
pip install pharmacophore-toolkit
```

Optional notebook extras can also be installed for JupyterLab or Marimo environments:

```bash
pip install "pharmacophore-toolkit[jupyter]"
pip install "pharmacophore-toolkit[marimo]"
```

Alternatively, you can install from source by cloning the repository and using `uv` or `pip`:

```bash
git clone https://github.com/tlint101/pharmacophore-toolkit.git
cd pharmacophore-toolkit

# Using uv (installs runtime + dev dependencies from pyproject.toml / uv.lock)
uv sync

# Or using pip (editable install, optionally with notebook extras)
pip install -e .
pip install -e ".[jupyter,marimo]"
```
