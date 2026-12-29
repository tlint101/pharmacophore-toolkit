# A Simple Pharmacophore-Toolkit

[![Pharmacophore-Toolkit Versions](https://img.shields.io/pypi/v/pharmacophore-toolkit.svg?label=Pharmacophore-Toolkit&color=blue)](https://pypi.org/project/pharmacophore-toolkit/)
[![Python Versions](https://img.shields.io/badge/python-3.11+-blue.svg?logo=python&logoColor=white)](https://pypi.org/project/pharmacophore-toolkit/)
[![Tests](https://github.com/tlint101/pharmacophore-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/tlint101/pharmacophore-toolkit/actions/workflows/tests.yml)
[![Read the Docs](https://readthedocs.org/projects/pharmacophore-toolkit/badge/?version=latest)](https://pharmacophore-toolkit.readthedocs.io/en/latest/#)


The Pharmacophore-Toolkit is built on RDKit and allows for building simple pharmacophore models. The
Pharmacophore-Toolkit can generate models from crystal structures, docking poses, or SMILES string. To generate a 3D
model, a .pml file will be generated. This file contains scripts to generate spheres with color and XYZ coordinates
defined. The final 3D image can be rendered in PyMOL. 

Documentation for the project can be found [here](https://pharmacophore-toolkit.readthedocs.io/en/latest/#).

## Install

You can install the Pharmacophore-Toolkit using pip:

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

## Tutorials

Tutorials are written as Jupyter Notebooks and can be found [here](https://pharmacophore-toolkit.readthedocs.io/en/latest/tutorials/tutorials.html). The 3D drawing tools are also supported in 
Marimo notebooks, which can be found [here](https://github.com/tlint101/pharmacophore-toolkit/tree/main/tutorials). Users can generate pharmacophores on the molecules, generate
protein-ligand interaction tables, and volumetric 3D cliffs. 

The Pharmacophore-Toolkit can generate several types of images:

## Example Images

### 3D Model

A 3D conformation of molecules and alignment was performed using RDKit. Spheres can be generated for each query
molecule to highlight pharmacophore features, such as Hydrogen Bond Donor/Acceptor, Hydrophobic, Aromatic, etc. The
molecules can be generated in 3D using two methods:

- **[py3Dmol](https://github.com/3dmol/3Dmol.js)**

<figure>
    <img src="img/pharmacophore-demo.gif" width="400">
    <figcaption>
    The 3D model can be interactive in a Jupyter Notebook.
    </figcaption>
</figure>

<figure>
    <img src="img/3d_example_py3dmol.png" width="400">
    <figcaption>
    Images rendered in Jupyter Notebook using py3Dmol using a screenshot. The 3D models can also be rendered in Marimo
    notebooks. Pharmacophore features for each molecule is highlighted. Blue spheres represent Hydrogen Bond Donors, 
    gold spheres for Aromatic rings, and green for Hydrophobes. 
    </figcaption>
</figure>



- **[PyMOL](https://pymol.org)**

<figure>
    <img src="img/3d_example_pymol.png" width="400">
    <figcaption>
    Images rendered in PyMOL using the generated .pml file. Molecules are colored using default settings and mirror 
    those found using py3Dmol above. In this example, the spheres are mapped to Serotonin. Blue spheres represent 
    Hydrogen Bond Donors and gold spheres represent Aromatic rings.  
    </figcaption>
</figure>

### 2D Model

The pharmacophore features can also be depicted as a 2D image, where each atom is highlighted with their respective
pharmacophore features.

<figure>
    <img src="img/2d_pharmacophore.png" width="400">
    <figcaption>
    2D Pharmacophore images. Images were lightly edited to remove duplicate figure legends. 
    </figcaption>
</figure>

### Similarity Map

For funsies, a method to generate [Similarity Maps](https://jcheminf.biomedcentral.com/articles/10.1186/1758-2946-5-43)
are also available using RDKit's built-in Cairo drawer. Additional information on how Similarity Maps
work can be found on
the [RDKit blog](https://greglandrum.github.io/rdkit-blog/posts/2020-01-03-similarity-maps-with-new-drawing-code.html).

<figure>
    <img src="img/similarity_exmaple.png" width="400">
    <figcaption>
    Similarity map of molecules. All molecules were compared to Serotonin. More information can be seen
    at the <a href="https://www.rdkit.org/docs/source/rdkit.Chem.Draw.SimilarityMaps.html">RDKit documentation</a>.
    </figcaption>
</figure>

### Protein-Ligand Interaction Diagrams

Generate 2D protein-ligand interactions in different styles:
<table>
  <tr>
    <td align="center">
      <img src="img/pli_structures.png" width="380" alt="Structures style"><br>
      <sub><b>Structures</b> — <code>PLI.draw(style="structures")</code></sub>
    </td>
    <td align="center">
      <img src="img/pli_circles.png" width="380" alt="Circles style"><br>
      <sub><b>Circles</b> — <code>PLI.draw(style="circles")</code></sub>
    </td>
  </tr>
  <tr>
    <td align="center">
      <img src="img/pli_teardrops.png" width="380" alt="Teardrops style"><br>
      <sub><b>Teardrops</b> — <code>PLI.draw(style="teardrops")</code></sub>
    </td>
    <td align="center">
      <img src="img/pli_pose.png" width="380" alt="2.5D binding-site pose figure"><br>
      <sub><b>2.5 Binding Pose</b> — <code>PLI.draw_pose()</code></sub>
    </td>
  </tr>
</table>

### Volumetric 3D Cliffs

Volumetric 3D Cliffs can also be rendered. Unlike the examples above, the volumetric cliffs take into account the 
protein-ligand interactions. With activity given as input, it will be normalized and a weighted-average used to compute 
the 3D grid. This will highlight the conserved 3D features of the most **potent compounds in the given series**. Once 
calculated, the information can be rendered in the notebook or as a .pml file for use in PyMOL. The cliff spheres can be 
rendered based on activities across a series of molecules or by individual molecules.

<figure>
    <img src="img/vc_example.png" width="400">
    <figcaption>
    Example image of volumetric 3D cliffs rendered in PyMOL. The cliffs presented were calculated across a series of 
    molecules. Royal Blue - Positive Electrostatics, Crimson Red - Negative Electrostatics, Emerald Teal - Favorable 
    Hydrophobic, Gold - Unfavorable Steric.
    </figcaption>
</figure>

Additional information can be found in the tutorials.

## Citation
If you find this helpful in your work, consider a citation:
```bibtex
@software{lin_pharmacophore_toolkit,
  author  = {Lin, Tony Eight},
  title   = {Pharmacophore-Toolkit: Generate Simple Pharmacophore Models with RDKit},
  version = {X.X.X},
  url     = {https://github.com/tlint101/pharmacophore-toolkit}
}
```
**NOTE:** Replace 'X.X.X' with the pharmacophore-toolkit version used. 