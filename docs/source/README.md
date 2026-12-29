# A Simple Pharmacophore-Toolkit

[![Pharmacophore-Toolkit Versions](https://img.shields.io/pypi/v/pharmacophore-toolkit.svg?label=Pharmacophore-Toolkit&color=blue)](https://pypi.org/project/pharmacophore-toolkit/)
[![Python Versions](https://img.shields.io/badge/python-3.11+-blue.svg?logo=python&logoColor=white)](https://pypi.org/project/pharmacophore-toolkit/)
[![Tests](https://github.com/tlint101/pharmacophore-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/tlint101/pharmacophore-toolkit/actions/workflows/tests.yml)

The Pharmacophore-Toolkit is built on RDKit and allows for building simple pharmacophore models. The
Pharmacophore-Toolkit can generate models from crystal structures, docking poses, or SMILES strings. To generate a 3D
model, a `.pml` file will be generated containing scripts to render spheres with defined colors and XYZ coordinates in
PyMOL.

Tutorials are written as Jupyter Notebooks and can be found under the [Tutorials](tutorials/tutorials.md) section. The
3D drawing tools are also supported in Marimo notebooks, which can be found
[here](https://github.com/tlint101/pharmacophore-toolkit/tree/main/tutorials). Users can generate pharmacophores on
molecules, protein–ligand interaction tables, and volumetric 3D cliffs.

## Example Images

### 3D Model

A 3D conformation of molecules and alignment was performed using RDKit. Spheres can be generated for each query
molecule to highlight pharmacophore features, such as Hydrogen Bond Donor/Acceptor, Hydrophobic, Aromatic, etc. The
molecules can be generated in 3D using two methods:

**[py3Dmol](https://github.com/3dmol/3Dmol.js)**

```{figure} img/pharmacophore-demo.gif
:alt: py3Dmol
:width: 800px
:align: center
The 3D model can be interactive in a Jupyter Notebook.
```

```{figure} img/3d_example_py3dmol.png
:alt: py3Dmol
:width: 800px
:align: center
Images rendered in Jupyter Notebook using py3Dmol using a screenshot. The 3D models can also be rendered in Marimo
notebooks. Pharmacophore features for each molecule is highlighted. Blue spheres represent Hydrogen Bond Donors,
gold spheres for Aromatic rings, and green for Hydrophobes.
```

**[PyMOL](https://pymol.org)**

```{figure} img/3d_example_pymol.png
:alt: PyMOL
:width: 800px
:align: center
Images rendered in PyMOL using the generated .pml file. Molecules are colored using default settings and mirror
those found using py3Dmol above. In this example, the spheres are mapped to Serotonin. Blue spheres represent
Hydrogen Bond Donors and gold spheres represent Aromatic rings.
```

### 2D Model

The pharmacophore features can also be depicted as a 2D image, where each atom is highlighted with their respective
pharmacophore features.

```{figure} img/2d_pharmacophore.png
:alt: 2d_pharmacophore
:width: 800px
:align: center
2D Pharmacophore images. Images were lightly edited to remove duplicate figure legends.
```

### Similarity Map

For funsies, a method to generate [Similarity Maps](https://jcheminf.biomedcentral.com/articles/10.1186/1758-2946-5-43)
are also available using RDKit's built-in Cairo drawer. Additional information on how Similarity Maps
work can be found on
the [RDKit blog](https://greglandrum.github.io/rdkit-blog/posts/2020-01-03-similarity-maps-with-new-drawing-code.html).

```{figure} img/similarity_exmaple.png
:alt: similarity_map
:width: 400px
:align: center
Similarity map of molecules. All molecules were compared to Serotonin. More information can be seen
at the <a href="https://www.rdkit.org/docs/source/rdkit.Chem.Draw.SimilarityMaps.html">RDKit documentation</a>.
```

### Protein-Ligand Interaction Diagrams

Non-covalent protein–ligand interactions (H-bonds, salt bridges, π–π stacking, hydrophobic contacts, and more) can be
visualized as 2D diagrams in three styles (`structures`, `circles`, and `teardrops`) using `PLI.draw()`, or rendered
as a 2.5D binding-site pose figure (for one or multiple overlaid ligands) using `PLI.draw_pose()`.

```{list-table}
:widths: 50 50
:align: center

* - ![Structures](img/pli_structures.png)

    **Structures** — `PLI.draw(style="structures")`
  - ![Circles](img/pli_circles.png)

    **Circles** — `PLI.draw(style="circles")`
* - ![Teardrops](img/pli_teardrops.png)

    **Teardrops** — `PLI.draw(style="teardrops")`
  - ![Pose](img/pli_pose.png)

    **Pose** — `PLI.draw_pose()`
```

### Volumetric 3D Cliffs

Volumetric 3D Cliffs can also be rendered. Unlike the examples above, the volumetric cliffs take into account the
protein–ligand interactions. Once calculated, the information can be rendered in the notebook or as a `.pml` file for
use in PyMOL. The cliff spheres can be rendered based on activities across a series of molecules or by individual
molecules.

```{figure} img/vc_example.png
:alt: volumetric_cliffs
:width: 600px
:align: center
Example image of volumetric 3D cliffs rendered in PyMOL. The cliffs presented were calculated across a series of
molecules. Royal Blue - Positive Electrostatics, Crimson Red - Negative Electrostatics, Emerald Teal - Favorable
Hydrophobic, Gold - Unfavorable Steric.
```

Additional information can be found in the [Tutorials](tutorials/tutorials.md).
