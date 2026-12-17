"""
Script to draw pharmacophore
"""

import os
import io
import math
import py3Dmol
import warnings
import statistics
import matplotlib.image as img
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from typing import Optional, Union, Any
from PIL import Image
from collections import defaultdict
from pharmacophore.constants import FEATURE_COLORS, INTERACTIVE_COLORS
from pharmacophore._utils import (
    create_cairo_drawer,
    import_marimo,
    json_for_script,
    resolve_color_palette,
)
from pharmacophore._view3d import (
    ADD_WEDGE_JS,
    THREEDMOL_SCRIPT_TAG,
    _css_color,
    build_sphere_wedge_mesh as _build_sphere_wedge_mesh,
    build_view_feature_specs as _build_view_feature_specs,
    marimo_snapshot_and_pan_js,
    marimo_standard_toolbar_html,
)
from pharmacophore.pharmacophore import Pharmacophore
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdFingerprintGenerator
from rdkit.Chem.Draw import rdMolDraw2D, SimilarityMaps


class Draw:
    def __init__(self, mol: Optional[Chem.Mol] = None, features: Optional[Union[str, dict]] = 'default'):
        self.mol = mol
        self.features = features

    def draw_pharm(
        self,
        mol: Optional[Chem.Mol] = None,
        features: Optional[Union[str, dict]] = None,
        color: Optional[dict] = None,
        savepath: Optional[str] = None,
        show: bool = True,
    ):
        """
        Draw a 2D pharmacophore image.

        :param mol: Optional[Chem.Mol]
            A molecule in ROMol format. Falls back to ``self.mol`` when ``None``.
        :param features: Optional[Union[str, dict]]
            Determines which feature algorithm to use: ``'default'``, ``'rdkit'``, or a custom
            ``{family: [SMARTS, ...]}`` dictionary. Falls back to ``self.features`` when ``None``.
        :param color: Optional[dict]
            Optional mapping of ``{family: color}`` to override or add feature colors (CSS color
            names, hex codes, or RGB tuples). Merged onto default colors without mutating the input
            dictionary.
        :param savepath: Optional[str]
            Set the savepath to save the image.
        :param show: bool
            If ``True`` (default), display the figure with ``plt.show()``, close it to avoid figure
            leaks, and return ``None``. If ``False``, return the open Matplotlib ``Figure`` without
            displaying it.

        :return: Optional[matplotlib.figure.Figure]
            Returns the Matplotlib ``Figure`` when ``show=False``, otherwise ``None``.
        """
        # set instance variables
        if mol is None:
            mol = self.mol
        if mol is None:
            raise ValueError("mol cannot be None.")
        if features is None:
            features = self.features

        if not (features in ("default", "rdkit") or isinstance(features, dict)):
            raise ValueError(
                'Unknown features! Only "default" or "rdkit", or custom features as dict are supported!'
            )

        # validate and merge custom colors without mutating caller dict
        color_palette = resolve_color_palette(FEATURE_COLORS, color)

        # work on a copy. Compute2DCoords replaces the conformer, so operating on the input
        # would strip the caller's molecule of its 3D coordinates
        mol = Chem.Mol(mol)

        # flatten molecule into 2D before calculating features so 0-conformer SMILES mols
        # have a conformer available for feature detection
        # NOTE: do not set rdDepictor.SetPreferCoordGen() here. It is a process-wide RDKit setting,
        # so toggling it inside this method changes the depiction of every later call in the session
        rdDepictor.Compute2DCoords(mol)

        # calculate pharmacophore features
        pharm = Pharmacophore(features=features)
        calc_features = pharm.calc_pharm(mol=mol)

        # highlight_rads is in molecule units, so scale it to the depiction to keep the circles the
        # same size relative to the molecule no matter which depictor produced the coordinates
        highlight_radius = 0.33 * _median_bond_length(mol)

        # dictionaries to highlight atoms and highlight radius
        atom_highlights = defaultdict(list)
        highlight_rads = {}

        # map calculated features to atom highlights using resolved palette (deduplicating RGB per atom)
        for feature in calc_features:
            if feature[0] in color_palette:
                feat_color = color_palette[feature[0]]
                for atom_id in feature[1]:
                    if feat_color not in atom_highlights[atom_id]:
                        atom_highlights[atom_id].append(feat_color)
                    highlight_rads[atom_id] = highlight_radius

        drawer = create_cairo_drawer(800, 800)

        # set drawing options
        # Use black for all elements
        drawer.drawOptions().useBWAtomPalette()
        drawer.SetLineWidth(2)
        drawer.SetFontSize(6.0)
        drawer.drawOptions().continuousHighlight = False
        drawer.drawOptions().splitBonds = False
        drawer.drawOptions().fillHighlights = True

        drawer.DrawMoleculeWithHighlights(
            mol, "", dict(atom_highlights), {}, highlight_rads, {}
        )
        drawer.FinishDrawing()
        png = drawer.GetDrawingText()

        # resolve legend annotations by family key so colors always match highlights
        if isinstance(features, dict):
            circle_annotations = [fam for fam in features.keys() if fam in color_palette]
        elif features == "rdkit":
            rdkit_order = (
                "Donor",
                "Acceptor",
                "Aromatic",
                "Hydrophobe",
                "LumpedHydrophobe",
                "PosIonizable",
                "NegIonizable",
                "ZnBinder",
            )
            detected = {feat[0] for feat in calc_features if feat[0] in color_palette}
            if detected:
                circle_annotations = [fam for fam in rdkit_order if fam in detected]
                for feat in calc_features:
                    fam = feat[0]
                    if fam in color_palette and fam not in circle_annotations:
                        circle_annotations.append(fam)
            else:
                circle_annotations = [fam for fam in rdkit_order if fam in color_palette]
        else:
            circle_annotations = [
                fam for fam in ("Donor", "Acceptor", "Aromatic", "Hydrophobe")
                if fam in color_palette
            ]

        n_items = len(circle_annotations)
        n_rows = max(1, math.ceil(n_items / 4))
        cols = max(1, math.ceil(n_items / n_rows))
        legend_height_ratio = 1.0 + 0.7 * (n_rows - 1)

        # Set figure legend for feature and color type
        fig, (ax, picture) = plt.subplots(
            nrows=2,
            figsize=(4, 4),
            gridspec_kw={"height_ratios": [legend_height_ratio, 5]},
        )

        # draw molecule image
        mol_image = img.imread(io.BytesIO(png), format="png")
        picture.imshow(mol_image)
        picture.axis("off")

        max_label_len = max((len(label) for label in circle_annotations), default=0)
        fontsize = 5 if (max_label_len > 12 or (cols >= 4 and max_label_len > 10)) else 6

        legend_width = 280.0
        row_step = 36.0
        for row_idx in range(n_rows):
            row_start = row_idx * cols
            row_labels = circle_annotations[row_start:row_start + cols]
            if not row_labels:
                continue
            row_len = len(row_labels)
            slot_width = legend_width / cols
            row_x_offset = 0.5 * (cols - row_len) * slot_width
            y_center = (n_rows - 1 - row_idx) * row_step

            for col_idx, annotation in enumerate(row_labels):
                x = row_x_offset + (col_idx + 0.5) * slot_width
                dot_color = color_palette[annotation]
                circle = plt.Circle((x, y_center - 5), 5, color=dot_color)
                ax.add_patch(circle)
                ax.annotate(
                    annotation,
                    (x, y_center + 10),
                    va="center",
                    ha="center",
                    fontsize=fontsize,
                    fontweight="bold",
                )

        # Set axis limits
        ax.set_xlim(0, legend_width)
        ax.set_ylim(-18, (n_rows - 1) * row_step + 22)
        ax.axis("off")

        # Set aspect ratio to equal
        ax.set_aspect("equal", adjustable="box")
        if savepath:
            fig.savefig(f"{savepath}", dpi=300)
        if show:
            plt.show()
            plt.close(fig)
            return None
        return fig

    # support function to draw molecule with atom index
    def atom_number(self, mol: Optional[Chem.Mol] = None, label: str = "atomNote", size: tuple = (300, 300)):
        """
        Draw query molecule with labeled RDKit atom indices.

        :param mol: Optional[Chem.Mol]
            A molecule in ROMol format. Falls back to ``self.mol`` when ``None``.
        :param label: str
            Determines which style to label the molecule. Defaults to ``'atomNote'``.
            Accepts ``'atomNote'``, ``'atomLabel'``, or ``'molAtomMapNumber'``.
        :param size: tuple
            Determine the size of the molecule image to draw.

        :return: PIL.Image.Image
            2D depiction of the molecule with RDKit atom indices labeled.
        """
        if mol is None:
            mol = self.mol
        if mol is None:
            raise ValueError("mol cannot be None.")

        if label not in ("atomNote", "atomLabel", "molAtomMapNumber"):
            raise ValueError("Only 'atomNote', 'atomLabel', and 'molAtomMapNumber' accepted!")

        # Work on a copy so caller's 3D conformer and atom properties are never mutated in place
        mol_copy = Chem.Mol(mol)

        if not mol_copy.GetNumConformers() or mol_copy.GetConformer().Is3D():
            rdDepictor.Compute2DCoords(mol_copy)

        for atom in mol_copy.GetAtoms():
            atom.SetProp(label, str(atom.GetIdx()))

        return Chem.Draw.MolToImage(mol_copy, size=size)

    def similarity_maps(self, refmol: Chem.Mol = None, querymol: Chem.Mol = None, radius: int = 2, nbits: int = 2048,
                        fpType: str = 'bv', cmap: Optional[Union[str, list]] = None, savepath: str = None):
        """
        Generate similarity map between query molecule and reference molecule. Only Morgan fingerprints are used.
        Image must be in png format.

        :param refmol: Optional[Chem.Mol]
            Reference molecule in ROMol format. Falls back to ``self.mol`` when ``None``.
        :param querymol: Chem.Mol
            Query molecule. Must be in ROMol format.
        :param radius: int
            Set the radius for the MorganFingerprint. Default to 2.
        :param nbits: int
            Set the number of bits for the generated fingerprint. Default to 2048.
        :param fpType: str
            Set the fingerprint type. Default to 'bv'. Can only use 'bv' or 'count'.
        :param cmap: Optional[Union[str, list]]
            Set the colormap of figure. Uses matplotlib color scheme:
            https://matplotlib.org/stable/users/explain/colors/colormaps.html
        :param savepath: Optional[str]
            Set image savepath.
        :return: PIL.Image.Image
            Rendered 2D similarity map image.
        """
        # set instance variable
        if refmol is None:
            refmol = self.mol
        if refmol is None:
            raise ValueError("refmol cannot be None.")
        if querymol is None:
            raise ValueError("querymol cannot be None.")

        # check fpType
        if fpType not in ['bv', 'count']:
            raise ValueError("Only 'bv' or 'count' accepted!")

        # convert list into a matplotlib colormap
        if isinstance(cmap, list):
            if len(cmap) != 3:
                raise ValueError("Only three colors are accepted!")
            cmap = LinearSegmentedColormap.from_list("custom_similarity_colors", cmap)

        d = create_cairo_drawer(400, 400)
        fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
        _, maxWeight = SimilarityMaps.GetSimilarityMapForFingerprintGenerator(refMol=refmol, probeMol=querymol,
                                                                              fpg=fpgen, useCounts=(fpType == "count"),
                                                                              draw2d=d, colorMap=cmap)

        # finish drawing
        d.FinishDrawing()
        img_data = d.GetDrawingText()

        # draw image as png file
        bio = io.BytesIO(img_data)
        img = Image.open(bio)

        # if savepath given in params
        if savepath:
            img.save(savepath)

        return img


class View:
    def __init__(
        self,
        mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]] = None,
        pharmacophore: Optional[Union[str, dict, list, tuple]] = "default",
        type: str = "jupyter",
    ):
        """
        Shared functions for the View() class.

        :param mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]]
            A single RDKit molecule or a list/tuple of molecules to render.
        :param pharmacophore: Optional[Union[str, dict, list, tuple]]
            Feature mode (``'default'``, ``'rdkit'``, or custom SMARTS dict) or precomputed
            pharmacophore feature list(s) for rendering.
        :param type: str
            Set the output for Jupyter or Marimo notebooks (case-insensitive). Defaults to ``'jupyter'``.
        """
        if not isinstance(type, str) or type.lower() not in ("jupyter", "marimo"):
            raise ValueError("Only 'jupyter' or 'marimo' accepted!")
        self.type = type.lower()
        self.mol = mol
        self.pharmacophore = pharmacophore

    @staticmethod
    def _is_feature_entry(item: Any) -> bool:
        """Return True if ``item`` matches ``[family, atom_indices, x, y, z, ...]``."""
        return isinstance(item, (list, tuple)) and len(item) >= 5 and isinstance(item[0], str)

    def _normalize_view_inputs(
        self,
        mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]],
        pharmacophore: Optional[Union[str, dict, list, tuple]],
        color: Optional[dict[Any, Any]],
    ) -> tuple[list[Chem.Mol], list[list], dict[Any, Any]]:
        """Normalize molecule, pharmacophore, and color inputs shared by Jupyter and Marimo viewers."""
        resolved_mol = self.mol if mol is None else mol
        if resolved_mol is None:
            raise ValueError("mol cannot be None.")

        if isinstance(resolved_mol, Chem.Mol):
            mols = [resolved_mol]
        elif isinstance(resolved_mol, (list, tuple)):
            mols = list(resolved_mol)
        else:
            raise ValueError("mol must be an RDKit Chem.Mol or a list/tuple of Chem.Mol objects.")

        if not mols:
            raise ValueError("mol cannot be empty.")
        for idx, m in enumerate(mols):
            if m is None:
                raise ValueError(f"mol[{idx}] cannot be None.")
            if not isinstance(m, Chem.Mol):
                raise ValueError(f"Expected RDKit Chem.Mol at mol[{idx}], got {type(m).__name__}.")

        pharma_spec = self.pharmacophore if pharmacophore is None else pharmacophore
        if pharma_spec is None or isinstance(pharma_spec, (str, dict)):
            feat_spec = "default" if pharma_spec is None else pharma_spec
            if not (feat_spec in ("default", "rdkit") or isinstance(feat_spec, dict)):
                raise ValueError(
                    "Only 'default', 'rdkit', or custom features as dictionary are supported!"
                )
            calc = Pharmacophore(features=feat_spec)
            pharma_list = [
                [] if m.GetNumConformers() == 0 else calc.calc_pharm(mol=m)
                for m in mols
            ]
        elif isinstance(pharma_spec, (list, tuple)):
            if len(pharma_spec) == 0:
                if len(mols) == 1:
                    pharma_list = [[]]
                else:
                    raise ValueError(
                        f"pharmacophore length (0) does not match number of molecules ({len(mols)})."
                    )
            elif self._is_feature_entry(pharma_spec[0]):
                pharma_list = [list(pharma_spec) for _ in mols]
            else:
                if len(pharma_spec) != len(mols):
                    raise ValueError(
                        f"pharmacophore length ({len(pharma_spec)}) does not match number of molecules ({len(mols)})."
                    )
                pharma_list = []
                for idx, item in enumerate(pharma_spec):
                    if not isinstance(item, (list, tuple)):
                        raise ValueError(
                            f"Expected a list or tuple of features at pharmacophore[{idx}], got {type(item).__name__}."
                        )
                    pharma_list.append(list(item))
        else:
            raise ValueError(
                "pharmacophore must be 'default', 'rdkit', a feature dict, or a list/tuple of features."
            )

        resolved_colors = resolve_color_palette(INTERACTIVE_COLORS, color, normalize_base=False)

        return mols, pharma_list, resolved_colors

    def view(
        self,
        mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]] = None,
        pharmacophore: Optional[Union[str, dict, list, tuple]] = None,
        color: Optional[dict] = None,
        labels: bool = True,
        window: tuple = (500, 500),
        prefix: str = "pharmacophore",
    ):
        """
        Generate an interactive py3Dmol image in either Jupyter or Marimo Notebook of the molecule and its
        pharmacophores. Accepts a single molecule or a list/tuple of molecules together with precomputed
        features from ``Pharmacophore.calc_pharm()`` or a feature specification (``'default'``, ``'rdkit'``,
        or custom SMARTS dictionary).

        :param mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]]
            A molecule in ROMol format, or a list/tuple of molecules. Falls back to ``self.mol`` when ``None``.
        :param pharmacophore: Optional[Union[str, dict, list, tuple]]
            Precomputed pharmacophore feature list(s) from ``Pharmacophore.calc_pharm()``, or a feature
            mode (``'default'``, ``'rdkit'``, or custom dict). Falls back to ``self.pharmacophore`` when ``None``.
        :param color: Optional[dict]
            A dictionary mapping ``{feature_family: color}`` using hex codes, color names, or RGB tuples.
            Merged onto default colors without mutating the input dictionary.
        :param labels: bool
            Whether to generate labels overlay on the pharmacophore spheres.
        :param window: tuple
            Set the window size of the py3Dmol figure.
        :param prefix: str
            Set the prefix for the saved image. Only works for Marimo notebooks.

        :return:
            An iframe widget in Marimo mode, or ``None`` after displaying the interactive view in Jupyter mode.
        """
        if self.type == "jupyter":
            return self._jupyter(mol, labels, color, pharmacophore, window)
        elif self.type == "marimo":
            return self._marimo(mol, labels, color, pharmacophore, window, prefix)
        else:
            raise ValueError("Only 'jupyter' or 'marimo' accepted!")

    def _jupyter(
        self,
        mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]],
        labels: bool,
        color: Optional[dict[Any, Any]],
        pharmacophore: Optional[Union[str, dict, list, tuple]],
        window: tuple,
    ):
        mols, pharma_list, resolved_colors = self._normalize_view_inputs(mol, pharmacophore, color)

        # set render state for use in _render (without mutating self.pharmacophore)
        self.mols = mols
        self._render_pharmacophores = pharma_list
        self.colors = resolved_colors
        self.labels = labels
        self.window = window

        # skip dropdown when viewing a single molecule
        if len(mols) == 1:
            self._render(0)
            return

        # dropdown menu
        import ipywidgets as widgets
        dropdown = widgets.Dropdown(
            options=[(f"Molecule {i + 1}", i) for i in range(len(mols))],
            value=0,
            description="Select:",
            style={"description_width": "initial"},
        )

        widgets.interact(self._render, index=dropdown)

    def _render(self, index):
        """Function to render molecules and its pharmacophore"""
        mol = self.mols[index]
        mol_block = Chem.MolToMolBlock(mol)

        viewer = py3Dmol.view(width=self.window[0], height=self.window[1])
        viewer.setBackgroundColor("white")
        viewer.addModel(mol_block, "mol")
        viewer.setStyle({"stick": {}})
        viewer.zoomTo()

        pharma_index = self._render_pharmacophores[index]
        # build sphere feature labels
        for feat in _build_view_feature_specs(pharma_index, self.colors):
            if feat["phi0"] is None:
                viewer.addSphere({
                    "center": {"x": feat["x"], "y": feat["y"], "z": feat["z"]},
                    "radius": feat["radius"],
                    "color": feat["color"],
                    "opacity": feat["opacity"],
                })
            else:
                mesh = _build_sphere_wedge_mesh(
                    feat["x"], feat["y"], feat["z"], feat["radius"], feat["phi0"], feat["phi1"]
                )
                viewer.addCustom({
                    **mesh,
                    "color": feat["color"],
                    "opacity": feat["opacity"],
                })

            if self.labels:
                label_spec = {
                    "position": {"x": feat["x"], "y": feat["y"], "z": feat["z"]},
                    "fontSize": 12,
                    "showBackground": True,
                    "backgroundColor": feat["color"],
                    "fontColor": "white",
                }
                if feat["screenOffsetY"] != 0:
                    label_spec["screenOffset"] = {"x": 0, "y": feat["screenOffsetY"]}
                viewer.addLabel(feat["label"], label_spec)

        viewer.show()

    def _marimo(
        self,
        mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]],
        labels: bool,
        color: Optional[dict[Any, Any]],
        pharmacophore: Optional[Union[str, dict, list, tuple]],
        window: tuple,
        prefix,
    ):
        """
        Output Marimo interactive window.
        """
        mo = import_marimo()

        mols, pharma_list, resolved_colors = self._normalize_view_inputs(mol, pharmacophore, color)

        # serialize molecule data
        data = []
        for i, (m, feats) in enumerate(zip(mols, pharma_list)):
            if m.GetNumConformers() == 0:
                warnings.warn(
                    f"Molecule {i + 1} has no conformer. calc_pharm() cannot compute "
                    f"feature centroids without 3D coordinates, so no spheres will be "
                    f"drawn. Embed the molecule first (AllChem.EmbedMolecule).",
                    stacklevel=2,
                )
            elif not feats:
                warnings.warn(f"Molecule {i + 1} has no pharmacophore features.", stacklevel=2)

            data.append({
                "name": f"Molecule {i + 1}",
                "mol": Chem.MolToMolBlock(m),
                "feats": _build_view_feature_specs(feats, resolved_colors),
            })

        width, height = window
        toolbar_html = marimo_standard_toolbar_html(hide_selector=len(data) <= 1)
        controls_js = marimo_snapshot_and_pan_js(
            r'PREFIX + "_" + DATA[+sel.value].name.replace(/\s+/g, "_") + ".png"',
        )

        html = f"""
        {THREEDMOL_SCRIPT_TAG}
        {toolbar_html}
        <div id="viewer" style="width:{width}px;height:{height}px;position:relative"></div>
        <script>
        const DATA = {json_for_script(data)};
        const LABELS = {json_for_script(bool(labels))};
        const PREFIX = {json_for_script(str(prefix))};
        const box = document.getElementById("viewer");
        const sel = document.getElementById("sel");
        DATA.forEach((d, i) => sel.add(new Option(d.name, i)));
        const viewer = $3Dmol.createViewer(box, {{backgroundColor: "white"}});

        {ADD_WEDGE_JS}

        function render(i) {{
          const d = DATA[i];
          viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllLabels();
          viewer.addModel(d.mol, "mol");
          viewer.setStyle({{}}, {{stick: {{}}}});
          d.feats.forEach(f => {{
            const pos = {{x: f.x, y: f.y, z: f.z}};
            if (f.phi0 !== null) {{
              addWedge(viewer, f);
            }} else {{
              viewer.addSphere({{center: pos, radius: f.radius, color: f.color, opacity: f.opacity}});
            }}
            if (LABELS) {{
              const lspec = {{position: pos, fontSize: 12, showBackground: true,
                              backgroundColor: f.color, fontColor: "white"}};
              if (f.screenOffsetY) lspec.screenOffset = {{x: 0, y: f.screenOffsetY}};
              viewer.addLabel(f.label, lspec);
            }}
          }});
          viewer.zoomTo(); viewer.render();
        }}

        {controls_js}
        sel.onchange = e => render(+e.target.value);
        render(0);
        </script>"""

        return mo.iframe(html, height=f"{height + 110}px")


def _median_bond_length(mol: Chem.Mol):
    """
    Support function for the draw_pharm(). This measures the median bond length of a 2D depiction and scales the bonds
    for consistency. This allows for draw_pharm() to be used in a loop without issues to highlight radius sizes.

    :param mol: Chem.Mol
        A molecule in ROMol format, with 2D coordinates already computed.
    :return: float
        Median bond length in molecule units. Falls back to 1.5 for molecules without bonds.
    """
    conf = mol.GetConformer()
    lengths = []
    for bond in mol.GetBonds():
        begin = conf.GetAtomPosition(bond.GetBeginAtomIdx())
        end = conf.GetAtomPosition(bond.GetEndAtomIdx())
        lengths.append(((begin.x - end.x) ** 2 + (begin.y - end.y) ** 2) ** 0.5)

    if not lengths:
        return 1.5

    return statistics.median(lengths)


if __name__ == "__main__":
    import doctest

    doctest.testmod()
