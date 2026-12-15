import io
import math
import os
import re
import pandas as pd
import numpy as np
import py3Dmol
from PIL import Image
from rdkit import Chem, DataStructs
from rdkit.Chem import Draw, rdDepictor, rdFMCS, rdFingerprintGenerator, MACCSkeys
from rdkit.Chem.Crippen import MolLogP
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Avalon import pyAvalonTools
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from typing import Optional, Union

from pharmacophore._utils import (
    import_marimo,
    is_hbond_acceptor_nitrogen,
    json_for_script,
    resolve_pml_output_paths,
)

_CONCENTRATION_UNITS = frozenset({"nM", "uM", "µM", "mM"})


def _cliff_atom_roles(atom: Chem.Atom) -> tuple[bool, bool]:
    """Return (is_donor, is_acceptor) for a heavy cliff atom (handles explicit and implicit hydrogens)."""
    symbol = atom.GetSymbol()
    donor = symbol in ["N", "O", "S"] and atom.GetTotalNumHs(includeNeighbors=True) > 0
    acceptor = (symbol == "O" and atom.GetFormalCharge() <= 0) or (
        symbol == "N" and is_hbond_acceptor_nitrogen(atom)
    )
    return donor, acceptor


def _resolve_name_col(data: pd.DataFrame, name_col: Optional[str] = None) -> Optional[str]:
    """Return the compound-identifier column name in ``data``, or ``None`` if unavailable."""
    if name_col is not None:
        if name_col not in data.columns:
            raise KeyError(f"Column {name_col!r} not found in data (available: {list(data.columns)}).")
        return name_col
    for candidate in ("name", "chembl_id", "mol_name", "compound", "id"):
        if candidate in data.columns:
            return candidate
    return None


class SAR:
    def __init__(self, data: pd.DataFrame, smi_col: str = "smiles", act_col: str = "activity", units: str = "nM",
                 type: str = "jupyter", name_col: Optional[str] = None):
        """
        Shared functions for the SAR() class.
        :param data: pd.DataFrame
            A DataFrame containing the SMILES and activity of each molecule.
        :param smi_col: str
            Column name containing SMILES strings.
        :param act_col: str
            Column name containing the activity values.
        :param units: str
            Units of the activity values. Accepts 'nM', 'uM'/'µM', 'mM', '%', or a higher-is-better scale
            ('pIC50', 'pKi', 'pEC50', 'pKd', 'raw').
        :param type: str
            Set the output for Jupyter or Marimo notebooks. Defaults to Jupyter.
        :param name_col: Optional[str]
            Optional column name containing compound identifiers. Auto-detects 'name', 'chembl_id',
            'mol_name', 'compound', or 'id' when omitted.
        """
        # check type
        if type.lower() not in ("jupyter", "marimo"):
            raise ValueError("Only 'jupyter' or 'marimo' accepted!")
        self.type = type.lower()

        self.atom_difference = None
        self.mols: Optional[list[Chem.Mol]] = None
        self._mcs_mol: Optional[Chem.Mol] = None
        self.sali_df: Optional[pd.DataFrame] = None
        self._sali_metric: Optional[str] = None
        self.smi_col = smi_col
        self.act_col = act_col
        self.units = units
        self.name_col = _resolve_name_col(data, name_col)

        # coerce activity column to float
        if pd.api.types.is_numeric_dtype(data[act_col]):
            data[act_col] = data[act_col].astype(float)
        else:
            data[act_col] = data[act_col].astype(str).str.replace(',', '', regex=False).astype(float)

        # calculate and add pIC50 and append to data
        act_list = data[act_col].tolist()
        pIC = _to_pscale(act_list, units)
        data['pIC50'] = pIC
        self.data = data

    # todo add different fp types?
    def calc_LiPE(self, smi_col: Optional[list] = None, act_col: Optional[list] = None):
        """
        Calculate the Lipophilic Efficiency (LiPE) for a query molecule. The LiPE is calculated as LipE = pIC50 - LogP
        :param smi_col: Optional[list]
            Designate the smiles cols.
        :param act_col: Optional[list]
            Designate the activities cols.
        :return:
        """
        global smi_list
        if smi_col is None:
            smi_col = self.smi_col
        if act_col is None:
            act_col = self.act_col

        data = self.data
        smi_list = data[smi_col].tolist()
        pIC50_list = data['pIC50'].tolist()

        # calculate LogP
        logp = []
        for x in smi_list:
            mol = Chem.MolFromSmiles(x)
            calc_logp = MolLogP(mol)
            logp.append(calc_logp)

        # calculate LiPE
        LiPE = []
        for x, y in zip(pIC50_list, logp):
            calc_LiPE = x - y
            # result = np.round(calc_LiPE, decimals=3)
            # LiPE.append(float(result))
            LiPE.append(calc_LiPE)

        data["LiPE"] = LiPE
        self.data = data

        return self.data

    def get_sali(
        self,
        smi_col: Optional[list] = None,
        bits: int = 1024,
        radius: int = 2,
        type: str = 'morgan',
        assay: str = 'ic50',
    ):
        """
        Calculate the Structure-Activity Landscape Index (SALI) between every pair of molecules.
        :param smi_col: Optional[list]
            Designate the smiles cols.
        :param bits: int
            Fingerprint size in bits. This param is ignored if 'maccs' is used.
        :param radius: int
            Param only used for 'morgan' and 'featmorgan' fingerprints.
        :param type: str
            Available fingerprint type: 'morgan' (default), 'featmorgan', 'rdkit', 'atompair', 'torsion', 'maccs',
            'pattern', 'layered' or 'avalon'.
        :param assay: str
            Assay type used to name the potency columns (e.g. ``'ic50'``, ``'ki'``, ``'ec50'``, ``'kd'``,
            ``'ac50'``, ``'gi50'``, ``'kb'``, or ``'%'``). Defaults to ``'ic50'`` (producing ``pIC50_1`` and
            ``pIC50_2``; when ``SAR`` was initialized with a named potency scale like ``units='pKi'`` or ``'%'``
            and ``assay`` is left at its default, that scale is preserved automatically).
        :return: pd.DataFrame
        """
        if smi_col is None:
            smi_col = self.smi_col

        data = self.data
        smi_list = data[smi_col].tolist()
        pIC50_list = data['pIC50'].tolist()

        # add fp col
        mol_list = [Chem.MolFromSmiles(x) for x in smi_list]
        data['fp'] = [_calculate_fingerprint(x, fp_type=type, radius=radius, fpSize=bits) for x in mol_list]
        fp_list = data['fp'].tolist()

        if self.name_col is not None and self.name_col in data.columns:
            mol_names = [str(v) for v in data[self.name_col].tolist()]
        elif 'name' in data.columns:
            mol_names = [str(v) for v in data['name'].tolist()]
        else:
            mol_names = [f"Mol_{k}" for k in range(len(data))]

        col_prefix, metric = _resolve_assay_metric(assay=assay, units=self.units)

        sal_list = []
        for i, fp in enumerate(data.fp):
            sim_list = DataStructs.BulkTanimotoSimilarity(fp, fp_list)
            for j in range(0, i):
                if pIC50_list[i] >= pIC50_list[j]:
                    hi, lo = i, j
                else:
                    hi, lo = j, i

                delta = abs(pIC50_list[hi] - pIC50_list[lo])
                sim = sim_list[j]
                sal_list.append(
                    [mol_names[hi], mol_names[lo], sim, delta / (1 - sim + 0.001), smi_list[hi], smi_list[lo],
                     pIC50_list[hi], pIC50_list[lo]])

        sal_df = pd.DataFrame(
            sal_list,
            columns=[
                "mol_1",
                "mol_2",
                "tanimoto",
                "SALI",
                "smiles_1",
                "smiles_2",
                f"{col_prefix}_1",
                f"{col_prefix}_2",
            ],
        )
        if not sal_df.empty:
            sal_df = sal_df.sort_values("SALI", ascending=False).reset_index(drop=True)

        self.sali_df = sal_df
        self._sali_metric = metric
        return sal_df

    def highlight_cliffs(self, smi_list: Optional[list] = None, ncols: int = 2, subsize: tuple = (400, 400),
                         legend: Optional[list] = None, highlight_color: Optional[str] = None, radius: float = 0.3,
                         SVG: bool = False, savepath: Optional[str] = None):
        """
        Draw and highlight differing structures in 2D. For each molecule, the Maximum Common Substructure (MCS) is
        identified. Only differing functional groups will be highlighted. Information is pulled from the pd.DataFrame
        given when initializing class SAR().

        :param smi_list: Optional[list]
            Optional list of SMILES strings to depict. Defaults to ``self.data[self.smi_col]``.
        :param ncols: int
            Set the number of columns for drawn molecules.
        :param subsize: tuple
            Set the drawing size for each molecule.
        :param legend: Optional[list]
            Set the legend for each molecule in the grid.
        :param highlight_color: Optional[str]
            Set the color style of the highlights. Names must be found in Matplotlib.
        :param radius: float
            Set the highlight radius.
        :param SVG: bool
            Whether to output image in SVG format. Defaults to False, giving a .png image.
        :param savepath: Optional[str]
            Set the savepath for the image.

        :return:
            RDKit grid image (PIL image or SVG object) with non-MCS substituent atoms highlighted.
        """
        # extract smi and convert to RDKit object
        if smi_list is None:
            smi_col = self.smi_col
            smi_list = self.data[smi_col].tolist()
        mol_list = [Chem.MolFromSmiles(smi) for smi in smi_list]

        # checks
        if len(mol_list) == 0:
            raise ValueError("No valid molecules found from provided SMILES")

        # if only one molecule, handle specially (can't find MCS)
        if len(mol_list) == 1:
            print("Only one molecule provided, no MCS can be calculated.")
            img = Draw.MolsToGridImage(
                mol_list,
                molsPerRow=1,
                subImgSize=(400, 400),
                legends=[f"Molecule {i + 1}" for i in range(len(mol_list))]
            )
            if savepath:
                img.save(savepath)
            return img

        # find mcs and create RDKit object
        mcs = rdFMCS.FindMCS(mol_list)
        mcs_mol = Chem.MolFromSmarts(mcs.smartsString) if mcs.numAtoms > 0 and mcs.smartsString else None
        self._mcs_mol = mcs_mol

        # align mols onto shared MCS template with per-molecule fallback
        ref = Chem.Mol(mol_list[0])
        rdDepictor.Compute2DCoords(ref)
        if mcs_mol is not None and mcs.numAtoms >= 3 and ref.HasSubstructMatch(mcs_mol):
            for mol in mol_list:
                try:
                    rdDepictor.GenerateDepictionMatching2DStructure(mol, ref, refPatt=mcs_mol)
                except Exception:
                    rdDepictor.Compute2DCoords(mol)
        else:
            for mol in mol_list:
                rdDepictor.Compute2DCoords(mol)

        # extract differing atoms outside MCS
        atom_difference = []
        for mol in mol_list:
            match_atoms = set(mol.GetSubstructMatch(mcs_mol)) if mcs_mol is not None else set()
            diff_atoms = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIdx() not in match_atoms]
            atom_difference.append(diff_atoms)

        # save for view
        self.atom_difference = atom_difference

        if legend is None:
            id_col = self.name_col if (self.name_col and self.name_col in self.data.columns) else "name"
            if id_col in self.data.columns:
                legend = [str(v) for v in self.data[id_col].tolist()]
            else:
                raise KeyError("Cannot find 'name' (or configured name_col) column. No legend set!")

        if highlight_color is None:
            highlight_colors = None
        else:
            highlight = _color_to_rgb(highlight_color)
            # give color palette to each mol
            highlight_colors = [{atom_idx: highlight for atom_idx in atom_list} for atom_list in atom_difference]

        # set highlight radius
        opts = Draw.MolDrawOptions()
        opts.highlightRadius = radius

        # draw molecules
        img = Draw.MolsToGridImage(
            mols=mol_list,
            molsPerRow=ncols,
            subImgSize=subsize,
            legends=legend,
            highlightAtomLists=atom_difference,
            highlightAtomColors=highlight_colors,
            drawOptions=opts,
            useSVG=SVG,
        )

        if savepath:
            if SVG:
                with open(savepath, "w") as f:
                    f.write(img.data if hasattr(img, "data") else str(img))
            else:
                if hasattr(img, "save"):
                    img.save(savepath)
                else:
                    with open(savepath, "wb") as f:
                        f.write(img.data)

        return img

    def _diff_indices_for_mol(self, mol: Chem.Mol, mol_idx: Optional[int] = None) -> list[int]:
        """
        Return heavy-atom indices in ``mol`` that fall outside the shared MCS.

        When ``highlight_cliffs()`` has stored ``self._mcs_mol``, matches the MCS directly onto ``mol``
        so differences reflect ``mol``'s own atom ordering (including 3D ``.sdf`` poses with explicit Hs).
        Falls back to per-molecule ``self.atom_difference`` indexing when ``self._mcs_mol`` is not set.
        """
        if self._mcs_mol is not None:
            match_atoms = mol.GetSubstructMatch(self._mcs_mol)
            if not match_atoms and any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
                tagged = Chem.Mol(mol)
                for atom in tagged.GetAtoms():
                    atom.SetIntProp("_sar_full_idx", atom.GetIdx())
                mol_no_h = Chem.RemoveHs(tagged)
                no_h_match = mol_no_h.GetSubstructMatch(self._mcs_mol)
                if no_h_match:
                    match_atoms = tuple(
                        mol_no_h.GetAtomWithIdx(i).GetIntProp("_sar_full_idx")
                        for i in no_h_match
                    )
            if match_atoms:
                match_set = set(match_atoms)
                return [
                    atom.GetIdx()
                    for atom in mol.GetAtoms()
                    if atom.GetAtomicNum() > 1 and atom.GetIdx() not in match_set
                ]

        if self.atom_difference is None:
            raise ValueError(
                "No activity-cliff atom differences found. Call highlight_cliffs() before "
                "view_cliffs() or output_cliffs()."
            )
        if not self.atom_difference:
            return []

        if mol_idx is not None:
            if 0 <= mol_idx < len(self.atom_difference):
                raw = self.atom_difference[mol_idx]
            elif len(self.atom_difference) == 1:
                raw = self.atom_difference[0]
            else:
                raise IndexError(
                    f"mol_idx={mol_idx} out of range for atom_difference of length {len(self.atom_difference)}."
                )
        elif len(self.atom_difference) == 1:
            raw = self.atom_difference[0]
        else:
            raise IndexError(
                "Cannot infer molecule index for atom_difference when multiple entries exist."
            )

        num_atoms = mol.GetNumAtoms()
        return [idx for idx in raw if 0 <= idx < num_atoms]

    def _resolve_mol_names(
        self,
        mol_list: list[Chem.Mol],
        mol_names: Optional[Union[str, list[str], tuple[str, ...]]] = None,
    ) -> list[str]:
        """Resolve molecule names from explicit input, ``_Name``, ``self.data['name']``, or canonical SMILES."""
        if mol_names is not None:
            if isinstance(mol_names, str):
                if len(mol_list) != 1:
                    raise ValueError(
                        f"Expected {len(mol_list)} molecule names in mol_names, got single string {mol_names!r}."
                    )
                return [mol_names]
            if isinstance(mol_names, (list, tuple)):
                if len(mol_names) != len(mol_list):
                    raise ValueError(
                        f"Length of mol_names ({len(mol_names)}) must match number of molecules ({len(mol_list)})."
                    )
                return ["" if n is None else str(n) for n in mol_names]
            raise TypeError("mol_names must be a string or a sequence of strings.")

        id_col = self.name_col if (self.name_col and self.name_col in self.data.columns) else "name"
        has_name_col = id_col in self.data.columns
        smi_to_name: dict[str, str] = {}
        if has_name_col and self.smi_col in self.data.columns:
            for smi_val, name_val in zip(self.data[self.smi_col].tolist(), self.data[id_col].tolist()):
                ref_mol = Chem.MolFromSmiles(str(smi_val)) if smi_val is not None else None
                if ref_mol is not None and pd.notna(name_val):
                    can_smi = Chem.MolToSmiles(ref_mol, canonical=True)
                    name_str = str(name_val).strip()
                    if name_str and can_smi not in smi_to_name:
                        smi_to_name[can_smi] = name_str

        resolved: list[str] = []
        for i, mol in enumerate(mol_list):
            prop_name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
            if prop_name:
                resolved.append(prop_name)
                continue
            if has_name_col and len(mol_list) == len(self.data):
                row_name = self.data[id_col].iloc[i]
                if pd.notna(row_name) and str(row_name).strip():
                    resolved.append(str(row_name).strip())
                    continue
            mol_no_h = Chem.RemoveHs(Chem.Mol(mol))
            can_mol = Chem.MolToSmiles(mol_no_h, canonical=True)
            if can_mol in smi_to_name:
                resolved.append(smi_to_name[can_mol])
                continue
            resolved.append(f"Mol_{i}")
        return resolved

    def output_cliffs(
        self,
        mols: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]] = None,
        savepath: Optional[Union[str, os.PathLike]] = None,
        mol_names: Optional[Union[str, list[str]]] = None,
    ) -> Union[str, list[str]]:
        """
        Output the 3D activity cliffs for one or more molecules as PyMOL ``.pml`` script(s).

        For a single molecule, ``savepath`` may be a ``.pml`` file path or an output directory
        (writing ``<dir>/<mol_name>_cliffs.pml``). For multiple molecules, ``savepath`` must be an
        output directory and writes ``<mol_name>_cliffs.pml`` per molecule with molecule-prefixed
        PyMOL object and group names.
        :param mols: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]]
            Single 3D RDKit ``Chem.Mol``, sequence of ``Chem.Mol`` objects, or ``None`` to use the
            molecules previously passed to ``view_cliffs()``.
        :param savepath: Optional[Union[str, os.PathLike]]
            Required ``.pml`` file path (single molecule) or output directory path (single or multiple molecules).
        :param mol_names: Optional[Union[str, list[str]]]
            Optional molecule name(s) used for ``<mol_name>_cliffs.pml`` filenames and PyMOL object prefixes.
        :return: Union[str, list[str]]
            Written ``.pml`` path for a single molecule, or list of written paths for multiple molecules.
        """
        if mols is None:
            if self.mols is None:
                raise ValueError("No molecules available. Pass mols or call view_cliffs() first.")
            mol_list = list(self.mols)
        elif isinstance(mols, Chem.Mol):
            mol_list = [mols]
        elif isinstance(mols, (list, tuple)):
            if not mols:
                raise ValueError("mols sequence cannot be empty.")
            for idx, m in enumerate(mols):
                if not isinstance(m, Chem.Mol):
                    raise TypeError(f"Expected RDKit Chem.Mol at mols[{idx}], got {type(m).__name__}.")
            mol_list = list(mols)
        else:
            raise TypeError("mols must be an RDKit Chem.Mol, a sequence of Chem.Mol objects, or None.")

        if self._mcs_mol is None and self.atom_difference is None:
            raise ValueError(
                "No activity-cliff atom differences found. Call highlight_cliffs() before output_cliffs()."
            )

        for idx, m in enumerate(mol_list):
            if m.GetNumConformers() == 0:
                raise ValueError(
                    f"Molecule at index {idx} has no 3D conformer. Embed or load 3D coordinates before output_cliffs()."
                )

        names = self._resolve_mol_names(mol_list, mol_names=mol_names)
        out_paths, safe_names = resolve_pml_output_paths(savepath, names, suffix="cliffs")

        is_multi = len(out_paths) > 1
        for idx, (mol, out_path, mol_prefix) in enumerate(zip(mol_list, out_paths, safe_names)):
            diff_indices = self._diff_indices_for_mol(mol, mol_idx=idx)
            _write_single_cliff_pml(
                mol=mol,
                diff_indices=diff_indices,
                mol_prefix=mol_prefix,
                savepath=out_path,
                verbose=not is_multi,
            )

        if is_multi:
            print(f"Number of molecules: {len(out_paths)}")
            print(f"Activity cliff scripts written to {str(savepath).strip()}.")

        return out_paths if is_multi else out_paths[0]

    def view_cliffs(self, mols: Union[Chem.Mol, list[Chem.Mol]] = None, protein_path: Optional[str] = None,
                    window: tuple = (500, 500), prefix: str = "cliffs"):
        """
        View the activity cliffs of molecules in py3Dmol, in either a Jupyter or Marimo notebook. Only atoms not found
        using Maximum Common Substructure (MCS) will be highlighted.
        :param mols: Union[Chem.Mol, list[Chem.Mol]]
            RDKit molecule object for rendering. Should be the same as the smiles given as the pd.DataFrame input when
            initializing SAR.
        :param protein_path: Optional[str]
            Filepath to the target protein structure.
        :param window: tuple
            Set the windows size of the visualization window.
        :param prefix: str
            Set the prefix for the saved image. Only works for Marimo notebooks.
        :return:
        """
        if mols is None:
            raise ValueError(f"No valid RDKit molecules given!")

        self.mols = [mols] if isinstance(mols, Chem.Mol) else mols
        self.window = window
        self.protein_path = protein_path

        if self.type == "jupyter":
            return self._jupyter_cliffs()
        elif self.type == "marimo":
            return self._marimo_cliffs(prefix)
        else:
            raise ValueError("Only 'jupyter' or 'marimo' accepted!")

    def _jupyter_cliffs(self):
        """Output Jupyter interactive window."""
        import ipywidgets as widgets
        dropdown = widgets.Dropdown(
            options=[(f"Molecule {i + 1}", i) for i in range(len(self.mols))],
            value=0,
            description="Select:",
            style={"description_width": "initial"}
        )

        widgets.interact(self._render_cliffs, index=dropdown)

    def _cliff_shapes(self, mol, mol_idx: Optional[int] = None):
        """
        Support function for _render_cliffs and _marimo_cliffs. Computes the highlight spheres and the per-atom sphere
        styles for the atoms of one molecule that fall outside the MCS.
        """
        if mol.GetNumConformers() == 0:
            raise ValueError(
                "Molecule has no 3D conformer. Embed or load 3D coordinates before rendering activity cliffs."
            )

        diff_indices = self._diff_indices_for_mol(mol, mol_idx=mol_idx)

        # track aromatic atoms
        spheres = []
        aromatic_atom_indices = set()
        ring_info = mol.GetRingInfo()
        for ring in ring_info.AtomRings():
            # check if aromatic atom not in MCS
            if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
                if any(idx in diff_indices for idx in ring):
                    # calculate centroid
                    conf = mol.GetConformer()
                    coords = [conf.GetAtomPosition(idx) for idx in ring]
                    centroid = np.mean(coords, axis=0)

                    # add sphere
                    spheres.append({
                        'center': {'x': float(centroid[0]), 'y': float(centroid[1]), 'z': float(centroid[2])},
                        'radius': 0.6,
                        'color': 'gold',
                        'opacity': 1.0
                    })
                    # tag aromatic atoms
                    for idx in ring: aromatic_atom_indices.add(idx)

        # track other atoms
        atoms = []
        for idx in diff_indices:
            atom = mol.GetAtomWithIdx(idx)
            symbol = atom.GetSymbol()
            if symbol == 'H':
                continue

            # tag donor/acceptor
            donor, acceptor = _cliff_atom_roles(atom)

            # set color var
            color = None
            # donor/acceptor colorscheme
            if donor and acceptor:
                color = 'magenta'
            elif donor:
                color = 'blue'
            elif acceptor:
                color = 'red'

            # hydrophobic colorscheme
            elif idx not in aromatic_atom_indices:
                if symbol in ['C', 'F', 'Cl', 'Br', 'I'] and not atom.GetIsAromatic():
                    # only use 'C' if halogens are going to be acceptors
                    # if symbol == 'C':
                    color = '#2ecc71'
                else:
                    color = '#7f8c8d'

            # collect style
            if color:
                atoms.append({
                    'index': idx,
                    'color': color,
                    'opacity': 0.7,
                    'radius': 0.7 if idx in aromatic_atom_indices else 1.0
                })

        return spheres, atoms

    def _render_cliffs(self, index):
        """
        Render molecules with fog effect on differing atoms
        """
        mol = self.mols[index]
        mol_block = Chem.MolToMolBlock(mol)

        viewer = py3Dmol.view(width=self.window[0], height=self.window[1])
        viewer.setBackgroundColor("white")

        # set protein
        if self.protein_path:
            with open(self.protein_path, 'r') as f:
                pdb_data = f.read()
            viewer.addModel(pdb_data, "pdb")
            # protein style
            viewer.setStyle({'model': -1}, {'cartoon': {'color': 'lightgray', 'opacity': 0.6},
                                            'line': {'color': 'lightgray', 'opacity': 0.3}})

        # set ligand once
        viewer.addModel(mol_block, "mol")
        viewer.setStyle({'model': -1}, {'stick': {'radius': 0.15, 'colorscheme': 'grayCarbon'}})

        spheres, atoms = self._cliff_shapes(mol, mol_idx=index)
        for sphere in spheres:
            viewer.addSphere(sphere)

        # apply style
        for atom in atoms:
            viewer.addStyle({'model': -1, 'index': atom['index']}, {
                'sphere': {'color': atom['color'], 'opacity': atom['opacity'], 'radius': atom['radius']}
            })

        viewer.zoomTo({'model': -1})
        viewer.show()

    def _marimo_cliffs(self, prefix):
        """
        Output Marimo interactive window.
        """
        mo = import_marimo()

        # serialize molecule data
        data = []
        for i, mol in enumerate(self.mols):
            spheres, atoms = self._cliff_shapes(mol, mol_idx=i)
            data.append({
                "name": f"Molecule {i + 1}",
                "mol": Chem.MolToMolBlock(mol),
                "pdb": Chem.MolToPDBBlock(mol),
                "spheres": spheres,
                "atoms": atoms,
            })

        protein = None
        if self.protein_path:
            with open(self.protein_path, 'r') as f:
                protein = f.read()

        width, height = self.window

        html = f"""
        <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
        <div style="font:13px sans-serif;display:flex;gap:8px;align-items:center;margin-bottom:8px">
          <select id="sel"></select>
          <select id="scale" title="Export resolution">
            <option value="1">1x</option><option value="2" selected>2x</option><option value="4">4x</option>
          </select>
          <label><input type="checkbox" id="transparent"> transparent</label>
          <span style="display:inline-flex;gap:2px">
            <button data-pan="-20,0">&larr;</button><button data-pan="20,0">&rarr;</button>
            <button data-pan="0,-20">&uarr;</button><button data-pan="0,20">&darr;</button>
            <button id="recenter" title="Recenter">&#8982;</button>
          </span>
          <button id="shot" title="Save PNG" style="display:flex;align-items:center;justify-content:center;
                  width:28px;height:28px;padding:0;cursor:pointer;border:1px solid #ccc;border-radius:4px;background:#fff">
            <svg width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor"
                 stroke-width="2" stroke-linecap="round" stroke-linejoin="round">
              <path d="M19 21H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2h11l5 5v11a2 2 0 0 1-2 2z"/>
              <polyline points="17 21 17 13 7 13 7 21"/><polyline points="7 3 7 8 15 8"/>
            </svg>
          </button>
        </div>
        <div id="viewer" style="width:{width}px;height:{height}px;position:relative"></div>
        <script>
        const DATA = {json_for_script(data)};
        const PROTEIN = {json_for_script(protein)};
        const PREFIX = {json_for_script(str(prefix))};
        const box = document.getElementById("viewer");
        const sel = document.getElementById("sel");
        DATA.forEach((d, i) => sel.add(new Option(d.name, i)));
        const viewer = $3Dmol.createViewer(box, {{backgroundColor: "white"}});

        function render(i) {{
          const d = DATA[i];
          viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllLabels();
          if (PROTEIN) {{
            viewer.addModel(PROTEIN, "pdb");
            viewer.setStyle({{model: -1}}, {{cartoon: {{color: "lightgray", opacity: 0.6}},
                                            line: {{color: "lightgray", opacity: 0.3}}}});
          }}
          viewer.addModel(d.mol, "mol");
          viewer.setStyle({{model: -1}}, {{stick: {{radius: 0.15, colorscheme: "grayCarbon"}}}});
          d.spheres.forEach(s => viewer.addSphere(s));
          d.atoms.forEach(a => viewer.addStyle({{model: -1, index: a.index}},
            {{sphere: {{color: a.color, opacity: a.opacity, radius: a.radius}}}}));
          viewer.zoomTo({{model: -1}});
          viewer.render();
        }}

        function snapshot() {{
          const scale = +document.getElementById("scale").value;
          const transparent = document.getElementById("transparent").checked;
          const w = box.style.width, h = box.style.height;
          if (transparent) viewer.setBackgroundColor(0xffffff, 0);
          if (scale !== 1) {{
            box.style.width = parseInt(w) * scale + "px";
            box.style.height = parseInt(h) * scale + "px";
            viewer.resize();
          }}
          viewer.render();
          const uri = viewer.pngURI();
          if (transparent) viewer.setBackgroundColor("white");
          if (scale !== 1) {{ box.style.width = w; box.style.height = h; viewer.resize(); }}
          viewer.render();
          const a = document.createElement("a");
          a.href = uri;
          a.download = PREFIX + "_" + DATA[+sel.value].name.replace(/\\s+/g, "_") + ".png";
          document.body.appendChild(a); a.click(); a.remove();
        }}

        document.querySelectorAll("[data-pan]").forEach(b => b.onclick = () => {{
          const [dx, dy] = b.dataset.pan.split(",").map(Number);
          viewer.translate(dx, dy, 200);
        }});
        document.getElementById("recenter").onclick = () => viewer.zoomTo();
        sel.onchange = e => render(+e.target.value);
        document.getElementById("shot").onclick = snapshot;
        render(0);
        </script>"""

        return mo.iframe(html, height=f"{height + 110}px")

    def cliff_wheel(
        self,
        mol: Union[int, str] = 0,
        sali_df: Optional[pd.DataFrame] = None,
        top_n: int = 10,
        highlight_diff: bool = True,
        gain_color: str = "#5A9BD0",
        loss_color: str = "#D96B62",
        title: Optional[str] = "Activity Cliff",
        figsize: tuple[float, float] = (8.0, 6.9),
        dpi: int = 300,
        savefig: Optional[Union[str, os.PathLike]] = None,
        show: bool = True,
    ):
        """
        Render a 2D radial activity-cliff neighborhood wheel around a focus compound directly
        from the pairwise SALI table computed by :meth:`get_sali`.
        :param mol: Union[int, str]
            0-based row index or compound name string identifying the central focus molecule.
        :param sali_df: Optional[pd.DataFrame]
            Optional SALI DataFrame returned by :meth:`get_sali`. When omitted, reuses the cached
            result from the most recent :meth:`get_sali` call (running ``get_sali()`` once if needed).
        :param top_n: int
            Maximum number of highest-SALI neighbors shown around the ring. Defaults to 10.
        :param highlight_diff: bool
            Highlight atoms differing from the focus molecule MCS on outer neighbor structures using
            soft tints matching ``gain_color`` (potency gain) and ``loss_color`` (potency loss).
        :param gain_color: str
            Color for potency-gain (``+``) wedges, colorbar end, and matching neighbor atom highlights.
            Accepts any Matplotlib color name or hex code. Defaults to ``'#5A9BD0'`` (steel blue).
        :param loss_color: str
            Color for potency-loss (``−``) wedges, colorbar end, and matching neighbor atom highlights.
            Accepts any Matplotlib color name or hex code. Defaults to ``'#D96B62'`` (coral-crimson).
        :param title: Optional[str]
            Figure title displayed above the wheel. Defaults to ``'Activity Cliff'``. Pass ``None`` or
            ``''`` to omit the title.
        :param figsize: tuple[float, float]
            Matplotlib figure size in inches. Defaults to ``(8.0, 6.9)``.
        :param dpi: int
            Output resolution in dots per inch when saving raster formats. Defaults to 300.
        :param savefig: Optional[Union[str, os.PathLike]]
            Optional file path (``.png``, ``.svg``, etc.) to save the rendered wheel.
        :param show: bool
            Display the figure inline when True; return the Matplotlib ``Figure`` when False.
        :return: Optional[matplotlib.figure.Figure]
            Returns the ``Figure`` when ``show=False``, otherwise ``None``.
        """
        table = sali_df if sali_df is not None else self.sali_df
        if table is None:
            table = self.get_sali()
        if table.empty:
            raise ValueError("SALI table is empty; at least 2 molecules are required for cliff_wheel().")

        # Resolve potency columns (e.g. pKi_1/pKi_2, pIC50_1/pIC50_2, activity_1/activity_2)
        col_1, col_2 = _find_sali_potency_cols(table)
        col_prefix = col_1[:-2]
        matched_metric = _match_assay_metric(col_prefix)
        if matched_metric is not None:
            potency_metric = matched_metric
        elif sali_df is None and self._sali_metric is not None:
            potency_metric = self._sali_metric
        else:
            potency_metric = _infer_potency_metric(self.units, self.act_col, self.data)

        # Resolve focus compound name from integer row index or string name
        id_col = self.name_col if (self.name_col and self.name_col in self.data.columns) else (
            "name" if "name" in self.data.columns else None
        )
        if isinstance(mol, (int, np.integer)):
            idx = int(mol)
            if not (0 <= idx < len(self.data)):
                raise IndexError(f"mol index {idx} out of range for {len(self.data)} molecules.")
            focus_query = str(self.data[id_col].iloc[idx]) if id_col is not None else f"Mol_{idx}"
        elif isinstance(mol, str):
            focus_query = mol
        else:
            raise TypeError("mol must be a 0-based integer index or compound name string.")

        return _render_cliff_wheel_from_sali(
            sali_df=table,
            focus_name=focus_query,
            col_1=col_1,
            col_2=col_2,
            potency_metric=potency_metric,
            top_n=top_n,
            highlight_diff=highlight_diff,
            gain_color=gain_color,
            loss_color=loss_color,
            title=title,
            figsize=figsize,
            dpi=dpi,
            savefig=savefig,
            show=show,
        )


def _resolve_assay_metric(assay: Optional[str], units: str = "nM") -> tuple[str, str]:
    """
    Resolve ``(column_prefix, canonical_metric)`` for :meth:`SAR.get_sali` and :meth:`SAR.cliff_wheel`.

    When ``assay`` is left at its default ``'ic50'`` and ``units`` already names a specific potency
    scale (such as ``'pKi'``, ``'pEC50'``, ``'pKd'``, or ``'%'``), that unit scale is preserved.
    """
    assay_clean = "ic50" if assay is None else str(assay).strip()
    unit_metric = _match_assay_metric(units)

    if assay_clean.lower() in ("ic50", "pic50") and unit_metric is not None and unit_metric != "pIC50":
        metric = unit_metric
    else:
        matched = _match_assay_metric(assay_clean)
        metric = matched if matched is not None else (assay_clean or "pIC50")

    col_prefix = "activity" if metric == "%" else metric
    return col_prefix, metric


def _find_sali_potency_cols(sali_df: pd.DataFrame) -> tuple[str, str]:
    """Identify the ``(<metric>_1, <metric>_2)`` potency columns in a SALI DataFrame."""
    skip = {"mol_1", "smiles_1"}
    cols_set = set(sali_df.columns)
    for col in sali_df.columns:
        if col.endswith("_1") and col not in skip:
            pair = f"{col[:-2]}_2"
            if pair in cols_set:
                return col, pair
    raise KeyError(
        f"Could not find potency columns (e.g. 'pIC50_1'/'pIC50_2' or 'pKi_1'/'pKi_2') in sali_df "
        f"(columns: {list(sali_df.columns)})."
    )


_ASSAY_METRIC_PATTERNS: tuple[tuple[str, str], ...] = (
    (r"p?ic\s*50", "pIC50"),
    (r"p?ec\s*50", "pEC50"),
    (r"p?ac\s*50", "pAC50"),
    (r"p?gi\s*50", "pGI50"),
    (r"(?:^|[^a-z0-9])p?ki(?:$|[^a-z0-9])", "pKi"),
    (r"(?:^|[^a-z0-9])p?kd(?:$|[^a-z0-9])", "pKd"),
    (r"(?:^|[^a-z0-9])p?kb(?:$|[^a-z0-9])", "pKb"),
)


def _match_assay_metric(text: Optional[str]) -> Optional[str]:
    """Match a standard pharmacological potency metric token from a unit, column, or assay label."""
    if text is None:
        return None
    cleaned = str(text).strip().lower()
    if not cleaned:
        return None
    if cleaned in ("%", "pct", "percent"):
        return "%"
    for pattern, canonical in _ASSAY_METRIC_PATTERNS:
        if re.search(pattern, cleaned):
            return canonical
    return None


def _infer_potency_metric(
    units: str,
    act_col: str = "activity",
    data: Optional[pd.DataFrame] = None,
) -> str:
    """Infer the displayed potency metric (e.g. 'pKi', 'pIC50', 'pEC50', 'pKd', '%') from SAR inputs."""
    from_units = _match_assay_metric(units)
    if from_units is not None:
        return from_units

    from_col = _match_assay_metric(act_col)
    if from_col is not None:
        return from_col

    if data is not None:
        for meta_col in ("assay_type", "standard_type", "activity_type"):
            if meta_col in data.columns:
                vals = [v for v in data[meta_col].dropna().astype(str).str.strip().unique().tolist() if v]
                if len(vals) == 1:
                    from_meta = _match_assay_metric(vals[0])
                    if from_meta is not None:
                        return from_meta

    if str(units).strip() in _CONCENTRATION_UNITS:
        return "pIC50"
    return str(act_col).strip() if act_col else "Activity"


def _format_potency_label(metric: str, bold: bool = False) -> str:
    """Format standard potency metrics with publication typography via Matplotlib mathtext."""
    bold_map = {
        "pIC50": r"$\mathbf{pIC}_{\mathbf{50}}$",
        "pEC50": r"$\mathbf{pEC}_{\mathbf{50}}$",
        "pAC50": r"$\mathbf{pAC}_{\mathbf{50}}$",
        "pGI50": r"$\mathbf{pGI}_{\mathbf{50}}$",
        "pKi": r"$\mathbf{p}\mathbfit{K}_{\mathbfit{i}}$",
        "pKd": r"$\mathbf{p}\mathbfit{K}_{\mathbfit{d}}$",
        "pKb": r"$\mathbf{p}\mathbfit{K}_{\mathbfit{b}}$",
        "%": "%",
    }
    regular_map = {
        "pIC50": r"$\mathrm{pIC}_{50}$",
        "pEC50": r"$\mathrm{pEC}_{50}$",
        "pAC50": r"$\mathrm{pAC}_{50}$",
        "pGI50": r"$\mathrm{pGI}_{50}$",
        "pKi": r"$\mathrm{p}\mathit{K}_{\mathit{i}}$",
        "pKd": r"$\mathrm{p}\mathit{K}_{\mathit{d}}$",
        "pKb": r"$\mathrm{p}\mathit{K}_{\mathit{b}}$",
        "%": "%",
    }
    table = bold_map if bold else regular_map
    return table.get(metric, metric)


def _draw_mol_rgba(
    mol: Chem.Mol,
    size: tuple[int, int] = (420, 320),
    highlight_atoms: Optional[list[int]] = None,
    highlight_color: tuple[float, float, float] = (0.65, 0.35, 0.85),
    highlight_radius: float = 0.46,
) -> np.ndarray:
    """Render an RDKit 2D molecule as an RGBA numpy array with a transparent background."""
    drawer = rdMolDraw2D.MolDraw2DCairo(size[0], size[1])
    opts = drawer.drawOptions()
    opts.padding = 0.10
    opts.bondLineWidth = 2.4
    opts.highlightRadius = highlight_radius
    opts.setBackgroundColour((1.0, 1.0, 1.0, 0.0))

    if highlight_atoms:
        atom_colors = {int(idx): highlight_color for idx in highlight_atoms}
        h_bonds = []
        h_set = set(highlight_atoms)
        for bond in mol.GetBonds():
            if bond.GetBeginAtomIdx() in h_set and bond.GetEndAtomIdx() in h_set:
                h_bonds.append(bond.GetIdx())
        bond_colors = {int(b): highlight_color for b in h_bonds}
        drawer.DrawMolecule(
            mol,
            highlightAtoms=list(highlight_atoms),
            highlightAtomColors=atom_colors,
            highlightBonds=h_bonds,
            highlightBondColors=bond_colors,
        )
    else:
        drawer.DrawMolecule(mol)

    drawer.FinishDrawing()
    png_bytes = drawer.GetDrawingText()
    img = Image.open(io.BytesIO(png_bytes)).convert("RGBA")
    arr = np.asarray(img, dtype=np.uint8).copy()
    near_white = (arr[:, :, 0] > 248) & (arr[:, :, 1] > 248) & (arr[:, :, 2] > 248)
    arr[near_white, 3] = 0
    return arr


def _blend_rgb(
    c1: tuple[float, float, float],
    c2: tuple[float, float, float],
    weight_c1: float,
) -> tuple[float, float, float]:
    """Linearly blend two RGB tuples (weight_c1 in [0, 1])."""
    w = float(weight_c1)
    return (
        w * c1[0] + (1.0 - w) * c2[0],
        w * c1[1] + (1.0 - w) * c2[1],
        w * c1[2] + (1.0 - w) * c2[2],
    )


def _mathtext_rc_for_active_font() -> dict:
    """
    Respect global ``plt.rcParams`` font settings and automatically sync Matplotlib mathtext
    (for stylized ``pKi`` / ``pIC50`` labels) when the user selects a custom global font family.
    """
    if plt.rcParams.get("mathtext.fontset") != "dejavusans":
        return {}
    fam = plt.rcParams.get("font.family", ["sans-serif"])
    primary = fam[0] if isinstance(fam, (list, tuple)) and fam else str(fam)
    low = str(primary).strip().lower()
    if low in ("", "sans-serif", "dejavu sans"):
        return {}
    if low in ("serif", "times", "times new roman"):
        return {"mathtext.fontset": "stix"}
    return {
        "mathtext.fontset": "custom",
        "mathtext.rm": primary,
        "mathtext.it": f"{primary}:italic",
        "mathtext.bf": f"{primary}:bold",
        "mathtext.bfit": f"{primary}:italic:bold",
        "mathtext.sf": primary,
        "mathtext.tt": primary,
        "mathtext.cal": primary,
    }


def _render_cliff_wheel_from_sali(
    sali_df: pd.DataFrame,
    focus_name: str,
    col_1: str,
    col_2: str,
    potency_metric: str = "pIC50",
    top_n: int = 10,
    highlight_diff: bool = True,
    gain_color: str = "#5A9BD0",
    loss_color: str = "#D96B62",
    title: Optional[str] = "Activity Cliff",
    figsize: tuple[float, float] = (8.0, 6.9),
    dpi: int = 300,
    savefig: Optional[Union[str, os.PathLike]] = None,
    show: bool = True,
):
    """Render a 2D radial SALI activity-cliff wheel directly from a pairwise ``sali_df``."""
    if top_n < 1:
        raise ValueError("top_n must be >= 1.")

    required = {"mol_1", "mol_2", "tanimoto", "SALI", "smiles_1", "smiles_2", col_1, col_2}
    missing = required - set(sali_df.columns)
    if missing:
        raise KeyError(f"sali_df is missing required columns: {sorted(missing)}")

    m1_series = sali_df["mol_1"].astype(str)
    m2_series = sali_df["mol_2"].astype(str)
    available = list(dict.fromkeys(m1_series.tolist() + m2_series.tolist()))

    # Match focus name (exact, then case-insensitive)
    if focus_name in available:
        resolved_focus = focus_name
    else:
        ci_matches = [nm for nm in available if nm.lower() == focus_name.strip().lower()]
        if not ci_matches:
            raise ValueError(f"Focus compound {focus_name!r} not found in sali_df. Available: {available}")
        resolved_focus = ci_matches[0]

    mask1 = m1_series == resolved_focus
    mask2 = m2_series == resolved_focus
    sub = sali_df[mask1 | mask2]
    if sub.empty:
        raise ValueError(f"No neighbor pairs found for focus compound {resolved_focus!r} in sali_df.")

    focus_smi: Optional[str] = None
    focus_act: Optional[float] = None
    neighbors = []
    for _, row in sub.iterrows():
        if str(row["mol_1"]) == resolved_focus:
            f_smi, f_act = str(row["smiles_1"]), float(row[col_1])
            n_name, n_smi, n_act = str(row["mol_2"]), str(row["smiles_2"]), float(row[col_2])
        else:
            f_smi, f_act = str(row["smiles_2"]), float(row[col_2])
            n_name, n_smi, n_act = str(row["mol_1"]), str(row["smiles_1"]), float(row[col_1])

        if focus_smi is None:
            focus_smi = f_smi
            focus_act = f_act

        sim = float(row["tanimoto"])
        sali_mag = abs(float(row["SALI"]))
        delta = n_act - f_act
        if abs(delta) <= 1e-12:
            signed_sali = 0.0
        else:
            signed_sali = sali_mag if delta > 0 else -sali_mag
        neighbors.append((sali_mag, signed_sali, delta, sim, n_name, n_smi))

    neighbors.sort(key=lambda item: item[0], reverse=True)
    selected = neighbors[: min(int(top_n), len(neighbors))]
    k = len(selected)

    focus_raw = Chem.MolFromSmiles(focus_smi)
    if focus_raw is None:
        raise ValueError(f"Could not parse SMILES for focus compound {resolved_focus!r}: {focus_smi!r}")
    focus_mol = Chem.RemoveHs(focus_raw)
    rdDepictor.Compute2DCoords(focus_mol)

    try:
        gain_rgb = mcolors.to_rgb(gain_color)
    except ValueError as exc:
        raise ValueError(f"Invalid gain_color={gain_color!r}: must be a valid Matplotlib color.") from exc
    try:
        loss_rgb = mcolors.to_rgb(loss_color)
    except ValueError as exc:
        raise ValueError(f"Invalid loss_color={loss_color!r}: must be a valid Matplotlib color.") from exc

    center_rgb = mcolors.to_rgb("#F8FAFC")
    white_rgb = (1.0, 1.0, 1.0)
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "cliff_div",
        [
            loss_rgb,
            _blend_rgb(loss_rgb, center_rgb, 0.62),
            _blend_rgb(loss_rgb, center_rgb, 0.28),
            center_rgb,
            _blend_rgb(gain_rgb, center_rgb, 0.28),
            _blend_rgb(gain_rgb, center_rgb, 0.62),
            gain_rgb,
        ],
    )
    gain_hl_rgb = _blend_rgb(gain_rgb, white_rgb, 0.62)
    loss_hl_rgb = _blend_rgb(loss_rgb, white_rgb, 0.62)
    neutral_hl_rgb = (0.80, 0.84, 0.88)

    def _label_rgb(rgb: tuple[float, float, float]) -> tuple[float, float, float]:
        lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
        return tuple(c * 0.75 for c in rgb) if lum > 0.45 else rgb

    gain_lbl_rgb = _label_rgb(gain_rgb)
    loss_lbl_rgb = _label_rgb(loss_rgb)
    max_abs = max((abs(item[1]) for item in selected), default=1.0)
    if max_abs < 1e-6:
        max_abs = 1.0
    norm = mcolors.TwoSlopeNorm(vmin=-max_abs, vcenter=0.0, vmax=max_abs)

    metric = potency_metric
    data_w, data_h = 3.68, 3.64  # xlim [-1.84, 1.84], ylim [-1.90, 1.74]
    ax_w_in = 0.79 * float(figsize[0])
    ax_h_in = 0.88 * float(figsize[1])
    in_per_data = min(ax_w_in / data_w, ax_h_in / data_h)
    scale = min(ax_w_in / 9.085, ax_h_in / 8.80)

    with plt.rc_context(_mathtext_rc_for_active_font()):
        fig = plt.figure(figsize=figsize, dpi=150, facecolor="white")
        ax = fig.add_axes([0.02, 0.03, 0.79, 0.88])
        ax.set_aspect("equal")
        ax.set_xlim(-1.84, 1.84)
        ax.set_ylim(-1.90, 1.74)
        ax.axis("off")

        center_bg = mpatches.Circle((0.0, 0.0), 0.46, facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=1.5 * scale, zorder=2)
        ax.add_patch(center_bg)
        focus_rgba = _draw_mol_rgba(focus_mol, size=(420, 320))
        focus_box = AnnotationBbox(
            OffsetImage(focus_rgba, zoom=0.40 * scale),
            (0.0, 0.07),
            frameon=False,
            zorder=4,
        )
        ax.add_artist(focus_box)

        if metric == "%":
            focus_sub = f"{focus_act:.4g}%"
        else:
            focus_sub = f"{_format_potency_label(metric, bold=True)} = {focus_act:.2f}"
        ax.text(
            0.0,
            -0.31,
            f"{resolved_focus}\n{focus_sub}",
            ha="center",
            va="center",
            fontsize=max(4.0, 8.6 * scale),
            fontweight="bold",
            color="#0F172A",
            zorder=5,
        )

        r_in = 0.49
        r_out = 0.96
        r_mol = 1.42
        span_deg = 360.0 / k
        gap_deg = min(2.0, span_deg * 0.07)
        mol_zoom = (0.35 if k <= 8 else (0.33 if k <= 10 else 0.27)) * scale
        data_per_px = (mol_zoom / 72.0) / max(in_per_data, 1e-6)

        for idx_pos, (_, signed_disp, delta, sim, nbr_name, nbr_smi) in enumerate(selected):
            center_deg = 90.0 - idx_pos * span_deg
            t1 = center_deg - 0.5 * span_deg + 0.5 * gap_deg
            t2 = center_deg + 0.5 * span_deg - 0.5 * gap_deg
            rgba = cmap(norm(signed_disp))
            wedge = mpatches.Wedge(
                (0.0, 0.0),
                r_out,
                t1,
                t2,
                width=(r_out - r_in),
                facecolor=rgba,
                edgecolor="#FFFFFF",
                linewidth=max(0.8, 1.6 * scale),
                zorder=3,
            )
            ax.add_patch(wedge)

            theta = math.radians(center_deg)
            tx = 0.5 * (r_in + r_out) * math.cos(theta)
            ty = 0.5 * (r_in + r_out) * math.sin(theta)
            lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
            txt_color = "#FFFFFF" if lum < 0.35 else "#0F172A"
            short_name = nbr_name if len(nbr_name) <= 14 else nbr_name[:12] + "…"
            sign_str = "+" if delta >= 0 else ""
            wedge_lbl = f"{short_name}\nΔ: {sign_str}{delta:.2f}\nS: {sim:.2f}"
            ax.text(
                tx,
                ty,
                wedge_lbl,
                ha="center",
                va="center",
                fontsize=max(3.0, (7.0 if k <= 10 else 6.2) * scale),
                fontweight="bold",
                color=txt_color,
                zorder=5,
            )

            nbr_raw = Chem.MolFromSmiles(nbr_smi)
            if nbr_raw is None:
                raise ValueError(f"Could not parse SMILES for neighbor compound {nbr_name!r}: {nbr_smi!r}")
            nbr_mol = Chem.RemoveHs(nbr_raw)
            diff_atoms: list[int] = []
            try:
                mcs = rdFMCS.FindMCS([focus_mol, nbr_mol])
                if mcs.numAtoms >= 3:
                    mcs_q = Chem.MolFromSmarts(mcs.smartsString)
                    focus_match = focus_mol.GetSubstructMatch(mcs_q)
                    nbr_match = nbr_mol.GetSubstructMatch(mcs_q)
                    if focus_match and nbr_match:
                        rdDepictor.GenerateDepictionMatching2DStructure(nbr_mol, focus_mol, refPatt=mcs_q)
                        if highlight_diff:
                            mset = set(nbr_match)
                            diff_atoms = [a.GetIdx() for a in nbr_mol.GetAtoms() if a.GetIdx() not in mset]
                    else:
                        rdDepictor.Compute2DCoords(nbr_mol)
                else:
                    rdDepictor.Compute2DCoords(nbr_mol)
            except Exception:
                rdDepictor.Compute2DCoords(nbr_mol)

            if delta > 1e-12:
                hl_rgb = gain_hl_rgb
            elif delta < -1e-12:
                hl_rgb = loss_hl_rgb
            else:
                hl_rgb = neutral_hl_rgb
            nbr_rgba = _draw_mol_rgba(
                nbr_mol,
                size=(420, 320),
                highlight_atoms=diff_atoms if highlight_diff else None,
                highlight_color=hl_rgb,
            )

            # Position each outer molecule with guaranteed clearance for a uniform dashed connector
            cos_t, sin_t = math.cos(theta), math.sin(theta)
            r_start = r_out + 0.025
            r_dash_end = r_out + 0.135
            min_inner_r = r_dash_end + 0.065  # 0.065 data-unit breathing gap past dash tip
            r_mol_eff = r_mol
            ink_y, ink_x = np.nonzero(nbr_rgba[:, :, 3] > 20)
            if len(ink_x) > 0:
                img_h, img_w = nbr_rgba.shape[:2]
                dx = (ink_x - 0.5 * img_w) * data_per_px
                dy = (0.5 * img_h - ink_y) * data_per_px
                d_perp = np.abs(-dx * sin_t + dy * cos_t)
                inward_proj = -(dx * cos_t + dy * sin_t)
                near_ray = d_perp <= 0.12
                inward_reach = float(inward_proj[near_ray].max()) if np.any(near_ray) else float(inward_proj.max())
                r_mol_eff = max(r_mol, min_inner_r + max(0.0, inward_reach))

            mx = r_mol_eff * cos_t
            my = r_mol_eff * sin_t
            ax.plot(
                [r_start * cos_t, r_dash_end * cos_t],
                [r_start * sin_t, r_dash_end * sin_t],
                color="#94A3B8",
                lw=max(0.7, 1.1 * scale),
                ls="--",
                zorder=2,
            )

            nbr_box = AnnotationBbox(
                OffsetImage(nbr_rgba, zoom=mol_zoom),
                (mx, my),
                frameon=False,
                zorder=4,
            )
            ax.add_artist(nbr_box)

        cax = fig.add_axes([0.85, 0.22, 0.025, 0.54])
        sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
        sm.set_array([])
        cbar = fig.colorbar(sm, cax=cax)
        cbar.ax.tick_params(labelsize=max(6.0, 10.0 * scale))
        cax.text(0.5, 1.04, "Potency Gain (+)", transform=cax.transAxes, ha="center", va="bottom",
                 fontsize=max(6.0, 10.0 * scale), fontweight="bold", color=gain_lbl_rgb)
        cax.text(0.5, -0.04, "Potency Loss (−)", transform=cax.transAxes, ha="center", va="top",
                 fontsize=max(6.0, 10.0 * scale), fontweight="bold", color=loss_lbl_rgb)

        if title:
            ax.set_title(
                str(title),
                fontsize=max(8.5, 15.8 * scale),
                fontweight="bold",
                pad=max(6.0, 12.0 * scale),
                color="#0F172A",
            )

        if metric == "%":
            delta_desc = "Change in % Activity"
        else:
            delta_desc = f"Change in {_format_potency_label(metric, bold=False)}"
        ax.text(
            0.0,
            -1.78,
            f"Δ = {delta_desc}   •   S = Similarity Score",
            ha="center",
            va="top",
            fontsize=max(5.5, 10.2 * scale),
            color="#475569",
        )

        if savefig is not None:
            save_str = os.fspath(savefig)
            parent = os.path.dirname(save_str)
            if parent:
                os.makedirs(parent, exist_ok=True)
            fig.savefig(save_str, dpi=dpi, bbox_inches="tight", facecolor="white")

        if show:
            plt.show()
            return None
        return fig


def _write_single_cliff_pml(
    mol: Chem.Mol,
    diff_indices: list[int],
    mol_prefix: str,
    savepath: str,
    verbose: bool = True,
) -> None:
    """Write a PyMOL ``.pml`` script highlighting one molecule's non-MCS activity-cliff features."""
    with open(savepath, "w") as f:
        f.write("# Drag-and-drop PyMOL script generated by pharmacophore-toolkit (SAR)\n")
        f.write("set auto_zoom, off\n\n")

        f.write("set_color Hydrophob, [46, 204, 113]\n")
        f.write("set_color HDonor, [33, 150, 243]\n")
        f.write("set_color HAcceptor, [244, 67, 54]\n")
        f.write("set_color DualH, [255, 0, 255]\n")
        f.write("set_color Aromatic, [255, 235, 59]\n\n")

        conf = mol.GetConformer()
        aromatic_atom_indices = set()
        group_members: list[str] = []
        ring_info = mol.GetRingInfo()
        for x, ring in enumerate(ring_info.AtomRings()):
            if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
                if any(idx in diff_indices for idx in ring):
                    coords = [conf.GetAtomPosition(idx) for idx in ring]
                    centroid = np.mean(coords, axis=0)

                    obj_name = f"{mol_prefix}_Aromatic_{x}"
                    f.write(
                        f"pseudoatom {obj_name}, pos=[{centroid[0]:.3f}, {centroid[1]:.3f}, {centroid[2]:.3f}]\n"
                    )
                    f.write(f"show spheres, {obj_name}\n")
                    f.write(f"hide nonbonded, {obj_name}\n")
                    f.write(f"set sphere_scale, 0.5, {obj_name}\n")
                    f.write(f"color Aromatic, {obj_name}\n")
                    f.write(f"set sphere_transparency, 0.0, {obj_name}\n\n")
                    group_members.append(obj_name)

                    for idx in ring:
                        aromatic_atom_indices.add(idx)

        for idx in diff_indices:
            atom = mol.GetAtomWithIdx(idx)
            symbol = atom.GetSymbol()
            if symbol == 'H':
                continue
            pos = conf.GetAtomPosition(idx)

            donor, acceptor = _cliff_atom_roles(atom)

            color = None
            label = ""
            if donor and acceptor:
                color, label = "DualH", "Dual"
            elif donor:
                color, label = "HDonor", "Donor"
            elif acceptor:
                color, label = "HAcceptor", "Acceptor"
            elif idx not in aromatic_atom_indices and symbol in ['C', 'F', 'Cl', 'Br', 'I']:
                color, label = "Hydrophob", "Hydrophobic"

            if color:
                obj_name = f"{mol_prefix}_Pin_{label}_{idx}"
                f.write(f"pseudoatom {obj_name}, pos=[{pos.x:.3f}, {pos.y:.3f}, {pos.z:.3f}]\n")
                f.write(f"show spheres, {obj_name}\n")
                f.write(f"color {color}, {obj_name}\n")
                f.write(f"set sphere_transparency, 0.3, {obj_name}\n")
                scale = 0.7 if idx in aromatic_atom_indices else 1.0
                f.write(f"set sphere_scale, {scale}, {obj_name}\n\n")
                group_members.append(obj_name)

        group_name = f"{mol_prefix}_cliffs"
        if group_members:
            f.write(f"group {group_name}, {' '.join(group_members)}\n")
        f.write("set auto_zoom, on\n")
        if group_members:
            f.write(f"zoom {group_name}\n")
        else:
            f.write("zoom all\n")

    if verbose:
        print(f"Activity cliff script written to {savepath}.")


def _to_pscale(activity: Optional[list], units: str = "nM"):
    """
    Convert activity values to a higher-is-better numeric potency scale.

    Molar concentration units (``'nM'``, ``'uM'``/``'µM'``, ``'mM'``) are converted via
    ``-log10(c_M)``. Higher-is-better scales (``'%'``, ``'pIC50'``, ``'pKi'``, ``'pEC50'``,
    ``'pKd'``, ``'raw'``) are returned as floats directly.
    """
    if units is None or not isinstance(units, str):
        raise ValueError(f"Invalid units={units!r}.")
    unit_clean = units.strip()
    unit_lower = unit_clean.lower()

    if unit_clean in ("nM", "uM", "µM", "mM"):
        arr = np.asarray(activity, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise ValueError("Error! Input Activity must be finite numbers!")
        if np.any(arr <= 0):
            raise ValueError("Error! Input Activity must be greater than 0!")
        offset = {"nM": 9.0, "uM": 6.0, "µM": 6.0, "mM": 3.0}[unit_clean]
        return [float(offset - np.log10(v)) for v in arr]

    if unit_lower in ("%", "pct", "percent", "pic50", "pki", "pec50", "pkd", "pac50", "pgi50", "pkb", "raw"):
        arr = np.asarray(activity, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise ValueError("Error! Input Activity must be finite numbers!")
        return [float(v) for v in arr]

    raise ValueError(
        f"Unsupported units={units!r}. Expected 'nM', 'uM'/'µM', 'mM', '%', "
        "'pIC50', 'pKi', 'pEC50', 'pKd', 'pAC50', 'pGI50', 'pKb', or 'raw'."
    )


def _calculate_fingerprint(mol, fp_type='morgan', radius=2, fpSize=1024):
    """
    Calculates a bit-vector fingerprint using one of RDKit's algorithms.
    :param mol: Chem.Mol
        RDKit Mol object.
    :param fp_type: str
        One of 'morgan' (ECFP), 'featmorgan' (FCFP), 'rdkit', 'atompair', 'torsion', 'maccs', 'pattern',
        'layered' or 'avalon'.
    :param radius: int
        Only used for Morgan and FeatMorgan types.
    :param fpSize: int
        Size of the bit vector. Parma is ignored if 'maccs' is used.
    :return: ExplicitBitVect
    """
    fingerprints = {
        'morgan': lambda: rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=fpSize).GetFingerprint(mol),
        'featmorgan': lambda: rdFingerprintGenerator.GetMorganGenerator(
            radius=radius, fpSize=fpSize,
            atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()).GetFingerprint(mol),
        'rdkit': lambda: rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=fpSize).GetFingerprint(mol),
        'atompair': lambda: rdFingerprintGenerator.GetAtomPairGenerator(fpSize=fpSize).GetFingerprint(mol),
        'torsion': lambda: rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=fpSize).GetFingerprint(mol),
        'maccs': lambda: MACCSkeys.GenMACCSKeys(mol),
        'pattern': lambda: Chem.PatternFingerprint(mol, fpSize=fpSize),
        'layered': lambda: Chem.LayeredFingerprint(mol, fpSize=fpSize),
        'avalon': lambda: pyAvalonTools.GetAvalonFP(mol, nBits=fpSize),
    }

    if fp_type.lower() not in fingerprints:
        raise ValueError(f"Unknown fingerprint type: {fp_type}. Choose from {list(fingerprints)}")
    return fingerprints[fp_type.lower()]()


def _color_to_rgb(color_input):
    """Support function to convert Matplotlib colors to RGB for RDKit highlighting"""
    try:
        return mcolors.to_rgb(color_input)
    except ValueError:
        return f"Error: '{color_input}' is not a recognized color name or hex code."


if __name__ == "__main__":
    import doctest

    doctest.testmod()
