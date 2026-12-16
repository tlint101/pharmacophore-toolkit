"""
Protein–Ligand Interactions (PLI): receptor/ligand loading, 3D contact detection,
PyMOL .pml generation, structure-based pharmacophores, and protein-ligand interaction 2D diagrams.
"""

from collections.abc import Iterable, Sequence
import io
import itertools
import math
import os
import re
from typing import Optional, Union
import contourpy
from matplotlib.colors import BoundaryNorm, ListedColormap
import matplotlib.patches as patches
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
import numpy as np
import pandas as pd
from PIL import Image
import py3Dmol
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point2D, Point3D
from tqdm import tqdm

from pharmacophore.constants import (
    AMINO_ACID_ALIASES,
    BACKBONE_ATOMS,
    DEFAULT_HBOND_ACCEPTOR_ANGLE,
    DEFAULT_HBOND_H_DIST,
    DEFAULT_HBOND_HEAVY_ANGLE,
    DEFAULT_PLI_CUTOFFS,
    FEATURE_COLORS,
    HYDROPHOBIC_RESIDUES,
    INTERACTIVE_COLORS,
    METAL_ATOMIC_NUMS,
    METAL_RESIDUES,
    PLI_CIRCLE_COLORS,
    PLI_COLORS,
    PLI_RESIDUE_COLORS,
    PML_COLORS,
    PROLIG_COLORS,
    PROLIG_DEFAULT_INTERACTIONS,
    PROLIG_INTERACTION_ORDER,
    PROTEIN_AROMATIC_RESIDUES,
    PROTEIN_AROMATIC_RING_ATOMS,
    PROTEIN_NEG_ATOMS,
    PROTEIN_POS_ATOMS,
    RESIDUE_PROPERTY_GROUPS,
    STANDARD_AMINO_ACIDS,
    WATER_RESIDUES,
)
from pharmacophore._utils import (
    coincident_feature_wedges,
    color_convert,
    create_cairo_drawer,
    extract_mol_name,
    format_pymol_split_spheres_block,
    import_marimo,
    is_hbond_acceptor_nitrogen,
    json_for_script,
    pymol_resi_expr,
    resolve_color_palette,
    resolve_mol_index,
    resolve_pml_output_paths,
    rgb_to_hex as _rgb_to_hex,
    sanitize_pymol_name,
    strip_hs_with_index_map,
)
from pharmacophore._view3d import (
    ADD_WEDGE_JS,
    THREEDMOL_SCRIPT_TAG,
    build_sphere_wedge_mesh,
    build_view_feature_specs,
    marimo_snapshot_and_pan_js,
    marimo_standard_toolbar_html,
)

_POS_CHARGED_N_QUERY = Chem.MolFromSmarts(
    "[#7;+;!$([#7+]([O-]));!$([#7+]=[#7-]);!$([#7+]#[#7]);!$([#7+]#[#6-])]"
)
_POS_AMINE_QUERY = Chem.MolFromSmarts(
    "[$([NX3;+0;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NS=O);!$(NP=O);!$(NC#N);!$(NN=O);!$(Na)])]"
)
_NEG_ACID_O_QUERY = Chem.MolFromSmarts(
    "[$([OX1-,OX2H1][CX3,SX4,PX4]=O),$([OX1]=[CX3,SX4,PX4][OX1-,OX2H1])]"
)

_SUMMARY_COLUMNS = [
    "residue_name",
    "residue_number",
    "insertion_code",
    "chain",
    "is_backbone",
    "interaction_type",
    "ligand_atom_indices",
    "protein_atom_name",
    "distance",
]

_DETAILED_COLUMNS = _SUMMARY_COLUMNS + [
    "angle",
    "ligand_coords",
    "protein_coords",
]

_DETECT_CUTOFF_KEYS = (
    "hbond_dist",
    "hbond_angle",
    "hydrophobic_dist",
    "ionic_dist",
    "pi_stacking_dist",
    "pi_face_dist",
    "pi_face_angle",
    "pi_edge_angle",
    "cation_pi_dist",
    "cation_pi_angle",
    "metal_dist",
    "clash_dist",
)
_DETECT_DEFAULTS: dict[str, Union[bool, float]] = {
    "include_hbonds": True,
    "include_hydrophobic": True,
    "include_aromatic": True,
    "include_ionic": True,
    "include_metal": True,
    "include_clashes": False,
    "detailed": False,
    **{k: DEFAULT_PLI_CUTOFFS[k] for k in _DETECT_CUTOFF_KEYS},
}
_DETECT_BOOL_KEYS = frozenset(
    {
        "include_hbonds",
        "include_hydrophobic",
        "include_aromatic",
        "include_ionic",
        "include_metal",
        "include_clashes",
        "detailed",
    }
)


def _detect_cache_key_for(**detect_kwargs) -> tuple:
    """Build a normalized cache key for ``PLI._detect()`` options, rejecting unknown kwargs."""
    unknown = [k for k in detect_kwargs if k not in _DETECT_DEFAULTS]
    if unknown:
        raise TypeError(f"_detect() got an unexpected keyword argument {unknown[0]!r}")
    return tuple(
        bool(detect_kwargs.get(k, default))
        if k in _DETECT_BOOL_KEYS
        else float(detect_kwargs.get(k, default))
        for k, default in _DETECT_DEFAULTS.items()
    )

#: Default Matplotlib ``(width, height)`` figure size in inches shared by ``PLI.draw()`` styles.
DEFAULT_PLI_FIGSIZE = (7.5, 6.0)
_PLI_MAX_RENDER_SCALE = 4.0
_PLI_MAX_CANVAS_DIM = 6000


class PLI:
    def __init__(
        self,
        protein: str,
        ligand: Union[str, os.PathLike, Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]],
        pocket_cutoff: float = 6.0,
        keep_waters: bool = False,
        keep_metals: bool = True,
        add_hs: bool = False,
    ):
        """
        Initialize a Protein–Ligand Interaction (PLI) analyzer from a receptor. A protein structure (.pdb) and the ligand
        file (.sdf) should be given. The protein structure is not modified. If waters are included, they are removed.
        Metals are kept by default and non-protein molecules (solvents or additional co-crystallized ligands) are
        ignored. For ligands, any existing hydrogens, charges, and 3D coordinates are kept. No hydrogens are added
        unless specified using ``add_hs``.

        :param protein: str
            File path to the receptor structure in ``.pdb`` format.
        :param ligand: Union[str, os.PathLike, Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]
            File path to a single- or multi-molecule 3D ligand ``.sdf`` file, an in-memory RDKit ``Chem.Mol``, or
            a non-empty sequence of 3D ``Chem.Mol`` objects. All loaded ligands are stored and scored by default in
            ``to_df()`` and ``plot_barcode()``.
        :param pocket_cutoff: float
            Heavy-atom distance cutoff in Ångströms used to define the binding pocket. Defaults to ``6.0``.
        :param keep_waters: bool
            Whether to keep crystallographic waters in the binding pocket. Defaults to ``False``.
        :param keep_metals: bool
            Whether to keep metal ions in the binding pocket. Defaults to ``True``.
        :param add_hs: bool
            If ``True``, adds 3D hydrogens to both protein and ligand with RDKit. Defaults to ``False``. Note that
            running ``add_hs=True`` on crystal PDBs lacking formal charges can neutralize ionizable sidechains
            (e.g., ``ASP``/``GLU``/``LYS``) or add spurious hydrogens to uncharged metal ions (e.g., ``MG`` → ``MgH2``);
            prefer pre-protonated receptors when exact protonation states are required.
        """
        if (
            isinstance(pocket_cutoff, bool)
            or not isinstance(pocket_cutoff, (int, float))
            or not math.isfinite(float(pocket_cutoff))
            or float(pocket_cutoff) <= 0
        ):
            raise ValueError(f"pocket_cutoff must be a positive finite number, got {pocket_cutoff!r}.")

        self.protein_pdb = str(protein)
        self.ligand_source = ligand
        self.pocket_cutoff = float(pocket_cutoff)
        self.keep_waters = bool(keep_waters)
        self.keep_metals = bool(keep_metals)
        self.add_hs = bool(add_hs)

        self.protein = _load_protein(self.protein_pdb, add_hs=self.add_hs)
        self._receptor_index = self._index_receptor_residues()

        loaded_mols = _load_ligands(ligand, add_hs=self.add_hs)
        single_ligand = len(loaded_mols) == 1
        entries: list[dict] = []
        for idx, mol_full in enumerate(loaded_mols):
            mol_no_h, f2h, h2f = _build_heavy_atom_map(mol_full)
            pocket_res = self._extract_pocket_residues(
                mol_no_h, validate_alignment=single_ligand
            )
            entries.append(
                {
                    "name": extract_mol_name(mol_full, fallback=f"Mol_{idx}"),
                    "ligand": mol_full,
                    "ligand_no_h": mol_no_h,
                    "full_to_heavy_idx": f2h,
                    "heavy_to_full_idx": h2f,
                    "pocket_residues": pocket_res,
                    "lig_feats": None,
                    "detect_cache": {},
                    "last_detect_key": None,
                    "last_records": [],
                    "last_df": None,
                    "features_list": None,
                }
            )

        if not single_ligand and not any(e["pocket_residues"] for e in entries):
            self._extract_pocket_residues(entries[0]["ligand_no_h"], validate_alignment=True)

        self._ligand_entries = entries
        self.ligands = [e["ligand"] for e in entries]
        self.mol_names = [e["name"] for e in entries]
        self._active_idx = -1
        self._select_ligand(0)

    def _resolve_ligand_index(self, mol: Union[int, str] = 0) -> int:
        """Resolve a 0-based index or molecule name into a validated ligand entry index."""
        return resolve_mol_index(
            mol,
            self.mol_names,
            allow_negative=True,
            not_found_exc=KeyError,
            label="Ligand",
        )

    def _select_ligand(self, mol: Union[int, str] = 0) -> int:
        """Bind active single-ligand attributes and restore per-ligand cached contact state."""
        idx = self._resolve_ligand_index(mol)
        if idx != self._active_idx:
            entry = self._ligand_entries[idx]
            self.ligand = entry["ligand"]
            self.ligand_no_h = entry["ligand_no_h"]
            self.full_to_heavy_idx = entry["full_to_heavy_idx"]
            self.heavy_to_full_idx = entry["heavy_to_full_idx"]
            self.pocket_residues = entry["pocket_residues"]
            self._active_idx = idx
            self._interaction_records = entry["last_records"]
            self.interactions_df = entry["last_df"]
            self._detect_cache_key: Optional[tuple] = entry["last_detect_key"]
            self.features_list = entry["features_list"]
        return idx

    def _index_receptor_residues(self) -> dict:
        """
        Parse and cache receptor residue metadata and heavy-atom 3D coordinates once per PLI instance.
        :return: dict
            Dictionary with 'residue_atoms', 'kept_heavy_atom_indices', 'kept_heavy_res_keys',
            and 'prot_heavy_coords'.
        """
        prot_positions = self.protein.GetConformer().GetPositions()
        residue_atoms: dict[tuple[str, int, str, str], dict] = {}
        kept_heavy_atom_indices: list[int] = []
        kept_heavy_res_keys: list[tuple[str, int, str, str]] = []

        for atom in self.protein.GetAtoms():
            info = atom.GetPDBResidueInfo()
            if info is None:
                continue

            raw_res_name = info.GetResidueName().strip().upper()
            res_num = int(info.GetResidueNumber())
            ins_code = info.GetInsertionCode().strip()
            chain_id = info.GetChainId().strip()
            is_het = bool(info.GetIsHeteroAtom())

            is_water = raw_res_name in WATER_RESIDUES
            is_metal = raw_res_name in METAL_RESIDUES
            is_amino_acid = (raw_res_name in STANDARD_AMINO_ACIDS) or (not is_het and not is_water and not is_metal)

            if is_water:
                if not self.keep_waters:
                    continue
            elif is_metal:
                if not self.keep_metals:
                    continue
            elif not is_amino_acid:
                continue

            res_key = (chain_id, res_num, ins_code, raw_res_name)
            if res_key not in residue_atoms:
                canonical_name = AMINO_ACID_ALIASES.get(raw_res_name, raw_res_name)
                residue_atoms[res_key] = {
                    "chain": chain_id,
                    "residue_number": res_num,
                    "insertion_code": ins_code,
                    "residue_name": canonical_name,
                    "pdb_residue_name": raw_res_name,
                    "is_water": is_water,
                    "is_metal": is_metal,
                    "atom_indices": [],
                    "heavy_atom_indices": [],
                }

            idx = atom.GetIdx()
            residue_atoms[res_key]["atom_indices"].append(idx)
            if atom.GetAtomicNum() > 1:
                residue_atoms[res_key]["heavy_atom_indices"].append(idx)
                kept_heavy_atom_indices.append(idx)
                kept_heavy_res_keys.append(res_key)

        if not kept_heavy_atom_indices:
            raise ValueError(
                f"No valid receptor heavy atoms found in {self.protein_pdb} after filtering."
            )

        # Precompute receptor aromatic rings (indices, centroid, unit normal) once per receptor
        heavy_idx_to_res_key = dict(zip(kept_heavy_atom_indices, kept_heavy_res_keys))
        aromatic_rings: dict[
            tuple[str, int, str, str], list[tuple[tuple[int, ...], np.ndarray, np.ndarray]]
        ] = {}
        seen_rings: dict[tuple[str, int, str, str], set[frozenset[int]]] = {}

        for ring in self.protein.GetRingInfo().AtomRings():
            if len(ring) not in (5, 6):
                continue
            first_rk = heavy_idx_to_res_key.get(ring[0])
            if first_rk is None:
                continue
            if residue_atoms[first_rk]["residue_name"] not in PROTEIN_AROMATIC_RESIDUES:
                continue
            if not all(heavy_idx_to_res_key.get(i) == first_rk for i in ring[1:]):
                continue
            fset = frozenset(ring)
            res_seen = seen_rings.setdefault(first_rk, set())
            if fset in res_seen:
                continue
            res_seen.add(fset)
            coords = prot_positions[list(ring)]
            aromatic_rings.setdefault(first_rk, []).append(
                (tuple(ring), coords.mean(axis=0), _ring_normal(coords))
            )

        # Fallback by standard PDB atom names when sanitization/bond order skipped a ring
        for res_key, res_entry in residue_atoms.items():
            ring_name_sets = PROTEIN_AROMATIC_RING_ATOMS.get(res_entry["residue_name"])
            if not ring_name_sets:
                continue
            name_to_idx = {
                self.protein.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip().upper(): i
                for i in res_entry["heavy_atom_indices"]
            }
            res_seen = seen_rings.setdefault(res_key, set())
            for ring_names in ring_name_sets:
                if all(n in name_to_idx for n in ring_names):
                    ring = tuple(name_to_idx[n] for n in ring_names)
                    fset = frozenset(ring)
                    if fset not in res_seen:
                        res_seen.add(fset)
                        coords = prot_positions[list(ring)]
                        aromatic_rings.setdefault(res_key, []).append(
                            (ring, coords.mean(axis=0), _ring_normal(coords))
                        )

        return {
            "residue_atoms": residue_atoms,
            "kept_heavy_atom_indices": kept_heavy_atom_indices,
            "kept_heavy_res_keys": kept_heavy_res_keys,
            "prot_heavy_coords": prot_positions[kept_heavy_atom_indices],
            "aromatic_rings": aromatic_rings,
        }

    @staticmethod
    def _chunked_min_sq_dists(
        prot_coords: np.ndarray,
        lig_coords: np.ndarray,
        chunk_size: int = 1024,
    ) -> np.ndarray:
        """Compute per-protein-atom minimum squared distance to ``lig_coords`` in memory-bounded chunks."""
        n_prot = len(prot_coords)
        out = np.empty(n_prot, dtype=float)
        for start in range(0, n_prot, chunk_size):
            end = min(start + chunk_size, n_prot)
            diff = prot_coords[start:end, None, :] - lig_coords[None, :, :]
            out[start:end] = np.sum(diff * diff, axis=-1).min(axis=1)
        return out

    def _extract_pocket_residues(
        self,
        lig_no_h: Optional[Chem.Mol] = None,
        validate_alignment: bool = True,
    ) -> list[dict]:
        """
        Validate 3D coordinate alignment against a heavy-atom ligand and collect all cached receptor residues
        within self.pocket_cutoff Å.

        :param lig_no_h: Optional[Chem.Mol]
            Heavy-atom ligand molecule. Defaults to self.ligand_no_h.
        :param validate_alignment: bool
            If True (default), raise ValueError when no receptor atom is within pocket_cutoff Å.
        :return: list[dict]
            Ordered list of pocket residue metadata dictionaries.
        """
        target_lig = self.ligand_no_h if lig_no_h is None else lig_no_h
        lig_heavy_coords = target_lig.GetConformer().GetPositions()
        if len(lig_heavy_coords) == 0:
            raise ValueError("Ligand contains no heavy atoms.")

        idx_cache = self._receptor_index
        prot_heavy_coords = idx_cache["prot_heavy_coords"]
        kept_res_keys = idx_cache["kept_heavy_res_keys"]
        cutoff = self.pocket_cutoff

        # Pure-NumPy AABB pre-filter + chunked squared distances (avoids dense N_prot x N_lig x 3 allocation)
        pad = cutoff + 1e-9
        lig_min = lig_heavy_coords.min(axis=0) - pad
        lig_max = lig_heavy_coords.max(axis=0) + pad
        cand_indices = np.flatnonzero(
            np.all((prot_heavy_coords >= lig_min) & (prot_heavy_coords <= lig_max), axis=1)
        )

        res_min_dist: dict[tuple[str, int, str, str], float] = {}
        if len(cand_indices) > 0:
            cand_dists = np.sqrt(
                self._chunked_min_sq_dists(prot_heavy_coords[cand_indices], lig_heavy_coords)
            )
            hit_local = np.flatnonzero(cand_dists <= cutoff)
            for loc_i in hit_local:
                res_key = kept_res_keys[int(cand_indices[int(loc_i)])]
                d_val = float(cand_dists[int(loc_i)])
                if res_key not in res_min_dist or d_val < res_min_dist[res_key]:
                    res_min_dist[res_key] = d_val

        if not res_min_dist:
            if not validate_alignment:
                return []
            all_min_d2 = self._chunked_min_sq_dists(prot_heavy_coords, lig_heavy_coords)
            overall_min_dist = float(math.sqrt(float(all_min_d2.min())))
            raise ValueError(
                f"No receptor atoms found within {cutoff:.1f} Å of the ligand "
                f"(closest heavy-atom distance: {overall_min_dist:.2f} Å). Ensure the protein .pdb "
                f"and ligand .sdf share the same 3D binding-site coordinate frame."
            )

        residue_atoms = idx_cache["residue_atoms"]
        pocket_list = []
        for res_key in sorted(res_min_dist.keys(), key=lambda k: (k[0], k[1], k[2], k[3])):
            entry = dict(residue_atoms[res_key])
            entry["min_distance"] = round(res_min_dist[res_key], 3)
            pocket_list.append(entry)

        return pocket_list

    def _get_pocket_residues(
        self,
        mol: Optional[Union[int, str]] = None,
        *,
        include_waters: bool = True,
    ) -> list[dict]:
        """
        Return shallow-copied pocket residue metadata dictionaries for one ligand or the deduplicated
        union across all loaded ligands.

        :param mol: Optional[Union[int, str]]
            0-based index or molecule name specifying a single ligand, or ``None`` (default) for the
            deduplicated union across all loaded ligands.
        :param include_waters: bool
            Whether to include crystallographic water entries. Defaults to ``True``.
        :return: list[dict]
            Shallow copies of pocket residue metadata dictionaries in deterministic order.
        """
        if mol is not None:
            entry = self._ligand_entries[self._resolve_ligand_index(mol)]
            return [
                dict(r)
                for r in entry["pocket_residues"]
                if include_waters or not r["is_water"]
            ]

        unique: dict[tuple[str, int, str, str], dict] = {}
        for entry in self._ligand_entries:
            for r in entry["pocket_residues"]:
                if not include_waters and r["is_water"]:
                    continue
                rk = _residue_key(r)
                existing = unique.get(rk)
                if existing is None:
                    unique[rk] = dict(r)
                elif r["min_distance"] < existing["min_distance"]:
                    existing["min_distance"] = r["min_distance"]

        return sorted(
            unique.values(),
            key=lambda r: (
                r["chain"],
                r["residue_number"],
                r["insertion_code"],
                r["residue_name"],
                r["pdb_residue_name"],
            ),
        )

    def _format_residue_tags(
        self,
        residues: Sequence[dict],
        *,
        show_chain: Union[bool, str] = True,
    ) -> list[str]:
        """
        Format uppercase table residue header tags aligned 1-to-1 with ``residues``.

        :param residues: Sequence[dict]
            Pocket residue metadata dictionaries (as returned by ``_get_pocket_residues()``).
        :param show_chain: Union[bool, str]
            Whether to append chain IDs (``True``, ``False``, or ``'auto'``). Defaults to ``True``.
        :return: list[str]
            Formatted residue tags matching ``PLI.to_df()`` column suffixes.
        """
        return _format_table_residue_tags(residues, show_chain=show_chain)

    def pocket_summary(self, mol: Union[int, str] = 0) -> pd.DataFrame:
        """
        Return a summary DataFrame of all receptor residues within pocket_cutoff of the selected ligand.

        :param mol: Union[int, str]
            0-based index or molecule name specifying which loaded ligand to summarize. Defaults to ``0``.
        :return: pd.DataFrame
            Columns: residue_name, pdb_residue_name, residue_number, insertion_code, chain, min_distance,
            num_heavy_atoms, is_water, is_metal.
        """
        entry = self._ligand_entries[self._resolve_ligand_index(mol)]
        rows = [
            {
                "residue_name": r["residue_name"],
                "pdb_residue_name": r["pdb_residue_name"],
                "residue_number": r["residue_number"],
                "insertion_code": r["insertion_code"],
                "chain": r["chain"],
                "min_distance": r["min_distance"],
                "num_heavy_atoms": len(r["heavy_atom_indices"]),
                "is_water": r["is_water"],
                "is_metal": r["is_metal"],
            }
            for r in entry["pocket_residues"]
        ]
        return pd.DataFrame(
            rows,
            columns=[
                "residue_name",
                "pdb_residue_name",
                "residue_number",
                "insertion_code",
                "chain",
                "min_distance",
                "num_heavy_atoms",
                "is_water",
                "is_metal",
            ],
        )

    def _detect(
        self,
        include_hbonds: bool = True,
        include_hydrophobic: bool = True,
        include_aromatic: bool = True,
        include_ionic: bool = True,
        include_metal: bool = True,
        include_clashes: bool = False,
        detailed: bool = False,
        hbond_dist: float = DEFAULT_PLI_CUTOFFS["hbond_dist"],
        hbond_angle: float = DEFAULT_PLI_CUTOFFS["hbond_angle"],
        hydrophobic_dist: float = DEFAULT_PLI_CUTOFFS["hydrophobic_dist"],
        ionic_dist: float = DEFAULT_PLI_CUTOFFS["ionic_dist"],
        pi_stacking_dist: float = DEFAULT_PLI_CUTOFFS["pi_stacking_dist"],
        pi_face_dist: float = DEFAULT_PLI_CUTOFFS["pi_face_dist"],
        pi_face_angle: float = DEFAULT_PLI_CUTOFFS["pi_face_angle"],
        pi_edge_angle: float = DEFAULT_PLI_CUTOFFS["pi_edge_angle"],
        cation_pi_dist: float = DEFAULT_PLI_CUTOFFS["cation_pi_dist"],
        cation_pi_angle: float = DEFAULT_PLI_CUTOFFS["cation_pi_angle"],
        metal_dist: float = DEFAULT_PLI_CUTOFFS["metal_dist"],
        clash_dist: float = DEFAULT_PLI_CUTOFFS["clash_dist"],
    ) -> pd.DataFrame:
        """
        Detect 3D protein–ligand interactions within the extracted binding pocket.

        :param include_hbonds: bool
            Detect hydrogen bonds (HBond_Donor / HBond_Acceptor from the ligand's perspective).
        :param include_hydrophobic: bool
            Detect hydrophobic contacts grouped per contacting residue (excluding residues with specific
            polar/aromatic contacts).
        :param include_aromatic: bool
            Detect aromatic pi-pi stacking and cation-pi interactions.
        :param include_ionic: bool
            Detect electrostatic salt bridges / ionic interactions.
        :param include_metal: bool
            Detect metal coordination interactions within ``metal_dist`` Å. Defaults to ``True``.
        :param include_clashes: bool
            Detect non-H-bonding, non-metal-coordinating heavy-atom steric clashes below ``clash_dist`` Å.
        :param detailed: bool
            If True, also include angle, ligand_coords, and protein_coords.
        :param hbond_dist: float
            Maximum heavy-atom donor–acceptor distance (Å) for hydrogen bonds.
        :param hbond_angle: float
            Minimum D-H...A angle (degrees) when explicit donor hydrogens are present.
        :param hydrophobic_dist: float
            Maximum heavy-atom distance (Å) for hydrophobic contacts.
        :param ionic_dist: float
            Maximum heavy-atom distance (Å) for salt bridges / ionic interactions.
        :param pi_stacking_dist: float
            Maximum ring-centroid distance (Å) for aromatic pi-pi stacking (edge-to-face).
        :param pi_face_dist: float
            Maximum ring-centroid distance (Å) for face-to-face pi-pi stacking. Defaults to 4.4.
        :param pi_face_angle: float
            Maximum inter-plane angle (degrees) for face-to-face pi-pi stacking. Defaults to 30.0.
        :param pi_edge_angle: float
            Minimum inter-plane angle (degrees) for edge-to-face pi-pi stacking. Defaults to 60.0.
        :param cation_pi_dist: float
            Maximum distance (Å) between a cation and an aromatic ring centroid for cation-pi contacts.
        :param cation_pi_angle: float
            Maximum angle (degrees) between the aromatic ring normal and the centroid-to-cation vector.
            Defaults to 30.0.
        :param metal_dist: float
            Maximum distance (Å) between a metal ion and a coordinating N/O/S/anionic atom. Defaults to 2.8.
        :param clash_dist: float
            Distance threshold (Å) below which non-H-bonding, non-metal-coordinating heavy-atom contacts count as
            steric clashes.

        :return: pd.DataFrame
            Detected interactions sorted by chain, residue number, and interaction type.
        """
        entry = self._ligand_entries[self._active_idx]
        active_types: set[str] = set()
        if include_hbonds:
            active_types.update(("HBDonor", "HBAcceptor"))
        if include_ionic:
            active_types.update(("Cationic", "Anionic"))
        if include_metal:
            active_types.update(("MetalAcceptor", "MetalDonor"))
        if include_aromatic:
            active_types.update(("PiStacking", "CationPi", "PiCation"))
        if include_hydrophobic:
            active_types.add("Hydrophobic")
        if include_clashes:
            active_types.add("Clash")

        cutoffs = {
            **DEFAULT_PLI_CUTOFFS,
            "hbond_dist": float(hbond_dist),
            "hbond_angle": float(hbond_angle),
            "hydrophobic_dist": float(hydrophobic_dist),
            "ionic_dist": float(ionic_dist),
            "pi_stacking_dist": float(pi_stacking_dist),
            "pi_face_dist": float(pi_face_dist),
            "pi_face_angle": float(pi_face_angle),
            "pi_edge_angle": float(pi_edge_angle),
            "cation_pi_dist": float(cation_pi_dist),
            "cation_pi_angle": float(cation_pi_angle),
            "metal_dist": float(metal_dist),
            "clash_dist": float(clash_dist),
        }

        rows = self._detect_raw_contacts(
            entry=entry,
            active_types=active_types,
            cutoffs=cutoffs,
            mode="records",
            exclude_specific_hydro=True,
        )

        columns = _DETAILED_COLUMNS if detailed else _SUMMARY_COLUMNS
        df = pd.DataFrame(rows, columns=columns)
        cache_key = _detect_cache_key_for(
            include_hbonds=include_hbonds,
            include_hydrophobic=include_hydrophobic,
            include_aromatic=include_aromatic,
            include_ionic=include_ionic,
            include_metal=include_metal,
            include_clashes=include_clashes,
            detailed=detailed,
            hbond_dist=hbond_dist,
            hbond_angle=hbond_angle,
            hydrophobic_dist=hydrophobic_dist,
            ionic_dist=ionic_dist,
            pi_stacking_dist=pi_stacking_dist,
            pi_face_dist=pi_face_dist,
            pi_face_angle=pi_face_angle,
            pi_edge_angle=pi_edge_angle,
            cation_pi_dist=cation_pi_dist,
            cation_pi_angle=cation_pi_angle,
            metal_dist=metal_dist,
            clash_dist=clash_dist,
        )
        entry["detect_cache"][cache_key] = (rows, df)
        entry["last_records"] = rows
        entry["last_df"] = df
        entry["last_detect_key"] = cache_key
        self._interaction_records = rows
        self.interactions_df = df
        self._detect_cache_key = cache_key
        return df

    def _ensure_detected(self, **detect_kwargs) -> pd.DataFrame:
        """Return cached detection result for the active ligand, computing only on cache miss."""
        key = _detect_cache_key_for(**detect_kwargs)
        entry = self._ligand_entries[self._active_idx]
        cached = entry["detect_cache"].get(key)
        if cached is not None:
            rows, df = cached
            self._interaction_records = rows
            self.interactions_df = df
            self._detect_cache_key = key
            entry["last_records"] = rows
            entry["last_df"] = df
            entry["last_detect_key"] = key
            return df
        return self._detect(**detect_kwargs)

    def to_df(
        self,
        mol_names: Optional[list[str]] = None,
        interactions: Union[str, list[str]] = "default",
        count: bool = True,
        show_chain: Union[bool, str] = "auto",
        drop_empty: bool = True,
        show_progress: bool = False,
        **cutoffs,
    ) -> pd.DataFrame:
        """
        Generate a protein–ligand interaction count table across all loaded ligands.

        :param mol_names: Optional[list[str]]
            Optional display names corresponding to each loaded ligand row. When None, uses each molecule's
            ``_Name`` property or falls back to ``'Mol_0'``, ``'Mol_1'``, ...
        :param interactions: Union[str, list[str]]
            Interaction types to compute: 'default' (HBDonor, HBAcceptor, PiStacking, Hydrophobic, VdWContact),
            'all' (all supported classes with PiStacking combined), or an explicit list of interaction
            names from PROLIG_INTERACTION_ORDER (e.g., ['HBDonor', 'HBAcceptor', 'FaceToFace', 'EdgeToFace']).
        :param count: bool
            If True (default), count unique contacting ligand atoms or rings per residue. If False, return
            binary 0/1 interaction presence.
        :param show_chain: Union[bool, str]
            Whether to append chain IDs to residue column headers ('auto' appends chains only when multiple
            chains appear in the pocket; True always appends; False omits).
        :param drop_empty: bool
            If True (default), omit interaction columns whose count is 0 across all rows.
        :param show_progress: bool
            If True, display a progress bar while calculating interactions across loaded ligands. Defaults to False.
        :param cutoffs: dict
            Optional geometric cutoff overrides: hbond_dist (3.5), hbond_angle (120.0), xbond_dist (3.5),
            xbond_donor_angle (120.0), xbond_acceptor_angle (90.0), hydrophobic_dist (4.0), ionic_dist (5.0),
            pi_stacking_dist (5.5), pi_face_dist (4.4), pi_face_angle (30.0), pi_edge_angle (60.0),
            cation_pi_dist (6.0), cation_pi_angle (30.0), metal_dist (2.8), vdw_tolerance (0.0),
            clash_dist (2.2).
        :return: pd.DataFrame
            DataFrame with 'name', 'smiles', and grouped <Interaction>_<RES><NUM> integer count columns.
        """
        if not isinstance(count, bool):
            raise TypeError(
                f"count must be a bool (True for ligand-atom counts, False for binary 0/1), got {count!r}."
            )

        if not isinstance(show_progress, bool):
            raise TypeError(f"show_progress must be a bool, got {show_progress!r}.")

        _resolve_show_chain(show_chain, ())

        if isinstance(interactions, str):
            preset = interactions.strip().lower()
            if preset == "default":
                active = list(PROLIG_DEFAULT_INTERACTIONS)
            elif preset == "all":
                active = [
                    name
                    for name in PROLIG_INTERACTION_ORDER
                    if name not in ("FaceToFace", "EdgeToFace")
                ]
            else:
                raise ValueError(
                    f"Unknown interactions preset {interactions!r}. Use 'default', 'all', or a list from "
                    f"{list(PROLIG_INTERACTION_ORDER)}."
                )
        else:
            req = list(interactions)
            unknown = [name for name in req if name not in PROLIG_INTERACTION_ORDER]
            if unknown:
                raise ValueError(
                    f"Unknown interaction type(s): {unknown}. Supported: {list(PROLIG_INTERACTION_ORDER)}."
                )
            req_set = set(req)
            active = [name for name in PROLIG_INTERACTION_ORDER if name in req_set]

        unknown_cutoffs = sorted(set(cutoffs.keys()) - set(DEFAULT_PLI_CUTOFFS.keys()))
        if unknown_cutoffs:
            raise ValueError(
                f"Unknown cutoff argument(s): {unknown_cutoffs}. Supported: {sorted(DEFAULT_PLI_CUTOFFS.keys())}."
            )
        resolved_cutoffs = dict(DEFAULT_PLI_CUTOFFS)
        for key, val in cutoffs.items():
            resolved_cutoffs[key] = float(val)

        if mol_names is not None:
            names_list = [str(n) for n in mol_names]
            if len(names_list) != len(self._ligand_entries):
                raise ValueError(
                    f"Length of mol_names ({len(names_list)}) must match number of ligands ({len(self._ligand_entries)})."
                )
        else:
            names_list = list(self.mol_names)

        per_mol_hits: list[dict[tuple[str, tuple], set]] = []
        per_mol_meta: list[tuple[str, str]] = []
        res_meta: dict[tuple, dict] = {}
        active_pairs: set[tuple[str, tuple]] = set()

        ligand_iter = zip(names_list, self._ligand_entries)
        if show_progress:
            ligand_iter = tqdm(
                ligand_iter,
                total=len(self._ligand_entries),
                desc="Calculating Interactions",
            )

        active_set = set(active)
        for mol_name, entry in ligand_iter:
            mol_no_h = entry["ligand_no_h"]
            pocket_res = entry["pocket_residues"]
            smiles = Chem.MolToSmiles(mol_no_h)
            per_mol_meta.append((mol_name, smiles))
            for r in pocket_res:
                res_meta.setdefault(_residue_key(r), r)
            raw_hits = self._detect_raw_contacts(
                entry=entry,
                active_types=active_set,
                cutoffs=resolved_cutoffs,
                mode="counts",
                exclude_specific_hydro=False,
            )
            non_empty_hits = {k: v for k, v in raw_hits.items() if v}
            per_mol_hits.append(non_empty_hits)
            active_pairs.update(non_empty_hits.keys())

        if drop_empty:
            pairs_to_emit = active_pairs
            chain_pool = {rk for _, rk in active_pairs}
        else:
            pairs_to_emit = {
                (itype, rk)
                for itype in active
                for rk in res_meta
            }
            chain_pool = set(res_meta.keys())

        pool_keys = sorted(
            chain_pool,
            key=lambda rk: (
                res_meta[rk]["residue_number"],
                res_meta[rk]["insertion_code"],
                res_meta[rk]["chain"],
                res_meta[rk]["residue_name"],
                res_meta[rk]["pdb_residue_name"],
            ),
        )
        pool_tags = self._format_residue_tags(
            [res_meta[rk] for rk in pool_keys],
            show_chain=show_chain,
        )
        rk_to_tag = dict(zip(pool_keys, pool_tags))

        order_idx = {name: i for i, name in enumerate(PROLIG_INTERACTION_ORDER)}
        sorted_pairs = sorted(
            pairs_to_emit,
            key=lambda item: (
                order_idx[item[0]],
                res_meta[item[1]]["residue_number"],
                res_meta[item[1]]["insertion_code"],
                res_meta[item[1]]["chain"],
                res_meta[item[1]]["residue_name"],
            ),
        )

        col_names: list[str] = []
        pair_to_col: dict[tuple[str, tuple], str] = {}
        seen_cols: set[str] = set()
        for itype, rk in sorted_pairs:
            col = f"{itype}_{rk_to_tag[rk]}"
            pair_to_col[(itype, rk)] = col
            if col not in seen_cols:
                seen_cols.add(col)
                col_names.append(col)

        records = []
        for (mol_name, smiles), hits in zip(per_mol_meta, per_mol_hits):
            row: dict[str, Union[str, int]] = {"name": mol_name, "smiles": smiles}
            for col in col_names:
                row[col] = 0
            col_units: dict[str, set] = {}
            for pair, units in hits.items():
                col = pair_to_col.get(pair)
                if col is not None and units:
                    if not count:
                        row[col] = 1
                    else:
                        col_units.setdefault(col, set()).update(units)
            if count:
                for col, units in col_units.items():
                    row[col] = len(units)
            records.append(row)

        df = pd.DataFrame(records, columns=["name", "smiles", *col_names])
        for col in col_names:
            df[col] = df[col].astype(int)
        return df

    def plot_barcode(
        self,
        data: Optional[pd.DataFrame] = None,
        group_by: str = "interaction",
        show_counts: bool = False,
        legend: bool = True,
        color: Optional[dict] = None,
        xlabel: Optional[str] = None,
        dpi: int = 300,
        show: bool = True,
        savefig: Optional[str] = None,
        figsize: Optional[tuple[float, float]] = None,
        **to_df_kwargs,
    ):
        """
        Render a categorical protein–ligand interaction fingerprint barcode plot using Matplotlib.

        :param data: Optional[pd.DataFrame]
            Optional interaction count DataFrame produced by PLI.to_df(). When None (default), computed internally
            via ``self.to_df(**to_df_kwargs)``.
        :param group_by: str
            How Y-axis rows are grouped: 'interaction' (default, matches PLI.to_df() column order grouped by
            PROLIG_INTERACTION_ORDER with dividers between interaction types) or 'residue' (stacks interactions
            by residue in sequence order with dividers between residues).
        :param show_counts: bool
            If True, overlay integer contact counts centered inside occupied barcode cells. Defaults to False.
        :param legend: bool
            Whether to draw a compact interaction color legend to the right of the plot. Defaults to True.
        :param color: Optional[dict]
            Optional dictionary overriding default PROLIG_COLORS entries by interaction type (e.g.,
            {'HBDonor': '#1E40AF', 'Hydrophobic': '#2E8B57'}).
        :param xlabel: Optional[str]
            Optional X-axis title displayed below the molecule/pose labels.
        :param dpi: int
            Output resolution in dots per inch when saving raster figures. Defaults to 300.
        :param show: bool
            If True (default), calls plt.show() for inline display and returns None. If False, returns the
            Matplotlib Figure object.
        :param savefig: Optional[str]
            Optional output file path (.png, .svg, or any Matplotlib-supported vector/raster format).
        :param figsize: Optional[tuple[float, float]]
            Optional Matplotlib figure size (width, height) in inches. Auto-scaled from table dimensions when None.
        :param to_df_kwargs: dict
            Optional keyword arguments forwarded to PLI.to_df() when data is None (e.g., interactions='all',
            count=False). When data is None, all loaded ligands are plotted automatically.
        :return: Optional[matplotlib.figure.Figure]
            Returns the Matplotlib Figure when show=False, otherwise None.
        """
        if group_by not in ("residue", "interaction"):
            raise ValueError(f"Invalid group_by={group_by!r}. Expected 'residue' or 'interaction'.")

        dpi_val, plot_figsize = _validate_dpi_and_figsize(dpi, figsize, default_figsize=None)

        if data is None:
            data = self.to_df(**to_df_kwargs)
        else:
            if to_df_kwargs:
                raise ValueError("Cannot specify both data and to_df keyword arguments.")
            if not isinstance(data, pd.DataFrame):
                raise TypeError("data must be a pandas DataFrame.")

        palette = resolve_color_palette(PROLIG_COLORS, color)
        if "name" in data.columns:
            mol_labels = data["name"].astype(str).tolist()
        elif "mol_name" in data.columns:
            mol_labels = data["mol_name"].astype(str).tolist()
        else:
            mol_labels = [str(i) for i in data.index]
        parsed, ytick_pos, ytick_labels, dividers = _prepare_barcode_rows(data, group_by)

        n_mols = len(data)
        n_rows = len(parsed)
        counts = (
            np.nan_to_num(data[[col for col, _, _ in parsed]].to_numpy(dtype=float).T, nan=0.0)
            if n_mols > 0 and n_rows > 0
            else np.empty((0, 0), dtype=float)
        )

        if n_mols == 0 or n_rows == 0 or not np.any(counts > 0):
            fig, ax = plt.subplots(figsize=plot_figsize or (5.0, 2.5), dpi=dpi_val)
            fig.patch.set_facecolor("white")
            ax.set_facecolor("white")
            ax.text(0.5, 0.5, "No interactions detected", ha="center", va="center", fontsize=11, color="#475569")
            ax.axis("off")
            return _finalize_matplotlib_figure(fig, savefig=savefig, dpi=dpi_val, show=show)

        present_set = {parsed[r][1] for r in range(n_rows) if np.any(counts[r] > 0)}
        present_interactions = [it for it in PROLIG_INTERACTION_ORDER if it in present_set]
        for _, itype, _ in parsed:
            if itype in present_set and itype not in present_interactions:
                present_interactions.append(itype)

        cat_id = {itype: idx + 1 for idx, itype in enumerate(present_interactions)}
        z_mat = np.zeros((n_rows, n_mols), dtype=int)
        for r, (_, itype, _) in enumerate(parsed):
            cid = cat_id.get(itype)
            if cid is not None:
                z_mat[r, counts[r] > 0] = cid

        cmap = ListedColormap(
            [(1.0, 1.0, 1.0)] + [palette.get(it, (0.45, 0.45, 0.45)) for it in present_interactions]
        )
        norm = BoundaryNorm(np.arange(-0.5, len(present_interactions) + 1.5, 1.0), cmap.N)

        if plot_figsize is None:
            height = max(2.8, min(18.0, 0.30 * n_rows + 1.2))
            base_w = max(2.4, min(14.0, 0.70 * n_mols + 1.2))
            legend_pad = 1.8 if legend else 0.4
            plot_figsize = (base_w + legend_pad, height)

        fig, ax = plt.subplots(figsize=plot_figsize, dpi=dpi_val)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")

        ax.pcolormesh(
            np.arange(n_mols + 1),
            np.arange(n_rows + 1),
            z_mat,
            cmap=cmap,
            norm=norm,
            edgecolors="white",
            linewidth=0.8,
            shading="flat",
        )
        ax.set_xlim(0.0, float(n_mols))
        ax.set_ylim(float(n_rows), 0.0)

        for div_y in dividers:
            ax.axhline(y=div_y, color="#94A3B8", linewidth=0.9, zorder=3)

        ax.set_yticks(ytick_pos)
        ax.set_yticklabels(ytick_labels, fontsize=8.5, color="#1E293B")
        ax.tick_params(axis="y", length=0, pad=6)

        max_lbl_len = max((len(lbl) for lbl in mol_labels), default=0)
        if n_mols <= 5 and max_lbl_len <= 14:
            x_rot, x_ha, rot_mode = 0, "center", "default"
        elif n_mols <= 30:
            x_rot, x_ha, rot_mode = 45, "right", "anchor"
        else:
            x_rot, x_ha, rot_mode = 90, "center", "default"

        ax.set_xticks(np.arange(n_mols, dtype=float) + 0.5)
        tick_kw = {"fontsize": 8.5, "color": "#1E293B", "rotation": x_rot, "ha": x_ha}
        if rot_mode == "anchor":
            tick_kw["rotation_mode"] = "anchor"
        ax.set_xticklabels(mol_labels, **tick_kw)
        ax.tick_params(axis="x", length=3, color="#CBD5E1", pad=4)

        for spine in ax.spines.values():
            spine.set_edgecolor("#CBD5E1")
            spine.set_linewidth(0.8)

        if xlabel:
            ax.set_xlabel(str(xlabel), fontsize=9.5, color="#1E293B", labelpad=6)

        if show_counts:
            for r in range(n_rows):
                rgb = palette.get(parsed[r][1], (0.45, 0.45, 0.45))
                lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
                txt_color = "#1E293B" if lum > 0.62 else "#FFFFFF"
                for c in range(n_mols):
                    val = counts[r, c]
                    if val > 0:
                        ax.text(
                            c + 0.5,
                            r + 0.5,
                            f"{int(round(val))}",
                            ha="center",
                            va="center",
                            fontsize=7.8,
                            fontweight="normal",
                            color=txt_color,
                            zorder=4,
                        )

        if legend and present_interactions:
            handles = [
                patches.Patch(
                    facecolor=palette.get(it, (0.45, 0.45, 0.45)),
                    edgecolor="#94A3B8",
                    linewidth=0.5,
                    label=it,
                )
                for it in present_interactions
            ]
            ax.legend(
                handles=handles,
                bbox_to_anchor=(1.02, 1.0),
                loc="upper left",
                borderaxespad=0.0,
                frameon=True,
                facecolor="white",
                edgecolor="#CBD5E1",
                framealpha=0.95,
                fontsize=8.5,
                title="Interaction",
                title_fontsize=9.0,
            )

        fig.tight_layout()
        return _finalize_matplotlib_figure(fig, savefig=savefig, dpi=dpi_val, show=show)

    def _records_to_pharmacophore(self) -> list:
        """Convert currently cached ``self._interaction_records`` into a pharmacophore feature list."""
        entry = self._ligand_entries[self._active_idx]
        h2f = entry["heavy_to_full_idx"]
        lig_feats = self._get_ligand_features(entry)
        pos_atoms = set(lig_feats["pos_atoms"])

        features_list: list = []
        seen: set[tuple[str, frozenset[int]]] = set()
        aromatic_atoms: set[int] = set()
        hydrophobic_atoms: set[int] = set()

        for rec in self._interaction_records:
            itype = rec["interaction_type"]
            atom_indices = tuple(rec["ligand_atom_indices"])
            lx, ly, lz = rec["ligand_coords"]

            if itype == "Hydrophobic":
                hydrophobic_atoms.update(atom_indices)
                continue

            if itype == "HBond_Donor":
                family = "Donor"
            elif itype == "HBond_Acceptor":
                family = "Acceptor"
            elif itype == "Pi_Stacking":
                family = "Aromatic"
            elif itype == "Cation_Pi":
                family = "Aromatic" if len(atom_indices) > 1 else "PosIonizable"
            elif itype == "Ionic":
                family = "PosIonizable" if atom_indices[0] in pos_atoms else "NegIonizable"
            elif itype == "Metal":
                if rec["residue_name"].strip().upper() in METAL_RESIDUES:
                    family = "ZnBinder"
                else:
                    continue
            else:
                continue

            dedup_key = (family, frozenset(atom_indices))
            if dedup_key in seen:
                continue
            seen.add(dedup_key)

            if family == "Aromatic":
                aromatic_atoms.update(atom_indices)

            full_indices = tuple(h2f[i] for i in atom_indices)
            features_list.append(
                [family, full_indices, round(float(lx), 4), round(float(ly), 4), round(float(lz), 4)]
            )

        remaining_hydrophobes = sorted(hydrophobic_atoms - aromatic_atoms)
        if remaining_hydrophobes:
            lig_conf = self.ligand_no_h.GetConformer()
            for patch in _connected_atom_patches(self.ligand_no_h, remaining_hydrophobes):
                coords = np.mean([lig_conf.GetAtomPosition(i) for i in patch], axis=0)
                full_patch = tuple(h2f[i] for i in patch)
                features_list.append(
                    [
                        "Hydrophobe",
                        full_patch,
                        round(float(coords[0]), 4),
                        round(float(coords[1]), 4),
                        round(float(coords[2]), 4),
                    ]
                )

        entry["features_list"] = features_list
        self.features_list = features_list
        return features_list

    def _to_pharmacophore(self, **detect_kwargs) -> list:
        """
        Internal helper to convert detected 3D protein–ligand interactions into pharmacophore-toolkit's
        standard feature list.

        :param detect_kwargs: dict
            Optional keyword arguments forwarded to ``PLI._detect()`` (recomputes when options differ
            from the cached detection state).

        :return: list
            List of ``[family: str, atom_indices: tuple, x: float, y: float, z: float]`` entries where
            ``atom_indices`` index ``self.ligand`` (matching ``Pharmacophore.calc_pharm(pli.ligand)``).
        """
        self._ensure_detected(**detect_kwargs)
        return self._records_to_pharmacophore()

    def output_pli(
        self,
        savepath: Union[str, os.PathLike],
        mol: Optional[Union[int, str, list[Union[int, str]], tuple[Union[int, str], ...]]] = None,
        pocket_repr: Optional[str] = "lines",
        show_labels: bool = False,
        split_hbonds: bool = False,
        include_pharmacophore: bool = False,
        sphere_size: float = 0.5,
        line_width: float = 3.0,
        dash_gap: Optional[float] = None,
        dash_width: Optional[float] = 5.0,
        dash_radius: Optional[float] = 0.12,
        color: Optional[dict] = None,
        **detect_kwargs,
    ) -> Union[str, list[str]]:
        """
        Write drag-and-drop PyMOL (``.pml``) visualization script(s) for detected protein–ligand interactions.

        When exporting a single ligand, ``savepath`` may be either an explicit ``.pml`` file path or an output
        directory (writing ``<dir>/<mol_name>_pli.pml``). When exporting multiple ligands (including the
        default ``mol=None`` on multi-ligand ``PLI`` objects), ``savepath`` must be an output directory and
        writes ``<mol_name>_pli.pml`` per ligand with molecule-prefixed PyMOL object and group names.

        :param savepath: Union[str, os.PathLike]
            Required ``.pml`` file path (single ligand) or output directory path (single or multiple ligands).
        :param mol: Optional[Union[int, str, list[Union[int, str]], tuple[Union[int, str], ...]]]
            0-based index, molecule name string, sequence of indices/names, or ``None`` (default: export all
            loaded ligands).
        :param pocket_repr: Optional[str]
            PyMOL representation for interacting pocket residues ('lines' default, 'sticks', or None to omit).
        :param show_labels: bool
            Whether to show Ångström distance numbers on 3D dashed lines. Defaults to False.
        :param split_hbonds: bool
            If True, color HBond_Donor and HBond_Acceptor dashes separately; if False (default), use one unified
            HBond color.
        :param include_pharmacophore: bool
            If True, also emit 3D receptor-validated pharmacophore spheres from _to_pharmacophore().
        :param sphere_size: float
            PyMOL sphere_scale used when include_pharmacophore=True. Defaults to 0.5.
        :param line_width: float
            PyMOL line_width setting for pocket residues when pocket_repr='lines'. Defaults to 3.0.
        :param dash_gap: Optional[float]
            Optional PyMOL dash_gap override. Defaults to None (uses PyMOL's native Measurement Wizard setting).
        :param dash_width: Optional[float]
            PyMOL dash_width setting for interactive OpenGL dash thickness (None for PyMOL default). Defaults to 5.0.
        :param dash_radius: Optional[float]
            PyMOL dash_radius setting for ray-traced interaction dash thickness (None for PyMOL default). Defaults to 0.12.
        :param color: Optional[dict]
            Optional dictionary mapping interaction types (e.g., 'HBond', 'Pi_Stacking') to color names,
            hex strings, or RGB tuples.
        :param detect_kwargs: dict
            Optional keyword arguments forwarded to PLI._detect() (recomputes when options differ from the
            cached detection state).
        :return: Union[str, list[str]]
            Written ``.pml`` file path when exporting one ligand, or list of written paths when exporting multiple.
        """
        if pocket_repr not in ("lines", "sticks", None):
            raise ValueError(
                f"Invalid pocket_repr={pocket_repr!r}. Only 'lines', 'sticks', or None are supported."
            )

        palette = resolve_color_palette(PML_COLORS, color)

        if mol is None:
            indices = list(range(len(self._ligand_entries)))
        elif isinstance(mol, (list, tuple)):
            if not mol:
                raise ValueError("mol sequence cannot be empty.")
            indices = [self._resolve_ligand_index(m) for m in mol]
        else:
            indices = [self._resolve_ligand_index(mol)]

        selected_names = [self.mol_names[i] for i in indices]
        out_paths, safe_names = resolve_pml_output_paths(savepath, selected_names, suffix="pli")

        is_multi = len(out_paths) > 1
        prev_idx = self._active_idx
        try:
            for lig_idx, out_path, mol_prefix in zip(indices, out_paths, safe_names):
                self._select_ligand(lig_idx)
                self._ensure_detected(**detect_kwargs)
                _write_single_pli_pml(
                    pli=self,
                    savepath_str=out_path,
                    mol_prefix=mol_prefix,
                    pocket_repr=pocket_repr,
                    show_labels=show_labels,
                    split_hbonds=split_hbonds,
                    include_pharmacophore=include_pharmacophore,
                    sphere_size=sphere_size,
                    line_width=line_width,
                    dash_gap=dash_gap,
                    dash_width=dash_width,
                    dash_radius=dash_radius,
                    palette=palette,
                    verbose=not is_multi,
                )
        finally:
            if prev_idx >= 0:
                self._select_ligand(prev_idx)

        if is_multi:
            print(f"Number of molecules: {len(out_paths)}")
            print(f"Protein–ligand interaction scripts written to {str(savepath).strip()}.")

        return out_paths if is_multi else out_paths[0]

    def view(
        self,
        type: str = "jupyter",
        pocket_repr: str = "stick",
        protein_repr: Optional[str] = "cartoon",
        show_labels: bool = True,
        show_distances: bool = False,
        split_hbonds: bool = False,
        include_pharmacophore: bool = False,
        color: Optional[dict] = None,
        window: tuple[int, int] = (600, 500),
        prefix: str = "pli",
        **detect_kwargs,
    ):
        """
        Render an interactive 3D protein–ligand interaction view using py3Dmol (Jupyter) or 3Dmol.js (Marimo).
        Automatically shows a dropdown molecule selector when multiple ligands are loaded, or renders directly when
        a single ligand is loaded.

        :param type: str
            Notebook rendering backend: 'jupyter' (default) or 'marimo'.
        :param pocket_repr: str
            3D style for interacting pocket residues: 'stick' (default) or 'line'.
        :param protein_repr: Optional[str]
            3D style for the surrounding receptor chain: 'cartoon' (default), 'line', or None (pocket only).
        :param show_labels: bool
            Whether to display residue labels on contacting pocket residues. Defaults to True.
        :param show_distances: bool
            Whether to show Ångström distance badges at the midpoints of dashed interaction lines. Defaults to False.
        :param split_hbonds: bool
            If True, color HBond_Donor and HBond_Acceptor dashed cylinders separately; if False (default),
            use one unified HBond color.
        :param include_pharmacophore: bool
            If True, also render 3D receptor-validated pharmacophore spheres (with split wedges for coincident
            features). Defaults to False.
        :param color: Optional[dict]
            Optional dictionary mapping interaction types (e.g., 'HBond', 'Pi_Stacking') to color names,
            hex strings, or RGB tuples.
        :param window: tuple[int, int]
            Viewer (width, height) in pixels. Defaults to (600, 500).
        :param prefix: str
            Filename prefix for Marimo PNG snapshot exports. Defaults to 'pli'.
        :param detect_kwargs: dict
            Optional keyword arguments forwarded to PLI._detect() (recomputes when options differ from the
            cached detection state).
        :return:
            Interactive py3Dmol viewer (when 1 ligand is loaded), None after displaying an ipywidgets dropdown in
            Jupyter (when multiple ligands are loaded), or Marimo iframe widget.
        """
        if not isinstance(type, str):
            raise ValueError("Only 'jupyter' or 'marimo' accepted for type!")
        backend = type.lower()
        if backend not in ("jupyter", "marimo"):
            raise ValueError("Only 'jupyter' or 'marimo' accepted for type!")

        pocket_norm = {"stick": "stick", "sticks": "stick", "line": "line", "lines": "line"}.get(pocket_repr)
        if pocket_norm is None:
            raise ValueError(f"Invalid pocket_repr={pocket_repr!r}. Expected 'stick' or 'line'.")

        if protein_repr is None:
            prot_norm = None
        else:
            prot_norm = {"cartoon": "cartoon", "line": "line", "lines": "line"}.get(protein_repr)
            if prot_norm is None:
                raise ValueError(
                    f"Invalid protein_repr={protein_repr!r}. Expected 'cartoon', 'line', or None."
                )

        if (
            not isinstance(window, (tuple, list))
            or len(window) != 2
            or any(
                isinstance(dim, bool) or not isinstance(dim, (int, np.integer)) or int(dim) <= 0
                for dim in window
            )
        ):
            raise ValueError(f"window must be a (width, height) tuple of positive integers, got {window!r}.")
        win_size = (int(window[0]), int(window[1]))

        with open(self.protein_pdb, "r") as f:
            pdb_data = f.read()
        labels = _dropdown_labels(self.mol_names)

        def _build_payload(idx: int, include_pdb: bool = True) -> dict:
            self._select_ligand(idx)
            self._ensure_detected(**detect_kwargs)
            return _prepare_view_payload(
                pli=self,
                pocket_repr=pocket_norm,
                protein_repr=prot_norm,
                show_labels=show_labels,
                show_distances=show_distances,
                split_hbonds=split_hbonds,
                include_pharmacophore=include_pharmacophore,
                color=color,
                pdb_data=pdb_data if include_pdb else None,
                include_pdb=include_pdb,
                name=labels[idx],
            )

        if len(self._ligand_entries) == 1:
            if backend == "jupyter":
                return _render_pli_jupyter(_build_payload(0, include_pdb=True), window=win_size)
            return _render_pli_marimo(
                pdb_data=pdb_data,
                lig_payloads=[_build_payload(0, include_pdb=False)],
                protein_repr=prot_norm,
                pocket_repr=pocket_norm,
                window=win_size,
                prefix=prefix,
            )

        if backend == "jupyter":
            import ipywidgets as widgets

            dropdown = widgets.Dropdown(
                options=[(lbl, i) for i, lbl in enumerate(labels)],
                value=0,
                description="Select:",
                style={"description_width": "initial"},
            )

            def _render_selected(index: int):
                prev_idx = self._active_idx
                try:
                    payload = _build_payload(index, include_pdb=True)
                finally:
                    if prev_idx >= 0:
                        self._select_ligand(prev_idx)
                return _render_pli_jupyter(payload, window=win_size)

            widgets.interact(_render_selected, index=dropdown)
            return

        prev_idx = self._active_idx
        try:
            lig_payloads = [
                _build_payload(idx, include_pdb=False)
                for idx in range(len(self._ligand_entries))
            ]
        finally:
            if prev_idx >= 0:
                self._select_ligand(prev_idx)
        return _render_pli_marimo(
            pdb_data=pdb_data,
            lig_payloads=lig_payloads,
            protein_repr=prot_norm,
            pocket_repr=pocket_norm,
            window=win_size,
            prefix=prefix,
        )

    def _prepare_2d_ligand(
        self,
        canvas_size: tuple[int, int] = (900, 900),
        padding: float = 0.28,
        black_and_white: bool = False,
    ) -> dict:
        """
        Compute a 2D depiction of the heavy-atom ligand on a padded Cairo canvas and map atom/ring pixel positions.
        :param canvas_size: tuple[int, int]
            Width and height of the 2D Cairo drawing canvas in pixels. Defaults to (900, 900).
        :param padding: float
            Fractional outer margin per side on the RDKit canvas (must satisfy 0.0 <= padding < 0.48).
            Defaults to 0.28.
        :param black_and_white: bool
            If True, override element atom colors with an all-black palette; if False (default), use RDKit's
            standard element colors.
        :return: dict
            Dictionary containing 'mol_2d', 'png_bytes', 'image', 'canvas_size', 'padding', 'atom_pixels',
            'ring_pixels', 'bond_segments', 'bond_pixel_length', and 'centroid'.
        """
        if not isinstance(canvas_size, (tuple, list)) or len(canvas_size) != 2:
            raise ValueError("canvas_size must be a (width, height) tuple of positive integers.")
        width, height = int(canvas_size[0]), int(canvas_size[1])
        if width <= 0 or height <= 0:
            raise ValueError(f"canvas_size dimensions must be positive, got {(width, height)}.")
        padding = float(padding)
        if not (0.0 <= padding < 0.48):
            raise ValueError(f"padding must satisfy 0.0 <= padding < 0.48, got {padding}.")

        # Copy self.ligand_no_h so the stored 3D conformers remain untouched
        mol_2d = Chem.Mol(self.ligand_no_h)
        rdDepictor.Compute2DCoords(mol_2d)

        drawer = create_cairo_drawer(width, height)
        opts = drawer.drawOptions()
        opts.padding = padding
        opts.bondLineWidth = 2.2
        if black_and_white:
            opts.useBWAtomPalette()

        drawer.DrawMolecule(mol_2d)
        drawer.FinishDrawing()
        png_bytes = drawer.GetDrawingText()
        image = np.array(Image.open(io.BytesIO(png_bytes)).convert("RGBA"))

        atom_pixels: dict[int, tuple[float, float]] = {}
        for idx in range(mol_2d.GetNumAtoms()):
            pt = drawer.GetDrawCoords(idx)
            atom_pixels[idx] = (float(pt.x), float(pt.y))

        ring_pixels: list[dict] = []
        for ring in mol_2d.GetRingInfo().AtomRings():
            coords = np.array([atom_pixels[i] for i in ring], dtype=float)
            cx, cy = coords.mean(axis=0)
            is_arom = all(mol_2d.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
            ring_pixels.append(
                {
                    "atom_indices": tuple(int(i) for i in ring),
                    "centroid": (float(cx), float(cy)),
                    "is_aromatic": bool(is_arom),
                }
            )

        bond_segments: list[tuple[tuple[float, float], tuple[float, float]]] = []
        bond_lengths: list[float] = []
        for bond in mol_2d.GetBonds():
            p0 = atom_pixels[bond.GetBeginAtomIdx()]
            p1 = atom_pixels[bond.GetEndAtomIdx()]
            bond_segments.append((p0, p1))
            bond_lengths.append(float(np.hypot(p1[0] - p0[0], p1[1] - p0[1])))

        bond_pixel_length = float(np.median(bond_lengths)) if bond_lengths else 45.0
        if atom_pixels:
            pts = np.array(list(atom_pixels.values()), dtype=float)
            centroid = (float(pts[:, 0].mean()), float(pts[:, 1].mean()))
        else:
            centroid = (width / 2.0, height / 2.0)

        return {
            "mol_2d": mol_2d,
            "png_bytes": png_bytes,
            "image": image,
            "canvas_size": (width, height),
            "padding": padding,
            "atom_pixels": atom_pixels,
            "ring_pixels": ring_pixels,
            "bond_segments": bond_segments,
            "bond_pixel_length": bond_pixel_length,
            "centroid": centroid,
        }

    def draw(
        self,
        mol: Union[int, str] = 0,
        style: str = "structures",
        show_chain: Union[bool, str] = True,
        show_distances: bool = False,
        split_hbonds: bool = False,
        legend: bool = True,
        black_and_white: bool = False,
        color: Optional[dict] = None,
        dpi: int = 300,
        show: bool = True,
        figsize: Optional[tuple[float, float]] = None,
        savefig: Optional[str] = None,
        **detect_kwargs,
    ):
        """
        Render a 2D protein–ligand interaction diagram using RDKit and Matplotlib.

        :param mol: Union[int, str]
            0-based index or molecule name specifying which loaded ligand to draw. Defaults to ``0``.
        :param style: str
            2D diagram rendering style: ``'structures'`` (default, 2D chemical residue fragments and
            hydrophobic contour splines) or ``'circles'`` (physicochemical-colored residue circles for
            directed interactions, directional connectors, and hydrophobic contour splines with residue
            labels for hydrophobic-only contacts).
        :param show_chain: Union[bool, str]
            Whether to append the PDB chain ID to residue labels (e.g., 'Phe97A' or 'ASP / 155A'). Can be
            True (default), False, or 'auto' (shows chain IDs only when multiple chains contact the ligand).
        :param show_distances: bool
            Whether to draw Ångström distance pills at the midpoints of connectors. Defaults to False.
        :param split_hbonds: bool
            If True, color HBond_Donor and HBond_Acceptor arrows separately; if False (default), use a unified
            HBond color.
        :param legend: bool
            Whether to render a compact upper-right legend of present interaction types (and residue classes
            when ``style='circles'``). Defaults to True.
        :param black_and_white: bool
            If True, render chemical atoms/labels in black & white while preserving interaction colors. Defaults to False.
        :param color: Optional[dict]
            Optional dictionary overriding default palette entries by interaction type (e.g.,
            ``{'HBond': '#1D4ED8'}``) or, when ``style='circles'``, residue property category (``'Hydrophobic'``,
            ``'Polar'``, ``'Charged_Pos'``, ``'Charged_Neg'``, ``'Glycine'``, ``'Water'``, ``'Metal'``). To override
            hydrophobic or metal circles and interactions independently in ``style='circles'``, use
            ``'Hydrophobic_Residue'``, ``'Hydrophobic_Contact'``, ``'Metal_Residue'``, or ``'Metal_Coordination'``.
        :param dpi: int
            Output resolution in dots per inch applied to interactive/returned Matplotlib figures and saved
            raster outputs. Embedded RDKit 2D chemistry is dynamically supersampled to match this DPI.
            Defaults to ``300``.
        :param show: bool
            If True (default), calls plt.show() for inline display and returns None. If False, returns the
            Matplotlib Figure object.
        :param figsize: Optional[tuple[float, float]]
            Optional Matplotlib figure size ``(width, height)`` in inches, applied identically across both
            ``'structures'`` and ``'circles'`` styles and preserved on display and export. Defaults to
            ``(7.5, 6.0)``. Pass ``figsize`` and ``savefig`` as keyword arguments to avoid positional ambiguity.
        :param savefig: Optional[str]
            Optional output file path (.png, .svg, or any Matplotlib-supported vector/raster format). Pass as a
            keyword argument alongside ``figsize``.
        :param detect_kwargs: dict
            Optional keyword arguments forwarded to PLI._detect() (recomputes when options differ from the
            cached detection state). By
            default, draw() shows H-bonds, hydrophobic contacts, and aromatic (pi-pi / cation-pi) interactions
            with include_ionic=False; pass include_ionic=True to display ionic/salt bridges.
        :return: Optional[matplotlib.figure.Figure]
            Returns the Matplotlib Figure when show=False, otherwise None.
        """
        if not isinstance(style, str) or style.strip().lower() not in ("structures", "circles"):
            raise ValueError(
                f"Invalid style={style!r}. Expected 'structures' or 'circles'."
            )
        style_norm = style.strip().lower()

        _resolve_show_chain(show_chain, ())
        dpi_val, plot_figsize = _validate_dpi_and_figsize(dpi, figsize, default_figsize=DEFAULT_PLI_FIGSIZE)

        prev_idx = self._active_idx
        try:
            self._select_ligand(mol)
            draw_detect_kwargs = {"include_ionic": False, **detect_kwargs}
            draw_include_ionic = bool(draw_detect_kwargs["include_ionic"])
            self._ensure_detected(**draw_detect_kwargs)

            draw_records = [
                r
                for r in self._interaction_records
                if draw_include_ionic or r["interaction_type"] != "Ionic"
            ]

            include_chain = _resolve_show_chain(show_chain, (r.get("chain", "") for r in draw_records))

            if style_norm == "circles":
                return self._draw_circle_diagram(
                    draw_records=draw_records,
                    include_chain=include_chain,
                    show_distances=show_distances,
                    split_hbonds=split_hbonds,
                    legend=legend,
                    black_and_white=black_and_white,
                    color=color,
                    dpi=dpi_val,
                    show=show,
                    savefig=savefig,
                    figsize=plot_figsize,
                )

            palette = resolve_color_palette(PLI_COLORS, color)
            ax_pos, ax_w_in, ax_h_in = _resolve_pli_axes_box(plot_figsize)
            target_aspect = ax_w_in / ax_h_in

            scene = self._layout_poseview_scene(
                include_chain=include_chain,
                black_and_white=black_and_white,
                records=draw_records,
                target_figsize=plot_figsize,
                target_dpi=dpi_val,
            )
        finally:
            if prev_idx >= 0:
                self._select_ligand(prev_idx)

        w, h = scene["canvas_size"]
        bond_px = scene["bond_pixel_length"]

        fig, ax = plt.subplots(figsize=plot_figsize, dpi=dpi_val)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")
        ax.set_position(ax_pos)
        ax.add_patch(
            patches.Rectangle(
                (0.0, 0.0),
                1.0,
                1.0,
                transform=ax.transAxes,
                facecolor="white",
                edgecolor="none",
                zorder=0,
            )
        )
        ax.imshow(
            scene["image"],
            extent=(0.0, float(w), float(h), 0.0),
            interpolation="antialiased",
            zorder=1,
        )

        x_min, x_max = 0.0, float(w)
        y_min, y_max = 0.0, float(h)
        present_types: set[str] = set()

        for conn in scene["connectors"]:
            itype = conn["interaction_type"]
            color_key = (
                (itype if split_hbonds else "HBond")
                if itype in ("HBond_Donor", "HBond_Acceptor")
                else itype
            )
            line_color = palette.get(color_key, (0.2, 0.2, 0.2))
            present_types.add(color_key)

            p0 = np.array(conn["lig_point"], dtype=float)
            p1 = np.array(conn["prot_point"], dtype=float)

            if conn["kind"] == "aromatic":
                dot_r = 0.16 * bond_px
                if conn["lig_is_ring"]:
                    ax.add_patch(
                        patches.Circle(p0, radius=dot_r, facecolor=line_color, edgecolor="none", zorder=5)
                    )
                if conn["prot_is_ring"]:
                    ax.add_patch(
                        patches.Circle(p1, radius=dot_r, facecolor=line_color, edgecolor="none", zorder=5)
                    )
            lig_pad = 0.0 if conn["lig_is_ring"] else conn["lig_pad_px"]
            prot_pad = 0.0 if conn["prot_is_ring"] else conn["prot_pad_px"]
            s0, s1 = _clip_segment_for_glyphs(p0, p1, lig_pad, prot_pad)

            if itype in ("HBond_Donor", "HBond_Acceptor"):
                start, end = (s0, s1) if itype == "HBond_Donor" else (s1, s0)
                _draw_dashed_arrow(ax, start, end, line_color, bond_px)
            elif itype == "Metal":
                start, end = (s0, s1) if conn.get("prot_is_metal", True) else (s1, s0)
                _draw_dashed_arrow(ax, start, end, line_color, bond_px)
            else:
                ax.add_line(
                    Line2D(
                        [s0[0], s1[0]],
                        [s0[1], s1[1]],
                        linestyle=(0, (4.2, 2.8)),
                        linewidth=1.9,
                        color=line_color,
                        solid_capstyle="butt",
                        zorder=4,
                    )
                )
            if show_distances and conn["distance"] is not None:
                mid = 0.5 * (s0 + s1)
                ax.text(
                    mid[0],
                    mid[1],
                    f"{conn['distance']:.1f} Å",
                    fontsize=7.5,
                    color=line_color,
                    ha="center",
                    va="center",
                    bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=line_color, lw=0.6, alpha=0.92),
                    zorder=7,
                )

        hydro_color = palette.get("Hydrophobic", PLI_COLORS["Hydrophobic"])
        for patch_info in scene["hydrophobic_patches"]:
            present_types.add("Hydrophobic")
            for arc_pts in patch_info["arcs"]:
                if len(arc_pts) < 2:
                    continue
                verts = np.asarray(arc_pts, dtype=float)
                ax.add_patch(
                    patches.PathPatch(
                        MplPath(verts),
                        facecolor="none",
                        edgecolor=hydro_color,
                        linewidth=1.85,
                        capstyle="round",
                        joinstyle="round",
                        zorder=3,
                    )
                )
                x_min = min(x_min, float(verts[:, 0].min()) - 12.0)
                x_max = max(x_max, float(verts[:, 0].max()) + 12.0)
                y_min = min(y_min, float(verts[:, 1].min()) - 12.0)
                y_max = max(y_max, float(verts[:, 1].max()) + 12.0)

            lx, ly = patch_info["label_pos"]
            ha = patch_info["label_ha"]
            labels = patch_info["labels"]
            label_text = "\n".join(labels)
            ax.text(
                lx,
                ly,
                label_text,
                color=hydro_color,
                fontsize=9.5,
                fontweight="normal",
                linespacing=1.25,
                ha=ha,
                va="center",
                zorder=6,
            )
            est_w, est_h = patch_info["label_box_size"]
            init_x0, init_x1, init_y0, init_y1 = _pad_bounds_to_aspect(
                x_min, x_max, y_min, y_max, target_aspect
            )
            px_per_pt = (init_x1 - init_x0) / max(ax_w_in * 72.0, 1.0)
            bx0, bx1, by0, by1 = _hydro_label_bounds(
                lx, ly, ha, labels, est_w, est_h, px_per_pt
            )
            x_min = min(x_min, bx0)
            x_max = max(x_max, bx1)
            y_min = min(y_min, by0)
            y_max = max(y_max, by1)

        x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
            x_min, x_max, y_min, y_max, target_aspect
        )
        # Re-verify physical hydrophobic text boxes against final padded scale
        if scene["hydrophobic_patches"]:
            final_px_per_pt = (x_max - x_min) / max(ax_w_in * 72.0, 1.0)
            expanded = False
            for patch_info in scene["hydrophobic_patches"]:
                lx, ly = patch_info["label_pos"]
                est_w, est_h = patch_info["label_box_size"]
                bx0, bx1, by0, by1 = _hydro_label_bounds(
                    lx,
                    ly,
                    patch_info["label_ha"],
                    patch_info["labels"],
                    est_w,
                    est_h,
                    final_px_per_pt,
                )
                if bx0 < x_min or bx1 > x_max or by0 < y_min or by1 > y_max:
                    x_min = min(x_min, bx0)
                    x_max = max(x_max, bx1)
                    y_min = min(y_min, by0)
                    y_max = max(y_max, by1)
                    expanded = True
            if expanded:
                x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
                    x_min, x_max, y_min, y_max, target_aspect
                )

        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_max, y_min)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")

        if legend and present_types:
            _draw_pli_legend(ax, present_types, palette)

        return _finalize_matplotlib_figure(
            fig, savefig=savefig, dpi=dpi_val, show=show, tight_bbox=False
        )

    def _draw_circle_diagram(
        self,
        draw_records: list[dict],
        include_chain: bool,
        show_distances: bool,
        split_hbonds: bool,
        legend: bool,
        black_and_white: bool,
        color: Optional[dict],
        dpi: Union[int, float],
        show: bool,
        savefig: Optional[str],
        figsize: Optional[tuple[float, float]],
    ):
        """Render the schematic residue-circle 2D interaction diagram (style='circles')."""
        plot_figsize = (
            DEFAULT_PLI_FIGSIZE
            if figsize is None
            else (float(figsize[0]), float(figsize[1]))
        )
        ax_pos, ax_w_in, ax_h_in = _resolve_pli_axes_box(plot_figsize)
        target_aspect = ax_w_in / ax_h_in

        res_palette, conn_palette = _resolve_circle_palettes(color)
        scene = self._layout_circle_scene(
            include_chain=include_chain,
            black_and_white=black_and_white,
            records=draw_records,
        )

        lig_w, lig_h = scene["canvas_size"]
        bond_px = scene["bond_pixel_length"]
        x_min, x_max, y_min, y_max = scene["bounds"]

        present_res_props: list[str] = []
        present_res_set: set[str] = set()
        for circ in scene["circles"]:
            prop = circ["property_group"]
            if prop not in present_res_set:
                present_res_set.add(prop)
                present_res_props.append(prop)

        present_conn_specs: list[tuple[str, str]] = []
        seen_conn_specs: set[tuple[str, str]] = set()
        for conn in scene["connectors"]:
            itype = conn["interaction_type"]
            is_bb = conn["is_backbone"]
            color_key = (
                (itype if split_hbonds else "HBond")
                if itype in ("HBond_Donor", "HBond_Acceptor")
                else itype
            )
            if itype in ("HBond_Donor", "HBond_Acceptor"):
                style_tag = "solid_arrow" if is_bb else "dashed_arrow"
                leg_key = (f"{color_key}_{'BB' if is_bb else 'SC'}", style_tag)
            elif itype == "Metal":
                leg_key = ("Metal", "dashed_arrow")
            elif itype == "Ionic":
                leg_key = ("Ionic", "dotted")
            elif itype in ("Pi_Stacking", "Cation_Pi"):
                leg_key = (itype, "arom_solid")
            else:
                leg_key = (itype, "dashed")
            if leg_key not in seen_conn_specs:
                seen_conn_specs.add(leg_key)
                present_conn_specs.append(leg_key)

        hydro_patches = scene.get("hydrophobic_patches", [])
        if hydro_patches:
            hydro_key = ("Hydrophobic", "spline")
            if hydro_key not in seen_conn_specs:
                seen_conn_specs.add(hydro_key)
                present_conn_specs.append(hydro_key)

        legend_handles = (
            _build_circle_legend_handles(
                present_res_props=present_res_props,
                present_conn_specs=present_conn_specs,
                res_palette=res_palette,
                conn_palette=conn_palette,
            )
            if legend
            else []
        )

        # Apply a gentle minimum data-span floor so compact ligands keep balanced proportions on the shared figsize
        min_span_w = 12.0 * bond_px
        min_span_h = 9.6 * bond_px
        if (x_max - x_min) < min_span_w:
            cx_mid = 0.5 * (x_min + x_max)
            x_min = cx_mid - 0.5 * min_span_w
            x_max = cx_mid + 0.5 * min_span_w
        if (y_max - y_min) < min_span_h:
            cy_mid = 0.5 * (y_min + y_max)
            y_min = cy_mid - 0.5 * min_span_h
            y_max = cy_mid + 0.5 * min_span_h

        # Ensure hydrophobic text labels fit inside bounds at the physical target figsize
        if hydro_patches:
            p0, p1, q0, q1 = _pad_bounds_to_aspect(x_min, x_max, y_min, y_max, target_aspect)
            px_per_pt = (p1 - p0) / max(ax_w_in * 72.0, 1.0)
            for patch_info in hydro_patches:
                lx, ly = patch_info["label_pos"]
                est_w, est_h = patch_info["label_box_size"]
                bx0, bx1, by0, by1 = _hydro_label_bounds(
                    lx, ly, patch_info["label_ha"], patch_info["labels"], est_w, est_h, px_per_pt
                )
                x_min = min(x_min, bx0)
                x_max = max(x_max, bx1)
                y_min = min(y_min, by0)
                y_max = max(y_max, by1)

        # Expand bounds cleanly if upper-right vertical legend would overlap circles, splines, labels, or ligand
        if legend_handles:
            n_leg = len(legend_handles)
            max_chars = max(len(h.get_label()) for h in legend_handles)
            leg_w_in = 0.72 + 0.065 * max_chars
            leg_h_in = 0.19 * n_leg + 0.28

            obs_boxes: list[tuple[float, float, float, float]] = []
            for circ in scene["circles"]:
                cx, cy = circ["center"]
                rb = circ["radius"]
                obs_boxes.append((cx - rb, cx + rb, cy - rb, cy + rb))
            atom_pad = 0.50 * bond_px
            for ax_px, ay_px in scene["atom_pixels"].values():
                obs_boxes.append((ax_px - atom_pad, ax_px + atom_pad, ay_px - atom_pad, ay_px + atom_pad))
            p0, p1, _, _ = _pad_bounds_to_aspect(x_min, x_max, y_min, y_max, target_aspect)
            obs_px_per_pt = (p1 - p0) / max(ax_w_in * 72.0, 1.0)
            for patch_info in hydro_patches:
                for arc_pts in patch_info["arcs"]:
                    if len(arc_pts) < 2:
                        continue
                    verts = np.asarray(arc_pts, dtype=float)
                    obs_boxes.append(
                        (
                            float(verts[:, 0].min()) - 8.0,
                            float(verts[:, 0].max()) + 8.0,
                            float(verts[:, 1].min()) - 8.0,
                            float(verts[:, 1].max()) + 8.0,
                        )
                    )
                lx, ly = patch_info["label_pos"]
                est_w, est_h = patch_info["label_box_size"]
                obs_boxes.append(
                    _hydro_label_bounds(
                        lx,
                        ly,
                        patch_info["label_ha"],
                        patch_info["labels"],
                        est_w,
                        est_h,
                        obs_px_per_pt,
                    )
                )

            init_x0, init_x1, init_y0, init_y1 = _pad_bounds_to_aspect(
                x_min, x_max, y_min, y_max, target_aspect
            )
            init_span_w = max(init_x1 - init_x0, 1e-6)
            init_span_h = max(init_y1 - init_y0, 1e-6)
            max_x_cap = init_x1 + 0.65 * init_span_w
            min_y_cap = init_y0 - 0.65 * init_span_h

            if leg_w_in < 0.55 * ax_w_in and leg_h_in < 0.55 * ax_h_in:
                for _ in range(3):
                    cur_x0, cur_x1, cur_y0, cur_y1 = _pad_bounds_to_aspect(
                        x_min, x_max, y_min, y_max, target_aspect
                    )
                    px_per_in = max(
                        (cur_x1 - cur_x0) / max(ax_w_in, 1e-3),
                        (cur_y1 - cur_y0) / max(ax_h_in, 1e-3),
                    )
                    leg_w_px = leg_w_in * px_per_in
                    leg_h_px = leg_h_in * px_per_in

                    intruding = [
                        box
                        for box in obs_boxes
                        if box[1] > (cur_x1 - leg_w_px) and box[2] < (cur_y0 + leg_h_px)
                    ]
                    if not intruding:
                        break
                    top_band_max_x = max(box[1] for box in obs_boxes if box[2] < (cur_y0 + leg_h_px))
                    right_band_min_y = min(box[2] for box in obs_boxes if box[1] > (cur_x1 - leg_w_px))
                    dx_needed = max(0.0, top_band_max_x + leg_w_px + 0.28 * bond_px - cur_x1)
                    dy_needed = max(0.0, cur_y0 - (right_band_min_y - leg_h_px - 0.28 * bond_px))
                    if dx_needed <= 1.35 * dy_needed:
                        x_max = min(max_x_cap, max(x_max, cur_x1 + dx_needed))
                    else:
                        y_min = max(min_y_cap, min(y_min, cur_y0 - dy_needed))

        x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
            x_min, x_max, y_min, y_max, target_aspect
        )
        if hydro_patches:
            final_px_per_pt = (x_max - x_min) / max(ax_w_in * 72.0, 1.0)
            expanded = False
            for patch_info in hydro_patches:
                lx, ly = patch_info["label_pos"]
                est_w, est_h = patch_info["label_box_size"]
                bx0, bx1, by0, by1 = _hydro_label_bounds(
                    lx,
                    ly,
                    patch_info["label_ha"],
                    patch_info["labels"],
                    est_w,
                    est_h,
                    final_px_per_pt,
                )
                if bx0 < x_min or bx1 > x_max or by0 < y_min or by1 > y_max:
                    x_min = min(x_min, bx0)
                    x_max = max(x_max, bx1)
                    y_min = min(y_min, by0)
                    y_max = max(y_max, by1)
                    expanded = True
            if expanded:
                x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
                    x_min, x_max, y_min, y_max, target_aspect
                )

        span_w = max(x_max - x_min, 1e-6)
        span_h = max(y_max - y_min, 1e-6)
        render_scale = _compute_rdkit_render_scale(
            lig_w, lig_h, span_w, span_h, ax_w_in, ax_h_in, dpi
        )
        if render_scale > 1.0 + 1e-3:
            lig_image, _, _ = _render_rdkit_cairo(
                scene["mol_2d"],
                (lig_w, lig_h),
                padding=0.20,
                bond_line_width=2.1,
                render_scale=render_scale,
                transparent_bg=True,
                black_and_white=black_and_white,
            )
        else:
            lig_image = scene["image"]

        fig, ax = plt.subplots(figsize=plot_figsize, dpi=dpi)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")
        ax.set_position(ax_pos)
        ax.add_patch(
            patches.Rectangle(
                (0.0, 0.0),
                1.0,
                1.0,
                transform=ax.transAxes,
                facecolor="white",
                edgecolor="none",
                zorder=0,
            )
        )
        ax.imshow(
            lig_image,
            extent=(0.0, float(lig_w), float(lig_h), 0.0),
            interpolation="antialiased",
            zorder=3,
        )

        hydro_color = conn_palette.get("Hydrophobic", PLI_CIRCLE_COLORS["Hydrophobic"])
        for patch_info in hydro_patches:
            for arc_pts in patch_info["arcs"]:
                if len(arc_pts) < 2:
                    continue
                verts = np.asarray(arc_pts, dtype=float)
                ax.add_patch(
                    patches.PathPatch(
                        MplPath(verts),
                        facecolor="none",
                        edgecolor=hydro_color,
                        linewidth=1.85,
                        capstyle="round",
                        joinstyle="round",
                        zorder=3.5,
                    )
                )
            lx, ly = patch_info["label_pos"]
            ax.text(
                lx,
                ly,
                "\n".join(patch_info["labels"]),
                color=hydro_color,
                fontsize=9.5,
                fontweight="normal",
                linespacing=1.25,
                ha=patch_info["label_ha"],
                va="center",
                zorder=6,
            )

        pt_per_data = (72.0 * ax_w_in) / span_w
        for circ in scene["circles"]:
            prop = circ["property_group"]
            fill_rgb, border_rgb = res_palette.get(prop, PLI_RESIDUE_COLORS["Polar"])
            cx, cy = circ["center"]
            r_badge = circ["radius"]
            circ_fontsize = _compute_circle_label_fontsize(
                circ["label"], 2.0 * r_badge * pt_per_data
            )
            ax.add_patch(
                patches.Circle(
                    (cx, cy),
                    radius=r_badge,
                    facecolor=fill_rgb,
                    edgecolor=border_rgb,
                    linewidth=1.55,
                    zorder=6,
                )
            )
            ax.text(
                cx,
                cy,
                circ["label"],
                ha="center",
                va="center",
                fontsize=circ_fontsize,
                fontweight="bold",
                color="#1E293B",
                linespacing=1.10,
                zorder=7,
            )

        # Group connectors sharing the same (ligand_target, circle_idx) pair for parallel lateral offsets
        pair_groups: dict[tuple[tuple[int, ...], int], list[dict]] = {}
        for conn in scene["connectors"]:
            pkey = (conn["lig_idxs"], conn["circle_idx"])
            pair_groups.setdefault(pkey, []).append(conn)

        ring_dots_drawn: set[tuple[tuple[int, ...], tuple[float, float, float]]] = set()

        for pkey, grp in pair_groups.items():
            k = len(grp)
            step_lat = (0.20 if k == 2 else 0.14) * bond_px
            for idx_in_grp, conn in enumerate(grp):
                itype = conn["interaction_type"]
                is_bb = conn["is_backbone"]
                color_key = (
                    (itype if split_hbonds else "HBond")
                    if itype in ("HBond_Donor", "HBond_Acceptor")
                    else itype
                )
                line_color = conn_palette.get(color_key, (0.25, 0.25, 0.25))

                p0_base = np.array(conn["lig_point"], dtype=float)
                p1_base = np.array(conn["circle_center"], dtype=float)
                vec = p1_base - p0_base
                seg_len = float(np.linalg.norm(vec))
                if seg_len < 1e-6:
                    continue
                u = vec / seg_len
                perp = np.array([-u[1], u[0]], dtype=float)
                lat_offset = (idx_in_grp - 0.5 * (k - 1)) * step_lat if k > 1 else 0.0

                p0 = p0_base + lat_offset * perp
                p1 = p1_base + lat_offset * perp

                r_circ = conn["circle_radius"]
                axial_r = math.sqrt(max(r_circ * r_circ - lat_offset * lat_offset, 0.0))
                pad1 = axial_r + 0.08 * bond_px
                pad0 = 0.0 if conn["lig_is_ring"] else conn["lig_pad_px"]

                if itype in ("Pi_Stacking", "Cation_Pi") and conn["lig_is_ring"]:
                    dot_sig = (conn["lig_idxs"], tuple(round(c, 4) for c in line_color))
                    if dot_sig not in ring_dots_drawn:
                        ring_dots_drawn.add(dot_sig)
                        ax.add_patch(
                            patches.Circle(
                                p0_base,
                                radius=0.14 * bond_px,
                                facecolor=line_color,
                                edgecolor="none",
                                zorder=5,
                            )
                        )

                s0, s1 = _clip_segment_for_glyphs(p0, p1, pad0, pad1)

                if itype in ("HBond_Donor", "HBond_Acceptor"):
                    start, end = (s0, s1) if itype == "HBond_Donor" else (s1, s0)
                    if is_bb:
                        _draw_solid_arrow(ax, start, end, line_color, bond_px)
                    else:
                        _draw_dashed_arrow(ax, start, end, line_color, bond_px)
                elif itype == "Metal":
                    start, end = (s0, s1) if conn.get("prot_is_metal", True) else (s1, s0)
                    _draw_dashed_arrow(ax, start, end, line_color, bond_px)
                elif itype == "Ionic":
                    ax.add_line(
                        Line2D(
                            [s0[0], s1[0]],
                            [s0[1], s1[1]],
                            linestyle=(0, (1.5, 2.2)),
                            linewidth=2.0,
                            color=line_color,
                            solid_capstyle="round",
                            zorder=4,
                        )
                    )
                elif itype in ("Pi_Stacking", "Cation_Pi"):
                    ax.add_line(
                        Line2D(
                            [s0[0], s1[0]],
                            [s0[1], s1[1]],
                            linestyle="-",
                            linewidth=1.85,
                            color=line_color,
                            solid_capstyle="round",
                            zorder=4,
                        )
                    )
                else:
                    ax.add_line(
                        Line2D(
                            [s0[0], s1[0]],
                            [s0[1], s1[1]],
                            linestyle=(0, (3.6, 2.4)),
                            linewidth=1.9,
                            color=line_color,
                            solid_capstyle="butt",
                            zorder=4,
                        )
                    )

                if show_distances and conn["distance"] is not None:
                    if k == 1:
                        pill_xy = 0.5 * (s0 + s1)
                    else:
                        frac = 0.36 + 0.28 * (idx_in_grp / max(k - 1, 1))
                        sign_out = (idx_in_grp - 0.5 * (k - 1))
                        pill_xy = (1.0 - frac) * s0 + frac * s1 + sign_out * 0.95 * bond_px * perp
                    ax.text(
                        pill_xy[0],
                        pill_xy[1],
                        f"{conn['distance']:.1f} Å",
                        fontsize=7.3,
                        color=line_color,
                        ha="center",
                        va="center",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=line_color, lw=0.6, alpha=0.94),
                        zorder=8,
                    )

        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_max, y_min)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")

        if legend_handles:
            _draw_circle_legend(
                ax=ax,
                present_res_props=present_res_props,
                present_conn_specs=present_conn_specs,
                res_palette=res_palette,
                conn_palette=conn_palette,
            )

        return _finalize_matplotlib_figure(
            fig, savefig=savefig, dpi=dpi, show=show, tight_bbox=False
        )

    def _layout_circle_scene(
        self,
        include_chain: bool = True,
        black_and_white: bool = False,
        records: Optional[list[dict]] = None,
        render_scale: float = 1.0,
    ) -> dict:
        """
        Render the heavy-atom ligand on a transparent Cairo canvas, deduplicate interacting residues to
        one circle per residue, and compute a collision- and crossing-minimized 2D circle layout.
        """
        if self.interactions_df is None:
            self._detect()
        active_records = self._interaction_records if records is None else records

        mol_2d = Chem.Mol(self.ligand_no_h)
        rdDepictor.Compute2DCoords(mol_2d)
        lig_conf = mol_2d.GetConformer()
        n_lig = mol_2d.GetNumAtoms()
        lig_pts_2d = np.array(
            [[lig_conf.GetAtomPosition(i).x, lig_conf.GetAtomPosition(i).y] for i in range(n_lig)],
            dtype=float,
        )

        bond_lengths_2d = [
            float(np.linalg.norm(lig_pts_2d[b.GetBeginAtomIdx()] - lig_pts_2d[b.GetEndAtomIdx()]))
            for b in mol_2d.GetBonds()
        ]
        l_bond_2d = float(np.median(bond_lengths_2d)) if bond_lengths_2d else 1.5

        px_per_unit = 54.0 / max(l_bond_2d, 1e-6)
        lig_pad = 0.20
        if n_lig > 0:
            span_2d_x = max(float(lig_pts_2d[:, 0].max() - lig_pts_2d[:, 0].min()), l_bond_2d)
            span_2d_y = max(float(lig_pts_2d[:, 1].max() - lig_pts_2d[:, 1].min()), l_bond_2d)
        else:
            span_2d_x = span_2d_y = l_bond_2d

        lig_w = int(np.clip(math.ceil(span_2d_x * px_per_unit / (1.0 - 2.0 * lig_pad)), 380, 1400))
        lig_h = int(np.clip(math.ceil(span_2d_y * px_per_unit / (1.0 - 2.0 * lig_pad)), 380, 1400))

        image, atom_pixels, _ = _render_rdkit_cairo(
            mol_2d,
            (lig_w, lig_h),
            padding=lig_pad,
            bond_line_width=2.1,
            render_scale=render_scale,
            transparent_bg=True,
            black_and_white=black_and_white,
        )

        lig_pts_px = (
            np.array([atom_pixels[i] for i in range(n_lig)], dtype=float)
            if n_lig > 0
            else np.array([[lig_w / 2.0, lig_h / 2.0]], dtype=float)
        )
        lig_bond_segs = [
            (
                np.array(atom_pixels[b.GetBeginAtomIdx()], dtype=float),
                np.array(atom_pixels[b.GetEndAtomIdx()], dtype=float),
            )
            for b in mol_2d.GetBonds()
        ]
        lig_bond_px_list = [float(np.linalg.norm(p1 - p0)) for p0, p1 in lig_bond_segs]
        bond_px = max(float(np.median(lig_bond_px_list)), 1e-6) if lig_bond_px_list else 54.0
        lig_centroid = lig_pts_px.mean(axis=0)

        pocket_lookup: dict[tuple[str, int, str, str], dict] = {}
        for pres in self.pocket_residues:
            pocket_lookup[
                (pres["chain"], int(pres["residue_number"]), pres.get("insertion_code", ""), pres["residue_name"])
            ] = pres

        # Deduplicate directed (non-hydrophobic) draw_records to one circle per unique residue;
        # hydrophobic-only residues are rendered via hydrophobic contour splines + stacked labels.
        residue_groups: dict[tuple[str, int, str, str], list[dict]] = {}
        for rec in active_records:
            if rec["interaction_type"] == "Hydrophobic":
                continue
            ins_code = rec.get("insertion_code", "")
            ukey = (rec["chain"], int(rec["residue_number"]), ins_code, rec["residue_name"])
            residue_groups.setdefault(ukey, []).append(rec)

        raw_specs: list[dict] = []
        for ukey, recs in residue_groups.items():
            chain_id, res_num, ins_code, res_name = ukey
            pmeta = pocket_lookup.get((chain_id, res_num, ins_code, res_name), {})
            pdb_res_name = pmeta.get("pdb_residue_name", res_name)
            is_water = bool(pmeta.get("is_water", res_name in WATER_RESIDUES))
            is_metal = bool(pmeta.get("is_metal", res_name in METAL_RESIDUES))

            prop_group = _classify_residue_property(
                res_name=res_name,
                pdb_res_name=pdb_res_name,
                is_water=is_water,
                is_metal=is_metal,
            )
            label_text = _format_circle_label(
                res_name=res_name,
                res_num=res_num,
                ins_code=ins_code,
                chain=chain_id,
                include_chain=include_chain,
                is_water=is_water,
                is_metal=is_metal,
            )
            max_line = max((len(line) for line in label_text.split("\n")), default=3)
            if is_water or is_metal:
                r_badge = 0.41 * bond_px
                font_sz = 7.4
            else:
                r_badge = max(0.55, 0.50 + 0.025 * max(0, max_line - 4)) * bond_px
                font_sz = 7.5 if max_line <= 5 else 7.0

            directed_recs = recs
            target_pts = [
                np.mean([atom_pixels[i] for i in r["ligand_atom_indices"]], axis=0)
                for r in directed_recs
            ]
            anchor_px = np.mean(target_pts, axis=0)
            anchor_atom_set = {i for r in directed_recs for i in r["ligand_atom_indices"]}

            # Local outward normal using ligand atoms within 3.0 * bond_px
            other_idxs = [i for i in range(n_lig) if i not in anchor_atom_set]
            cand_pool = lig_pts_px[other_idxs] if other_idxs else lig_pts_px
            dists_local = np.linalg.norm(cand_pool - anchor_px, axis=1)
            near_mask = dists_local <= 3.0 * bond_px
            local_ref = cand_pool[near_mask].mean(axis=0) if np.any(near_mask) else lig_centroid

            v_local = anchor_px - local_ref
            n_local = float(np.linalg.norm(v_local))
            v_local = (v_local / n_local) if n_local > 1e-6 else np.array([0.0, -1.0], dtype=float)

            v_cov = np.zeros(2, dtype=float)
            if len(anchor_atom_set) == 1:
                a_only = next(iter(anchor_atom_set))
                for nb in mol_2d.GetAtomWithIdx(a_only).GetNeighbors():
                    diff = lig_pts_px[a_only] - lig_pts_px[nb.GetIdx()]
                    dn = float(np.linalg.norm(diff))
                    if dn > 1e-6:
                        v_cov += diff / dn
            n_cov = float(np.linalg.norm(v_cov))
            if n_cov > 1e-6:
                v_out = 0.55 * v_local + 0.45 * (v_cov / n_cov)
                if np.linalg.norm(v_out) < 1e-6:
                    v_out = v_local
            else:
                v_out = v_local
            theta_0 = float(np.arctan2(v_out[1], v_out[0]))

            is_arom_only = bool(directed_recs) and all(
                r["interaction_type"] in ("Pi_Stacking", "Cation_Pi") and len(r["ligand_atom_indices"]) > 1
                for r in directed_recs
            )
            if len(directed_recs) >= 2:
                d_0 = 2.75 * bond_px
            elif is_arom_only:
                d_0 = 2.65 * bond_px
            else:
                d_0 = 2.45 * bond_px

            conn_targets = [
                np.mean([atom_pixels[i] for i in r["ligand_atom_indices"]], axis=0)
                for r in directed_recs
            ]

            raw_specs.append(
                {
                    "ukey": ukey,
                    "records": recs,
                    "directed_recs": directed_recs,
                    "conn_targets": conn_targets,
                    "property_group": prop_group,
                    "label": label_text,
                    "radius": r_badge,
                    "fontsize": font_sz,
                    "anchor_px": anchor_px,
                    "anchor_atoms": anchor_atom_set,
                    "theta_pref": theta_0,
                    "theta_init": theta_0,
                    "theta": theta_0,
                    "d_0": d_0,
                    "d": d_0,
                    "has_connector": True,
                }
            )

        # Initialize connected circles first, then standalone hydrophobic circles, via 72-angle sweep
        raw_specs.sort(
            key=lambda s: (
                0 if s["has_connector"] else 1,
                s["ukey"][0],
                s["ukey"][1],
                s["ukey"][2],
                s["ukey"][3],
            )
        )

        thetas_72 = np.linspace(0.0, 2.0 * np.pi, 72, endpoint=False)
        placed_centers: list[tuple[np.ndarray, float]] = []
        placed_segs: list[tuple[np.ndarray, np.ndarray]] = []

        for spec in raw_specs:
            r_b = spec["radius"]
            d_0 = spec["d_0"]
            anchor_px = spec["anchor_px"]
            th_0 = spec["theta_pref"]
            best_score = -1e18
            best_th = th_0

            for th in thetas_72:
                u = np.array([math.cos(th), math.sin(th)], dtype=float)
                c_cand = anchor_px + d_0 * u
                pts_1 = c_cand.reshape(1, 2)
                d_bond = (
                    float(_point_to_segments_min_dist(pts_1, lig_bond_segs)[0])
                    if lig_bond_segs
                    else float(np.linalg.norm(lig_pts_px - c_cand, axis=1).min())
                )
                d_atom = float(np.linalg.norm(lig_pts_px - c_cand, axis=1).min())
                d_lig = min(d_bond, d_atom)

                req_lig = r_b + 0.70 * bond_px
                score = min(d_lig, req_lig + 0.6 * bond_px)
                if d_lig < req_lig:
                    score -= 25.0 * ((req_lig - d_lig) ** 2) / max(bond_px, 1.0)

                if spec["conn_targets"]:
                    for l_pt in spec["conn_targets"]:
                        seg_a = l_pt + 0.18 * (c_cand - l_pt)
                        seg_b = c_cand
                        for b0, b1 in lig_bond_segs:
                            if _segments_intersect_2d(seg_a, seg_b, b0, b1):
                                score -= 180.0
                        for ps0, ps1 in placed_segs:
                            sa = l_pt + 0.08 * (c_cand - l_pt)
                            sb = l_pt + 0.92 * (c_cand - l_pt)
                            pa = ps0 + 0.08 * (ps1 - ps0)
                            pb = ps0 + 0.92 * (ps1 - ps0)
                            if _segments_intersect_2d(sa, sb, pa, pb):
                                score -= 200.0

                if placed_centers:
                    min_margin = min(
                        float(np.linalg.norm(c_cand - pc)) - (r_b + pr + 0.35 * bond_px)
                        for pc, pr in placed_centers
                    )
                    if min_margin < 0.0:
                        score -= 30.0 * (min_margin ** 2) / max(bond_px, 1.0)
                    else:
                        score += 0.65 * min(min_margin, 2.0 * bond_px)

                if placed_segs:
                    d_c_seg = float(_point_to_segments_min_dist(pts_1, placed_segs)[0])
                    req_seg = r_b + 0.30 * bond_px
                    if d_c_seg < req_seg:
                        score -= 20.0 * ((req_seg - d_c_seg) ** 2) / max(bond_px, 1.0)

                score += 1.05 * bond_px * math.cos(float(th) - th_0)
                if score > best_score:
                    best_score = score
                    best_th = float(th)

            spec["theta_init"] = best_th
            spec["theta"] = best_th
            c_init = anchor_px + d_0 * np.array([math.cos(best_th), math.sin(best_th)], dtype=float)
            placed_centers.append((c_init, r_b))
            for l_pt in spec["conn_targets"]:
                placed_segs.append((l_pt, c_init))

        if raw_specs:
            _relax_2d_circles(
                circle_specs=raw_specs,
                lig_pts_px=lig_pts_px,
                lig_bond_segs=lig_bond_segs,
                l_bond=bond_px,
            )

        circles_out: list[dict] = []
        connectors_out: list[dict] = []
        for c_idx, spec in enumerate(raw_specs):
            cx, cy = float(spec["center"][0]), float(spec["center"][1])
            circles_out.append(
                {
                    "ukey": spec["ukey"],
                    "center": (cx, cy),
                    "radius": spec["radius"],
                    "label": spec["label"],
                    "fontsize": spec["fontsize"],
                    "property_group": spec["property_group"],
                }
            )
            seen_rec_keys: set[tuple] = set()
            for rec in sorted(spec["directed_recs"], key=lambda r: (r["interaction_type"], r["distance"])):
                itype = rec["interaction_type"]
                l_idxs = tuple(rec["ligand_atom_indices"])
                dedup_sig = (itype, bool(rec["is_backbone"]), l_idxs)
                if dedup_sig in seen_rec_keys:
                    continue
                seen_rec_keys.add(dedup_sig)

                lig_is_ring = len(l_idxs) > 1
                if lig_is_ring:
                    l_xy = tuple(np.mean([atom_pixels[i] for i in l_idxs], axis=0))
                    lig_pad_px = 0.0
                else:
                    a_idx = l_idxs[0]
                    atom_obj = mol_2d.GetAtomWithIdx(a_idx)
                    l_xy = atom_pixels[a_idx]
                    lig_pad_px = _atom_glyph_radius_px(atom_obj, bond_px)
                    if atom_obj.GetTotalNumHs() > 0:
                        h_vec = np.zeros(2, dtype=float)
                        for nb in atom_obj.GetNeighbors():
                            dv = lig_pts_px[a_idx] - lig_pts_px[nb.GetIdx()]
                            dn = float(np.linalg.norm(dv))
                            if dn > 1e-6:
                                h_vec += dv / dn
                        hn = float(np.linalg.norm(h_vec))
                        conn_v = np.array([cx - l_xy[0], cy - l_xy[1]], dtype=float)
                        cn = float(np.linalg.norm(conn_v))
                        if hn > 1e-6 and cn > 1e-6:
                            align_h = float(np.dot(conn_v / cn, h_vec / hn))
                            if align_h > 0.35:
                                lig_pad_px = max(lig_pad_px, 0.64 * bond_px)

                connectors_out.append(
                    {
                        "circle_idx": c_idx,
                        "circle_center": (cx, cy),
                        "circle_radius": spec["radius"],
                        "interaction_type": itype,
                        "is_backbone": bool(rec["is_backbone"]),
                        "lig_idxs": l_idxs,
                        "lig_point": l_xy,
                        "lig_is_ring": lig_is_ring,
                        "lig_pad_px": lig_pad_px,
                        "prot_is_metal": rec["residue_name"].strip().upper() in METAL_RESIDUES,
                        "distance": rec["distance"],
                    }
                )

        circle_res_keys = {(c["ukey"][0], int(c["ukey"][1]), c["ukey"][2], c["ukey"][3]) for c in circles_out}
        hydro_only_records = [
            r
            for r in active_records
            if r["interaction_type"] == "Hydrophobic"
            and (r["chain"], int(r["residue_number"]), r.get("insertion_code", ""), r["residue_name"])
            not in circle_res_keys
        ]
        polar_lig_heavy_atoms = {
            r["ligand_atom_indices"][0]
            for r in active_records
            if r["interaction_type"] != "Hydrophobic" and len(r["ligand_atom_indices"]) == 1
        }
        spline_connectors: list[dict] = []
        for c in connectors_out:
            p0 = np.array(c["lig_point"], dtype=float)
            p1 = np.array(c["circle_center"], dtype=float)
            vec = p1 - p0
            seg_len = float(np.linalg.norm(vec))
            if seg_len > 1e-6:
                p1_rim = p1 - min(c["circle_radius"], 0.8 * seg_len) * (vec / seg_len)
                spline_connectors.append({"lig_point": tuple(p0), "prot_point": tuple(p1_rim)})

        hydrophobic_patches = _build_hydrophobic_splines_and_labels(
            records=hydro_only_records,
            mol_2d=mol_2d,
            n_heavy_lig=n_lig,
            atom_pixels=atom_pixels,
            frag_atom_pixels=[],
            connectors=spline_connectors,
            polar_lig_heavy_atoms=polar_lig_heavy_atoms,
            bond_px=bond_px,
            canvas_size=(lig_w, lig_h),
            include_chain=include_chain,
            circle_obstacles=circles_out,
        )

        lig_margin = 0.85 * bond_px
        x_lo = float(lig_pts_px[:, 0].min()) - lig_margin
        x_hi = float(lig_pts_px[:, 0].max()) + lig_margin
        y_lo = float(lig_pts_px[:, 1].min()) - lig_margin
        y_hi = float(lig_pts_px[:, 1].max()) + lig_margin
        for circ in circles_out:
            cx, cy = circ["center"]
            rb = circ["radius"]
            x_lo = min(x_lo, cx - rb)
            x_hi = max(x_hi, cx + rb)
            y_lo = min(y_lo, cy - rb)
            y_hi = max(y_hi, cy + rb)
        for patch_info in hydrophobic_patches:
            for arc_pts in patch_info["arcs"]:
                if len(arc_pts) < 2:
                    continue
                verts = np.asarray(arc_pts, dtype=float)
                x_lo = min(x_lo, float(verts[:, 0].min()) - 0.25 * bond_px)
                x_hi = max(x_hi, float(verts[:, 0].max()) + 0.25 * bond_px)
                y_lo = min(y_lo, float(verts[:, 1].min()) - 0.25 * bond_px)
                y_hi = max(y_hi, float(verts[:, 1].max()) + 0.25 * bond_px)
            lx, ly = patch_info["label_pos"]
            ha = patch_info["label_ha"]
            est_w, est_h = patch_info["label_box_size"]
            if ha == "left":
                bx0, bx1 = lx - 8.0, lx + est_w + 10.0
            elif ha == "right":
                bx0, bx1 = lx - est_w - 10.0, lx + 8.0
            else:
                bx0, bx1 = lx - 0.5 * est_w - 8.0, lx + 0.5 * est_w + 8.0
            x_lo = min(x_lo, bx0)
            x_hi = max(x_hi, bx1)
            y_lo = min(y_lo, ly - 0.5 * est_h - 10.0)
            y_hi = max(y_hi, ly + 0.5 * est_h + 10.0)

        outer_pad = 0.45 * bond_px
        bounds = (x_lo - outer_pad, x_hi + outer_pad, y_lo - outer_pad, y_hi + outer_pad)

        return {
            "mol_2d": mol_2d,
            "image": image,
            "canvas_size": (lig_w, lig_h),
            "atom_pixels": atom_pixels,
            "bond_pixel_length": bond_px,
            "circles": circles_out,
            "connectors": connectors_out,
            "hydrophobic_patches": hydrophobic_patches,
            "bounds": bounds,
        }

    def _layout_poseview_scene(
        self,
        include_chain: bool = True,
        black_and_white: bool = False,
        records: Optional[list[dict]] = None,
        target_figsize: Optional[tuple[float, float]] = None,
        target_dpi: Optional[Union[int, float]] = None,
        render_scale: Optional[float] = None,
    ) -> dict:
        """
        Build a crossing-free 2D protein-ligand interaction multi-fragment scene (ligand + surrounding 2D residue
        fragments, explicit donor hydrogens, and hydrophobic contour splines).
        """
        if self.interactions_df is None:
            self._detect()

        active_records = self._interaction_records if records is None else records

        mol_2d = Chem.Mol(self.ligand_no_h)
        rdDepictor.Compute2DCoords(mol_2d)
        lig_conf = mol_2d.GetConformer()
        n_lig = mol_2d.GetNumAtoms()
        lig_pts = np.array(
            [[lig_conf.GetAtomPosition(i).x, lig_conf.GetAtomPosition(i).y] for i in range(n_lig)],
            dtype=float,
        )

        bond_lengths_2d = [
            float(np.linalg.norm(lig_pts[b.GetBeginAtomIdx()] - lig_pts[b.GetEndAtomIdx()]))
            for b in mol_2d.GetBonds()
        ]
        l_bond = max(float(np.median(bond_lengths_2d)), 1e-6) if bond_lengths_2d else 1.5
        lig_centroid = lig_pts.mean(axis=0) if len(lig_pts) else np.zeros(2, dtype=float)

        # Group directed contacts so multi-contact/bidentate residues share one 2D residue mini-structure
        grouped_records: dict[tuple, list[dict]] = {}
        for rec in active_records:
            itype = rec["interaction_type"]
            if itype == "Hydrophobic":
                continue
            is_arom = itype == "Pi_Stacking" or (
                itype == "Cation_Pi" and rec["protein_atom_name"] == "RING"
            )
            gkey = (
                rec["chain"],
                rec["residue_number"],
                rec.get("insertion_code", ""),
                rec["residue_name"],
                rec["is_backbone"],
                "arom" if is_arom else "polar",
            )
            grouped_records.setdefault(gkey, []).append(rec)

        frag_specs: list[dict] = []
        used_targets: list[np.ndarray] = []

        # Order around ligand consistently (aromatic/backbone/sidechain sorted deterministically)
        for gkey in sorted(grouped_records.keys(), key=lambda x: (x[0], x[1], x[2], x[5])):
            recs = grouped_records[gkey]
            recs_sorted = sorted(recs, key=lambda r: r["distance"])
            primary = recs_sorted[0]
            itype = primary["interaction_type"]
            lig_idxs = tuple(primary["ligand_atom_indices"])
            res_label = _format_poseview_label(
                primary["residue_name"],
                primary["residue_number"],
                primary["chain"],
                include_chain=include_chain,
                ins_code=primary.get("insertion_code", ""),
            )
            tpl = _build_residue_2d_template(
                residue_name=primary["residue_name"],
                res_label=res_label,
                is_backbone=primary["is_backbone"],
                interaction_type=itype,
                protein_atom_name=primary["protein_atom_name"],
                target_bond_len=l_bond,
            )

            primary_xy = lig_pts[list(lig_idxs)].mean(axis=0)
            is_arom_group = gkey[5] == "arom"
            if len(recs_sorted) > 1 and not is_arom_group:
                anchor_xy = np.mean(
                    [lig_pts[list(r["ligand_atom_indices"])].mean(axis=0) for r in recs_sorted],
                    axis=0,
                )
            else:
                anchor_xy = primary_xy
            lig_is_ring = len(lig_idxs) > 1
            lig_is_donor = (itype == "HBond_Donor") and (len(lig_idxs) == 1)

            if lig_is_ring:
                theta_0 = float(np.arctan2(anchor_xy[1] - lig_centroid[1], anchor_xy[0] - lig_centroid[0]))
            else:
                a_idx = lig_idxs[0]
                nbrs = [nb.GetIdx() for nb in mol_2d.GetAtomWithIdx(a_idx).GetNeighbors()]
                if nbrs:
                    out_vec = np.zeros(2, dtype=float)
                    for nb_idx in nbrs:
                        diff = lig_pts[a_idx] - lig_pts[nb_idx]
                        nrm = float(np.linalg.norm(diff))
                        if nrm > 1e-8:
                            out_vec += diff / nrm
                    if np.linalg.norm(out_vec) > 1e-6:
                        theta_0 = float(np.arctan2(out_vec[1], out_vec[0]))
                    else:
                        theta_0 = float(np.arctan2(anchor_xy[1] - lig_centroid[1], anchor_xy[0] - lig_centroid[0]))
                else:
                    theta_0 = float(np.arctan2(anchor_xy[1] - lig_centroid[1], anchor_xy[0] - lig_centroid[0]))

            if is_arom_group and lig_is_ring:
                d_0 = 3.5 * l_bond
            elif lig_is_donor:
                d_0 = 3.3 * l_bond
            elif itype == "Cation_Pi":
                d_0 = 2.9 * l_bond
            else:
                d_0 = 2.5 * l_bond

            # Evaluate 72 initial outward directions for max clearance from ligand and earlier residues
            thetas = np.linspace(0.0, 2.0 * np.pi, 72, endpoint=False)
            best_score = -1e18
            best_theta = theta_0
            for th in thetas:
                u = np.array([np.cos(th), np.sin(th)], dtype=float)
                probe1 = anchor_xy + 1.8 * l_bond * u
                probe2 = anchor_xy + d_0 * u
                other_mask = [i for i in range(n_lig) if i not in lig_idxs]
                ref_pts = lig_pts[other_mask] if other_mask else lig_pts
                min_d1 = float(np.linalg.norm(ref_pts - probe1, axis=1).min())
                min_d2 = float(np.linalg.norm(lig_pts - probe2, axis=1).min())
                score = min(min_d1, 1.5 * l_bond) + min_d2
                if used_targets:
                    sep = min(float(np.linalg.norm(probe2 - prev_q)) for prev_q in used_targets)
                    score += min(sep, 3.0 * l_bond) * 0.7
                if not lig_is_ring:
                    score += 0.9 * l_bond * float(np.cos(th - theta_0))
                if score > best_score:
                    best_score = score
                    best_theta = float(th)

            q_init = anchor_xy + d_0 * np.array([np.cos(best_theta), np.sin(best_theta)], dtype=float)
            used_targets.append(q_init)

            frag_specs.append(
                {
                    "records": recs_sorted,
                    "primary": primary,
                    "tpl": tpl,
                    "lig_idxs": lig_idxs,
                    "primary_xy": primary_xy,
                    "anchor_xy": anchor_xy,
                    "theta_init": best_theta,
                    "theta_pref": best_theta if lig_is_ring else theta_0,
                    "theta": best_theta,
                    "d_0": d_0,
                    "d": d_0,
                    "lig_is_ring": lig_is_ring,
                    "lig_is_donor": lig_is_donor,
                    "is_arom_group": is_arom_group,
                }
            )

        if frag_specs:
            _relax_2d_fragments(frag_specs, lig_pts, mol_2d, l_bond)

        # Orient final fragment coordinates and compute outgoing vectors
        for spec in frag_specs:
            pts, q_pos = _orient_fragment_coords(
                spec["tpl"],
                spec["anchor_xy"],
                spec["theta"],
                spec["d"],
                lig_pts,
                l_bond,
            )
            if (
                len(spec["records"]) > 1
                and spec["tpl"]["contact_idx"] is not None
                and spec["tpl"]["anchor_heavy_idx"] is not None
            ):
                c_idx = spec["tpl"]["contact_idx"]
                h_idx = spec["tpl"]["anchor_heavy_idx"]
                if c_idx != h_idx and spec["tpl"]["mol"].GetAtomWithIdx(c_idx).GetAtomicNum() == 1:
                    v_h = spec["primary_xy"] - pts[h_idx]
                    vn = float(np.linalg.norm(v_h))
                    if vn > 1e-8:
                        pts = pts.copy()
                        pts[c_idx] = pts[h_idx] + l_bond * (v_h / vn)
                        q_pos = pts[c_idx]
            spec["coords_2d"] = pts
            spec["prot_anchor_2d"] = q_pos

        # Sprout collinear explicit polar donor H atoms on mol_2d for ligand HBond_Donor contacts
        rw_lig = Chem.RWMol(mol_2d)
        sprout_positions: list[tuple[int, np.ndarray]] = []
        remaining_hs = {i: mol_2d.GetAtomWithIdx(i).GetTotalNumHs() for i in range(n_lig)}
        atom_sprouted_hs: dict[int, list[int]] = {}
        record_lig_atom_override: dict[int, int] = {}

        for spec_idx, spec in enumerate(frag_specs):
            for rec in spec["records"]:
                if rec["interaction_type"] != "HBond_Donor" or len(rec["ligand_atom_indices"]) != 1:
                    continue
                lig_a = rec["ligand_atom_indices"][0]
                if remaining_hs.get(lig_a, 0) > 0:
                    atom_obj = rw_lig.GetAtomWithIdx(lig_a)
                    if atom_obj.GetNumExplicitHs() > 0:
                        atom_obj.SetNumExplicitHs(atom_obj.GetNumExplicitHs() - 1)
                    h_idx = rw_lig.AddAtom(Chem.Atom(1))
                    rw_lig.AddBond(lig_a, h_idx, Chem.BondType.SINGLE)
                    remaining_hs[lig_a] -= 1

                    out_vec = spec["prot_anchor_2d"] - lig_pts[lig_a]
                    nrm = float(np.linalg.norm(out_vec))
                    u = out_vec / nrm if nrm > 1e-8 else np.array([1.0, 0.0])
                    h_pos = lig_pts[lig_a] + l_bond * u
                    sprout_positions.append((h_idx, h_pos))
                    atom_sprouted_hs.setdefault(lig_a, []).append(h_idx)
                    record_lig_atom_override[id(rec)] = h_idx
                elif atom_sprouted_hs.get(lig_a):
                    record_lig_atom_override[id(rec)] = atom_sprouted_hs[lig_a][0]

        mol_2d_final = rw_lig.GetMol()
        if sprout_positions:
            Chem.SanitizeMol(mol_2d_final)
            conf_final = mol_2d_final.GetConformer()
            for h_idx, h_pos in sprout_positions:
                conf_final.SetAtomPosition(h_idx, Point3D(float(h_pos[0]), float(h_pos[1]), 0.0))

        # Write oriented coordinates back into each fragment Mol and combine into one unified scene
        combo_mol = Chem.Mol(mol_2d_final)
        frag_offsets: list[int] = []
        for spec in frag_specs:
            fmol = Chem.Mol(spec["tpl"]["mol"])
            fconf = fmol.GetConformer()
            fpts = spec["coords_2d"]
            for i in range(fmol.GetNumAtoms()):
                fconf.SetAtomPosition(i, Point3D(float(fpts[i, 0]), float(fpts[i, 1]), 0.0))
            offset = combo_mol.GetNumAtoms()
            frag_offsets.append(offset)
            combo_mol = Chem.CombineMols(combo_mol, fmol)

        # Compute bounding box expanded around hydrophobic ligand atoms for ample margin
        combo_conf = combo_mol.GetConformer()
        all_xy = np.array(
            [
                [combo_conf.GetAtomPosition(i).x, combo_conf.GetAtomPosition(i).y]
                for i in range(combo_mol.GetNumAtoms())
            ],
            dtype=float,
        )
        hydro_lig_idxs = sorted(
            {
                idx
                for r in active_records
                if r["interaction_type"] == "Hydrophobic"
                for idx in r["ligand_atom_indices"]
            }
        )
        if hydro_lig_idxs:
            hpts = lig_pts[hydro_lig_idxs]
            min_x = min(float(all_xy[:, 0].min()), float(hpts[:, 0].min()) - 2.3 * l_bond)
            max_x = max(float(all_xy[:, 0].max()), float(hpts[:, 0].max()) + 2.3 * l_bond)
            min_y = min(float(all_xy[:, 1].min()), float(hpts[:, 1].min()) - 2.3 * l_bond)
            max_y = max(float(all_xy[:, 1].max()), float(hpts[:, 1].max()) + 2.3 * l_bond)
        else:
            min_x, max_x = float(all_xy[:, 0].min()), float(all_xy[:, 0].max())
            min_y, max_y = float(all_xy[:, 1].min()), float(all_xy[:, 1].max())

        px_per_unit = 54.0 / l_bond
        padding = 0.16
        width = int(np.clip((max_x - min_x) * px_per_unit / (1.0 - 2.0 * padding), 900, 1650))
        height = int(np.clip((max_y - min_y) * px_per_unit / (1.0 - 2.0 * padding), 680, 1400))

        if render_scale is None:
            if target_figsize is not None and target_dpi is not None:
                _, ax_w_in, ax_h_in = _resolve_pli_axes_box(target_figsize)
                pad_x0, pad_x1, pad_y0, pad_y1 = _pad_bounds_to_aspect(
                    0.0, float(width), 0.0, float(height), ax_w_in / ax_h_in
                )
                eff_scale = _compute_rdkit_render_scale(
                    width,
                    height,
                    pad_x1 - pad_x0,
                    pad_y1 - pad_y0,
                    ax_w_in,
                    ax_h_in,
                    target_dpi,
                )
            else:
                eff_scale = 1.0
        else:
            eff_scale = float(render_scale)

        image, atom_pixels, _ = _render_rdkit_cairo(
            combo_mol,
            (width, height),
            padding=padding,
            bond_line_width=2.1,
            render_scale=eff_scale,
            transparent_bg=False,
            black_and_white=black_and_white,
            atom_palette=None if black_and_white else {0: (0.0, 0.0, 0.0), 1: (0.0, 0.0, 0.0)},
        )

        lig_bond_px = [
            float(
                np.hypot(
                    atom_pixels[b.GetBeginAtomIdx()][0] - atom_pixels[b.GetEndAtomIdx()][0],
                    atom_pixels[b.GetBeginAtomIdx()][1] - atom_pixels[b.GetEndAtomIdx()][1],
                )
            )
            for b in mol_2d_final.GetBonds()
        ]
        bond_px = max(float(np.median(lig_bond_px)), 1e-6) if lig_bond_px else 50.0

        # Build pixel-coordinate connectors
        connectors: list[dict] = []
        polar_lig_heavy_atoms: set[int] = set()
        for spec, offset in zip(frag_specs, frag_offsets):
            tpl = spec["tpl"]
            for rec in spec["records"]:
                itype = rec["interaction_type"]
                l_idxs = tuple(rec["ligand_atom_indices"])
                if len(l_idxs) == 1:
                    polar_lig_heavy_atoms.add(l_idxs[0])

                is_arom_interaction = itype in ("Pi_Stacking", "Cation_Pi")
                is_prot_arom_ring = itype == "Pi_Stacking" or (
                    itype == "Cation_Pi" and rec["protein_atom_name"] == "RING"
                )
                lig_is_ring = len(l_idxs) > 1
                if lig_is_ring:
                    l_xy = tuple(np.mean([atom_pixels[i] for i in l_idxs], axis=0))
                    lig_pad_px = 0.0
                else:
                    l_atom_idx = record_lig_atom_override.get(id(rec), l_idxs[0])
                    l_xy = atom_pixels[l_atom_idx]
                    lig_pad_px = _atom_glyph_radius_px(mol_2d_final.GetAtomWithIdx(l_atom_idx), bond_px)

                prot_ring_idxs = tpl["ring_indices"]
                prot_is_ring = is_prot_arom_ring and prot_ring_idxs is not None
                if prot_is_ring:
                    p_xy = tuple(np.mean([atom_pixels[offset + i] for i in prot_ring_idxs], axis=0))
                    prot_pad_px = 0.0
                else:
                    p_local_idx = _resolve_template_contact_idx(tpl, rec)
                    p_global_idx = offset + p_local_idx
                    p_xy = atom_pixels[p_global_idx]
                    prot_pad_px = _atom_glyph_radius_px(combo_mol.GetAtomWithIdx(p_global_idx), bond_px)

                connectors.append(
                    {
                        "interaction_type": itype,
                        "kind": "aromatic" if is_arom_interaction else "polar",
                        "lig_point": l_xy,
                        "prot_point": p_xy,
                        "lig_is_ring": lig_is_ring,
                        "prot_is_ring": prot_is_ring,
                        "lig_pad_px": lig_pad_px,
                        "prot_pad_px": prot_pad_px,
                        "prot_is_metal": rec["residue_name"].strip().upper() in METAL_RESIDUES,
                        "distance": rec["distance"],
                    }
                )

        # Build pixel-space hydrophobic patches, contour splines, and stacked unboxed labels
        frag_atom_pixels = [atom_pixels[i] for i in range(mol_2d_final.GetNumAtoms(), combo_mol.GetNumAtoms())]
        hydrophobic_patches = _build_hydrophobic_splines_and_labels(
            records=active_records,
            mol_2d=mol_2d_final,
            n_heavy_lig=n_lig,
            atom_pixels=atom_pixels,
            frag_atom_pixels=frag_atom_pixels,
            connectors=connectors,
            polar_lig_heavy_atoms=polar_lig_heavy_atoms,
            bond_px=bond_px,
            canvas_size=(width, height),
            include_chain=include_chain,
        )

        return {
            "combo_mol": combo_mol,
            "image": image,
            "canvas_size": (width, height),
            "atom_pixels": atom_pixels,
            "bond_pixel_length": bond_px,
            "connectors": connectors,
            "hydrophobic_patches": hydrophobic_patches,
        }

    def _classify_ligand_features(
        self,
        lig_full: Optional[Chem.Mol] = None,
        lig_no_h: Optional[Chem.Mol] = None,
        heavy_to_full: Optional[dict[int, int]] = None,
    ) -> dict:
        """
        Identify donors, acceptors, halogen donors, metal centers/acceptors, ionizable groups, aromatic
        rings, and hydrophobic atoms on a ligand.
        """
        lig_full = self.ligand if lig_full is None else lig_full
        lig_no_h = self.ligand_no_h if lig_no_h is None else lig_no_h
        heavy_to_full = self.heavy_to_full_idx if heavy_to_full is None else heavy_to_full

        donors: list[tuple[int, int, tuple[int, ...]]] = []
        acceptors: list[tuple[int, int]] = []
        halogen_donors: list[tuple[int, int]] = []
        metal_atoms: list[int] = []
        metal_acceptors: list[int] = []
        hydrophobes: set[int] = set()

        for heavy_idx in range(lig_no_h.GetNumAtoms()):
            full_idx = heavy_to_full[heavy_idx]
            full_atom = lig_full.GetAtomWithIdx(full_idx)
            heavy_atom = lig_no_h.GetAtomWithIdx(heavy_idx)
            anum = heavy_atom.GetAtomicNum()
            chg = heavy_atom.GetFormalCharge()

            if anum in (7, 8, 16):
                explicit_hs = tuple(
                    nbr.GetIdx() for nbr in full_atom.GetNeighbors() if nbr.GetAtomicNum() == 1
                )
                if explicit_hs or heavy_atom.GetTotalNumHs() > 0:
                    donors.append((heavy_idx, full_idx, explicit_hs))

                if anum == 8 and chg <= 0:
                    acceptors.append((heavy_idx, full_idx))
                elif anum == 7 and is_hbond_acceptor_nitrogen(full_atom):
                    acceptors.append((heavy_idx, full_idx))
                elif anum == 16 and chg <= 0 and heavy_atom.GetDegree() <= 2:
                    acceptors.append((heavy_idx, full_idx))

            if anum in METAL_ATOMIC_NUMS:
                metal_atoms.append(heavy_idx)
            # Broad donor set (all non-cationic N/O/S and anionic atoms) is intentional so amide/aryl
            # heteroatoms and carboxylates within strict metal_dist (<= 2.8 Å) are captured uniformly.
            elif chg <= 0 and (anum in (7, 8, 16) or chg < 0):
                metal_acceptors.append(heavy_idx)

            if anum in (17, 35, 53):
                c_nbrs = [nb.GetIdx() for nb in heavy_atom.GetNeighbors() if nb.GetAtomicNum() == 6]
                if c_nbrs:
                    halogen_donors.append((heavy_idx, c_nbrs[0]))

            is_nonpolar_c = (
                anum == 6
                and chg == 0
                and not any(nb.GetAtomicNum() in (7, 8, 15, 16) for nb in heavy_atom.GetNeighbors())
            )
            if is_nonpolar_c or (chg == 0 and anum in (9, 17, 35, 53)):
                hydrophobes.add(heavy_idx)

        pos_atoms: set[int] = set()
        for q in (_POS_CHARGED_N_QUERY, _POS_AMINE_QUERY):
            if q is not None:
                for match in lig_no_h.GetSubstructMatches(q):
                    pos_atoms.add(match[0])

        neg_atoms: set[int] = {
            atom.GetIdx()
            for atom in lig_no_h.GetAtoms()
            if atom.GetFormalCharge() < 0
            and not any(nb.GetFormalCharge() > 0 for nb in atom.GetNeighbors())
        }
        if _NEG_ACID_O_QUERY is not None:
            for match in lig_no_h.GetSubstructMatches(_NEG_ACID_O_QUERY):
                neg_atoms.add(match[0])

        lig_conf = lig_no_h.GetConformer()
        arom_rings: list[tuple[tuple[int, ...], np.ndarray, np.ndarray]] = []
        ring_info = lig_no_h.GetRingInfo()
        for ring, bond_ring in zip(ring_info.AtomRings(), ring_info.BondRings()):
            if len(ring) in (5, 6) and all(
                lig_no_h.GetBondWithIdx(b).GetIsAromatic() for b in bond_ring
            ):
                coords = np.array([lig_conf.GetAtomPosition(i) for i in ring], dtype=float)
                centroid = coords.mean(axis=0)
                normal = _ring_normal(coords)
                arom_rings.append((tuple(ring), centroid, normal))

        return {
            "donors": donors,
            "acceptors": acceptors,
            "halogen_donors": halogen_donors,
            "metal_atoms": metal_atoms,
            "metal_acceptors": metal_acceptors,
            "pos_atoms": sorted(pos_atoms),
            "neg_atoms": sorted(neg_atoms),
            "arom_rings": arom_rings,
            "hydrophobes": hydrophobes,
        }

    def _get_ligand_features(self, entry: dict) -> dict:
        """Return lazily cached chemical feature typing for a loaded ligand entry."""
        feats = entry.get("lig_feats")
        if feats is None:
            feats = self._classify_ligand_features(
                entry["ligand"],
                entry["ligand_no_h"],
                entry["heavy_to_full_idx"],
            )
            entry["lig_feats"] = feats
        return feats

    def _detect_raw_contacts(
        self,
        entry: dict,
        active_types: set[str],
        cutoffs: dict[str, float],
        *,
        mode: str = "records",
        exclude_specific_hydro: bool = True,
    ) -> Union[list[dict], dict[tuple[str, tuple], set]]:
        """
        Unified stateless 3D protein–ligand contact detector powering both visualization records
        (``mode='records'``) and interaction-table counts (``mode='counts'``).
        """
        if mode not in ("records", "counts"):
            raise ValueError(f"Invalid mode={mode!r}. Expected 'records' or 'counts'.")

        pocket_residues = entry["pocket_residues"]
        if not pocket_residues or not active_types:
            return [] if mode == "records" else {}

        ctx = _ScanContext(
            pocket_residues=pocket_residues,
            prot_conf=self.protein.GetConformer(),
            mol_full=entry["ligand"],
            mol_no_h=entry["ligand_no_h"],
            lig_feats=self._get_ligand_features(entry),
            active_types=active_types,
            cutoffs=cutoffs,
            mode=mode,
        )
        rows: list[dict] = []
        specific_contact_residues: set[tuple] = set()
        hbond_pairs: set[tuple[tuple, int, int]] = set()
        metal_pairs: set[tuple[tuple, int, int]] = set()

        def _collect(batch: list[dict], *, mark_specific: bool = True) -> None:
            if mode == "records" and batch:
                rows.extend(batch)
                if mark_specific:
                    specific_contact_residues.update(r["_res_key"] for r in batch)

        if active_types & {"HBDonor", "HBAcceptor", "XBDonor", "XBAcceptor", "Clash"}:
            prot_donors, prot_acceptors, prot_halogens = self._collect_protein_hbond_xbond_atoms(
                ctx, need_prot_halogens="XBAcceptor" in active_types
            )
            if active_types & {"HBDonor", "HBAcceptor", "Clash"}:
                hb_rows, hbond_pairs = self._scan_hbonds(ctx, prot_donors, prot_acceptors)
                _collect(hb_rows)
            if active_types & {"XBDonor", "XBAcceptor"}:
                self._scan_xbonds(ctx, prot_acceptors, prot_halogens)

        if active_types & {"Cationic", "Anionic"}:
            _collect(self._scan_ionic(ctx))

        if active_types & {"MetalAcceptor", "MetalDonor", "Clash"}:
            metal_rows, metal_pairs = self._scan_metal(ctx)
            _collect(metal_rows)

        if active_types & {"PiStacking", "FaceToFace", "EdgeToFace", "CationPi", "PiCation"}:
            _collect(self._scan_aromatic(ctx))

        if "Hydrophobic" in active_types and ctx.lig_feats["hydrophobes"]:
            _collect(
                self._scan_hydrophobic(
                    ctx, specific_contact_residues, exclude_specific_hydro=exclude_specific_hydro
                ),
                mark_specific=False,
            )

        if "VdWContact" in active_types and len(ctx.lig_heavy_pos) > 0:
            self._scan_vdw(ctx)

        if "Clash" in active_types and len(ctx.lig_heavy_pos) > 0:
            _collect(self._scan_clashes(ctx, hbond_pairs, metal_pairs), mark_specific=False)

        if mode == "counts":
            return ctx.hits

        for row in rows:
            row.pop("_res_key", None)
        rows.sort(
            key=lambda r: (
                r["chain"],
                r["residue_number"],
                r.get("insertion_code", ""),
                r["interaction_type"],
            )
        )
        return rows

    def _collect_protein_hbond_xbond_atoms(
        self, ctx: "_ScanContext", *, need_prot_halogens: bool
    ) -> tuple[list[tuple], list[tuple], list[tuple]]:
        """Collect protein H-bond donors/acceptors and optional halogen donors in one pocket scan."""
        prot_donors: list[tuple] = []
        prot_acceptors: list[tuple] = []
        prot_halogens: list[tuple] = []
        for res in ctx.pocket_residues:
            res_key = _residue_key(res)
            for p_idx in res["heavy_atom_indices"]:
                p_atom = self.protein.GetAtomWithIdx(p_idx)
                anum = p_atom.GetAtomicNum()
                if anum in (7, 8, 16):
                    atom_name = p_atom.GetPDBResidueInfo().GetName().strip().upper()
                    can_don, can_acc, is_bb = _protein_hbond_role(
                        res["residue_name"], res["pdb_residue_name"], atom_name, p_atom
                    )
                    if can_don or can_acc:
                        p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                        item = (res, res_key, p_idx, atom_name, is_bb, p_atom, p_pos)
                        if can_don:
                            prot_donors.append(item)
                        if can_acc:
                            prot_acceptors.append(item)
                elif need_prot_halogens and anum in (17, 35, 53):
                    c_nbrs = [nb for nb in p_atom.GetNeighbors() if nb.GetAtomicNum() == 6]
                    if c_nbrs:
                        p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                        c_pos = np.array(ctx.prot_conf.GetAtomPosition(c_nbrs[0].GetIdx()), dtype=float)
                        prot_halogens.append((res_key, p_idx, p_pos, c_pos))
        return prot_donors, prot_acceptors, prot_halogens

    def _scan_hbonds(
        self, ctx: "_ScanContext", prot_donors: list[tuple], prot_acceptors: list[tuple]
    ) -> tuple[list[dict], set[tuple[tuple, int, int]]]:
        """Scan hydrogen bonds and collect exact (res_key, p_idx, lig_h_idx) pairs for clash exemption."""
        hbond_dist = ctx.cutoffs["hbond_dist"]
        hbond_angle = ctx.cutoffs["hbond_angle"]
        max_h_dist = max(DEFAULT_HBOND_H_DIST, hbond_dist - 0.5)
        want_donor = "HBDonor" in ctx.active_types
        want_acceptor = "HBAcceptor" in ctx.active_types
        want_clash = "Clash" in ctx.active_types

        best: dict[tuple[tuple, str, int], dict] = {}
        hbond_pairs: set[tuple[tuple, int, int]] = set()

        if want_donor or want_clash:
            for lig_h_idx, lig_f_idx, _ in ctx.lig_feats["donors"]:
                d_atom = ctx.mol_full.GetAtomWithIdx(lig_f_idx)
                d_pos = np.array(ctx.lig_conf_full.GetAtomPosition(lig_f_idx), dtype=float)
                for res, res_key, p_idx, atom_name, is_bb, a_atom, a_pos in prot_acceptors:
                    dist = float(np.linalg.norm(d_pos - a_pos))
                    if not (2.0 <= dist <= hbond_dist):
                        continue
                    ok, ang = _eval_hbond_geometry(
                        d_atom, d_pos, a_pos, ctx.lig_conf_full, hbond_angle, DEFAULT_HBOND_HEAVY_ANGLE,
                        acceptor_atom=a_atom, acceptor_conf=ctx.prot_conf, max_h_dist=max_h_dist,
                    )
                    if not ok:
                        continue
                    hbond_pairs.add((res_key, p_idx, lig_h_idx))
                    if want_donor:
                        ctx.record(
                            best, (res_key, "HBond_Donor", lig_h_idx), "HBDonor",
                            res, res_key, is_bb, "HBond_Donor", (lig_h_idx,), lig_h_idx,
                            atom_name, dist, ang, d_pos, a_pos,
                        )

        if want_acceptor or want_clash:
            for res, res_key, p_idx, atom_name, is_bb, d_atom, d_pos in prot_donors:
                for lig_h_idx, lig_f_idx in ctx.lig_feats["acceptors"]:
                    a_atom = ctx.mol_full.GetAtomWithIdx(lig_f_idx)
                    a_pos = np.array(ctx.lig_conf_full.GetAtomPosition(lig_f_idx), dtype=float)
                    dist = float(np.linalg.norm(d_pos - a_pos))
                    if not (2.0 <= dist <= hbond_dist):
                        continue
                    ok, ang = _eval_hbond_geometry(
                        d_atom, d_pos, a_pos, ctx.prot_conf, hbond_angle, DEFAULT_HBOND_HEAVY_ANGLE,
                        acceptor_atom=a_atom, acceptor_conf=ctx.lig_conf_full, max_h_dist=max_h_dist,
                    )
                    if not ok:
                        continue
                    hbond_pairs.add((res_key, p_idx, lig_h_idx))
                    if want_acceptor:
                        ctx.record(
                            best, (res_key, "HBond_Acceptor", lig_h_idx), "HBAcceptor",
                            res, res_key, is_bb, "HBond_Acceptor", (lig_h_idx,), lig_h_idx,
                            atom_name, dist, ang, a_pos, d_pos,
                        )

        return list(best.values()), hbond_pairs

    def _scan_xbonds(
        self, ctx: "_ScanContext", prot_acceptors: list[tuple], prot_halogens: list[tuple]
    ) -> None:
        """Scan halogen bonds (XBDonor / XBAcceptor) into interaction count hits."""
        xbond_dist = ctx.cutoffs["xbond_dist"]
        min_don = ctx.cutoffs["xbond_donor_angle"]
        min_acc = ctx.cutoffs["xbond_acceptor_angle"]

        if "XBDonor" in ctx.active_types:
            for x_idx, c_idx in ctx.lig_feats["halogen_donors"]:
                x_pos, c_pos = ctx.lig_heavy_pos[x_idx], ctx.lig_heavy_pos[c_idx]
                for _, res_key, _, _, _, a_atom, a_pos in prot_acceptors:
                    dist = float(np.linalg.norm(x_pos - a_pos))
                    if 2.0 <= dist <= xbond_dist and _eval_xbond_geometry(
                        c_pos, x_pos, a_pos, a_atom, ctx.prot_conf, min_don, min_acc
                    ):
                        ctx.hits.setdefault(("XBDonor", res_key), set()).add(x_idx)

        if "XBAcceptor" in ctx.active_types and prot_halogens:
            for res_key, _, x_pos, c_pos in prot_halogens:
                for lig_h_idx, _ in ctx.lig_feats["acceptors"]:
                    a_atom = ctx.mol_no_h.GetAtomWithIdx(lig_h_idx)
                    a_pos = ctx.lig_heavy_pos[lig_h_idx]
                    dist = float(np.linalg.norm(x_pos - a_pos))
                    if 2.0 <= dist <= xbond_dist and _eval_xbond_geometry(
                        c_pos, x_pos, a_pos, a_atom, ctx.lig_conf_heavy, min_don, min_acc
                    ):
                        ctx.hits.setdefault(("XBAcceptor", res_key), set()).add(lig_h_idx)

    def _scan_ionic(self, ctx: "_ScanContext") -> list[dict]:
        """Scan electrostatic salt bridges / ionic interactions (Cationic / Anionic / Ionic)."""
        ionic_dist = ctx.cutoffs["ionic_dist"]
        want_anionic = "Anionic" in ctx.active_types
        want_cationic = "Cationic" in ctx.active_types
        best: dict[tuple[tuple, int], dict] = {}

        for res in ctx.pocket_residues:
            pos_names, neg_names = _protein_pos_neg_atom_names(res)
            if not pos_names and not neg_names:
                continue
            res_key = _residue_key(res)
            for p_idx in res["heavy_atom_indices"]:
                atom_name = self.protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo().GetName().strip().upper()
                if want_anionic and atom_name in pos_names:
                    p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                    for l_idx in ctx.lig_feats["neg_atoms"]:
                        l_pos = ctx.lig_heavy_pos[l_idx]
                        dist = float(np.linalg.norm(p_pos - l_pos))
                        if dist <= ionic_dist:
                            ctx.record(
                                best, (res_key, l_idx), "Anionic",
                                res, res_key, False, "Ionic", (l_idx,), l_idx,
                                atom_name, dist, None, l_pos, p_pos,
                            )
                if want_cationic and atom_name in neg_names:
                    p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                    for l_idx in ctx.lig_feats["pos_atoms"]:
                        l_pos = ctx.lig_heavy_pos[l_idx]
                        dist = float(np.linalg.norm(p_pos - l_pos))
                        if dist <= ionic_dist:
                            ctx.record(
                                best, (res_key, l_idx), "Cationic",
                                res, res_key, False, "Ionic", (l_idx,), l_idx,
                                atom_name, dist, None, l_pos, p_pos,
                            )

        return list(best.values())

    def _scan_metal(self, ctx: "_ScanContext") -> tuple[list[dict], set[tuple[tuple, int, int]]]:
        """Scan metal coordination bonds and collect exact pairs for clash exemption."""
        metal_dist = ctx.cutoffs["metal_dist"]
        want_acc = "MetalAcceptor" in ctx.active_types
        want_don = "MetalDonor" in ctx.active_types
        want_clash = "Clash" in ctx.active_types

        best: dict[tuple[tuple, int], dict] = {}
        metal_pairs: set[tuple[tuple, int, int]] = set()

        if (want_acc or want_clash) and ctx.lig_feats["metal_acceptors"]:
            for res in ctx.pocket_residues:
                if not res["is_metal"]:
                    continue
                res_key = _residue_key(res)
                for p_idx in res["heavy_atom_indices"]:
                    atom_name = self.protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo().GetName().strip().upper()
                    p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                    for l_idx in ctx.lig_feats["metal_acceptors"]:
                        l_pos = ctx.lig_heavy_pos[l_idx]
                        dist = float(np.linalg.norm(p_pos - l_pos))
                        if dist <= metal_dist:
                            metal_pairs.add((res_key, p_idx, l_idx))
                            if want_acc:
                                ctx.record(
                                    best, (res_key, l_idx), "MetalAcceptor",
                                    res, res_key, False, "Metal", (l_idx,), l_idx,
                                    atom_name, dist, None, l_pos, p_pos,
                                )

        if (want_don or want_clash) and ctx.lig_feats["metal_atoms"]:
            for res in ctx.pocket_residues:
                if res["is_metal"] or res["is_water"]:
                    continue
                res_key = _residue_key(res)
                for p_idx in res["heavy_atom_indices"]:
                    p_atom = self.protein.GetAtomWithIdx(p_idx)
                    if p_atom.GetAtomicNum() not in (7, 8, 16) or p_atom.GetFormalCharge() > 0:
                        continue
                    atom_name = p_atom.GetPDBResidueInfo().GetName().strip().upper()
                    is_bb = atom_name in BACKBONE_ATOMS
                    p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                    for l_idx in ctx.lig_feats["metal_atoms"]:
                        l_pos = ctx.lig_heavy_pos[l_idx]
                        dist = float(np.linalg.norm(p_pos - l_pos))
                        if dist <= metal_dist:
                            metal_pairs.add((res_key, p_idx, l_idx))
                            if want_don:
                                ctx.record(
                                    best, (res_key, l_idx), "MetalDonor",
                                    res, res_key, is_bb, "Metal", (l_idx,), l_idx,
                                    atom_name, dist, None, l_pos, p_pos,
                                )

        return list(best.values()), metal_pairs

    def _scan_aromatic(self, ctx: "_ScanContext") -> list[dict]:
        """Scan aromatic pi-pi stacking and cation-pi / pi-cation interactions."""
        want_pi = bool(ctx.active_types & {"PiStacking", "FaceToFace", "EdgeToFace"})
        want_cat_pi = "CationPi" in ctx.active_types
        want_pi_cat = "PiCation" in ctx.active_types
        c = ctx.cutoffs

        best_pi: dict[tuple[tuple, tuple[int, ...]], dict] = {}
        best_cat: dict[tuple[tuple, tuple[int, ...]], dict] = {}

        if want_pi or want_cat_pi:
            for res in ctx.pocket_residues:
                if res["residue_name"] not in PROTEIN_AROMATIC_RESIDUES:
                    continue
                res_key = _residue_key(res)
                for _, p_cent, p_norm in self._extract_protein_aromatic_rings(res):
                    if want_pi:
                        for l_ring, l_cent, l_norm in ctx.lig_feats["arom_rings"]:
                            is_f2f, is_e2f, dist, theta = _eval_pi_stacking_geometry(
                                p_cent, p_norm, l_cent, l_norm,
                                c["pi_stacking_dist"], c["pi_face_dist"],
                                c["pi_face_angle"], c["pi_edge_angle"],
                            )
                            if is_f2f or is_e2f:
                                if ctx.mode == "counts":
                                    if "PiStacking" in ctx.active_types:
                                        ctx.hits.setdefault(("PiStacking", res_key), set()).add(l_ring)
                                    if is_f2f and "FaceToFace" in ctx.active_types:
                                        ctx.hits.setdefault(("FaceToFace", res_key), set()).add(l_ring)
                                    if is_e2f and "EdgeToFace" in ctx.active_types:
                                        ctx.hits.setdefault(("EdgeToFace", res_key), set()).add(l_ring)
                                else:
                                    key = (res_key, l_ring)
                                    if key not in best_pi or dist < best_pi[key]["distance"]:
                                        best_pi[key] = _make_row(
                                            res, res_key, False, "Pi_Stacking", l_ring,
                                            "RING", dist, theta, l_cent, p_cent,
                                        )

                    if want_cat_pi:
                        for l_pos_idx in ctx.lig_feats["pos_atoms"]:
                            l_pos = ctx.lig_heavy_pos[l_pos_idx]
                            dist = float(np.linalg.norm(p_cent - l_pos))
                            if dist <= c["cation_pi_dist"]:
                                ang = _cation_pi_angle(l_pos, p_cent, p_norm)
                                if ang <= c["cation_pi_angle"]:
                                    ctx.record(
                                        best_cat, (res_key, (l_pos_idx,)), "CationPi",
                                        res, res_key, False, "Cation_Pi", (l_pos_idx,), l_pos_idx,
                                        "RING", dist, ang, l_pos, p_cent,
                                    )

        if want_pi_cat and ctx.lig_feats["arom_rings"]:
            for res in ctx.pocket_residues:
                cation_names = _protein_pi_cation_names(res)
                if not cation_names:
                    continue
                res_key = _residue_key(res)
                for p_idx in res["heavy_atom_indices"]:
                    atom_name = self.protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo().GetName().strip().upper()
                    if atom_name not in cation_names:
                        continue
                    p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                    for l_ring, l_cent, l_norm in ctx.lig_feats["arom_rings"]:
                        dist = float(np.linalg.norm(p_pos - l_cent))
                        if dist <= c["cation_pi_dist"]:
                            ang = _cation_pi_angle(p_pos, l_cent, l_norm)
                            if ang <= c["cation_pi_angle"]:
                                ctx.record(
                                    best_cat, (res_key, l_ring), "PiCation",
                                    res, res_key, False, "Cation_Pi", l_ring, l_ring,
                                    atom_name, dist, ang, l_cent, p_pos,
                                )

        return list(best_pi.values()) + list(best_cat.values())

    def _extract_protein_aromatic_rings(
        self, res_entry: dict
    ) -> list[tuple[tuple[int, ...], np.ndarray, np.ndarray]]:
        """
        Return cached (atom_indices, centroid, unit_normal) tuples for aromatic sidechain rings of a pocket residue.
        """
        return list(self._receptor_index["aromatic_rings"].get(_residue_key(res_entry), ()))

    def _scan_hydrophobic(
        self,
        ctx: "_ScanContext",
        specific_contact_residues: set[tuple],
        *,
        exclude_specific_hydro: bool,
    ) -> list[dict]:
        """
        Scan hydrophobic contacts using canonical ``_is_protein_hydrophobic_atom()`` typing.
        In visualization mode (``mode='records'`` + ``exclude_specific_hydro=True``), restricts
        to ``HYDROPHOBIC_RESIDUES`` without specific polar/aromatic contacts for clean 2D layout.
        """
        hydrophobic_dist = ctx.cutoffs["hydrophobic_dist"]
        lig_hyd_indices = sorted(ctx.lig_feats["hydrophobes"])
        apply_viz_filter = ctx.mode == "records" and exclude_specific_hydro
        rows: list[dict] = []

        for res in ctx.pocket_residues:
            res_key = _residue_key(res)
            if apply_viz_filter and (
                res["residue_name"] not in HYDROPHOBIC_RESIDUES or res_key in specific_contact_residues
            ):
                continue

            hit_lig_indices: set[int] = set()
            min_dist = float("inf")
            min_prot_name = ""
            min_prot_pos = None

            for p_idx in res["heavy_atom_indices"]:
                p_atom = self.protein.GetAtomWithIdx(p_idx)
                atom_name = p_atom.GetPDBResidueInfo().GetName().strip().upper()
                if not _is_protein_hydrophobic_atom(res, atom_name, p_atom):
                    continue
                p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                for l_idx in lig_hyd_indices:
                    dist = float(np.linalg.norm(p_pos - ctx.lig_heavy_pos[l_idx]))
                    if 2.0 <= dist <= hydrophobic_dist:
                        if ctx.mode == "counts":
                            ctx.hits.setdefault(("Hydrophobic", res_key), set()).add(l_idx)
                        else:
                            hit_lig_indices.add(l_idx)
                            if dist < min_dist:
                                min_dist = dist
                                min_prot_name = atom_name
                                min_prot_pos = p_pos

            if ctx.mode == "records" and hit_lig_indices and min_prot_pos is not None:
                sorted_lig = tuple(sorted(hit_lig_indices))
                lig_centroid = ctx.lig_heavy_pos[list(sorted_lig)].mean(axis=0)
                rows.append(
                    _make_row(
                        res, res_key, False, "Hydrophobic", sorted_lig,
                        min_prot_name, min_dist, None, lig_centroid, min_prot_pos,
                    )
                )

        return rows

    def _scan_vdw(self, ctx: "_ScanContext") -> None:
        """Scan van der Waals heavy-atom contacts into interaction count hits."""
        pt = Chem.GetPeriodicTable()
        lig_rvdw = np.array([pt.GetRvdw(a.GetAtomicNum()) for a in ctx.mol_no_h.GetAtoms()], dtype=float)
        tol = ctx.cutoffs["vdw_tolerance"]
        for res in ctx.pocket_residues:
            res_key = _residue_key(res)
            for p_idx in res["heavy_atom_indices"]:
                p_atom = self.protein.GetAtomWithIdx(p_idx)
                p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                p_r = pt.GetRvdw(p_atom.GetAtomicNum())
                dists = np.linalg.norm(ctx.lig_heavy_pos - p_pos, axis=1)
                for l_idx in np.where(dists <= lig_rvdw + p_r + tol)[0]:
                    ctx.hits.setdefault(("VdWContact", res_key), set()).add(int(l_idx))

    def _scan_clashes(
        self,
        ctx: "_ScanContext",
        hbond_pairs: set[tuple[tuple, int, int]],
        metal_pairs: set[tuple[tuple, int, int]],
    ) -> list[dict]:
        """Scan non-H-bonding, non-metal-coordinating heavy-atom steric clashes below ``clash_dist`` Å."""
        clash_cutoff = ctx.cutoffs["clash_dist"]
        best: dict[tuple[tuple, int], dict] = {}

        for res in ctx.pocket_residues:
            if res["is_water"]:
                continue
            res_key = _residue_key(res)
            for p_idx in res["heavy_atom_indices"]:
                p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
                dists = np.linalg.norm(ctx.lig_heavy_pos - p_pos, axis=1)
                hit_indices = np.where(dists < clash_cutoff)[0]
                if len(hit_indices) == 0:
                    continue
                atom_name = ""
                is_bb = False
                if ctx.mode == "records":
                    p_atom = self.protein.GetAtomWithIdx(p_idx)
                    atom_name = p_atom.GetPDBResidueInfo().GetName().strip().upper()
                    is_bb = atom_name in BACKBONE_ATOMS
                for l_idx_np in hit_indices:
                    l_idx = int(l_idx_np)
                    pair = (res_key, p_idx, l_idx)
                    if pair in hbond_pairs or pair in metal_pairs:
                        continue
                    ctx.record(
                        best, (res_key, l_idx), "Clash",
                        res, res_key, is_bb, "Clash", (l_idx,), l_idx,
                        atom_name, float(dists[l_idx]), None, ctx.lig_heavy_pos[l_idx], p_pos,
                    )

        return list(best.values())


class _ScanContext:
    """Per-ligand contact detection context shared across interaction scanners."""

    __slots__ = (
        "pocket_residues",
        "prot_conf",
        "mol_full",
        "mol_no_h",
        "lig_conf_full",
        "lig_conf_heavy",
        "lig_heavy_pos",
        "lig_feats",
        "active_types",
        "cutoffs",
        "mode",
        "hits",
    )

    def __init__(
        self,
        pocket_residues: list[dict],
        prot_conf: Chem.Conformer,
        mol_full: Chem.Mol,
        mol_no_h: Chem.Mol,
        lig_feats: dict,
        active_types: set[str],
        cutoffs: dict[str, float],
        mode: str,
    ) -> None:
        self.pocket_residues = pocket_residues
        self.prot_conf = prot_conf
        self.mol_full = mol_full
        self.mol_no_h = mol_no_h
        self.lig_conf_full = mol_full.GetConformer()
        self.lig_conf_heavy = mol_no_h.GetConformer()
        self.lig_heavy_pos = self.lig_conf_heavy.GetPositions()
        self.lig_feats = lig_feats
        self.active_types = active_types
        self.cutoffs = cutoffs
        self.mode = mode
        self.hits: dict[tuple[str, tuple], set] = {}

    def record(
        self,
        best: dict,
        key: tuple,
        count_type: str,
        res: dict,
        res_key: tuple,
        is_bb: bool,
        rec_type: str,
        lig_idxs: tuple[int, ...],
        lig_unit,
        atom_name: str,
        dist: float,
        angle: Optional[float],
        lig_pt: np.ndarray,
        prot_pt: np.ndarray,
    ) -> None:
        if self.mode == "counts":
            self.hits.setdefault((count_type, res_key), set()).add(lig_unit)
        elif key not in best or dist < best[key]["distance"]:
            best[key] = _make_row(
                res, res_key, is_bb, rec_type, lig_idxs, atom_name, dist, angle, lig_pt, prot_pt
            )


def _connected_atom_patches(mol: Chem.Mol, atom_indices: list[int]) -> list[tuple[int, ...]]:
    """
    Partition a subset of ligand atom indices into covalently connected components.
    """
    target = set(atom_indices)
    visited: set[int] = set()
    patches: list[tuple[int, ...]] = []

    for start in sorted(target):
        if start in visited:
            continue
        component: list[int] = []
        stack = [start]
        visited.add(start)
        while stack:
            cur = stack.pop()
            component.append(cur)
            for nbr in mol.GetAtomWithIdx(cur).GetNeighbors():
                nidx = nbr.GetIdx()
                if nidx in target and nidx not in visited:
                    visited.add(nidx)
                    stack.append(nidx)
        patches.append(tuple(sorted(component)))

    return patches


def _residue_key(res_entry: dict) -> tuple[str, int, str, str]:
    """Return a unique hashable key for a pocket residue entry."""
    return (
        res_entry["chain"],
        res_entry["residue_number"],
        res_entry["insertion_code"],
        res_entry["pdb_residue_name"],
    )


def _make_row(
    res_entry: dict,
    res_key: tuple,
    is_backbone: bool,
    interaction_type: str,
    ligand_atom_indices: tuple[int, ...],
    protein_atom_name: str,
    distance: float,
    angle: Optional[float],
    ligand_coords: np.ndarray,
    protein_coords: np.ndarray,
) -> dict:
    """Assemble one standardized interaction record."""
    return {
        "_res_key": res_key,
        "residue_name": res_entry["residue_name"],
        "residue_number": res_entry["residue_number"],
        "insertion_code": res_entry.get("insertion_code", ""),
        "chain": res_entry["chain"],
        "is_backbone": bool(is_backbone),
        "interaction_type": interaction_type,
        "ligand_atom_indices": tuple(ligand_atom_indices),
        "protein_atom_name": protein_atom_name,
        "distance": round(float(distance), 3),
        "angle": round(float(angle), 2) if angle is not None else None,
        "ligand_coords": tuple(round(float(v), 4) for v in ligand_coords),
        "protein_coords": tuple(round(float(v), 4) for v in protein_coords),
    }


def _ring_normal(coords: np.ndarray) -> np.ndarray:
    """Compute a unit normal vector for a planar ring via SVD."""
    centered = coords - coords.mean(axis=0)
    _, _, vh = np.linalg.svd(centered)
    normal = vh[-1]
    norm = float(np.linalg.norm(normal))
    return normal / norm if norm > 1e-12 else np.array([0.0, 0.0, 1.0])


def _angle_deg(a: np.ndarray, vertex: np.ndarray, b: np.ndarray) -> float:
    """Compute the angle A-vertex-B in degrees."""
    v1 = a - vertex
    v2 = b - vertex
    denom = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if denom < 1e-12:
        return 0.0
    cos_ang = float(np.clip(np.dot(v1, v2) / denom, -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_ang)))


def _eval_hbond_geometry(
    donor_atom: Chem.Atom,
    donor_pos: np.ndarray,
    acceptor_pos: np.ndarray,
    donor_conf: Chem.Conformer,
    min_h_angle: float,
    min_heavy_angle: float,
    acceptor_atom: Optional[Chem.Atom] = None,
    acceptor_conf: Optional[Chem.Conformer] = None,
    min_acceptor_angle: float = DEFAULT_HBOND_ACCEPTOR_ANGLE,
    max_h_dist: float = DEFAULT_HBOND_H_DIST,
) -> tuple[bool, Optional[float]]:
    """
    Validate hydrogen-bond geometry using explicit H neighbors when present, falling back to
    heavy-atom antecedent geometry on unprotonated structures, and enforcing acceptor
    heavy-neighbor angle checks on both branches.
    """
    acc_heavy_pos = (
        [
            np.array(acceptor_conf.GetAtomPosition(nbr.GetIdx()), dtype=float)
            for nbr in acceptor_atom.GetNeighbors()
            if nbr.GetAtomicNum() > 1
        ]
        if acceptor_atom is not None and acceptor_conf is not None
        else []
    )

    def _acceptor_angle_ok(ref_pos: np.ndarray) -> bool:
        if not acc_heavy_pos:
            return True
        acc_angles = [_angle_deg(ref_pos, acceptor_pos, p) for p in acc_heavy_pos]
        return float(np.mean(acc_angles)) >= min_acceptor_angle and min(acc_angles) >= min(
            75.0, min_acceptor_angle
        )

    h_neighbors = [nbr for nbr in donor_atom.GetNeighbors() if nbr.GetAtomicNum() == 1]
    if h_neighbors:
        best_ang = -1.0
        best_pass_ang = -1.0
        best_ok = False
        for h_atom in h_neighbors:
            h_pos = np.array(donor_conf.GetAtomPosition(h_atom.GetIdx()), dtype=float)
            h_acc_dist = float(np.linalg.norm(h_pos - acceptor_pos))
            ang = _angle_deg(donor_pos, h_pos, acceptor_pos)
            ok_h = h_acc_dist <= max_h_dist and ang >= min_h_angle and _acceptor_angle_ok(h_pos)
            if ang > best_ang:
                best_ang = ang
            if ok_h and ang > best_pass_ang:
                best_pass_ang = ang
                best_ok = True
        return best_ok, (best_pass_ang if best_ok else best_ang)

    acc_ok = _acceptor_angle_ok(donor_pos)
    heavy_neighbors = [nbr for nbr in donor_atom.GetNeighbors() if nbr.GetAtomicNum() > 1]
    if not heavy_neighbors:
        return acc_ok, None

    angles = [
        _angle_deg(
            np.array(donor_conf.GetAtomPosition(nbr.GetIdx()), dtype=float),
            donor_pos,
            acceptor_pos,
        )
        for nbr in heavy_neighbors
    ]
    mean_ang = float(np.mean(angles))
    donor_ok = mean_ang >= min_heavy_angle and min(angles) >= min(75.0, min_heavy_angle)
    return (donor_ok and acc_ok), mean_ang


def _eval_pi_stacking_geometry(
    p_cent: np.ndarray,
    p_norm: np.ndarray,
    l_cent: np.ndarray,
    l_norm: np.ndarray,
    pi_stacking_dist: float,
    pi_face_dist: float,
    pi_face_angle: float,
    pi_edge_angle: float,
    max_offset: float = 2.0,
) -> tuple[bool, bool, float, float]:
    """
    Evaluate aromatic pi-pi stacking geometry (centroid distance, inter-plane angle, and lateral slippage).

    Returns ``(is_f2f, is_e2f, dist, theta)``.
    """
    vec = l_cent - p_cent
    dist = float(np.linalg.norm(vec))
    if dist > max(pi_stacking_dist, pi_face_dist):
        return False, False, dist, 0.0
    theta = float(
        np.degrees(np.arccos(np.clip(abs(float(np.dot(p_norm, l_norm))), 0.0, 1.0)))
    )
    proj_p = abs(float(np.dot(vec, p_norm)))
    offset_p = math.sqrt(max(0.0, dist * dist - proj_p * proj_p))
    proj_l = abs(float(np.dot(vec, l_norm)))
    offset_l = math.sqrt(max(0.0, dist * dist - proj_l * proj_l))
    min_offset = min(offset_p, offset_l)
    is_f2f = dist <= pi_face_dist and theta <= pi_face_angle and min_offset <= max_offset
    is_e2f = dist <= pi_stacking_dist and pi_edge_angle <= theta <= 90.0 and min_offset <= max_offset
    return is_f2f, is_e2f, dist, theta


def _cation_pi_angle(cation_pos: np.ndarray, ring_cent: np.ndarray, ring_norm: np.ndarray) -> float:
    """Return the angle (0..90 degrees) between the ring normal and the centroid-to-cation vector."""
    vec = cation_pos - ring_cent
    dist = float(np.linalg.norm(vec))
    if dist < 1e-8:
        return 0.0
    cos_ang = abs(float(np.dot(ring_norm, vec / dist)))
    return float(np.degrees(np.arccos(np.clip(cos_ang, 0.0, 1.0))))


def _eval_xbond_geometry(
    c_pos: np.ndarray,
    x_pos: np.ndarray,
    a_pos: np.ndarray,
    acceptor_atom: Optional[Chem.Atom],
    acceptor_conf: Optional[Chem.Conformer],
    min_donor_angle: float,
    min_acceptor_angle: float,
) -> bool:
    """Validate halogen-bond C-X...A and optional X...A-R angles."""
    if _angle_deg(c_pos, x_pos, a_pos) < min_donor_angle:
        return False
    if acceptor_atom is not None and acceptor_conf is not None:
        acc_heavy = [nbr for nbr in acceptor_atom.GetNeighbors() if nbr.GetAtomicNum() > 1]
        if acc_heavy:
            acc_angles = [
                _angle_deg(x_pos, a_pos, np.array(acceptor_conf.GetAtomPosition(nbr.GetIdx()), dtype=float))
                for nbr in acc_heavy
            ]
            if float(np.mean(acc_angles)) < min_acceptor_angle or min(acc_angles) < min(
                75.0, min_acceptor_angle
            ):
                return False
    return True


def _protein_pos_neg_atom_names(res: dict) -> tuple[set[str], set[str]]:
    """Return sets of positively and negatively charged PDB atom names for a residue."""
    canon = res["residue_name"]
    pdb_res = res["pdb_residue_name"]
    pos_names = set(PROTEIN_POS_ATOMS.get(canon, ()))
    if pdb_res in ("HIP", "HSP"):
        pos_names.update({"ND1", "NE2"})
    if pdb_res == "LYN":
        pos_names.clear()
    neg_names = set(PROTEIN_NEG_ATOMS.get(canon, ()))
    if pdb_res in ("ASH", "GLH"):
        neg_names.clear()
    return pos_names, neg_names


def _protein_pi_cation_names(res: dict) -> set[str]:
    """Return PDB atom names of protein cationic centers capable of PiCation interactions."""
    canon = res["residue_name"]
    pdb_res = res["pdb_residue_name"]
    if canon == "LYS":
        return set() if pdb_res == "LYN" else {"NZ"}
    if canon == "ARG":
        return {"CZ"}
    if pdb_res in ("HIP", "HSP"):
        return {"ND1", "NE2"}
    return set()


def _is_protein_hydrophobic_atom(res: dict, atom_name: str, p_atom: Chem.Atom) -> bool:
    """Return True if a protein heavy atom is a nonpolar sidechain carbon or MET/CYS sulfur."""
    if res["is_water"] or res["is_metal"] or atom_name in BACKBONE_ATOMS:
        return False
    anum = p_atom.GetAtomicNum()
    if anum == 6:
        return not any(nb.GetAtomicNum() in (7, 8, 15) for nb in p_atom.GetNeighbors())
    if anum == 16:
        return res["residue_name"] in ("MET", "CYS") and res["pdb_residue_name"] != "CYM"
    return False


_SHORT_RESIDUE_NAMES = frozenset(
    METAL_RESIDUES | {"DA", "DG", "DC", "DT", "DI", "DU", "A", "C", "G", "U", "T", "I"}
)
_RES_TAG_PATTERNS = (
    # Standard 3+ letter residue names (ASP173A, SER-5A, LEU60AA, GLY42)
    re.compile(r"^([A-Za-z]{3,})(-?\d+)([A-Za-z]*)$"),
    # Leading- or middle-digit 2-3 char CCD names (2MG105A, 1MA42A, H2O501A, 5MU12)
    re.compile(r"^([0-9][A-Za-z]{1,2}|[A-Za-z][0-9][A-Za-z])(-?\d+)([A-Za-z]*)$"),
    # Negative residue numbers with any 1-3 char residue name (SO4-5A, ZN-1A)
    re.compile(r"^([A-Za-z0-9]{1,3})(-\d+)([A-Za-z]*)$"),
)
_RES_TAG_SHORT_RE = re.compile(r"^([A-Za-z]{1,2})(\d+)([A-Za-z]*)$")
_RES_TAG_ALNUM3_RE = re.compile(r"^([A-Za-z][A-Za-z0-9]{2})(\d+)([A-Za-z]*)$")
_RES_TAG_FALLBACK_RE = re.compile(r"^([A-Za-z0-9]{1,3}?)(-?\d+)([A-Za-z]*)$")


def _parse_residue_tag_sort_key(res_tag: str) -> tuple:
    """
    Parse a residue tag (e.g. ``'ASP173A'``, ``'SER-5A'``, ``'SO4105A'``, ``'2MG105A'``,
    ``'ZN401A'``, ``'LEU60A:A'``, or ``'ASP10:1'``) into ``(res_num, ins_code, chain, res_name, res_tag)``.
    """
    tag = str(res_tag)
    if ":" in tag:
        head, explicit_chain = tag.rsplit(":", 1)
    else:
        head, explicit_chain = tag, None

    match = None
    for pat in _RES_TAG_PATTERNS:
        match = pat.match(head)
        if match is not None:
            break

    if match is None:
        m_short = _RES_TAG_SHORT_RE.match(head)
        if m_short is not None and m_short.group(1).upper() in _SHORT_RESIDUE_NAMES:
            match = m_short
        else:
            match = _RES_TAG_ALNUM3_RE.match(head) or _RES_TAG_FALLBACK_RE.match(head)

    if match is None:
        return (float("inf"), "", "", tag, tag)

    res_name, res_num_str, suffix = match.groups()
    if explicit_chain is not None:
        ins_code, chain = suffix, explicit_chain
    elif len(suffix) >= 2:
        ins_code, chain = suffix[0], suffix[1:]
    else:
        ins_code, chain = "", suffix

    return (int(res_num_str), ins_code, chain, res_name, tag)


def _resolve_pli_axes_box(
    figsize: tuple[float, float],
) -> tuple[list[float], float, float]:
    """Return Matplotlib axes [left, bottom, width, height] fractions and usable (ax_w_in, ax_h_in) inches."""
    fig_w, fig_h = float(figsize[0]), float(figsize[1])
    margin_in = min(0.1, 0.05 * min(fig_w, fig_h))
    ax_w_in = max(fig_w - 2.0 * margin_in, 1e-3)
    ax_h_in = max(fig_h - 2.0 * margin_in, 1e-3)
    return (
        [margin_in / fig_w, margin_in / fig_h, ax_w_in / fig_w, ax_h_in / fig_h],
        ax_w_in,
        ax_h_in,
    )


def _pad_bounds_to_aspect(
    x_min: float,
    x_max: float,
    y_min: float,
    y_max: float,
    target_aspect: float,
) -> tuple[float, float, float, float]:
    """Symmetrically expand x or y bounds so (x_max - x_min) / (y_max - y_min) matches target_aspect."""
    span_w = max(float(x_max) - float(x_min), 1e-6)
    span_h = max(float(y_max) - float(y_min), 1e-6)
    aspect = max(float(target_aspect), 1e-6)
    cur_aspect = span_w / span_h
    if cur_aspect < aspect:
        pad_x = 0.5 * (span_h * aspect - span_w)
        x_min -= pad_x
        x_max += pad_x
    elif cur_aspect > aspect:
        pad_y = 0.5 * (span_w / aspect - span_h)
        y_min -= pad_y
        y_max += pad_y
    return float(x_min), float(x_max), float(y_min), float(y_max)


def _hydro_label_bounds(
    lx: float,
    ly: float,
    ha: str,
    labels: list[str],
    est_w: float,
    est_h: float,
    px_per_pt: float,
) -> tuple[float, float, float, float]:
    """Return data-coordinate bounding box (bx0, bx1, by0, by1) enclosing a 9.5 pt hydrophobic label."""
    max_chars = max((len(s) for s in labels), default=1)
    n_lines = max(len(labels), 1)
    phys_w = max_chars * 0.65 * 9.5 * px_per_pt + 6.0 * px_per_pt
    phys_h = n_lines * 1.30 * 9.5 * px_per_pt + 4.0 * px_per_pt
    box_w = max(float(est_w), phys_w)
    box_h = max(float(est_h), phys_h)
    if ha == "left":
        bx0, bx1 = lx - 8.0, lx + box_w + 10.0
    elif ha == "right":
        bx0, bx1 = lx - box_w - 10.0, lx + 8.0
    else:
        bx0, bx1 = lx - 0.5 * box_w - 8.0, lx + 0.5 * box_w + 8.0
    by0 = ly - 0.5 * box_h - 10.0
    by1 = ly + 0.5 * box_h + 10.0
    return float(bx0), float(bx1), float(by0), float(by1)


def _compute_rdkit_render_scale(
    canvas_w: int,
    canvas_h: int,
    span_w: float,
    span_h: float,
    ax_w_in: float,
    ax_h_in: float,
    dpi: Union[int, float],
) -> float:
    """
    Compute the Cairo supersampling factor s >= 1.0 needed so an embedded RDKit raster achieves >= 1:1
    native pixel density at (ax_w_in, ax_h_in, dpi), bounded by safety caps.
    """
    px_per_data = min(
        (float(ax_w_in) * float(dpi)) / max(float(span_w), 1e-6),
        (float(ax_h_in) * float(dpi)) / max(float(span_h), 1e-6),
    )
    max_dim_scale = _PLI_MAX_CANVAS_DIM / max(float(canvas_w), float(canvas_h), 1.0)
    scale_cap = max(1.0, min(_PLI_MAX_RENDER_SCALE, max_dim_scale))
    return float(np.clip(px_per_data, 1.0, scale_cap))


def _render_rdkit_cairo(
    mol: Chem.Mol,
    logical_size: tuple[int, int],
    padding: float,
    bond_line_width: float = 2.1,
    render_scale: float = 1.0,
    transparent_bg: bool = False,
    black_and_white: bool = False,
    atom_palette: Optional[dict] = None,
) -> tuple[np.ndarray, dict[int, tuple[float, float]], float]:
    """
    Render a 2D RDKit molecule on a MolDraw2DCairo surface supersampled by render_scale and return
    (rgba_image, atom_pixels_in_logical_coords, effective_scale).
    """
    w, h = int(logical_size[0]), int(logical_size[1])
    max_dim_scale = _PLI_MAX_CANVAS_DIM / max(float(w), float(h), 1.0)
    scale_cap = max(1.0, min(_PLI_MAX_RENDER_SCALE, max_dim_scale))
    s = float(np.clip(float(render_scale), 1.0, scale_cap))
    px_w = max(1, int(round(w * s)))
    px_h = max(1, int(round(h * s)))
    sx = px_w / float(w)
    sy = px_h / float(h)
    eff_s = 0.5 * (sx + sy)

    drawer = create_cairo_drawer(px_w, px_h)
    opts = drawer.drawOptions()
    opts.padding = float(padding)
    opts.bondLineWidth = float(bond_line_width) * eff_s
    if eff_s > 1.0 + 1e-6:
        base_max = opts.maxFontSize if opts.maxFontSize > 0 else 40
        base_min = opts.minFontSize if opts.minFontSize > 0 else 6
        opts.maxFontSize = int(round(base_max * eff_s))
        opts.minFontSize = max(6, int(round(base_min * eff_s)))
    if transparent_bg:
        opts.setBackgroundColour((1.0, 1.0, 1.0, 0.0))
    if black_and_white:
        opts.useBWAtomPalette()
    elif atom_palette is not None:
        opts.updateAtomPalette(atom_palette)

    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    png_bytes = drawer.GetDrawingText()
    image = np.array(Image.open(io.BytesIO(png_bytes)).convert("RGBA"))

    atom_pixels: dict[int, tuple[float, float]] = {}
    for idx in range(mol.GetNumAtoms()):
        pt = drawer.GetDrawCoords(idx)
        atom_pixels[idx] = (float(pt.x) / sx, float(pt.y) / sy)

    return image, atom_pixels, eff_s


def _compute_circle_label_fontsize(label: str, diam_pt: float) -> float:
    """Scale bold residue-circle label fontsize to target ~65-75% circle width fill."""
    lines = label.split("\n")
    n_lines = max(len(lines), 1)
    max_chars = max((len(line) for line in lines), default=3)
    f_width = (0.70 * float(diam_pt)) / max(max_chars * 0.72, 1.0)
    f_height = (0.54 * float(diam_pt)) / (2.20 if n_lines >= 2 else 1.15)
    return float(np.clip(min(f_width, f_height), 5.0, 14.0))


def _validate_dpi_and_figsize(
    dpi: Union[int, float],
    figsize: Optional[tuple[float, float]],
    default_figsize: Optional[tuple[float, float]] = None,
) -> tuple[Union[int, float], Optional[tuple[float, float]]]:
    """Validate Matplotlib ``dpi`` and optional ``figsize`` parameters."""
    if (
        isinstance(dpi, bool)
        or not isinstance(dpi, (int, float))
        or not math.isfinite(float(dpi))
        or float(dpi) <= 0
    ):
        raise ValueError(f"dpi must be a positive finite number, got {dpi!r}.")
    dpi_val: Union[int, float] = int(dpi) if float(dpi).is_integer() else float(dpi)

    if figsize is not None:
        if (
            not isinstance(figsize, (tuple, list))
            or len(figsize) != 2
            or any(
                isinstance(dim, bool)
                or not isinstance(dim, (int, float))
                or not math.isfinite(float(dim))
                or float(dim) <= 0
                for dim in figsize
            )
        ):
            raise ValueError(
                f"figsize must be a (width, height) tuple of positive finite numbers, got {figsize!r}."
            )
        plot_figsize: Optional[tuple[float, float]] = (float(figsize[0]), float(figsize[1]))
    else:
        plot_figsize = default_figsize
    return dpi_val, plot_figsize


def _finalize_matplotlib_figure(
    fig,
    savefig: Optional[str],
    dpi: Union[int, float],
    show: bool,
    tight_bbox: bool = True,
):
    """Save a Matplotlib figure when savefig is set and either display or return it."""
    if savefig is not None:
        savefig_str = str(savefig).strip()
        if not savefig_str:
            raise ValueError("savefig must be a non-empty file path when provided.")
        parent_dir = os.path.dirname(savefig_str)
        if parent_dir:
            os.makedirs(parent_dir, exist_ok=True)
        save_kwargs = {"dpi": dpi, "facecolor": "white"}
        if tight_bbox:
            save_kwargs["bbox_inches"] = "tight"
            save_kwargs["pad_inches"] = 0.1
        fig.savefig(savefig_str, **save_kwargs)

    if show:
        plt.show()
        plt.close(fig)
        return None
    return fig


def _write_single_pli_pml(
    pli: "PLI",
    savepath_str: str,
    mol_prefix: str,
    pocket_repr: Optional[str],
    show_labels: bool,
    split_hbonds: bool,
    include_pharmacophore: bool,
    sphere_size: float,
    line_width: float,
    dash_gap: Optional[float],
    dash_width: Optional[float],
    dash_radius: Optional[float],
    palette: dict[str, tuple[float, float, float]],
    verbose: bool = True,
) -> None:
    """Write a PyMOL ``.pml`` script for the currently active ligand in ``pli``."""
    dash_prefixes = {
        "HBond_Donor": "hbond",
        "HBond_Acceptor": "hbond",
        "Pi_Stacking": "pistack",
        "Cation_Pi": "catpi",
        "Ionic": "ionic",
        "Metal": "metal",
        "Clash": "clash",
    }

    mol_prefix = sanitize_pymol_name(mol_prefix, fallback="Lig")
    pocket_sel = f"{mol_prefix}_pli_pocket_residues"
    group_members: list[str] = []
    has_pocket = False

    palette_color_names: dict[str, str] = {}
    used_palette_colors: set[str] = set()
    for idx, key in enumerate(palette):
        base_name = sanitize_pymol_name(str(key).lower(), fallback=f"color_{idx}")
        cname = base_name
        suffix = 2
        while cname in used_palette_colors:
            cname = f"{base_name}_{suffix}"
            suffix += 1
        used_palette_colors.add(cname)
        palette_color_names[key] = cname

    pharm_color_names: dict[str, str] = {}
    used_pharm_colors: set[str] = set()
    for idx, fam in enumerate(FEATURE_COLORS):
        base_name = sanitize_pymol_name(str(fam).lower(), fallback=f"pharm_{idx}")
        cname = base_name
        suffix = 2
        while cname in used_pharm_colors:
            cname = f"{base_name}_{suffix}"
            suffix += 1
        used_pharm_colors.add(cname)
        pharm_color_names[fam] = cname

    with open(savepath_str, "w") as f:
        f.write("# Drag-and-drop PyMOL script generated by pharmacophore-toolkit (PLI)\n")
        f.write("set auto_zoom, off\n\n")

        for key, rgb in palette.items():
            f.write(
                f"set_color {mol_prefix}_pli_{palette_color_names[key]}_color, "
                f"[{rgb[0]:.4f}, {rgb[1]:.4f}, {rgb[2]:.4f}]\n"
            )

        if include_pharmacophore:
            for fam, rgb in FEATURE_COLORS.items():
                f.write(
                    f"set_color {mol_prefix}_pli_pharm_{pharm_color_names[fam]}_color, "
                    f"[{rgb[0]:.4f}, {rgb[1]:.4f}, {rgb[2]:.4f}]\n"
                )
        f.write("recolor\n\n")

        unique_residues = sorted(
            {(rec["chain"], int(rec["residue_number"]), rec.get("insertion_code", "")) for rec in pli._interaction_records}
        )
        if unique_residues:
            has_pocket = True
            has_metal = any(rec["residue_name"] in METAL_RESIDUES for rec in pli._interaction_records)
            has_water = any(rec["residue_name"] in WATER_RESIDUES for rec in pli._interaction_records)
            has_protein = any(
                rec["residue_name"] not in METAL_RESIDUES and rec["residue_name"] not in WATER_RESIDUES
                for rec in pli._interaction_records
            )
            scope_parts = ["polymer.protein"]
            if has_metal:
                scope_parts.append("inorganic")
            if has_water:
                scope_parts.append("solvent")
            scope_expr = scope_parts[0] if len(scope_parts) == 1 else f"({' or '.join(scope_parts)})"
            clauses = [
                f"(chain {ch} and resi {pymol_resi_expr(rnum, ins)})"
                if ch
                else f"(resi {pymol_resi_expr(rnum, ins)})"
                for ch, rnum, ins in unique_residues
            ]
            f.write(f"select {pocket_sel}, {scope_expr} and ({' or '.join(clauses)})\n")
            f.write("deselect\n")
            if pocket_repr is not None:
                if not has_metal and not has_water:
                    f.write(f"show {pocket_repr}, {pocket_sel}\n")
                    if pocket_repr == "lines":
                        f.write(f"set line_width, {line_width}, {pocket_sel}\n")
                    f.write(f"util.cnc {pocket_sel}\n")
                else:
                    if has_protein:
                        f.write(f"show {pocket_repr}, {pocket_sel} and polymer.protein\n")
                        if pocket_repr == "lines":
                            f.write(f"set line_width, {line_width}, {pocket_sel} and polymer.protein\n")
                        f.write(f"util.cnc {pocket_sel} and polymer.protein\n")
                    if has_metal:
                        f.write(f"show spheres, {pocket_sel} and inorganic\n")
                        f.write(f"set sphere_scale, 0.35, {pocket_sel} and inorganic\n")
                    if has_water:
                        f.write(f"show nb_spheres, {pocket_sel} and solvent\n")
            f.write("\n")
            group_members.append(pocket_sel)

        dash_idx = 0
        for rec in pli._interaction_records:
            itype = rec["interaction_type"]
            if itype not in dash_prefixes:
                continue
            dash_idx += 1
            prefix = dash_prefixes[itype]
            rnum_int = int(rec["residue_number"])
            res_part = sanitize_pymol_name(str(rec["residue_name"]), fallback="RES")
            rnum_part = f"_m{abs(rnum_int)}" if rnum_int < 0 else str(rnum_int)
            ins_raw = rec.get("insertion_code", "")
            ins_part = sanitize_pymol_name(ins_raw, fallback="") if ins_raw else ""
            obj_name = f"{mol_prefix}_{prefix}_{res_part}{rnum_part}{ins_part}_{dash_idx}"
            color_key = (
                (itype if split_hbonds else "HBond")
                if itype in ("HBond_Donor", "HBond_Acceptor")
                else itype
            )
            color_slug = palette_color_names.get(
                color_key, sanitize_pymol_name(str(color_key).lower(), fallback="interaction")
            )
            lx, ly, lz = rec["ligand_coords"]
            px, py, pz = rec["protein_coords"]

            f.write(f"pseudoatom _pli_tmp_a, pos=[{lx}, {ly}, {lz}]\n")
            f.write(f"pseudoatom _pli_tmp_b, pos=[{px}, {py}, {pz}]\n")
            f.write(f"distance {obj_name}, _pli_tmp_a, _pli_tmp_b\n")
            f.write("delete _pli_tmp_a\n")
            f.write("delete _pli_tmp_b\n")
            f.write(f"set dash_color, {mol_prefix}_pli_{color_slug}_color, {obj_name}\n")
            if dash_gap is not None:
                f.write(f"set dash_gap, {dash_gap}, {obj_name}\n")
            if dash_width is not None:
                f.write(f"set dash_width, {dash_width}, {obj_name}\n")
            if dash_radius is not None:
                f.write(f"set dash_radius, {dash_radius}, {obj_name}\n")
            if not show_labels:
                f.write(f"hide labels, {obj_name}\n")
            f.write("\n")
            group_members.append(obj_name)

        if include_pharmacophore:
            feats = pli._records_to_pharmacophore()
            wedges = coincident_feature_wedges(feats)

            pharm_counts: dict[str, int] = {}
            split_specs = []
            for (fam, _, x, y, z), (_, group_size, phi0, phi1) in zip(feats, wedges):
                pharm_counts[fam] = pharm_counts.get(fam, 0) + 1
                fam_obj = sanitize_pymol_name(str(fam), fallback="Feature")
                obj_name = f"{mol_prefix}_pli_pharm_{fam_obj}_{pharm_counts[fam]}"
                if group_size == 1:
                    fam_color = pharm_color_names.get(
                        fam, sanitize_pymol_name(str(fam).lower(), fallback="feature")
                    )
                    f.write(f"pseudoatom {obj_name}, pos=[{x}, {y}, {z}]\n")
                    f.write(f"show spheres, {obj_name}\n")
                    f.write(f"hide nonbonded, {obj_name}\n")
                    f.write(f"color {mol_prefix}_pli_pharm_{fam_color}_color, {obj_name}\n")
                    f.write(f"set sphere_scale, {sphere_size}, {obj_name}\n")
                    f.write(f"set sphere_transparency, 0.25, {obj_name}\n\n")
                else:
                    rgb = tuple(FEATURE_COLORS.get(fam, (0.5, 0.5, 0.5)))
                    split_specs.append((obj_name, float(x), float(y), float(z), rgb, phi0, phi1))
                group_members.append(obj_name)

            if split_specs:
                f.write(
                    format_pymol_split_spheres_block(
                        split_specs,
                        sphere_scale=sphere_size,
                        transparency=0.25,
                    )
                )

        if group_members:
            f.write(f"group {mol_prefix}_pli_interactions, {' '.join(group_members)}\n")
        f.write("set auto_zoom, on\n")
        if has_pocket:
            f.write(f"zoom {pocket_sel}, 6\n")

    if verbose:
        print(f"Protein–ligand interaction script written to {savepath_str}.")


def _prepare_view_payload(
    pli: "PLI",
    pocket_repr: str,
    protein_repr: Optional[str],
    show_labels: bool,
    show_distances: bool,
    split_hbonds: bool,
    include_pharmacophore: bool,
    color: Optional[dict],
    pdb_data: Optional[str] = None,
    include_pdb: bool = True,
    name: Optional[str] = None,
) -> dict:
    """Build backend-neutral 3D receptor/ligand/interaction geometry specs for PLI.view()."""
    palette = resolve_color_palette(PLI_COLORS, color)
    if include_pdb and pdb_data is None:
        with open(pli.protein_pdb, "r") as f:
            pdb_data = f.read()
    lig_molblock = Chem.MolToMolBlock(pli.ligand_no_h)

    prot_conf = pli.protein.GetConformer()
    res_lookup = {
        (res["chain"], int(res["residue_number"]), res.get("insertion_code", ""), res["residue_name"]): res
        for res in pli.pocket_residues
    }

    multi_chain = _resolve_show_chain("auto", (rec.get("chain", "") for rec in pli._interaction_records))

    seen_res: dict[tuple[str, int, str, str], dict] = {}
    for rec in pli._interaction_records:
        rk = (rec["chain"], int(rec["residue_number"]), rec.get("insertion_code", ""), rec["residue_name"])
        if rk not in seen_res:
            seen_res[rk] = rec

    pocket_sels: list[dict] = []
    metal_sels: list[dict] = []
    water_sels: list[dict] = []
    residue_labels: list[dict] = []
    for (ch, rnum, ins_code, rname) in sorted(seen_res.keys(), key=lambda x: (x[0], x[1], x[2], x[3])):
        rec = seen_res[(ch, rnum, ins_code, rname)]
        res_entry = res_lookup.get((ch, rnum, ins_code, rname))
        is_metal = (
            bool(res_entry["is_metal"])
            if res_entry is not None
            else (rname.strip().upper() in METAL_RESIDUES)
        )
        is_water = (
            bool(res_entry["is_water"])
            if res_entry is not None
            else (rname.strip().upper() in WATER_RESIDUES)
        )

        sel: dict[str, Union[str, int]] = {"model": 0, "resi": rnum}
        if ch:
            sel["chain"] = ch
        if ins_code:
            sel["icode"] = ins_code
        if is_metal or is_water:
            pdb_rname = res_entry["pdb_residue_name"] if res_entry is not None else rname
            sel["resn"] = pdb_rname
            if is_metal:
                metal_sels.append(sel)
            else:
                water_sels.append(sel)
        else:
            pocket_sels.append(sel)

        if show_labels:
            anchor = None
            if res_entry is not None:
                for p_idx in res_entry["heavy_atom_indices"]:
                    info = pli.protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo()
                    if info is not None and info.GetName().strip().upper() == "CA":
                        pos = prot_conf.GetAtomPosition(p_idx)
                        anchor = (float(pos.x), float(pos.y), float(pos.z))
                        break
                if anchor is None and res_entry["heavy_atom_indices"]:
                    pts = np.mean([prot_conf.GetAtomPosition(i) for i in res_entry["heavy_atom_indices"]], axis=0)
                    anchor = (float(pts[0]), float(pts[1]), float(pts[2]))
            if anchor is None:
                anchor = tuple(float(c) for c in rec["protein_coords"])

            residue_labels.append({
                "text": _format_poseview_label(
                    rec["residue_name"], rnum, ch, include_chain=multi_chain, ins_code=ins_code
                ),
                "x": anchor[0],
                "y": anchor[1],
                "z": anchor[2],
            })

    dash_types = {"HBond_Donor", "HBond_Acceptor", "Pi_Stacking", "Cation_Pi", "Ionic", "Metal", "Clash"}
    cylinders: list[dict] = []
    ring_spheres: list[dict] = []
    distance_labels: list[dict] = []

    for rec in pli._interaction_records:
        itype = rec["interaction_type"]
        if itype not in dash_types:
            continue
        color_key = (
            (itype if split_hbonds else "HBond")
            if itype in ("HBond_Donor", "HBond_Acceptor")
            else itype
        )
        hex_col = _rgb_to_hex(palette.get(color_key, (0.2, 0.2, 0.2)))
        lx, ly, lz = [float(v) for v in rec["ligand_coords"]]
        px, py, pz = [float(v) for v in rec["protein_coords"]]
        cylinders.append({
            "start": {"x": lx, "y": ly, "z": lz},
            "end": {"x": px, "y": py, "z": pz},
            "radius": 0.06,
            "dashed": True,
            "dashLength": 0.25,
            "gapLength": 0.18,
            "color": hex_col,
        })
        if len(rec["ligand_atom_indices"]) > 1:
            ring_spheres.append({"x": lx, "y": ly, "z": lz, "radius": 0.18, "color": hex_col})
        if rec.get("protein_atom_name") == "RING":
            ring_spheres.append({"x": px, "y": py, "z": pz, "radius": 0.18, "color": hex_col})
        if show_distances and rec.get("distance") is not None:
            distance_labels.append({
                "text": f"{float(rec['distance']):.1f} Å",
                "x": 0.5 * (lx + px),
                "y": 0.5 * (ly + py),
                "z": 0.5 * (lz + pz),
                "color": hex_col,
            })

    pharm_feats: list[dict] = []
    if include_pharmacophore:
        feats = pli._records_to_pharmacophore()
        pharm_feats = build_view_feature_specs(feats, INTERACTIVE_COLORS, opacity=0.35)

    payload = {
        "lig_molblock": lig_molblock,
        "protein_repr": protein_repr,
        "pocket_repr": pocket_repr,
        "pocket_sels": pocket_sels,
        "metal_sels": metal_sels,
        "water_sels": water_sels,
        "residue_labels": residue_labels,
        "cylinders": cylinders,
        "ring_spheres": ring_spheres,
        "distance_labels": distance_labels,
        "pharm_feats": pharm_feats,
    }
    if include_pdb:
        payload["pdb_data"] = pdb_data
    if name is not None:
        payload["name"] = name
    return payload


def _render_pli_jupyter(payload: dict, window: tuple[int, int]):
    """Render an interactive py3Dmol widget in Jupyter for a PLI complex."""
    viewer = py3Dmol.view(width=window[0], height=window[1])
    viewer.setBackgroundColor("white")
    viewer.addModel(payload["pdb_data"], "pdb")
    if payload["protein_repr"] == "cartoon":
        viewer.setStyle({"model": 0}, {"cartoon": {"color": "#CBD5E1", "opacity": 0.65}})
    elif payload["protein_repr"] == "line":
        viewer.setStyle({"model": 0}, {"line": {"color": "#CBD5E1", "opacity": 0.45}})
    else:
        viewer.setStyle({"model": 0}, {})

    pocket_style = (
        {"stick": {"colorscheme": "grayCarbon", "radius": 0.16}}
        if payload["pocket_repr"] == "stick"
        else {"line": {"colorscheme": "grayCarbon", "linewidth": 2.0}}
    )
    for sel in payload["pocket_sels"]:
        viewer.addStyle(sel, pocket_style)
    for sel in payload.get("metal_sels", ()):
        viewer.addStyle(sel, {"sphere": {"colorscheme": "Jmol", "radius": 0.45}})
    for sel in payload.get("water_sels", ()):
        viewer.addStyle(sel, {"sphere": {"colorscheme": "Jmol", "radius": 0.30}})

    viewer.addModel(payload["lig_molblock"], "mol")
    viewer.setStyle({"model": 1}, {"stick": {"colorscheme": "cyanCarbon", "radius": 0.20}})

    for cyl in payload["cylinders"]:
        viewer.addCylinder(cyl)

    for sp in payload["ring_spheres"]:
        viewer.addSphere({
            "center": {"x": sp["x"], "y": sp["y"], "z": sp["z"]},
            "radius": sp["radius"],
            "color": sp["color"],
            "opacity": 0.9,
        })

    for lbl in payload["residue_labels"]:
        viewer.addLabel(lbl["text"], {
            "position": {"x": lbl["x"], "y": lbl["y"], "z": lbl["z"]},
            "fontSize": 11,
            "fontColor": "#1E293B",
            "showBackground": True,
            "backgroundColor": "#F8FAFC",
            "backgroundOpacity": 0.85,
        })

    for dl in payload["distance_labels"]:
        viewer.addLabel(dl["text"], {
            "position": {"x": dl["x"], "y": dl["y"], "z": dl["z"]},
            "fontSize": 10,
            "fontColor": "white",
            "showBackground": True,
            "backgroundColor": dl["color"],
            "backgroundOpacity": 0.9,
        })

    if payload["pharm_feats"]:
        for feat in payload["pharm_feats"]:
            if feat["phi0"] is None:
                viewer.addSphere({
                    "center": {"x": feat["x"], "y": feat["y"], "z": feat["z"]},
                    "radius": feat["radius"],
                    "color": feat["color"],
                    "opacity": feat["opacity"],
                })
            else:
                mesh = build_sphere_wedge_mesh(
                    feat["x"], feat["y"], feat["z"], feat["radius"], feat["phi0"], feat["phi1"]
                )
                viewer.addCustom({**mesh, "color": feat["color"], "opacity": feat["opacity"]})

    viewer.zoomTo({"model": 1})
    return viewer.show()


def _render_pli_marimo(
    pdb_data: str,
    lig_payloads: list[dict],
    protein_repr: Optional[str],
    pocket_repr: str,
    window: tuple[int, int],
    prefix: str,
):
    """Render a self-contained 3Dmol.js Marimo iframe for one or more PLI complexes."""
    mo = import_marimo()

    width, height = window
    toolbar_html = marimo_standard_toolbar_html(hide_selector=len(lig_payloads) <= 1)
    controls_js = marimo_snapshot_and_pan_js(
        'LIGANDS.length > 1 ? PREFIX + "_mol_" + (+sel.value + 1) + "_interactions.png" : PREFIX + "_interactions.png"',
        recenter_target="{model: 1}",
    )
    html = f"""
    {THREEDMOL_SCRIPT_TAG}
    {toolbar_html}
    <div id="viewer" style="width:{width}px;height:{height}px;position:relative"></div>
    <script>
    const PDB_DATA = {json_for_script(pdb_data)};
    const LIGANDS = {json_for_script(lig_payloads)};
    const PROTEIN_REPR = {json_for_script(protein_repr)};
    const POCKET_REPR = {json_for_script(pocket_repr)};
    const PREFIX = {json_for_script(str(prefix))};
    const box = document.getElementById("viewer");
    const sel = document.getElementById("sel");
    LIGANDS.forEach((d, i) => sel.add(new Option(d.name || ("Molecule " + (i + 1)), i)));
    const viewer = $3Dmol.createViewer(box, {{backgroundColor: "white"}});

    {ADD_WEDGE_JS}

    function render(i) {{
      const d = LIGANDS[i];
      viewer.removeAllModels();
      viewer.removeAllShapes();
      viewer.removeAllLabels();

      viewer.addModel(PDB_DATA, "pdb");
      if (PROTEIN_REPR === "cartoon") {{
        viewer.setStyle({{model: 0}}, {{cartoon: {{color: "#CBD5E1", opacity: 0.65}}}});
      }} else if (PROTEIN_REPR === "line") {{
        viewer.setStyle({{model: 0}}, {{line: {{color: "#CBD5E1", opacity: 0.45}}}});
      }} else {{
        viewer.setStyle({{model: 0}}, {{}});
      }}

      const pocketStyle = POCKET_REPR === "stick"
        ? {{stick: {{colorscheme: "grayCarbon", radius: 0.16}}}}
        : {{line: {{colorscheme: "grayCarbon", linewidth: 2.0}}}};
      d.pocket_sels.forEach(s => viewer.addStyle(s, pocketStyle));
      (d.metal_sels || []).forEach(s => viewer.addStyle(s, {{sphere: {{colorscheme: "Jmol", radius: 0.45}}}}));
      (d.water_sels || []).forEach(s => viewer.addStyle(s, {{sphere: {{colorscheme: "Jmol", radius: 0.30}}}}));

      viewer.addModel(d.lig_molblock, "mol");
      viewer.setStyle({{model: 1}}, {{stick: {{colorscheme: "cyanCarbon", radius: 0.20}}}});

      d.cylinders.forEach(c => viewer.addCylinder(c));
      d.ring_spheres.forEach(sp => {{
        viewer.addSphere({{center: {{x: sp.x, y: sp.y, z: sp.z}}, radius: sp.radius, color: sp.color, opacity: 0.9}});
      }});
      d.residue_labels.forEach(lbl => {{
        viewer.addLabel(lbl.text, {{
          position: {{x: lbl.x, y: lbl.y, z: lbl.z}},
          fontSize: 11, fontColor: "#1E293B", showBackground: true,
          backgroundColor: "#F8FAFC", backgroundOpacity: 0.85
        }});
      }});
      d.distance_labels.forEach(dl => {{
        viewer.addLabel(dl.text, {{
          position: {{x: dl.x, y: dl.y, z: dl.z}},
          fontSize: 10, fontColor: "white", showBackground: true,
          backgroundColor: dl.color, backgroundOpacity: 0.9
        }});
      }});
      d.pharm_feats.forEach(f => {{
        if (f.phi0 !== null) addWedge(viewer, f);
        else viewer.addSphere({{center: {{x: f.x, y: f.y, z: f.z}}, radius: f.radius, color: f.color, opacity: f.opacity}});
      }});

      viewer.zoomTo({{model: 1}});
      viewer.render();
    }}

    {controls_js}
    sel.onchange = () => render(+sel.value);
    render(0);
    </script>"""
    return mo.iframe(html, height=f"{height + 65}px")


def _resolve_show_chain(show_chain: Union[bool, str], chains: Iterable[Optional[str]]) -> bool:
    """Validate ``show_chain`` (strict bool or ``'auto'``) and resolve whether to include chain IDs."""
    if not (isinstance(show_chain, bool) or show_chain == "auto"):
        raise ValueError(f"Invalid show_chain={show_chain!r}. Expected True, False, or 'auto'.")
    if show_chain == "auto":
        distinct_chains = {str(ch or "").strip() for ch in chains}
        return len(distinct_chains) > 1
    return show_chain


def _format_table_residue_tags(
    residues: Sequence[dict],
    *,
    show_chain: Union[bool, str] = True,
) -> list[str]:
    """
    Format uppercase residue header tags aligned 1-to-1 with ``residues``.

    When ``include_chain`` resolves to ``True``, keeps compact legacy tags (e.g. ``'ASP173A'``,
    ``'LEU60AA'``) whenever unambiguous, and inserts a ``':'`` chain delimiter (e.g. ``'ASP10:1'``,
    ``'LEU60:A'``) for numeric chains or whenever two distinct residues would otherwise share the
    same raw tag.
    """
    res_list = list(residues)
    include_chain = _resolve_show_chain(show_chain, (r.get("chain", "") for r in res_list))
    if not res_list:
        return []
    if not include_chain:
        return [
            f"{r['residue_name']}{int(r['residue_number'])}{str(r.get('insertion_code', '') or '').strip()}"
            for r in res_list
        ]

    parsed = [
        (
            str(r["residue_name"]),
            int(r["residue_number"]),
            str(r.get("insertion_code", "") or "").strip(),
            str(r.get("chain", "") or "").strip(),
        )
        for r in res_list
    ]
    raw_to_identities: dict[str, set[tuple[str, int, str, str]]] = {}
    for ident in parsed:
        res_name, res_num, ins, ch = ident
        raw_tag = f"{res_name}{res_num}{ins}{ch}"
        raw_to_identities.setdefault(raw_tag, set()).add(ident)

    tags: list[str] = []
    for res_name, res_num, ins, ch in parsed:
        raw_tag = f"{res_name}{res_num}{ins}{ch}"
        needs_colon = bool(ch) and (ch[0].isdigit() or len(raw_to_identities[raw_tag]) > 1)
        if needs_colon:
            tags.append(f"{res_name}{res_num}{ins}:{ch}")
        else:
            tags.append(raw_tag)
    return tags


def _prepare_barcode_rows(
    df: pd.DataFrame,
    group_by: str,
) -> tuple[list[tuple[str, str, str]], list[float], list[str], list[float]]:
    """Parse, sort, and compute Y-axis tick centers and divider lines for PLI.plot_barcode()."""
    raw_cols = [
        c
        for c in df.columns
        if c not in ("name", "mol_name", "smiles")
        and (pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_bool_dtype(df[c]))
    ]
    parsed: list[tuple[str, str, str]] = []
    for col in raw_cols:
        col_str = str(col)
        if "_" in col_str:
            itype, res_tag = col_str.split("_", 1)
        else:
            itype, res_tag = col_str, col_str
        parsed.append((col, itype, res_tag))

    if not parsed:
        return [], [], [], []

    order_map = {name: i for i, name in enumerate(PROLIG_INTERACTION_ORDER)}
    if group_by == "residue":
        parsed.sort(
            key=lambda item: (
                _parse_residue_tag_sort_key(item[2]),
                order_map.get(item[1], len(order_map)),
                item[1],
            )
        )
        ytick_pos: list[float] = []
        ytick_labels: list[str] = []
        dividers: list[float] = []
        start = 0
        while start < len(parsed):
            tag = parsed[start][2]
            end = start + 1
            while end < len(parsed) and parsed[end][2] == tag:
                end += 1
            ytick_pos.append(0.5 * (start + end))
            ytick_labels.append(tag)
            if end < len(parsed):
                dividers.append(float(end))
            start = end
        return parsed, ytick_pos, ytick_labels, dividers

    parsed.sort(
        key=lambda item: (
            order_map.get(item[1], len(order_map)),
            item[1],
            _parse_residue_tag_sort_key(item[2]),
        )
    )
    ytick_pos = [r + 0.5 for r in range(len(parsed))]
    ytick_labels = [item[2] for item in parsed]
    dividers = [float(r) for r in range(1, len(parsed)) if parsed[r][1] != parsed[r - 1][1]]
    return parsed, ytick_pos, ytick_labels, dividers


def _protein_hbond_role(
    canonical_res: str,
    pdb_res: str,
    atom_name: str,
    atom: Chem.Atom,
) -> tuple[bool, bool, bool]:
    """
    Return (can_donate, can_accept, is_backbone) for a protein N/O/S atom.
    """
    if canonical_res in WATER_RESIDUES:
        return True, True, False
    if atom_name == "N":
        return canonical_res != "PRO", False, True
    if atom_name in ("O", "OXT"):
        return False, True, True

    if canonical_res == "LYS" and atom_name == "NZ":
        return (True, True, False) if pdb_res == "LYN" else (True, False, False)

    pure_donors = {
        ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
        ("TRP", "NE1"),
        ("ASN", "ND2"),
        ("GLN", "NE2"),
    }
    if (canonical_res, atom_name) in pure_donors:
        return True, False, False

    if canonical_res == "ASP" and atom_name in ("OD1", "OD2"):
        return pdb_res == "ASH", True, False
    if canonical_res == "GLU" and atom_name in ("OE1", "OE2"):
        return pdb_res == "GLH", True, False
    if (canonical_res, atom_name) in {("ASN", "OD1"), ("GLN", "OE1"), ("MET", "SD")}:
        return False, True, False

    if (canonical_res, atom_name) in {("SER", "OG"), ("THR", "OG1"), ("TYR", "OH")}:
        return True, True, False
    if canonical_res == "CYS" and atom_name == "SG":
        if pdb_res == "CYX":
            return False, False, False
        if pdb_res == "CYM":
            return False, True, False
        return True, True, False

    if canonical_res == "HIS" and atom_name in ("ND1", "NE2"):
        if any(nbr.GetAtomicNum() == 1 for nbr in atom.GetNeighbors()):
            return True, False, False
        if pdb_res in ("HIP", "HSP"):
            return True, False, False
        if pdb_res in ("HID", "HSD"):
            return atom_name == "ND1", atom_name == "NE2", False
        if pdb_res in ("HIE", "HSE"):
            return atom_name == "NE2", atom_name == "ND1", False
        partner_name = "NE2" if atom_name == "ND1" else "ND1"
        for nb in atom.GetNeighbors():
            for nb2 in nb.GetNeighbors():
                if nb2.GetIdx() == atom.GetIdx() or nb2.GetAtomicNum() != 7:
                    continue
                nb2_info = nb2.GetPDBResidueInfo()
                if nb2_info is not None and nb2_info.GetName().strip().upper() != partner_name:
                    continue
                if any(h.GetAtomicNum() == 1 for h in nb2.GetNeighbors()):
                    return False, True, False
        return True, True, False

    return False, False, False


def _load_protein(protein_pdb: str, add_hs: bool = False) -> Chem.Mol:
    """
    Load a receptor .pdb structure with RDKit while preserving existing hydrogens and handling minor valence quirks.
    """
    if not os.path.isfile(protein_pdb):
        raise FileNotFoundError(f"Protein PDB file not found: {protein_pdb}")
    if os.path.getsize(protein_pdb) == 0:
        raise ValueError(f"Protein PDB file is empty: {protein_pdb}")

    with rdBase.BlockLogs():
        mol = Chem.MolFromPDBFile(protein_pdb, removeHs=False, sanitize=True)
    if mol is None:
        mol = Chem.MolFromPDBFile(protein_pdb, removeHs=False, sanitize=False)
        if mol is None:
            raise ValueError(f"RDKit failed to parse protein PDB file: {protein_pdb}")
        Chem.SanitizeMol(
            mol,
            sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
            catchErrors=True,
        )
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)

    if mol.GetNumConformers() == 0:
        raise ValueError(f"Protein PDB file contains no 3D coordinates: {protein_pdb}")

    if add_hs:
        mol = Chem.AddHs(mol, addCoords=True, addResidueInfo=True)

    return mol


def _repair_pymol_aromatic_mol(mol: Chem.Mol) -> Optional[Chem.Mol]:
    """Repair unsanitized PyMOL-exported aromatic 5-membered ring NH bonds so RDKit can sanitize."""
    try:
        base = Chem.Mol(mol)
        base.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(base)
        ring_info = base.GetRingInfo()
        ring_candidates: list[list[int]] = []
        for atom_ring, bond_ring in zip(ring_info.AtomRings(), ring_info.BondRings()):
            if len(atom_ring) != 5:
                continue
            if not all(
                base.GetBondWithIdx(b_idx).GetBondType() == Chem.BondType.AROMATIC
                for b_idx in bond_ring
            ):
                continue
            has_donor = False
            candidates: list[int] = []
            for idx in atom_ring:
                atom = base.GetAtomWithIdx(idx)
                anum = atom.GetAtomicNum()
                if anum in (8, 16, 34):
                    has_donor = True
                    break
                if anum == 7:
                    if atom.GetDegree() >= 3 or atom.GetTotalNumHs(includeNeighbors=True) > 0:
                        has_donor = True
                        break
                    if atom.GetDegree() == 2 and atom.GetFormalCharge() == 0:
                        candidates.append(idx)
            if not has_donor and candidates:
                ring_candidates.append(candidates)
    except Exception:
        return None

    combos = (
        itertools.islice(itertools.product(*ring_candidates), 64)
        if ring_candidates
        else [()]
    )
    for choice in combos:
        cand = Chem.Mol(base)
        for idx in set(choice):
            cand.GetAtomWithIdx(idx).SetNumExplicitHs(1)
        try:
            with rdBase.BlockLogs():
                Chem.SanitizeMol(cand)
            return cand
        except Exception:
            continue
    return None


def _prepare_ligand_mol(
    mol: Chem.Mol,
    add_hs: bool = False,
    needs_sanitize: bool = False,
) -> Chem.Mol:
    """Validate 3D conformer presence, repair unsanitized PyMOL aromatic SDFs if needed, and optionally add explicit hydrogens."""
    if mol.GetNumConformers() == 0:
        raise ValueError(
            "Ligand has no 3D conformer. Supply a 3D bound/docked SDF or embed 3D coordinates first."
        )

    prop_name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
    if needs_sanitize:
        repaired = _repair_pymol_aromatic_mol(mol)
        if repaired is None:
            raise ValueError(
                "RDKit could not sanitize the SDF ligand. Ensure the SDF has valid bond orders and valence."
            )
        mol = repaired
    if add_hs:
        mol = Chem.AddHs(mol, addCoords=True)

    if prop_name and not (mol.HasProp("_Name") and mol.GetProp("_Name")):
        mol.SetProp("_Name", prop_name)
    return mol


def _read_sdf_records(sdf_path: str, add_hs: bool = False) -> list[Chem.Mol]:
    """Read and prepare all SDF records, falling back to sanitize=False repair when needed."""
    with rdBase.BlockLogs():
        supplier = Chem.SDMolSupplier(sdf_path, removeHs=False)
        num_records = len(supplier)

    if num_records == 0:
        raise ValueError(f"No molecule records found in SDF file: {sdf_path}")

    raw_supplier = None
    mols: list[Chem.Mol] = []
    for idx in range(num_records):
        needs_sanitize = False
        with rdBase.BlockLogs():
            mol = supplier[idx]
        if mol is None:
            if raw_supplier is None:
                raw_supplier = Chem.SDMolSupplier(sdf_path, removeHs=False, sanitize=False)
            mol = raw_supplier[idx]
            needs_sanitize = True
        if mol is None:
            raise ValueError(f"RDKit failed to parse ligand at index {idx} in {sdf_path}.")
        mols.append(
            _prepare_ligand_mol(
                mol,
                add_hs=add_hs,
                needs_sanitize=needs_sanitize,
            )
        )
    return mols


def _load_ligands(
    ligand: Union[str, os.PathLike, Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]],
    add_hs: bool = False,
) -> list[Chem.Mol]:
    """Load one or more 3D ligands from an .sdf file, an RDKit Chem.Mol, or a sequence of Chem.Mol."""
    if isinstance(ligand, Chem.Mol):
        return [_prepare_ligand_mol(Chem.Mol(ligand), add_hs=add_hs)]
    if isinstance(ligand, (str, os.PathLike)):
        sdf_path = str(ligand)
        if not os.path.isfile(sdf_path):
            raise FileNotFoundError(f"Ligand SDF file not found: {sdf_path}")
        return _read_sdf_records(sdf_path, add_hs=add_hs)

    try:
        items = list(ligand)
    except TypeError as exc:
        raise TypeError(
            "ligand must be a path to an .sdf file, an RDKit Chem.Mol, or a sequence of Chem.Mol."
        ) from exc

    if not items:
        raise ValueError("ligand sequence cannot be empty.")
    out: list[Chem.Mol] = []
    for idx, item in enumerate(items):
        if not isinstance(item, Chem.Mol):
            raise TypeError(f"Expected RDKit Chem.Mol at ligand[{idx}], got {type(item).__name__}.")
        out.append(_prepare_ligand_mol(Chem.Mol(item), add_hs=add_hs))
    return out


def _dropdown_labels(names: list[str]) -> list[str]:
    """Build dropdown option labels, prefixing duplicate molecule names with 0-based indices."""
    counts: dict[str, int] = {}
    for name in names:
        counts[name] = counts.get(name, 0) + 1
    return [name if counts[name] == 1 else f"{i}: {name}" for i, name in enumerate(names)]


def _build_heavy_atom_map(mol: Chem.Mol) -> tuple[Chem.Mol, dict[int, int], dict[int, int]]:
    """
    Create a heavy-atom-only copy of mol (removing explicit and isotopic hydrogens) and return bidirectional atom index maps.
    :return: (mol_no_h, full_to_heavy_idx, heavy_to_full_idx)
    """
    return strip_hs_with_index_map(mol, remove_isotopes=True)


def _format_poseview_label(
    residue_name: str,
    residue_number: int,
    chain: str,
    include_chain: bool = True,
    ins_code: str = "",
) -> str:
    """
    Format a 2D protein-ligand interaction figure with residue labels such as 'Phe97A' or 'HOH12A'.
    """
    ch = chain if (include_chain and chain) else ""
    ins = str(ins_code or "").strip()
    canon = AMINO_ACID_ALIASES.get(residue_name.upper(), residue_name.upper())
    if canon in STANDARD_AMINO_ACIDS:
        return f"{canon.capitalize()}{residue_number}{ins}{ch}"
    return f"{residue_name.upper()}{residue_number}{ins}{ch}"


_AROMATIC_2D_SPECS: dict[str, tuple[str, tuple[int, ...]]] = {
    "PHE": ("[*]c1ccccc1", (1, 2, 3, 4, 5, 6)),
    "TYR": ("[*]c1ccc(O)cc1", (1, 2, 3, 4, 6, 7)),
    "HIS": ("[*]c1c[nH]cn1", (1, 2, 3, 4, 5)),
    "TRP": ("[*]c1c[nH]c2ccccc12", (4, 5, 6, 7, 8, 9)),
}

# (smiles, default_contact_idx, anchor_heavy_idx, aux_contacts) keyed by (canonical_res, donor_variant)
_SIDECHAIN_2D_SPECS: dict[tuple[str, bool], tuple[str, int, int, dict[str, int]]] = {
    ("LYS", True): ("[*]C[NH2+][H]", 3, 2, {"NZ": 3}),
    ("LYS", False): ("[*]C[NH3+]", 2, 1, {"NZ": 2}),
    ("ARG", True): ("[*]NC(=[NH2+])N[H]", 5, 4, {"NE": 1, "CZ": 2, "NH1": 3, "NH2": 5}),
    ("ARG", False): ("[*]NC(=[NH2+])N", 3, 2, {"NE": 1, "CZ": 2, "NH1": 3, "NH2": 4}),
    ("ASP", True): ("[*]C(=O)O[H]", 4, 3, {"OD1": 2, "OD2": 4}),
    ("ASP", False): ("[*]C(=O)[O-]", 2, 1, {"OD1": 2, "OD2": 3}),
    ("GLU", True): ("[*]C(=O)O[H]", 4, 3, {"OE1": 2, "OE2": 4}),
    ("GLU", False): ("[*]C(=O)[O-]", 2, 1, {"OE1": 2, "OE2": 3}),
    ("ASN", True): ("[*]C(=O)N([H])[H]", 4, 3, {"OD1": 2, "ND2": 4}),
    ("ASN", False): ("[*]C(=O)N", 2, 1, {"OD1": 2, "ND2": 3}),
    ("GLN", True): ("[*]C(=O)N([H])[H]", 4, 3, {"OE1": 2, "NE2": 4}),
    ("GLN", False): ("[*]C(=O)N", 2, 1, {"OE1": 2, "NE2": 3}),
    ("SER", True): ("[*]CO[H]", 3, 2, {"OG": 3}),
    ("SER", False): ("[*]CO", 2, 1, {"OG": 2}),
    ("THR", True): ("[*]CO[H]", 3, 2, {"OG1": 3}),
    ("THR", False): ("[*]CO", 2, 1, {"OG1": 2}),
    ("CYS", True): ("[*]CS[H]", 3, 2, {"SG": 3}),
    ("CYS", False): ("[*]CS", 2, 1, {"SG": 2}),
    ("MET", True): ("[*]CSC", 2, 1, {"SD": 2}),
    ("MET", False): ("[*]CSC", 2, 1, {"SD": 2}),
    ("TYR", True): ("[*]c1ccc(O[H])cc1", 6, 5, {"OH": 6}),
    ("TYR", False): ("[*]c1ccc(O)cc1", 5, 4, {"OH": 5}),
    ("HIS", True): ("[*]c1c[n]([H])cn1", 4, 3, {"NE2": 4, "ND1": 6}),
    ("HIS", False): ("[*]c1c[nH]cn1", 5, 1, {"NE2": 3, "ND1": 5}),
    ("TRP", True): ("[*]c1c[n]([H])c2ccccc12", 4, 3, {"NE1": 4}),
    ("TRP", False): ("[*]c1c[n]([H])c2ccccc12", 4, 3, {"NE1": 4}),
}


def _build_residue_2d_template(
    residue_name: str,
    res_label: str,
    is_backbone: bool,
    interaction_type: str,
    protein_atom_name: str,
    target_bond_len: float,
) -> dict:
    """
    Build a 2D RDKit mini-structure template representing an interacting amino acid residue, water, or metal.
    """
    canon = AMINO_ACID_ALIASES.get(residue_name.upper(), residue_name.upper())
    pname = str(protein_atom_name or "").strip().upper()
    is_prot_donor = interaction_type == "HBond_Acceptor"
    is_arom = interaction_type == "Pi_Stacking" or (
        interaction_type == "Cation_Pi" and pname == "RING"
    )

    contact_idx: Optional[int] = None
    anchor_heavy_idx: Optional[int] = None
    stub_idx = 0
    ring_indices: Optional[tuple[int, ...]] = None
    label_map: dict[int, str] = {}
    wedge_bond: Optional[tuple[int, int]] = None
    aux_contacts: dict[str, int] = {}

    if canon in WATER_RESIDUES:
        smi, contact_idx, anchor_heavy_idx, stub_idx = (
            ("[H]O[H]", 0, 1, 2) if is_prot_donor else ("O", 0, 0, 0)
        )
    elif canon in METAL_RESIDUES:
        smi, contact_idx, anchor_heavy_idx, stub_idx = "[*]", 0, 0, 0
        label_map = {0: res_label}
    elif is_backbone:
        stub_idx = 4
        label_map = {0: "R", 4: res_label, 6: "R"}
        wedge_bond = (3, 4)
        if is_prot_donor:
            smi, contact_idx, anchor_heavy_idx = "[*]C(=O)[CH]([*])N([*])[H]", 7, 5
            aux_contacts = {"N": 7, "O": 2}
        else:
            smi = "[*]C(=O)[CH]([*])N[*]"
            contact_idx, anchor_heavy_idx = (5, 3) if pname == "N" else (2, 1)
            aux_contacts = {"O": 2, "N": 5}
    elif is_arom:
        smi, ring_indices = _AROMATIC_2D_SPECS.get(canon, _AROMATIC_2D_SPECS["PHE"])
        label_map = {0: res_label}
    else:
        donor_variant = is_prot_donor or (canon == "HIS" and interaction_type == "Ionic")
        spec = _SIDECHAIN_2D_SPECS.get((canon, donor_variant))
        if spec is not None:
            smi, contact_idx, anchor_heavy_idx, aux_spec = spec
            aux_contacts = dict(aux_spec)
            if canon in ("ASP", "GLU") and not donor_variant and interaction_type == "Ionic":
                contact_idx = 3
        else:
            smi, contact_idx, anchor_heavy_idx = "[*]C", 1, 0
        label_map = {0: res_label}

    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    mol = Chem.MolFromSmiles(smi, ps)
    rdDepictor.Compute2DCoords(mol)

    for idx, text in label_map.items():
        mol.GetAtomWithIdx(idx).SetProp("atomLabel", text)
    if wedge_bond is not None:
        bond = mol.GetBondBetweenAtoms(wedge_bond[0], wedge_bond[1])
        if bond is not None:
            bond.SetBondDir(Chem.BondDir.BEGINWEDGE)

    conf = mol.GetConformer()
    pts = np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())],
        dtype=float,
    )
    blens = [
        float(np.linalg.norm(pts[b.GetBeginAtomIdx()] - pts[b.GetEndAtomIdx()]))
        for b in mol.GetBonds()
    ]
    if blens:
        med = float(np.median(blens))
        if med > 1e-6:
            pts *= target_bond_len / med
            for i in range(mol.GetNumAtoms()):
                conf.SetAtomPosition(i, Point3D(float(pts[i, 0]), float(pts[i, 1]), 0.0))

    label_box_radii = []
    for i in range(mol.GetNumAtoms()):
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() == 0:
            lbl = atom.GetProp("atomLabel") if atom.HasProp("atomLabel") else "*"
            if len(lbl) > 1:
                label_box_radii.append((1.45 * target_bond_len, 0.72 * target_bond_len))
            else:
                label_box_radii.append((0.85 * target_bond_len, 0.75 * target_bond_len))
        else:
            label_box_radii.append((0.68 * target_bond_len, 0.68 * target_bond_len))

    return {
        "mol": mol,
        "base_coords": pts,
        "contact_idx": contact_idx,
        "anchor_heavy_idx": anchor_heavy_idx,
        "stub_idx": stub_idx,
        "ring_indices": ring_indices,
        "aux_contacts": aux_contacts,
        "label_box_radii": label_box_radii,
    }


def _resolve_template_contact_idx(tpl: dict, rec: dict) -> int:
    """Resolve the local fragment atom index corresponding to a contact record."""
    if tpl["contact_idx"] is None:
        return 0
    aux = tpl.get("aux_contacts", {})
    pname = str(rec.get("protein_atom_name", "") or "").strip().upper()
    idx = int(aux[pname]) if pname in aux else int(tpl["contact_idx"])
    if rec.get("interaction_type") != "HBond_Acceptor":
        atom = tpl["mol"].GetAtomWithIdx(idx)
        if atom.GetAtomicNum() == 1:
            heavy_nbrs = [nbr.GetIdx() for nbr in atom.GetNeighbors() if nbr.GetAtomicNum() > 1]
            if heavy_nbrs:
                return int(heavy_nbrs[0])
            if tpl.get("anchor_heavy_idx") is not None:
                return int(tpl["anchor_heavy_idx"])
    return idx


def _rotate_translate_2d(
    base_pts: np.ndarray,
    origin: np.ndarray,
    src_vec: np.ndarray,
    dst_dir: np.ndarray,
    flip_y: bool,
) -> np.ndarray:
    """Rotate and optionally reflect 2D coordinates around origin so src_vec aligns with dst_dir."""
    sn = float(np.linalg.norm(src_vec))
    dn = float(np.linalg.norm(dst_dir))
    if sn < 1e-8 or dn < 1e-8:
        return base_pts.copy()

    ex = dst_dir / dn
    ey = np.array([-ex[1], ex[0]], dtype=float)

    ax_u = src_vec / sn
    ax_v = np.array([-ax_u[1], ax_u[0]], dtype=float)
    if flip_y:
        ax_v = -ax_v

    shifted = base_pts - origin
    proj_x = shifted @ ax_u
    proj_y = shifted @ ax_v
    return proj_x[:, None] * ex + proj_y[:, None] * ey


def _orient_fragment_coords(
    tpl: dict,
    anchor_xy: np.ndarray,
    theta: float,
    dist: float,
    lig_pts: np.ndarray,
    l_bond: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Place a 2D residue template at (theta, dist) around anchor_xy, pointing its reactive contact atom
    toward the ligand while flipping laterally for optimal ligand clearance.
    """
    u = np.array([np.cos(theta), np.sin(theta)], dtype=float)
    w = -u
    q = anchor_xy + dist * u
    base = tpl["base_coords"]
    mol = tpl["mol"]

    if len(base) == 1:
        return np.tile(q, (1, 1)), q

    best_pts = None
    best_clear = -1e18

    if tpl["ring_indices"] is not None:
        r_idxs = list(tpl["ring_indices"])
        c0 = base[r_idxs].mean(axis=0)
        v_cur = base[tpl["stub_idx"]] - c0
        for flip in (False, True):
            rot = _rotate_translate_2d(base, c0, v_cur, u, flip_y=flip)
            cand = rot + q
            clr = min(
                float(np.linalg.norm(lig_pts - cand[i], axis=1).min())
                for i in range(len(cand))
            )
            if clr > best_clear:
                best_clear = clr
                best_pts = cand
        return best_pts, q

    c_idx = tpl["contact_idx"]
    h_idx = tpl["anchor_heavy_idx"]
    origin = base[h_idx]
    v_cur = base[c_idx] - origin
    is_collinear_h = mol.GetAtomWithIdx(c_idx).GetAtomicNum() == 1 and c_idx != h_idx

    for flip in (False, True):
        rot = _rotate_translate_2d(base, origin, v_cur, w, flip_y=flip)
        if is_collinear_h:
            rot[c_idx] = rot[h_idx] + l_bond * w
        cand = rot + (q - rot[c_idx])
        clr = min(
            float(np.linalg.norm(lig_pts - cand[i], axis=1).min())
            for i in range(len(cand))
        )
        if clr > best_clear:
            best_clear = clr
            best_pts = cand

    return best_pts, q


def _segments_intersect_2d(a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray) -> bool:
    """Return True if two closed 2D line segments a0-a1 and b0-b1 intersect cleanly in their interiors."""
    def _cross(o: np.ndarray, p: np.ndarray, q: np.ndarray) -> float:
        return float((p[0] - o[0]) * (q[1] - o[1]) - (p[1] - o[1]) * (q[0] - o[0]))

    if (
        max(a0[0], a1[0]) < min(b0[0], b1[0])
        or max(b0[0], b1[0]) < min(a0[0], a1[0])
        or max(a0[1], a1[1]) < min(b0[1], b1[1])
        or max(b0[1], b1[1]) < min(a0[1], a1[1])
    ):
        return False

    c1 = _cross(a0, a1, b0)
    c2 = _cross(a0, a1, b1)
    c3 = _cross(b0, b1, a0)
    c4 = _cross(b0, b1, a1)
    return (c1 * c2 < -1e-6) and (c3 * c4 < -1e-6)


def _count_segment_intersections_batch(
    a0: np.ndarray, a1: np.ndarray, b0_arr: np.ndarray, b1_arr: np.ndarray
) -> int:
    """Count strict 2D intersections between segment (a0, a1) and packed segments (b0_arr, b1_arr)."""
    if len(b0_arr) == 0:
        return 0
    ax0, ay0 = float(a0[0]), float(a0[1])
    ax1, ay1 = float(a1[0]), float(a1[1])
    adx, ady = ax1 - ax0, ay1 - ay0
    bx0, by0 = b0_arr[:, 0], b0_arr[:, 1]
    bx1, by1 = b1_arr[:, 0], b1_arr[:, 1]
    c1 = adx * (by0 - ay0) - ady * (bx0 - ax0)
    c2 = adx * (by1 - ay0) - ady * (bx1 - ax0)
    bdx = bx1 - bx0
    bdy = by1 - by0
    c3 = bdx * (ay0 - by0) - bdy * (ax0 - bx0)
    c4 = bdx * (ay1 - by0) - bdy * (ax1 - bx0)
    return int(np.count_nonzero((c1 * c2 < -1e-6) & (c3 * c4 < -1e-6)))


def _point_to_single_seg_dist(points: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Compute Euclidean distance from each (M, 2) point to one 2D line segment (a, b)."""
    ax, ay = float(a[0]), float(a[1])
    abx = float(b[0]) - ax
    aby = float(b[1]) - ay
    ab2 = abx * abx + aby * aby
    dx = points[:, 0] - ax
    dy = points[:, 1] - ay
    if ab2 < 1e-12:
        return np.hypot(dx, dy)
    t = np.clip((dx * abx + dy * aby) / ab2, 0.0, 1.0)
    return np.hypot(dx - t * abx, dy - t * aby)


def _point_to_single_seg_dist_scalar(pt: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    """Compute Euclidean distance from one 2D point to one 2D line segment (a, b)."""
    ax, ay = float(a[0]), float(a[1])
    abx = float(b[0]) - ax
    aby = float(b[1]) - ay
    ab2 = abx * abx + aby * aby
    dx = float(pt[0]) - ax
    dy = float(pt[1]) - ay
    if ab2 < 1e-12:
        return math.hypot(dx, dy)
    t = (dx * abx + dy * aby) / ab2
    if t < 0.0:
        t = 0.0
    elif t > 1.0:
        t = 1.0
    return math.hypot(dx - t * abx, dy - t * aby)


def _point_to_segs_min_dist_packed(
    pt: np.ndarray, b0_arr: np.ndarray, ab_arr: np.ndarray, ab2_arr: np.ndarray
) -> float:
    """Compute minimum Euclidean distance from one 2D point to packed segments (b0, b1-b0, |b1-b0|^2)."""
    dx = float(pt[0]) - b0_arr[:, 0]
    dy = float(pt[1]) - b0_arr[:, 1]
    safe_ab2 = np.where(ab2_arr < 1e-12, 1.0, ab2_arr)
    t = np.where(ab2_arr < 1e-12, 0.0, np.clip((dx * ab_arr[:, 0] + dy * ab_arr[:, 1]) / safe_ab2, 0.0, 1.0))
    d2 = (dx - t * ab_arr[:, 0]) ** 2 + (dy - t * ab_arr[:, 1]) ** 2
    return float(math.sqrt(float(d2.min())))


def _point_to_segments_min_dist(points: np.ndarray, segs: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Compute the minimum Euclidean distance from each (M, 2) point to a list of 2D line segments."""
    if not segs:
        return np.full(len(points), np.inf, dtype=float)
    min_d2 = np.full(len(points), np.inf, dtype=float)
    for a, b in segs:
        ab = b - a
        ab2 = float(np.dot(ab, ab))
        if ab2 < 1e-12:
            d2 = np.sum((points - a) ** 2, axis=1)
        else:
            t = np.clip(((points - a) @ ab) / ab2, 0.0, 1.0)
            proj = a + t[:, None] * ab
            d2 = np.sum((points - proj) ** 2, axis=1)
        min_d2 = np.minimum(min_d2, d2)
    return np.sqrt(min_d2)


def _relax_2d_fragments(
    frag_specs: list[dict],
    lig_pts: np.ndarray,
    mol_2d: Chem.Mol,
    l_bond: float,
    max_sweeps: int = 80,
) -> None:
    """
    Iteratively relax residue fragment angles and radial distances in 2D molecule units to eliminate
    ligand overlaps, fragment/label collisions, and connector crossings.
    """
    n_frags = len(frag_specs)
    if n_frags == 0:
        return

    l_bond = max(float(l_bond), 1e-6)
    lig_bonds = [
        (lig_pts[b.GetBeginAtomIdx()], lig_pts[b.GetEndAtomIdx()])
        for b in mol_2d.GetBonds()
    ]
    if lig_bonds:
        b0_arr = np.array([p0 for p0, _ in lig_bonds], dtype=float)
        b1_arr = np.array([p1 for _, p1 in lig_bonds], dtype=float)
        lig_coll = np.vstack([lig_pts, 0.5 * (b0_arr + b1_arr)]) if len(lig_pts) else 0.5 * (b0_arr + b1_arr)
    else:
        b0_arr = np.empty((0, 2), dtype=float)
        b1_arr = np.empty((0, 2), dtype=float)
        lig_coll = np.asarray(lig_pts, dtype=float).reshape(-1, 2)
    lig_x = lig_coll[:, 0]
    lig_y = lig_coll[:, 1]

    rad_x: list[np.ndarray] = []
    rad_y: list[np.ndarray] = []
    inv_lig_rx: list[np.ndarray] = []
    inv_lig_ry: list[np.ndarray] = []
    max_rx: list[float] = []
    max_ry: list[float] = []
    anchors = [spec["anchor_xy"] for spec in frag_specs]

    for spec in frag_specs:
        r_arr = np.asarray(spec["tpl"]["label_box_radii"], dtype=float).reshape(-1, 2)
        rx = r_arr[:, 0]
        ry = r_arr[:, 1]
        rad_x.append(rx)
        rad_y.append(ry)
        inv_lig_rx.append(1.0 / np.maximum(rx + 0.55 * l_bond, 1e-6))
        inv_lig_ry.append(1.0 / np.maximum(ry + 0.55 * l_bond, 1e-6))
        max_rx.append(float(rx.max()) if len(rx) else 0.0)
        max_ry.append(float(ry.max()) if len(ry) else 0.0)

    def _frag_bbox(pts: np.ndarray, idx: int) -> tuple[float, float, float, float]:
        if len(pts) == 0:
            return (0.0, 0.0, 0.0, 0.0)
        mx, my = max_rx[idx], max_ry[idx]
        return (
            float(pts[:, 0].min()) - mx,
            float(pts[:, 0].max()) + mx,
            float(pts[:, 1].min()) - my,
            float(pts[:, 1].max()) + my,
        )

    cache_pts: list[np.ndarray] = []
    cache_qs: list[np.ndarray] = []
    cache_bbox: list[tuple[float, float, float, float]] = []
    for i, spec in enumerate(frag_specs):
        pts, q = _orient_fragment_coords(
            spec["tpl"], spec["anchor_xy"], spec["theta"], spec["d"], lig_pts, l_bond
        )
        cache_pts.append(pts)
        cache_qs.append(q)
        cache_bbox.append(_frag_bbox(pts, i))

    seg_thresh = 0.85 * l_bond

    def _unary_energy(i: int, theta_i: float, d_i: float, pts_i: np.ndarray, q_i: np.ndarray) -> float:
        spec_i = frag_specs[i]
        dtheta = math.atan2(
            math.sin(theta_i - spec_i["theta_pref"]),
            math.cos(theta_i - spec_i["theta_pref"]),
        )
        dd = (d_i - spec_i["d_0"]) / l_bond
        energy = 0.25 * (dtheta * dtheta) + 0.15 * (dd * dd)

        if len(lig_coll) and len(pts_i):
            dx = (lig_x[None, :] - pts_i[:, 0:1]) * inv_lig_rx[i][:, None]
            dy = (lig_y[None, :] - pts_i[:, 1:2]) * inv_lig_ry[i][:, None]
            norm2 = dx * dx + dy * dy
            mask = norm2 < 1.0
            if mask.any():
                pen = 1.0 - np.sqrt(norm2[mask])
                energy += 30.0 * float(np.dot(pen, pen))

        if len(b0_arr):
            p_i = anchors[i]
            p_inset = p_i + 0.2 * (q_i - p_i)
            energy += 80.0 * _count_segment_intersections_batch(p_inset, q_i, b0_arr, b1_arr)
        return energy

    def _pair_energy(
        i: int,
        pts_i: np.ndarray,
        q_i: np.ndarray,
        bb_i: tuple[float, float, float, float],
        j: int,
        pts_j: np.ndarray,
        q_j: np.ndarray,
        bb_j: tuple[float, float, float, float],
    ) -> float:
        p_i, p_j = anchors[i], anchors[j]
        energy = 120.0 if _segments_intersect_2d(p_i, q_i, p_j, q_j) else 0.0

        if (
            len(pts_i)
            and len(pts_j)
            and not (bb_i[1] <= bb_j[0] or bb_j[1] <= bb_i[0] or bb_i[3] <= bb_j[2] or bb_j[3] <= bb_i[2])
        ):
            rx_sum = np.maximum(rad_x[i][:, None] + rad_x[j][None, :], 1e-6)
            ry_sum = np.maximum(rad_y[i][:, None] + rad_y[j][None, :], 1e-6)
            dx = (pts_i[:, 0:1] - pts_j[None, :, 0]) / rx_sum
            dy = (pts_i[:, 1:2] - pts_j[None, :, 1]) / ry_sum
            norm2 = dx * dx + dy * dy
            mask = norm2 < 1.0
            if mask.any():
                pen = 1.0 - np.sqrt(norm2[mask])
                energy += 35.0 * float(np.dot(pen, pen))

        if len(pts_i) > 1:
            d_seg = _point_to_single_seg_dist(pts_i, p_j, q_j)
            pen_seg = np.maximum(0.0, seg_thresh - d_seg)
            energy += 15.0 * float(np.dot(pen_seg, pen_seg))
        if len(pts_j) > 1:
            d_seg = _point_to_single_seg_dist(pts_j, p_i, q_i)
            pen_seg = np.maximum(0.0, seg_thresh - d_seg)
            energy += 15.0 * float(np.dot(pen_seg, pen_seg))
        return energy

    def _elem_energy(
        k: int,
        theta_k: float,
        d_k: float,
        pts_k: np.ndarray,
        q_k: np.ndarray,
        bb_k: tuple[float, float, float, float],
    ) -> float:
        e = _unary_energy(k, theta_k, d_k, pts_k, q_k)
        for j in range(n_frags):
            if j != k:
                e += _pair_energy(k, pts_k, q_k, bb_k, j, cache_pts[j], cache_qs[j], cache_bbox[j])
        return e

    def _total_energy() -> float:
        e = 0.0
        for i in range(n_frags):
            e += _unary_energy(i, frag_specs[i]["theta"], frag_specs[i]["d"], cache_pts[i], cache_qs[i])
            for j in range(i + 1, n_frags):
                e += _pair_energy(
                    i, cache_pts[i], cache_qs[i], cache_bbox[i],
                    j, cache_pts[j], cache_qs[j], cache_bbox[j],
                )
        return e

    best_energy = _total_energy()

    # Initial uncrossing swap for intersecting connector pairs (gated on strict energy improvement)
    for i in range(n_frags):
        for j in range(i + 1, n_frags):
            if _segments_intersect_2d(anchors[i], cache_qs[i], anchors[j], cache_qs[j]):
                ti, tj = frag_specs[i]["theta"], frag_specs[j]["theta"]
                di, dj = frag_specs[i]["d"], frag_specs[j]["d"]
                old_ij = (
                    _unary_energy(i, ti, di, cache_pts[i], cache_qs[i])
                    + _unary_energy(j, tj, dj, cache_pts[j], cache_qs[j])
                    + _pair_energy(
                        i, cache_pts[i], cache_qs[i], cache_bbox[i],
                        j, cache_pts[j], cache_qs[j], cache_bbox[j],
                    )
                )
                for m in range(n_frags):
                    if m != i and m != j:
                        old_ij += _pair_energy(
                            i, cache_pts[i], cache_qs[i], cache_bbox[i],
                            m, cache_pts[m], cache_qs[m], cache_bbox[m],
                        ) + _pair_energy(
                            j, cache_pts[j], cache_qs[j], cache_bbox[j],
                            m, cache_pts[m], cache_qs[m], cache_bbox[m],
                        )

                new_pts_i, new_q_i = _orient_fragment_coords(
                    frag_specs[i]["tpl"], anchors[i], tj, di, lig_pts, l_bond
                )
                new_pts_j, new_q_j = _orient_fragment_coords(
                    frag_specs[j]["tpl"], anchors[j], ti, dj, lig_pts, l_bond
                )
                new_bb_i = _frag_bbox(new_pts_i, i)
                new_bb_j = _frag_bbox(new_pts_j, j)

                new_ij = (
                    _unary_energy(i, tj, di, new_pts_i, new_q_i)
                    + _unary_energy(j, ti, dj, new_pts_j, new_q_j)
                    + _pair_energy(i, new_pts_i, new_q_i, new_bb_i, j, new_pts_j, new_q_j, new_bb_j)
                )
                for m in range(n_frags):
                    if m != i and m != j:
                        new_ij += _pair_energy(
                            i, new_pts_i, new_q_i, new_bb_i,
                            m, cache_pts[m], cache_qs[m], cache_bbox[m],
                        ) + _pair_energy(
                            j, new_pts_j, new_q_j, new_bb_j,
                            m, cache_pts[m], cache_qs[m], cache_bbox[m],
                        )

                if new_ij < old_ij - 1e-6:
                    frag_specs[i]["theta"], frag_specs[j]["theta"] = tj, ti
                    cache_pts[i], cache_qs[i], cache_bbox[i] = new_pts_i, new_q_i, new_bb_i
                    cache_pts[j], cache_qs[j], cache_bbox[j] = new_pts_j, new_q_j, new_bb_j
                    best_energy += new_ij - old_ij

    if best_energy < 1e-4:
        return

    step_thetas = np.radians([-14.0, -6.0, 0.0, 6.0, 14.0])
    step_ds = np.array([-0.25, 0.0, 0.35], dtype=float) * l_bond
    max_ang = math.radians(78.0)

    for _ in range(max_sweeps):
        improved = False
        for k in range(n_frags):
            spec = frag_specs[k]
            cur_th = spec["theta"]
            cur_d = spec["d"]
            min_d = max(1.8 * l_bond, spec["d_0"] - 0.35 * l_bond)
            max_d = spec["d_0"] + 2.4 * l_bond
            cur_dev = abs(
                math.atan2(
                    math.sin(cur_th - spec["theta_init"]),
                    math.cos(cur_th - spec["theta_init"]),
                )
            )

            cur_k_e = _elem_energy(k, cur_th, cur_d, cache_pts[k], cache_qs[k], cache_bbox[k])
            best_k_e = cur_k_e
            best_k = (cur_th, cur_d, cache_pts[k], cache_qs[k], cache_bbox[k])

            for dt in step_thetas:
                cand_th = cur_th + float(dt)
                dev = abs(
                    math.atan2(
                        math.sin(cand_th - spec["theta_init"]),
                        math.cos(cand_th - spec["theta_init"]),
                    )
                )
                if dev > max_ang and dev > cur_dev + 1e-9:
                    continue
                for dd in step_ds:
                    if dt == 0.0 and dd == 0.0:
                        continue
                    cand_d = float(np.clip(cur_d + float(dd), min_d, max_d))
                    if dt == 0.0 and abs(cand_d - cur_d) < 1e-12:
                        continue
                    cand_pts, cand_q = _orient_fragment_coords(
                        spec["tpl"], anchors[k], cand_th, cand_d, lig_pts, l_bond
                    )
                    cand_bb = _frag_bbox(cand_pts, k)
                    cand_e = _elem_energy(k, cand_th, cand_d, cand_pts, cand_q, cand_bb)
                    if cand_e < best_k_e - 1e-6:
                        best_k_e = cand_e
                        best_k = (cand_th, cand_d, cand_pts, cand_q, cand_bb)
                        improved = True

            if best_k_e < cur_k_e - 1e-6:
                spec["theta"], spec["d"], cache_pts[k], cache_qs[k], cache_bbox[k] = best_k
                best_energy += best_k_e - cur_k_e

        if not improved or best_energy < 1e-4:
            break


def _extract_kept_runs(
    poly: np.ndarray,
    keep: np.ndarray,
) -> list[np.ndarray]:
    """Split a contourpy polyline into contiguous kept point runs, merging closed-loop wrap-arounds."""
    n = len(poly)
    if n < 2 or not keep.any():
        return []

    is_closed = n >= 3 and bool(np.allclose(poly[0], poly[-1], atol=1e-3))
    pts = poly[:-1] if is_closed else poly
    mask = keep[:-1] if is_closed else keep

    if mask.all():
        return [poly.copy()]

    runs: list[list[int]] = []
    cur: list[int] = []
    for idx, flag in enumerate(mask):
        if flag:
            cur.append(idx)
        elif cur:
            runs.append(cur)
            cur = []
    if cur:
        runs.append(cur)

    if is_closed and len(runs) >= 2 and runs[0][0] == 0 and runs[-1][-1] == len(pts) - 1:
        merged = runs[-1] + runs[0]
        runs = [merged] + runs[1:-1]

    return [pts[np.array(r)] for r in runs if len(r) >= 3]


def _smooth_polyline(pts: np.ndarray, passes: int = 2) -> np.ndarray:
    """Smooth an open 2D polyline lightly via a 3-point binomial filter while keeping endpoints fixed."""
    out = pts.copy()
    if len(out) < 4:
        return out
    for _ in range(passes):
        nxt = out.copy()
        nxt[1:-1] = 0.25 * out[:-2] + 0.5 * out[1:-1] + 0.25 * out[2:]
        out = nxt
    return out


def _build_hydrophobic_splines_and_labels(
    records: list[dict],
    mol_2d: Chem.Mol,
    n_heavy_lig: int,
    atom_pixels: dict[int, tuple[float, float]],
    frag_atom_pixels: list[tuple[float, float]],
    connectors: list[dict],
    polar_lig_heavy_atoms: set[int],
    bond_px: float,
    canvas_size: tuple[int, int],
    include_chain: bool,
    circle_obstacles: Optional[list[dict]] = None,
) -> list[dict]:
    """
    Group contacting hydrophobic residues into spatial ligand bays, extract smooth offset contour splines
    via contourpy, and place non-overlapping stacked unboxed residue labels outside each curve.
    """
    hydro_rows = [r for r in records if r["interaction_type"] == "Hydrophobic"]
    if not hydro_rows or n_heavy_lig == 0:
        return []
    bond_px = max(float(bond_px), 1e-6)

    row_pts = [
        np.array([atom_pixels[i] for i in r["ligand_atom_indices"]], dtype=float)
        for r in hydro_rows
    ]

    # Connected components grouping hydrophobic rows whose contacted atoms lie within 2.5 * bond_px
    n_rows = len(hydro_rows)
    visited = [False] * n_rows
    components: list[list[int]] = []
    merge_dist = 2.5 * bond_px

    for start in range(n_rows):
        if visited[start]:
            continue
        comp = []
        stack = [start]
        visited[start] = True
        while stack:
            cur = stack.pop()
            comp.append(cur)
            pts_c = row_pts[cur]
            for nxt in range(n_rows):
                if visited[nxt]:
                    continue
                dmin = float(np.linalg.norm(pts_c[:, None, :] - row_pts[nxt][None, :, :], axis=2).min())
                if dmin <= merge_dist:
                    visited[nxt] = True
                    stack.append(nxt)
        components.append(comp)

    lig_heavy_pts = np.array([atom_pixels[i] for i in range(n_heavy_lig)], dtype=float)
    lig_segs = [
        (
            np.array(atom_pixels[b.GetBeginAtomIdx()], dtype=float),
            np.array(atom_pixels[b.GetEndAtomIdx()], dtype=float),
        )
        for b in mol_2d.GetBonds()
        if b.GetBeginAtomIdx() < n_heavy_lig and b.GetEndAtomIdx() < n_heavy_lig
    ]
    conn_segs = [
        (np.array(c["lig_point"], dtype=float), np.array(c["prot_point"], dtype=float))
        for c in connectors
    ]
    frag_pts_arr = np.array(frag_atom_pixels, dtype=float) if frag_atom_pixels else np.empty((0, 2))
    lig_all_pts = np.array([atom_pixels[i] for i in range(mol_2d.GetNumAtoms())], dtype=float)
    circle_centers = (
        np.array([c["center"] for c in circle_obstacles], dtype=float)
        if circle_obstacles
        else np.empty((0, 2), dtype=float)
    )
    circle_radii = (
        np.array([c["radius"] for c in circle_obstacles], dtype=float)
        if circle_obstacles
        else np.empty((0,), dtype=float)
    )

    step = 4.0
    pad_g = 2.0 * bond_px
    x0 = math.floor((float(lig_heavy_pts[:, 0].min()) - pad_g) / step) * step
    x1 = math.ceil((float(lig_heavy_pts[:, 0].max()) + pad_g) / step) * step + step
    y0 = math.floor((float(lig_heavy_pts[:, 1].min()) - pad_g) / step) * step
    y1 = math.ceil((float(lig_heavy_pts[:, 1].max()) + pad_g) / step) * step + step
    xs = np.arange(x0, x1, step, dtype=float)
    ys = np.arange(y0, y1, step, dtype=float)
    X, Y = np.meshgrid(xs, ys)
    grid_pts = np.column_stack([X.ravel(), Y.ravel()])

    if lig_segs:
        d_grid = _point_to_segments_min_dist(grid_pts, lig_segs).reshape(X.shape)
    else:
        d_grid = np.linalg.norm(grid_pts[:, None, :] - lig_heavy_pts[None, :, :], axis=2).min(axis=1).reshape(X.shape)

    r_arc = 0.72 * bond_px
    cg = contourpy.contour_generator(x=xs, y=ys, z=d_grid)
    contour_polys = cg.lines(r_arc)

    placed_label_boxes: list[tuple[float, float, float, float]] = []
    patches_out: list[dict] = []

    for comp in components:
        labels: list[str] = []
        seen_lbls: set[str] = set()
        patch_atoms: set[int] = set()
        for r_idx in comp:
            rec = hydro_rows[r_idx]
            patch_atoms.update(rec["ligand_atom_indices"])
            lbl = _format_poseview_label(
                rec["residue_name"],
                rec["residue_number"],
                rec["chain"],
                include_chain=include_chain,
                ins_code=rec.get("insertion_code", ""),
            )
            if lbl not in seen_lbls:
                seen_lbls.add(lbl)
                labels.append(lbl)

        h_pts = np.array([atom_pixels[i] for i in sorted(patch_atoms)], dtype=float)
        other_polar = sorted(polar_lig_heavy_atoms - patch_atoms)
        other_polar_pts = np.array([atom_pixels[i] for i in other_polar], dtype=float) if other_polar else np.empty((0, 2))

        kept_arcs: list[np.ndarray] = []
        for poly in contour_polys:
            d_h = np.linalg.norm(poly[:, None, :] - h_pts[None, :, :], axis=2).min(axis=1)
            keep = d_h <= 1.25 * r_arc
            if len(other_polar_pts):
                d_pol = np.linalg.norm(poly[:, None, :] - other_polar_pts[None, :, :], axis=2).min(axis=1)
                keep &= d_h <= 1.15 * d_pol
            if len(frag_pts_arr):
                d_frag = np.linalg.norm(poly[:, None, :] - frag_pts_arr[None, :, :], axis=2).min(axis=1)
                keep &= d_frag >= 0.78 * bond_px
            if len(circle_centers):
                d_circ_rim = (
                    np.linalg.norm(poly[:, None, :] - circle_centers[None, :, :], axis=2)
                    - circle_radii[None, :]
                )
                keep &= d_circ_rim.min(axis=1) >= 0.25 * bond_px
            if conn_segs:
                d_conn = _point_to_segments_min_dist(poly, conn_segs)
                keep &= d_conn >= 0.55 * bond_px

            for run in _extract_kept_runs(poly, keep):
                arc_len = float(np.sum(np.linalg.norm(np.diff(run, axis=0), axis=1)))
                if arc_len >= 0.55 * bond_px:
                    kept_arcs.append(_smooth_polyline(run, passes=4))

        # Keep up to the 2 longest distinct runs in a patch to keep visual style clean
        kept_arcs.sort(
            key=lambda a: float(np.sum(np.linalg.norm(np.diff(a, axis=0), axis=1))),
            reverse=True,
        )
        kept_arcs = kept_arcs[:2]

        # Fallback outward circular arc if tight crowding removed every contour run
        if not kept_arcs:
            lig_center = lig_heavy_pts.mean(axis=0)
            out_dir = h_pts.mean(axis=0) - lig_center
            nrm = float(np.linalg.norm(out_dir))
            if nrm < 1e-6:
                out_dir = np.array([0.0, 1.0])
            else:
                out_dir /= nrm
            ang0 = float(np.arctan2(out_dir[1], out_dir[0]))
            angs = np.linspace(ang0 - 0.55, ang0 + 0.55, 16)
            most_exp = h_pts[int(np.argmax((h_pts - lig_center) @ out_dir))]
            arc_r = 0.78 * bond_px
            fb_poly = np.column_stack([most_exp[0] + arc_r * np.cos(angs), most_exp[1] + arc_r * np.sin(angs)])
            if len(circle_centers):
                d_fb_circ = (
                    np.linalg.norm(fb_poly[:, None, :] - circle_centers[None, :, :], axis=2)
                    - circle_radii[None, :]
                )
                keep_fb = d_fb_circ.min(axis=1) >= 0.16 * bond_px
                if conn_segs:
                    keep_fb &= _point_to_segments_min_dist(fb_poly, conn_segs) >= 0.35 * bond_px
                fb_runs = _extract_kept_runs(fb_poly, keep_fb)
                if fb_runs:
                    kept_arcs = [max(fb_runs, key=len)]
                else:
                    # Crowded fallback: keep the least-colliding arc around h_pts so the patch/label never drops
                    best_fb = fb_poly
                    best_clr = -1e18
                    for k_ang in range(12):
                        cand_ang = ang0 + k_ang * (2.0 * math.pi / 12.0)
                        cand_dir = np.array([math.cos(cand_ang), math.sin(cand_ang)], dtype=float)
                        cand_exp = h_pts[int(np.argmax((h_pts - lig_center) @ cand_dir))]
                        cand_angs = np.linspace(cand_ang - 0.45, cand_ang + 0.45, 14)
                        cand_poly = np.column_stack(
                            [cand_exp[0] + arc_r * np.cos(cand_angs), cand_exp[1] + arc_r * np.sin(cand_angs)]
                        )
                        d_c = (
                            np.linalg.norm(cand_poly[:, None, :] - circle_centers[None, :, :], axis=2)
                            - circle_radii[None, :]
                        )
                        clr = float(d_c.min())
                        if conn_segs:
                            clr = min(clr, float(_point_to_segments_min_dist(cand_poly, conn_segs).min()))
                        ang_bias = 0.05 * bond_px * math.cos(cand_ang - ang0)
                        if clr + ang_bias > best_clr:
                            best_clr = clr + ang_bias
                            best_fb = cand_poly
                    kept_arcs = [best_fb]
            else:
                kept_arcs = [fb_poly]

        if not kept_arcs:
            continue

        primary_arc = kept_arcs[0]
        mid_idx = len(primary_arc) // 2
        arc_mid = primary_arc[mid_idx]
        nearest_h = h_pts[int(np.argmin(np.linalg.norm(h_pts - arc_mid, axis=1)))]
        n_vec = arc_mid - nearest_h
        nn = float(np.linalg.norm(n_vec))
        n_out = n_vec / nn if nn > 1e-6 else np.array([0.0, 1.0])

        max_chars = max(len(lbl) for lbl in labels)
        est_w = max_chars * 0.17 * bond_px + 12.0
        est_h = len(labels) * 0.34 * bond_px + 8.0

        if n_out[0] > 0.25:
            ha = "left"
        elif n_out[0] < -0.25:
            ha = "right"
        else:
            ha = "center"

        base_offset = 0.50 * bond_px + 0.5 * est_h * abs(n_out[1]) + 0.15 * est_w * abs(n_out[0])
        best_pos = arc_mid + base_offset * n_out

        # Nudge stacked label outward / sideways if it would overlap fragments, connectors, or earlier labels
        t_vec = np.array([-n_out[1], n_out[0]], dtype=float)
        best_score = -1e18
        for radial_mul in (1.0, 1.25, 1.55, 1.9, 2.3):
            for tang_shift in (0.0, -0.8 * bond_px, 0.8 * bond_px, -1.6 * bond_px, 1.6 * bond_px):
                cand = arc_mid + (base_offset * radial_mul) * n_out + tang_shift * t_vec
                if ha == "left":
                    cx0, cx1 = cand[0], cand[0] + est_w
                elif ha == "right":
                    cx0, cx1 = cand[0] - est_w, cand[0]
                else:
                    cx0, cx1 = cand[0] - 0.5 * est_w, cand[0] + 0.5 * est_w
                cy0, cy1 = cand[1] - 0.5 * est_h, cand[1] + 0.5 * est_h

                pen = 0.0
                # Check ligand + fragment atom overlap against label rectangle
                for obs_pts in (lig_all_pts, frag_pts_arr):
                    if not len(obs_pts):
                        continue
                    ox = np.maximum(0.0, np.maximum(cx0 - obs_pts[:, 0], obs_pts[:, 0] - cx1))
                    oy = np.maximum(0.0, np.maximum(cy0 - obs_pts[:, 1], obs_pts[:, 1] - cy1))
                    min_box_d = float(np.hypot(ox, oy).min())
                    if min_box_d < 0.65 * bond_px:
                        pen += (0.65 * bond_px - min_box_d) * 5.0
                # Check residue circles against label rectangle
                if len(circle_centers):
                    ox = np.maximum(0.0, np.maximum(cx0 - circle_centers[:, 0], circle_centers[:, 0] - cx1))
                    oy = np.maximum(0.0, np.maximum(cy0 - circle_centers[:, 1], circle_centers[:, 1] - cy1))
                    min_circ_d = float((np.hypot(ox, oy) - circle_radii).min())
                    if min_circ_d < 0.35 * bond_px:
                        pen += (0.35 * bond_px - min_circ_d) * 18.0
                # Keep label clear of its spline curves
                for arc in kept_arcs:
                    ox = np.maximum(0.0, np.maximum(cx0 - arc[:, 0], arc[:, 0] - cx1))
                    oy = np.maximum(0.0, np.maximum(cy0 - arc[:, 1], arc[:, 1] - cy1))
                    min_arc_d = float(np.hypot(ox, oy).min())
                    if min_arc_d < 0.22 * bond_px:
                        pen += (0.22 * bond_px - min_arc_d) * 8.0
                # Check prior label boxes
                for px0, px1, py0, py1 in placed_label_boxes:
                    if not (cx1 < px0 - 6.0 or cx0 > px1 + 6.0 or cy1 < py0 - 6.0 or cy0 > py1 + 6.0):
                        pen += 100.0
                # Check connectors
                if conn_segs:
                    box_samples = np.array(
                        [[cand[0], cand[1]], [cx0, cy0], [cx1, cy0], [cx0, cy1], [cx1, cy1]],
                        dtype=float,
                    )
                    d_c = float(_point_to_segments_min_dist(box_samples, conn_segs).min())
                    if d_c < 0.5 * bond_px:
                        pen += (0.5 * bond_px - d_c) * 4.0

                score = -pen - 0.15 * radial_mul - 0.05 * abs(tang_shift / bond_px)
                if score > best_score:
                    best_score = score
                    best_pos = cand

        if ha == "left":
            placed_label_boxes.append((best_pos[0], best_pos[0] + est_w, best_pos[1] - 0.5 * est_h, best_pos[1] + 0.5 * est_h))
        elif ha == "right":
            placed_label_boxes.append((best_pos[0] - est_w, best_pos[0], best_pos[1] - 0.5 * est_h, best_pos[1] + 0.5 * est_h))
        else:
            placed_label_boxes.append((best_pos[0] - 0.5 * est_w, best_pos[0] + 0.5 * est_w, best_pos[1] - 0.5 * est_h, best_pos[1] + 0.5 * est_h))

        patches_out.append(
            {
                "arcs": kept_arcs,
                "labels": labels,
                "label_pos": (float(best_pos[0]), float(best_pos[1])),
                "label_ha": ha,
                "label_box_size": (est_w, est_h),
            }
        )

    return patches_out


def _atom_glyph_radius_px(atom: Chem.Atom, bond_px: float) -> float:
    """Estimate pixel clearance radius around an atom symbol so dashed connectors stop outside glyphs."""
    anum = atom.GetAtomicNum()
    if anum == 1:
        return 0.28 * bond_px
    if anum == 0:
        lbl = atom.GetProp("atomLabel") if atom.HasProp("atomLabel") else "*"
        return (0.48 if len(lbl) > 2 else 0.32) * bond_px
    if atom.GetTotalNumHs() > 0 or atom.GetFormalCharge() != 0:
        return 0.36 * bond_px
    if anum == 6:
        return 0.14 * bond_px
    return 0.28 * bond_px


def _clip_segment_for_glyphs(
    p0: np.ndarray,
    p1: np.ndarray,
    pad0_px: float,
    pad1_px: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Clip segment endpoints inward along its unit direction without reversing short connectors."""
    vec = p1 - p0
    length = float(np.linalg.norm(vec))
    if length < 1e-6:
        return p0, p1
    u = vec / length
    total_pad = pad0_px + pad1_px
    if total_pad >= 0.8 * length:
        scale = 0.8 * length / max(total_pad, 1e-6)
        pad0_px *= scale
        pad1_px *= scale
    return p0 + pad0_px * u, p1 - pad1_px * u


def _draw_dashed_arrow(
    ax,
    start: np.ndarray,
    end: np.ndarray,
    color,
    bond_px: float,
) -> None:
    """Draw a dashed connector from start to end with a solid directional arrowhead at end."""
    vec = end - start
    seg_len = float(np.linalg.norm(vec))
    if seg_len < 1e-6:
        return
    u = vec / seg_len
    perp = np.array([-u[1], u[0]], dtype=float)

    head_len = min(0.24 * bond_px, 0.35 * seg_len)
    head_half_w = 0.40 * head_len
    shaft_end = end - 0.85 * head_len * u

    ax.add_line(
        Line2D(
            [start[0], shaft_end[0]],
            [start[1], shaft_end[1]],
            linestyle=(0, (4.2, 2.8)),
            linewidth=1.9,
            color=color,
            solid_capstyle="butt",
            zorder=4,
        )
    )
    base_center = end - head_len * u
    tri = np.array(
        [
            end,
            base_center + head_half_w * perp,
            base_center - head_half_w * perp,
        ],
        dtype=float,
    )
    ax.add_patch(
        patches.Polygon(
            tri,
            closed=True,
            facecolor=color,
            edgecolor="none",
            zorder=5,
        )
    )


def _draw_pli_legend(ax, present_types: set[str], palette: dict) -> None:
    """Render a compact 2D protein-ligand interaction legend for present interaction types."""
    legend_order = [
        ("HBond", "H-Bond (D → A)"),
        ("HBond_Donor", "H-Bond (Lig Donor)"),
        ("HBond_Acceptor", "H-Bond (Lig Acceptor)"),
        ("Ionic", "Ionic / Salt Bridge"),
        ("Metal", "Metal Coordination"),
        ("Pi_Stacking", "π–π Stacking"),
        ("Cation_Pi", "Cation–π"),
        ("Hydrophobic", "Hydrophobic"),
        ("Clash", "Steric Clash"),
    ]
    handles = []
    for key, text in legend_order:
        if key not in present_types:
            continue
        col = palette.get(key, (0.2, 0.2, 0.2))
        if key == "Hydrophobic":
            handles.append(Line2D([0], [0], color=col, lw=2.0, linestyle="-", label=text))
        elif key in ("HBond", "HBond_Donor", "HBond_Acceptor", "Metal"):
            handles.append(
                Line2D([0], [0], color=col, lw=1.8, linestyle=(0, (4.0, 2.8)), marker=">", markersize=5.5, label=text)
            )
        elif key in ("Pi_Stacking", "Cation_Pi"):
            handles.append(
                Line2D([0], [0], color=col, lw=1.8, linestyle=(0, (4.0, 2.8)), marker="o", markersize=5.5, label=text)
            )
        else:
            handles.append(Line2D([0], [0], color=col, lw=1.8, linestyle=(0, (4.0, 2.8)), label=text))

    if handles:
        ax.legend(
            handles=handles,
            loc="upper right",
            fontsize=8.5,
            frameon=True,
            facecolor="white",
            edgecolor="#CBD5E1",
            framealpha=0.95,
        )


_CIRCLE_EXPLICIT_RES_KEYS: dict[str, str] = {
    "Hydrophobic_Residue": "Hydrophobic",
    "Metal_Residue": "Metal",
}
_CIRCLE_EXPLICIT_CONN_KEYS: dict[str, str] = {
    "Hydrophobic_Contact": "Hydrophobic",
    "Metal_Coordination": "Metal",
}


def _resolve_circle_palettes(
    color: Optional[dict],
) -> tuple[dict[str, tuple[tuple[float, float, float], tuple[float, float, float]]], dict[str, tuple[float, float, float]]]:
    """
    Resolve residue circle (fill, border) RGB pairs and interaction connector RGB tuples for
    PLI.draw(style='circles'), supporting overrides for both residue-property and interaction keys.
    Bare ``'Hydrophobic'`` / ``'Metal'`` keys update both residue circles and interactions for
    backward compatibility, while explicit ``'Hydrophobic_Residue'`` / ``'Hydrophobic_Contact'``
    and ``'Metal_Residue'`` / ``'Metal_Coordination'`` keys override each independently.
    """
    res_palette: dict[str, tuple[tuple[float, float, float], tuple[float, float, float]]] = {
        k: (tuple(float(c) for c in v[0]), tuple(float(c) for c in v[1]))
        for k, v in PLI_RESIDUE_COLORS.items()
    }
    conn_palette: dict[str, tuple[float, float, float]] = {
        k: tuple(float(c) for c in v[:3])
        for k, v in PLI_CIRCLE_COLORS.items()
    }
    if color is None:
        return res_palette, conn_palette
    if not isinstance(color, dict):
        raise ValueError("color must be a dictionary mapping interaction or residue property types to colors.")

    def _to_res_pair(val) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
        if (
            isinstance(val, (tuple, list))
            and len(val) == 2
            and not all(isinstance(x, (int, float)) for x in val)
        ):
            return color_convert(val[0]), color_convert(val[1])
        base_rgb = color_convert(val)
        lum = 0.299 * base_rgb[0] + 0.587 * base_rgb[1] + 0.114 * base_rgb[2]
        if lum > 0.78:
            return base_rgb, tuple(max(0.0, 0.48 * c) for c in base_rgb)
        return tuple(min(1.0, 0.76 + 0.24 * c) for c in base_rgb), base_rgb

    # First pass: bare residue-property and interaction keys (backward-compatible Hydrophobic/Metal sync)
    for key, val in color.items():
        if key in _CIRCLE_EXPLICIT_RES_KEYS or key in _CIRCLE_EXPLICIT_CONN_KEYS:
            continue
        if key in res_palette:
            fill_rgb, border_rgb = _to_res_pair(val)
            res_palette[key] = (fill_rgb, border_rgb)
            if key in conn_palette:
                conn_palette[key] = border_rgb
        else:
            conn_palette[key] = color_convert(val)

    # Second pass: explicit disambiguated overrides always take precedence over bare keys
    for key, val in color.items():
        if key in _CIRCLE_EXPLICIT_RES_KEYS:
            res_palette[_CIRCLE_EXPLICIT_RES_KEYS[key]] = _to_res_pair(val)
        elif key in _CIRCLE_EXPLICIT_CONN_KEYS:
            conn_palette[_CIRCLE_EXPLICIT_CONN_KEYS[key]] = color_convert(val)

    return res_palette, conn_palette


def _classify_residue_property(
    res_name: str,
    pdb_res_name: str,
    is_water: bool,
    is_metal: bool,
) -> str:
    """Classify a pocket residue into its physicochemical badge category for style='circles'."""
    raw_pdb = (pdb_res_name or "").strip().upper()
    canon = (res_name or "").strip().upper()
    if is_water or raw_pdb in WATER_RESIDUES or canon in WATER_RESIDUES:
        return "Water"
    if is_metal or raw_pdb in METAL_RESIDUES or canon in METAL_RESIDUES:
        return "Metal"
    if raw_pdb in ("HIP", "HSP"):
        return "Charged_Pos"
    if raw_pdb in ("ASH", "GLH", "LYN"):
        return "Polar"
    return RESIDUE_PROPERTY_GROUPS.get(canon, "Polar")


def _format_circle_label(
    res_name: str,
    res_num: int,
    ins_code: str,
    chain: str,
    include_chain: bool,
    is_water: bool,
    is_metal: bool,
) -> str:
    """Format centered badge text for style='circles' (two-line residue/number, H₂O, or metal symbol)."""
    if is_water or res_name.strip().upper() in WATER_RESIDUES:
        return "H₂O"
    if is_metal or res_name.strip().upper() in METAL_RESIDUES:
        sym = res_name.strip()
        return sym[:1].upper() + sym[1:].lower() if sym else "M"
    chain_part = str(chain).strip() if include_chain and chain else ""
    ins_part = str(ins_code).strip() if ins_code else ""
    return f"{res_name.strip().upper()}\n{int(res_num)}{ins_part}{chain_part}"


def _relax_2d_circles(
    circle_specs: list[dict],
    lig_pts_px: np.ndarray,
    lig_bond_segs: list[tuple[np.ndarray, np.ndarray]],
    l_bond: float,
    max_sweeps: int = 80,
) -> None:
    """
    Iteratively optimize 2D circle angles and radial distances around the ligand to enforce
    circle-to-ligand clearance, circle-to-circle separation, connector-to-circle clearance,
    and minimal connector crossings.
    """
    n_circ = len(circle_specs)
    if n_circ == 0:
        return

    l_bond = max(float(l_bond), 1e-6)
    inv_scale = 1.0 / max(l_bond, 1.0)
    lig_pts_arr = np.asarray(lig_pts_px, dtype=float).reshape(-1, 2)

    if lig_bond_segs:
        b0_arr = np.array([p0 for p0, _ in lig_bond_segs], dtype=float)
        b1_arr = np.array([p1 for _, p1 in lig_bond_segs], dtype=float)
        ab_arr = b1_arr - b0_arr
        ab2_arr = ab_arr[:, 0] ** 2 + ab_arr[:, 1] ** 2
    else:
        b0_arr = np.empty((0, 2), dtype=float)
        b1_arr = np.empty((0, 2), dtype=float)
        ab_arr = np.empty((0, 2), dtype=float)
        ab2_arr = np.empty((0,), dtype=float)

    centers_arr = np.array(
        [
            spec["anchor_px"]
            + spec["d"] * np.array([math.cos(spec["theta"]), math.sin(spec["theta"])], dtype=float)
            for spec in circle_specs
        ],
        dtype=float,
    )
    radii_arr = np.array([float(spec["radius"]) for spec in circle_specs], dtype=float)
    targs_list = [spec["conn_targets"] for spec in circle_specs]
    req_seg_arr = radii_arr + 0.30 * l_bond

    def _unary_energy(i: int, theta_i: float, d_i: float, c_i: np.ndarray) -> float:
        spec_i = circle_specs[i]
        dtheta = math.atan2(
            math.sin(theta_i - spec_i["theta_pref"]),
            math.cos(theta_i - spec_i["theta_pref"]),
        )
        dd = (d_i - spec_i["d_0"]) * inv_scale
        energy = (0.24 if spec_i["has_connector"] else 0.14) * (dtheta * dtheta) + 0.14 * (dd * dd)

        if len(lig_pts_arr):
            d_atom = float(math.sqrt(float(np.sum((lig_pts_arr - c_i) ** 2, axis=1).min())))
        else:
            d_atom = float("inf")
        d_bond = _point_to_segs_min_dist_packed(c_i, b0_arr, ab_arr, ab2_arr) if len(b0_arr) else d_atom
        d_lig = min(d_bond, d_atom)
        req_lig = radii_arr[i] + 0.70 * l_bond
        if d_lig < req_lig:
            pen = (req_lig - d_lig) * inv_scale
            energy += 45.0 * pen * pen

        if len(b0_arr) and targs_list[i]:
            for l_pt in targs_list[i]:
                seg_a = l_pt + 0.18 * (c_i - l_pt)
                energy += 95.0 * _count_segment_intersections_batch(seg_a, c_i, b0_arr, b1_arr)
        return energy

    def _pair_single(i: int, c_i: np.ndarray, j: int, c_j: np.ndarray) -> float:
        energy = 0.0
        dist_ij = math.hypot(float(c_i[0] - c_j[0]), float(c_i[1] - c_j[1]))
        req_cc = radii_arr[i] + radii_arr[j] + 0.35 * l_bond
        if dist_ij < req_cc:
            pen = (req_cc - dist_ij) * inv_scale
            energy += 55.0 * pen * pen

        targs_i, targs_j = targs_list[i], targs_list[j]
        if targs_i and targs_j:
            for p_i in targs_i:
                sa = p_i + 0.08 * (c_i - p_i)
                sb = p_i + 0.92 * (c_i - p_i)
                for p_j in targs_j:
                    pa = p_j + 0.08 * (c_j - p_j)
                    pb = p_j + 0.92 * (c_j - p_j)
                    if _segments_intersect_2d(sa, sb, pa, pb):
                        energy += 135.0
        if targs_i:
            d_seg = min(_point_to_single_seg_dist_scalar(c_j, p_i, c_i) for p_i in targs_i)
            if d_seg < req_seg_arr[j]:
                pen = (req_seg_arr[j] - d_seg) * inv_scale
                energy += 38.0 * pen * pen
        if targs_j:
            d_seg = min(_point_to_single_seg_dist_scalar(c_i, p_j, c_j) for p_j in targs_j)
            if d_seg < req_seg_arr[i]:
                pen = (req_seg_arr[i] - d_seg) * inv_scale
                energy += 38.0 * pen * pen
        return energy

    def _pair_sum_for(k: int, c_k: np.ndarray, skip_idx: int = -1) -> float:
        energy = 0.0
        diffs = centers_arr - c_k
        dists = np.hypot(diffs[:, 0], diffs[:, 1])
        req_cc = radii_arr[k] + radii_arr + 0.35 * l_bond
        mask = dists < req_cc
        mask[k] = False
        if skip_idx >= 0:
            mask[skip_idx] = False
        if mask.any():
            pen = (req_cc[mask] - dists[mask]) * inv_scale
            energy += 55.0 * float(np.dot(pen, pen))

        targs_k = targs_list[k]
        if targs_k:
            min_d = np.full(n_circ, np.inf, dtype=float)
            for p_k in targs_k:
                min_d = np.minimum(min_d, _point_to_single_seg_dist(centers_arr, p_k, c_k))
            m_seg = min_d < req_seg_arr
            m_seg[k] = False
            if skip_idx >= 0:
                m_seg[skip_idx] = False
            if m_seg.any():
                pen = (req_seg_arr[m_seg] - min_d[m_seg]) * inv_scale
                energy += 38.0 * float(np.dot(pen, pen))

            segs_k = [(p_k + 0.08 * (c_k - p_k), p_k + 0.92 * (c_k - p_k)) for p_k in targs_k]
            for j in range(n_circ):
                if j == k or j == skip_idx or not targs_list[j]:
                    continue
                c_j = centers_arr[j]
                for sa, sb in segs_k:
                    for p_j in targs_list[j]:
                        pa = p_j + 0.08 * (c_j - p_j)
                        pb = p_j + 0.92 * (c_j - p_j)
                        if _segments_intersect_2d(sa, sb, pa, pb):
                            energy += 135.0

        req_k = req_seg_arr[k]
        for j in range(n_circ):
            if j == k or j == skip_idx or not targs_list[j]:
                continue
            c_j = centers_arr[j]
            d_seg = min(_point_to_single_seg_dist_scalar(c_k, p_j, c_j) for p_j in targs_list[j])
            if d_seg < req_k:
                pen = (req_k - d_seg) * inv_scale
                energy += 38.0 * pen * pen
        return energy

    def _elem_energy(k: int, theta_k: float, d_k: float, c_k: np.ndarray) -> float:
        return _unary_energy(k, theta_k, d_k, c_k) + _pair_sum_for(k, c_k)

    def _total_energy() -> float:
        e = 0.0
        for i in range(n_circ):
            e += _unary_energy(i, circle_specs[i]["theta"], circle_specs[i]["d"], centers_arr[i])
            for j in range(i + 1, n_circ):
                e += _pair_single(i, centers_arr[i], j, centers_arr[j])
        return e

    # Initial uncrossing swap for intersecting connected circle pairs (gated on strict energy improvement)
    cur_energy = _total_energy()
    for i in range(n_circ):
        if not targs_list[i]:
            continue
        for j in range(i + 1, n_circ):
            if not targs_list[j]:
                continue
            p_i = targs_list[i][0]
            p_j = targs_list[j][0]
            ci, cj = centers_arr[i], centers_arr[j]
            if _segments_intersect_2d(
                p_i + 0.08 * (ci - p_i),
                p_i + 0.92 * (ci - p_i),
                p_j + 0.08 * (cj - p_j),
                p_j + 0.92 * (cj - p_j),
            ):
                ti, tj = circle_specs[i]["theta"], circle_specs[j]["theta"]
                di, dj = circle_specs[i]["d"], circle_specs[j]["d"]
                old_ij = (
                    _unary_energy(i, ti, di, ci)
                    + _unary_energy(j, tj, dj, cj)
                    + _pair_sum_for(i, ci, skip_idx=j)
                    + _pair_sum_for(j, cj, skip_idx=i)
                    + _pair_single(i, ci, j, cj)
                )
                new_ci = circle_specs[i]["anchor_px"] + di * np.array([math.cos(tj), math.sin(tj)], dtype=float)
                new_cj = circle_specs[j]["anchor_px"] + dj * np.array([math.cos(ti), math.sin(ti)], dtype=float)
                new_ij = (
                    _unary_energy(i, tj, di, new_ci)
                    + _unary_energy(j, ti, dj, new_cj)
                    + _pair_sum_for(i, new_ci, skip_idx=j)
                    + _pair_sum_for(j, new_cj, skip_idx=i)
                    + _pair_single(i, new_ci, j, new_cj)
                )
                if new_ij < old_ij - 1e-6:
                    circle_specs[i]["theta"], circle_specs[j]["theta"] = tj, ti
                    centers_arr[i] = new_ci
                    centers_arr[j] = new_cj
                    cur_energy += new_ij - old_ij

    phases = [
        (max(20, max_sweeps // 2), np.radians([-28.0, -14.0, -6.0, 0.0, 6.0, 14.0, 28.0]), np.array([-0.28, 0.0, 0.32, 0.65]) * l_bond),
        (max(20, max_sweeps - max_sweeps // 2), np.radians([-9.0, -3.5, 0.0, 3.5, 9.0]), np.array([-0.14, 0.0, 0.16]) * l_bond),
    ]

    for n_sweeps, step_thetas, step_ds in phases:
        for _ in range(n_sweeps):
            improved = False
            for k in range(n_circ):
                spec = circle_specs[k]
                cur_th = spec["theta"]
                cur_d = spec["d"]
                cur_c = centers_arr[k].copy()
                min_d = (1.95 if spec["has_connector"] else 1.35) * l_bond
                max_d = spec["d_0"] + 2.8 * l_bond
                max_ang = math.radians(95.0 if spec["has_connector"] else 150.0)
                cur_dev = abs(
                    math.atan2(
                        math.sin(cur_th - spec["theta_pref"]),
                        math.cos(cur_th - spec["theta_pref"]),
                    )
                )

                cur_k_e = _elem_energy(k, cur_th, cur_d, cur_c)
                best_k_e = cur_k_e
                best_state = (cur_th, cur_d, cur_c)

                for dt in step_thetas:
                    cand_th = cur_th + float(dt)
                    dev = abs(
                        math.atan2(
                            math.sin(cand_th - spec["theta_pref"]),
                            math.cos(cand_th - spec["theta_pref"]),
                        )
                    )
                    if dev > max_ang and dev > cur_dev + 1e-9:
                        continue
                    u_cand = np.array([math.cos(cand_th), math.sin(cand_th)], dtype=float)
                    for dd in step_ds:
                        if dt == 0.0 and dd == 0.0:
                            continue
                        cand_d = float(np.clip(cur_d + float(dd), min_d, max_d))
                        if dt == 0.0 and abs(cand_d - cur_d) < 1e-12:
                            continue
                        cand_c = spec["anchor_px"] + cand_d * u_cand
                        cand_e = _elem_energy(k, cand_th, cand_d, cand_c)
                        if cand_e < best_k_e - 1e-6:
                            best_k_e = cand_e
                            best_state = (cand_th, cand_d, cand_c)
                            improved = True

                if best_k_e < cur_k_e - 1e-6:
                    spec["theta"], spec["d"], centers_arr[k] = best_state
                    cur_energy += best_k_e - cur_k_e
            if not improved or cur_energy < 1e-4:
                break

    # Final safety projection guaranteeing zero circle-ligand and circle-circle overlap in dense pockets
    lig_center = lig_pts_arr.mean(axis=0) if len(lig_pts_arr) else np.zeros(2, dtype=float)
    for _ in range(60):
        moved = False
        for i in range(n_circ):
            c_i = centers_arr[i]
            r_i = radii_arr[i]
            req_atom = r_i + 0.42 * l_bond
            if len(lig_pts_arr):
                diffs = c_i - lig_pts_arr
                dists = np.hypot(diffs[:, 0], diffs[:, 1])
                min_idx = int(np.argmin(dists))
                if dists[min_idx] < req_atom:
                    push_dir = diffs[min_idx]
                    nrm = float(np.linalg.norm(push_dir))
                    if nrm < 1e-6:
                        push_dir = c_i - lig_center
                        nrm = float(np.linalg.norm(push_dir))
                    u = (push_dir / nrm) if nrm > 1e-6 else np.array([0.0, -1.0], dtype=float)
                    centers_arr[i] = c_i + (req_atom - float(dists[min_idx]) + 1.0) * u
                    moved = True

            if len(b0_arr):
                d_b = _point_to_segs_min_dist_packed(centers_arr[i], b0_arr, ab_arr, ab2_arr)
                if d_b < req_atom:
                    out_v = centers_arr[i] - lig_center
                    on = float(np.linalg.norm(out_v))
                    u = (out_v / on) if on > 1e-6 else np.array([0.0, -1.0], dtype=float)
                    centers_arr[i] = centers_arr[i] + (req_atom - d_b + 1.0) * u
                    moved = True

        for i in range(n_circ):
            for j in range(i + 1, n_circ):
                diff_ij = centers_arr[i] - centers_arr[j]
                dist_ij = math.hypot(float(diff_ij[0]), float(diff_ij[1]))
                req_cc = radii_arr[i] + radii_arr[j] + 0.16 * l_bond
                if dist_ij < req_cc:
                    if dist_ij > 1e-6:
                        u_ij = diff_ij / dist_ij
                    else:
                        u_ij = np.array([1.0, 0.0], dtype=float)
                    shift = 0.52 * (req_cc - dist_ij + 0.5) * u_ij
                    centers_arr[i] = centers_arr[i] + shift
                    centers_arr[j] = centers_arr[j] - shift
                    moved = True
        if not moved:
            break

    for i, spec in enumerate(circle_specs):
        spec["center"] = centers_arr[i].copy()


def _draw_solid_arrow(
    ax,
    start: np.ndarray,
    end: np.ndarray,
    color,
    bond_px: float,
) -> None:
    """Draw a solid connector from start to end with a filled directional arrowhead at end."""
    vec = end - start
    seg_len = float(np.linalg.norm(vec))
    if seg_len < 1e-6:
        return
    u = vec / seg_len
    perp = np.array([-u[1], u[0]], dtype=float)

    head_len = min(0.24 * bond_px, 0.35 * seg_len)
    head_half_w = 0.40 * head_len
    shaft_end = end - 0.85 * head_len * u

    ax.add_line(
        Line2D(
            [start[0], shaft_end[0]],
            [start[1], shaft_end[1]],
            linestyle="-",
            linewidth=1.9,
            color=color,
            solid_capstyle="butt",
            zorder=4,
        )
    )
    base_center = end - head_len * u
    tri = np.array(
        [
            end,
            base_center + head_half_w * perp,
            base_center - head_half_w * perp,
        ],
        dtype=float,
    )
    ax.add_patch(
        patches.Polygon(
            tri,
            closed=True,
            facecolor=color,
            edgecolor="none",
            zorder=5,
        )
    )


def _build_circle_legend_handles(
    present_res_props: list[str],
    present_conn_specs: list[tuple[str, str]],
    res_palette: dict,
    conn_palette: dict,
) -> list[Line2D]:
    """Build ordered Matplotlib legend handles for present residue classes and interactions in style='circles'."""
    res_order = [
        ("Hydrophobic", "Hydrophobic"),
        ("Polar", "Polar"),
        ("Charged_Pos", "Charged (+)"),
        ("Charged_Neg", "Charged (−)"),
        ("Glycine", "Glycine"),
        ("Water", "Water"),
        ("Metal", "Metal"),
    ]
    conn_order = [
        ("HBond_BB", "solid_arrow", "HBond", "H-Bond (Backbone)"),
        ("HBond_SC", "dashed_arrow", "HBond", "H-Bond (Sidechain)"),
        ("HBond_Donor_BB", "solid_arrow", "HBond_Donor", "H-Bond Donor (BB)"),
        ("HBond_Donor_SC", "dashed_arrow", "HBond_Donor", "H-Bond Donor (SC)"),
        ("HBond_Acceptor_BB", "solid_arrow", "HBond_Acceptor", "H-Bond Acceptor (BB)"),
        ("HBond_Acceptor_SC", "dashed_arrow", "HBond_Acceptor", "H-Bond Acceptor (SC)"),
        ("Ionic", "dotted", "Ionic", "Salt Bridge"),
        ("Metal", "dashed_arrow", "Metal", "Metal Coordination"),
        ("Pi_Stacking", "arom_solid", "Pi_Stacking", "π–π Stacking"),
        ("Cation_Pi", "arom_solid", "Cation_Pi", "Cation–π"),
        ("Hydrophobic", "spline", "Hydrophobic", "Hydrophobic Contact"),
        ("Clash", "dashed", "Clash", "Steric Clash"),
    ]

    present_res_set = set(present_res_props)
    present_conn_set = set(present_conn_specs)
    handles: list[Line2D] = []

    for prop_key, label_txt in res_order:
        if prop_key not in present_res_set:
            continue
        fill_rgb, border_rgb = res_palette.get(prop_key, PLI_RESIDUE_COLORS["Polar"])
        handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="None",
                markerfacecolor=fill_rgb,
                markeredgecolor=border_rgb,
                markeredgewidth=1.35,
                markersize=8.5,
                label=label_txt,
            )
        )

    for leg_id, style_tag, color_key, label_txt in conn_order:
        if (leg_id, style_tag) not in present_conn_set:
            continue
        col = conn_palette.get(color_key, (0.25, 0.25, 0.25))
        if style_tag == "solid_arrow":
            handles.append(
                Line2D([0], [0], color=col, lw=1.85, linestyle="-", marker=">", markersize=5.2, label=label_txt)
            )
        elif style_tag == "dashed_arrow":
            handles.append(
                Line2D([0], [0], color=col, lw=1.85, linestyle=(0, (3.8, 2.5)), marker=">", markersize=5.2, label=label_txt)
            )
        elif style_tag == "dotted":
            handles.append(
                Line2D([0], [0], color=col, lw=2.0, linestyle=(0, (1.5, 2.2)), label=label_txt)
            )
        elif style_tag == "arom_solid":
            handles.append(
                Line2D([0], [0], color=col, lw=1.85, linestyle="-", marker="o", markersize=5.0, label=label_txt)
            )
        elif style_tag == "spline":
            handles.append(
                Line2D([0], [0], color=col, lw=2.0, linestyle="-", label=label_txt)
            )
        else:
            handles.append(
                Line2D([0], [0], color=col, lw=1.85, linestyle=(0, (3.6, 2.4)), label=label_txt)
            )

    return handles


def _draw_circle_legend(
    ax,
    present_res_props: list[str],
    present_conn_specs: list[tuple[str, str]],
    res_palette: dict,
    conn_palette: dict,
) -> None:
    """Render a compact upper-right vertical legend matching style='structures' for PLI.draw(style='circles')."""
    handles = _build_circle_legend_handles(
        present_res_props=present_res_props,
        present_conn_specs=present_conn_specs,
        res_palette=res_palette,
        conn_palette=conn_palette,
    )
    if handles:
        leg = ax.legend(
            handles=handles,
            loc="upper right",
            fontsize=8.5,
            frameon=True,
            facecolor="white",
            edgecolor="#CBD5E1",
            framealpha=0.95,
        )
        leg.set_zorder(9)
