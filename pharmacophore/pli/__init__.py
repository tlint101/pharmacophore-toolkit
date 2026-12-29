"""
Protein–Ligand Interactions (PLI): receptor/ligand loading, 3D contact detection,
PyMOL ``.pml`` generation, structure-based pharmacophores, and 2D/3D interaction visualization.
"""

from collections.abc import Sequence
import math
import os
from typing import Optional, Union

import numpy as np
import pandas as pd
from rdkit import Chem

from pharmacophore.constants import DEFAULT_PLI_CUTOFFS
from pharmacophore._utils import extract_mol_name, resolve_mol_index
from pharmacophore.pli.barcode import (
    _build_interaction_df,
    _format_table_residue_tags,
    _plot_barcode,
)
from pharmacophore.pli.circles_2d import _draw_circle_diagram, _layout_circle_scene
from pharmacophore.pli.detect import (
    _DETAILED_COLUMNS,
    _SUMMARY_COLUMNS,
    _classify_ligand_features,
    _detect_cache_key_for,
    _detect_raw_contacts,
    _extract_protein_aromatic_rings,
    _records_to_pharmacophore,
)
from pharmacophore.pli.export_3d import _output_pli, _view_pli
from pharmacophore.pli.overlay import _draw_overlay_diagram
from pharmacophore.pli.io import (
    _build_heavy_atom_map,
    _build_pocket_summary_df,
    _chunked_min_sq_dists,
    _collect_pocket_residues,
    _extract_pocket_residues,
    _index_receptor_residues,
    _load_ligands,
    _load_protein,
    _resolve_show_chain,
)
from pharmacophore.pli.render_2d import (
    DEFAULT_PLI_FIGSIZE as _DEFAULT_PLI_FIGSIZE,
    _validate_dpi_and_figsize,
)
from pharmacophore.pli.structures_2d import _draw_structures_diagram, _layout_poseview_scene

#: Default Matplotlib ``(width, height)`` figure size in inches shared by ``PLI.draw()`` styles.
DEFAULT_PLI_FIGSIZE = _DEFAULT_PLI_FIGSIZE

__all__ = ["PLI", "DEFAULT_PLI_FIGSIZE"]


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
        """Parse and cache receptor residue metadata, heavy-atom coordinates, and aromatic rings."""
        return _index_receptor_residues(
            self.protein,
            self.protein_pdb,
            keep_waters=self.keep_waters,
            keep_metals=self.keep_metals,
        )

    @staticmethod
    def _chunked_min_sq_dists(
        prot_coords: np.ndarray,
        lig_coords: np.ndarray,
        chunk_size: int = 1024,
    ) -> np.ndarray:
        """Compute per-protein-atom minimum squared distance to ``lig_coords`` in memory-bounded chunks."""
        return _chunked_min_sq_dists(prot_coords, lig_coords, chunk_size=chunk_size)

    def _extract_pocket_residues(
        self,
        lig_no_h: Optional[Chem.Mol] = None,
        validate_alignment: bool = True,
    ) -> list[dict]:
        """Collect all cached receptor residues within ``self.pocket_cutoff`` Å of ``lig_no_h``."""
        target_lig = self.ligand_no_h if lig_no_h is None else lig_no_h
        return _extract_pocket_residues(
            self._receptor_index,
            target_lig,
            self.pocket_cutoff,
            validate_alignment=validate_alignment,
        )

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
        mol_idx = self._resolve_ligand_index(mol) if mol is not None else None
        return _collect_pocket_residues(
            self._ligand_entries,
            mol_idx=mol_idx,
            include_waters=include_waters,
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
        return _build_pocket_summary_df(entry["pocket_residues"])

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
        return _build_interaction_df(
            self,
            mol_names=mol_names,
            interactions=interactions,
            count=count,
            show_chain=show_chain,
            drop_empty=drop_empty,
            show_progress=show_progress,
            **cutoffs,
        )

    def plot_barcode(
        self,
        data: Optional[pd.DataFrame] = None,
        group_by: str = "interaction",
        show_counts: bool = False,
        legend: bool = True,
        color: Optional[dict] = None,
        divider_color: Union[str, tuple, None] = "#94A3B8",
        xlabel: Optional[str] = None,
        orient: str = "y",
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
        :param divider_color: Union[str, tuple, None]
            Set the color for the group-separator divider. Defaults to #94A3B8.
        :param xlabel: Optional[str]
                        Optional X-axis title displayed below the molecule/pose labels.
        :param orient: str
            Set the orientation of the figure. Accepts ``'y'`` (vertical, default) or ``'x'`` (horizontal) layouts.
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
        return _plot_barcode(
            self,
            data=data,
            group_by=group_by,
            show_counts=show_counts,
            legend=legend,
            color=color,
            xlabel=xlabel,
            dpi=dpi,
            show=show,
            savefig=savefig,
            figsize=figsize,
            orient=orient,
            divider_color=divider_color,
            **to_df_kwargs,
        )

    def _records_to_pharmacophore(self) -> list:
        """Convert currently cached ``self._interaction_records`` into a pharmacophore feature list."""
        entry = self._ligand_entries[self._active_idx]
        lig_feats = self._get_ligand_features(entry)
        features_list = _records_to_pharmacophore(self._interaction_records, entry, lig_feats)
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
        return _output_pli(
            self,
            savepath=savepath,
            mol=mol,
            pocket_repr=pocket_repr,
            show_labels=show_labels,
            split_hbonds=split_hbonds,
            include_pharmacophore=include_pharmacophore,
            sphere_size=sphere_size,
            line_width=line_width,
            dash_gap=dash_gap,
            dash_width=dash_width,
            dash_radius=dash_radius,
            color=color,
            **detect_kwargs,
        )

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
        return _view_pli(
            self,
            type=type,
            pocket_repr=pocket_repr,
            protein_repr=protein_repr,
            show_labels=show_labels,
            show_distances=show_distances,
            split_hbonds=split_hbonds,
            include_pharmacophore=include_pharmacophore,
            color=color,
            window=window,
            prefix=prefix,
            **detect_kwargs,
        )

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
            hydrophobic contour splines), ``'circles'`` (physicochemical-colored residue circles for
            directed interactions, directional connectors, and hydrophobic contour splines with residue
            labels for hydrophobic-only contacts), or ``'teardrops'`` (same schematic layout as
            ``'circles'``, rendering amino acid badges as ligand-facing teardrops while keeping water
            and metal badges as circles).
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
            when ``style`` is ``'circles'`` or ``'teardrops'``). Defaults to True.
        :param black_and_white: bool
            If True, render chemical atoms/labels in black & white while preserving interaction colors. Defaults to False.
        :param color: Optional[dict]
            Optional dictionary overriding default palette entries by interaction type (e.g.,
            ``{'HBond': '#1D4ED8'}``) or, when ``style`` is ``'circles'`` or ``'teardrops'``, residue property
            category (``'Hydrophobic'``, ``'Polar'``, ``'Charged_Pos'``, ``'Charged_Neg'``, ``'Glycine'``,
            ``'Water'``, ``'Metal'``). To override hydrophobic or metal badges and interactions independently in
            ``'circles'`` or ``'teardrops'``, use ``'Hydrophobic_Residue'``, ``'Hydrophobic_Contact'``,
            ``'Metal_Residue'``, or ``'Metal_Coordination'``.
        :param dpi: int
            Output resolution in dots per inch applied to interactive/returned Matplotlib figures and saved
            raster outputs. Embedded RDKit 2D chemistry is dynamically supersampled to match this DPI.
            Defaults to ``300``.
        :param show: bool
            If True (default), calls plt.show() for inline display and returns None. If False, returns the
            Matplotlib Figure object.
        :param figsize: Optional[tuple[float, float]]
            Optional Matplotlib figure size ``(width, height)`` in inches, applied identically across
            ``'structures'``, ``'circles'``, and ``'teardrops'`` styles and preserved on display and export.
            Defaults to ``(7.5, 6.0)``. Pass ``figsize`` and ``savefig`` as keyword arguments to avoid
            positional ambiguity.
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
        if not isinstance(style, str) or style.strip().lower() not in ("structures", "circles", "teardrops"):
            raise ValueError(
                f"Invalid style={style!r}. Expected 'structures', 'circles', or 'teardrops'."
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

            if style_norm in ("circles", "teardrops"):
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
                    teardrop=(style_norm == "teardrops"),
                )

            return _draw_structures_diagram(
                self,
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
        finally:
            if prev_idx >= 0:
                self._select_ligand(prev_idx)

    def draw_pose(
        self,
        mols: Optional[Union[int, str, Sequence[Union[int, str]]]] = None,
        ref: Optional[Union[int, str]] = None,
        show_chain: Union[bool, str] = "auto",
        show_distances: bool = True,
        split_hbonds: bool = False,
        legend: bool = True,
        x_rot: float = 35.0,
        y_rot: float = 0.0,
        cartoon: bool = False,
        cartoon_trans: float = 0.8,
        cartoon_color: Optional[Union[str, tuple]] = None,
        ligand_colors: Optional[Sequence[Union[str, tuple]]] = None,
        color: Optional[dict] = None,
        dpi: int = 300,
        show: bool = True,
        figsize: Optional[tuple[float, float]] = None,
        savefig: Optional[str] = None,
        pml_output: Optional[Union[str, os.PathLike]] = None,
        **detect_kwargs,
    ):
        """
        Render a 2.5D depth-sorted binding-site stick pose figure for one or multiple overlaid ligands.

        Ligand(s) and contacting receptor sidechains (gray carbons with CPK heteroatoms) are projected
        from their 3D coordinates onto an automatic PCA camera plane centered on the ligand(s) and
        rotated by ``x_rot`` / ``y_rot``, depth-sorted back-to-front with depth fog and thickness
        cueing, and annotated with reference-ligand interactions (weighted by ``k/N`` conservation when
        overlaying multiple ligands).

        :param mols: Optional[Union[int, str, Sequence[Union[int, str]]]]
            0-based index, molecule name, sequence of indices/names, or ``None`` (default: draw all
            loaded ligands). Pass a single index/name (e.g. ``mol=0``) for a single-ligand pose figure,
            or a list (e.g. ``mol=[0, 1, 18]``) to overlay multiple ligands in the same binding site.
        :param ref: Optional[Union[int, str]]
            Reference ligand (0-based index or molecule name) drawn thickest with its contacts highlighted
            when overlaying multiple ligands. Defaults to the first ligand in ``mol``.
        :param show_chain: Union[bool, str]
            Whether to append chain IDs to residue labels (``'auto'`` default, ``True``, or ``False``).
        :param show_distances: bool
            Whether to annotate non-hydrophobic contacts with distance (``'3.1 Å'`` for one ligand, or
            ``'3.1 · 3/3'`` when overlaying multiple ligands). Defaults to ``True``.
        :param split_hbonds: bool
            If ``True``, color ``HBond_Donor`` and ``HBond_Acceptor`` contacts separately. Defaults to ``False``.
        :param legend: bool
            Whether to draw the upper-right boxed legend matching ``PLI.draw()`` styles. Defaults to ``True``.
        :param x_rot: float
            Rotation in degrees around the horizontal camera X-axis after PCA alignment (positive leans the
            top away from the viewer for 2.5D depth). Defaults to ``35.0``.
        :param y_rot: float
            Rotation in degrees around the vertical camera Y-axis (left/right spin around the ligand(s)).
            Defaults to ``0.0``.
        :param cartoon: bool
            If ``True``, render a translucent pocket-local smooth ``Cα`` backbone tube behind/around the
            binding site (and emit matching PyMOL pocket cartoon styling when ``pml_output`` is set).
            Defaults to ``False``.
        :param cartoon_trans: float
            PyMOL-style cartoon transparency in ``[0.0, 1.0]`` (``0.0`` = opaque, ``1.0`` = invisible).
            Defaults to ``0.8`` (80% transparent / 20% visible) to keep the binding pocket uncluttered.
        :param cartoon_color: Optional[Union[str, tuple]]
            Optional color (name, hex string, or RGB tuple) for the pocket backbone cartoon. Defaults to
            ``None`` (uses the contacting-residue carbon slate gray).
        :param ligand_colors: Optional[Sequence[Union[str, tuple]]]
            Optional sequence of carbon colors (hex strings, color names, or RGB tuples) paired in the order
            of ``mol`` (or loaded ligand order when ``mol=None``).
        :param color: Optional[dict]
            Optional dictionary overriding default ``PLI_COLORS`` interaction line colors.
        :param dpi: int
            Output resolution in dots per inch. Defaults to ``300``.
        :param show: bool
            If ``True`` (default), calls ``plt.show()`` and returns ``None``. If ``False``, returns the
            Matplotlib ``Figure``.
        :param figsize: Optional[tuple[float, float]]
            Optional Matplotlib figure size ``(width, height)`` in inches. Defaults to ``(7.5, 6.0)``.
        :param savefig: Optional[str]
            Optional output file path (``.png``, ``.svg``, ``.pdf``, etc.).
        :param pml_output: Optional[Union[str, os.PathLike]]
            Optional path to write a drag-and-drop PyMOL ``.pml`` script selecting/styling contacting pocket
            residues (gray carbons + CPK heteroatoms), drawing reference interaction dashes, and aligning the
            PyMOL camera view to match the figure.
        :param detect_kwargs: dict
            Optional keyword arguments forwarded to ``PLI._detect()`` (e.g., ``include_hydrophobic=False``,
            ``hbond_dist=3.2``).
        :return: Optional[matplotlib.figure.Figure]
            Returns the Matplotlib ``Figure`` when ``show=False``, otherwise ``None``.
        """
        return _draw_overlay_diagram(
            self,
            mol=mols,
            ref=ref,
            show_chain=show_chain,
            show_distances=show_distances,
            split_hbonds=split_hbonds,
            legend=legend,
            x_rot=x_rot,
            y_rot=y_rot,
            cartoon=cartoon,
            cartoon_trans=cartoon_trans,
            cartoon_color=cartoon_color,
            ligand_colors=ligand_colors,
            color=color,
            dpi=dpi,
            show=show,
            figsize=figsize,
            savefig=savefig,
            pml_output=pml_output,
            **detect_kwargs,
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
        teardrop: bool = False,
    ):
        """Render the schematic 2D residue-badge interaction diagram (``style='circles'`` or ``'teardrops'``)."""
        return _draw_circle_diagram(
            self,
            draw_records=draw_records,
            include_chain=include_chain,
            show_distances=show_distances,
            split_hbonds=split_hbonds,
            legend=legend,
            black_and_white=black_and_white,
            color=color,
            dpi=dpi,
            show=show,
            savefig=savefig,
            figsize=figsize,
            teardrop=teardrop,
        )

    def _layout_circle_scene(
        self,
        include_chain: bool = True,
        black_and_white: bool = False,
        records: Optional[list[dict]] = None,
        teardrop: bool = False,
    ) -> dict:
        """Compute the 2D residue-badge scene layout for ``style='circles'`` or ``style='teardrops'``."""
        return _layout_circle_scene(
            self,
            include_chain=include_chain,
            black_and_white=black_and_white,
            records=records,
            teardrop=teardrop,
        )

    def _layout_poseview_scene(
        self,
        include_chain: bool = True,
        black_and_white: bool = False,
        records: Optional[list[dict]] = None,
        target_figsize: Optional[tuple[float, float]] = None,
        target_dpi: Optional[Union[int, float]] = None,
        render_scale: Optional[float] = None,
    ) -> dict:
        """Compute the 2D multi-fragment scene layout for ``style='structures'``."""
        return _layout_poseview_scene(
            self,
            include_chain=include_chain,
            black_and_white=black_and_white,
            records=records,
            target_figsize=target_figsize,
            target_dpi=target_dpi,
            render_scale=render_scale,
        )

    def _classify_ligand_features(
        self,
        lig_full: Optional[Chem.Mol] = None,
        lig_no_h: Optional[Chem.Mol] = None,
        heavy_to_full: Optional[dict[int, int]] = None,
    ) -> dict:
        """Identify donors, acceptors, halogens, metals, ionizable groups, aromatic rings, and hydrophobes."""
        return _classify_ligand_features(
            self.ligand if lig_full is None else lig_full,
            self.ligand_no_h if lig_no_h is None else lig_no_h,
            self.heavy_to_full_idx if heavy_to_full is None else heavy_to_full,
        )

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
        """Run unified 3D contact detection for visualization records or interaction-table counts."""
        return _detect_raw_contacts(
            protein=self.protein,
            receptor_index=self._receptor_index,
            entry=entry,
            lig_feats=self._get_ligand_features(entry),
            active_types=active_types,
            cutoffs=cutoffs,
            mode=mode,
            exclude_specific_hydro=exclude_specific_hydro,
        )

    def _extract_protein_aromatic_rings(
        self, res_entry: dict
    ) -> list[tuple[tuple[int, ...], np.ndarray, np.ndarray]]:
        """Return cached ``(atom_indices, centroid, unit_normal)`` tuples for aromatic sidechain rings."""
        return _extract_protein_aromatic_rings(self._receptor_index, res_entry)
