import math
import os
import collections
import pandas as pd
import numpy as np
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import AllChem
from typing import Union, Optional

from pharmacophore.constants import (
    feature_factory,
    FEATURES,
    FEATURE_COLORS,
)
from pharmacophore._utils import (
    coincident_feature_wedges,
    extract_mol_name,
    format_pymol_split_spheres_block,
    normalize_mol_names,
    resolve_color_palette,
    resolve_pml_output_paths,
    sanitize_pymol_name,
)


def _is_single_feature_entry(item) -> bool:
    """Return True if ``item`` matches ``[family, atom_indices, x, y, z]``."""
    return isinstance(item, (list, tuple)) and len(item) == 5 and isinstance(item[0], str)


def _validate_pml_render_params(sphere_size: float, transparency: float) -> tuple[float, float]:
    """Validate numeric PyMOL ``sphere_size`` (> 0) and ``transparency`` (in [0, 1])."""
    if (
        isinstance(sphere_size, bool)
        or not isinstance(sphere_size, (int, float, np.number))
        or not math.isfinite(float(sphere_size))
        or float(sphere_size) <= 0.0
    ):
        raise ValueError(f"sphere_size must be a positive finite number, got {sphere_size!r}.")
    if (
        isinstance(transparency, bool)
        or not isinstance(transparency, (int, float, np.number))
        or not math.isfinite(float(transparency))
        or not (0.0 <= float(transparency) <= 1.0)
    ):
        raise ValueError(
            f"transparency must be a finite number in [0.0, 1.0], got {transparency!r}."
        )
    return float(sphere_size), float(transparency)


class Pharmacophore:
    def __init__(self, features: Union[str, dict] = 'default'):
        """
        Initialize the Pharmacophore class.

        :param features: Union[str, dict]
            Set features to use. Will default to 'default'. Can also accept RDKit features or a dictionary of features.
        """
        self.sdf = None
        self.features = features
        self.features_list = None
        self.mol_names: Optional[list[str]] = None
        self._features_is_batch: bool = False

    def read_sdf(self, sdf_file: Optional[Union[str, os.PathLike]] = None, verbose: bool = False):
        """
        Read molecules from an SDF file, skipping unreadable records.

        :param sdf_file: Optional[Union[str, os.PathLike]]
            File path to ``.sdf`` file.
        :param verbose: bool
            Output a progress bar when reading the ``.sdf`` file.
        :return: list
            A list of valid molecules in ``Chem.Mol`` format.
        """
        if sdf_file is None:
            raise ValueError("sdf_file cannot be None.")
        sdf_path = os.fspath(sdf_file) if isinstance(sdf_file, os.PathLike) else sdf_file
        if not isinstance(sdf_path, str) or not sdf_path.strip():
            raise ValueError(f"sdf_file must be a non-empty file path, got {sdf_file!r}.")

        supplier = Chem.SDMolSupplier(sdf_path)
        iterator = tqdm(supplier, desc="Reading Molecules") if verbose else supplier
        mol_list = [mol for mol in iterator if mol is not None]

        self.sdf = mol_list

        return mol_list

    def feature_types(self, features: Optional[Union[str, dict]] = None) -> str:
        """
        Output feature types that will be displayed in the pharmacophore model. Defaults to ``'default'`` settings;
        also supports ``'rdkit'`` or a custom ``{feature: [SMARTS, ...]}`` dictionary.

        :param features: Optional[Union[str, dict]]
            The feature type to be used in the pharmacophore model. Defaults to ``self.features`` when ``None``.
            Accepts ``'default'``, ``'rdkit'``, or a dictionary mapping feature names to lists of SMARTS strings.

        :return: str
            Formatted description of the selected feature families.
        """
        if features is None:
            features = self.features

        if features == "default":
            return "Default features: \n('Donor', 'Acceptor', 'Aromatic', 'Hydrophobe')"
        if features == "rdkit":
            return f"Default features from RDKit: \n{feature_factory.GetFeatureFamilies()}"
        if isinstance(features, dict):
            return f"Custom features: \n{list(features.keys())}"
        raise ValueError("Only 'default', 'rdkit', or custom features as dictionary are supported!")

    def to_df(
        self,
        mols: Optional[Union[Chem.Mol, list[Chem.Mol]]] = None,
        mol_name: Optional[Union[str, list[str]]] = None,
        features: Optional[Union[str, dict]] = None,
    ) -> pd.DataFrame:
        """
        From a molecule or sequence of ``Chem.Mol`` objects and optional molecule names, create a DataFrame
        displaying matching feature counts per molecule. Defaults to ``"default"`` settings; also accepts
        ``"rdkit"`` or a custom ``{feature: [SMARTS, ...]}`` dictionary without mutating ``self.features``.

        :param mols: Optional[Union[Chem.Mol, list[Chem.Mol]]]
            A ``Chem.Mol`` object or sequence of ``Chem.Mol`` objects.
        :param mol_name: Optional[Union[str, list[str]]]
            Optional molecule name or sequence of names matching ``mols``.
        :param features: Optional[Union[str, dict]]
            The feature type to be used for this call (``"default"``, ``"rdkit"``,
            or a custom ``{feature: [SMARTS, ...]}`` dictionary). Falls back to ``self.features``
            when ``None``.

        :return: pandas.DataFrame
            Feature-frequency table with feature families as rows and molecules as columns.
        """
        if mols is None:
            raise ValueError("mols cannot be None.")
        if isinstance(mols, Chem.Mol):
            mol_list = [mols]
        elif isinstance(mols, (str, bytes)):
            raise ValueError("mols must be an RDKit Chem.Mol or a sequence of Chem.Mol objects.")
        else:
            try:
                mol_list = list(mols)
            except TypeError as exc:
                raise ValueError("mols must be an RDKit Chem.Mol or a sequence of Chem.Mol objects.") from exc

        for idx, m in enumerate(mol_list):
            if not isinstance(m, Chem.Mol):
                raise ValueError(f"Expected RDKit Chem.Mol at mols[{idx}], got {type(m).__name__}.")

        if mol_name is None:
            resolved_names = [f"Mol{x}" for x in range(len(mol_list))]
        elif isinstance(mol_name, str):
            resolved_names = [mol_name]
        else:
            try:
                resolved_names = list(mol_name)
            except TypeError as exc:
                raise ValueError("mol_name must be a string or a sequence of strings.") from exc

        if len(resolved_names) != len(mol_list):
            raise ValueError(
                f"Length of mol_name ({len(resolved_names)}) must match number of molecules ({len(mol_list)})."
            )

        if features is None:
            features = self.features

        if features not in ("default", "rdkit") and not isinstance(features, dict):
            raise ValueError("Only 'default', 'rdkit', or custom features as dictionary are supported!")

        if len(mol_list) == 0:
            return pd.DataFrame()

        molecule_feature_frequencies = []
        if features == "rdkit":
            for mol in mol_list:
                feats = [feature.GetFamily() for feature in feature_factory.GetFeaturesForMol(mol)]
                molecule_feature_frequencies.append(collections.Counter(feats))
        else:
            custom_feats = None if features == "default" else features
            for mol in mol_list:
                feats = self._calc_pharmacophore(mol, custom_feats, require_conformer=False)
                molecule_feature_frequencies.append(collections.Counter(feat[0] for feat in feats))

        # reformat table and rename columns to molecule list
        df = pd.DataFrame(molecule_feature_frequencies)
        feature_frequencies_df = df.transpose()
        feature_frequencies_df = feature_frequencies_df.fillna(0).astype(int)
        feature_frequencies_df = feature_frequencies_df.set_axis(resolved_names, axis=1)

        return feature_frequencies_df

    def _calc_single_pharm(self, mol: Chem.Mol, features: Union[str, dict]) -> list:
        """Compute pharmacophore features for a single RDKit molecule."""
        if features == 'rdkit':
            return self._calc_rdkit(mol)
        if features == 'default':
            return self._calc_pharmacophore(mol)
        if isinstance(features, dict):
            return self._calc_pharmacophore(mol, features)
        raise ValueError("Only 'default', 'rdkit', or custom features as dictionary are supported!")

    def calc_pharm(
        self,
        mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]] = None,
        features: Optional[Union[str, dict]] = None,
    ):
        """
        Generate pharmacophore features and 3D positions from one or more molecules.

        :param mol: Optional[Union[Chem.Mol, list[Chem.Mol], tuple[Chem.Mol, ...]]]
            A single molecule or a sequence of molecules in RDKit ``Chem.Mol`` format.
        :param features: Optional[Union[str, dict]]
            Designate the type of pharmacophore features to calculate from. Will default to "default" settings. This
            param can also accept "rdkit" to use RDKit default features or give a dictionary containing feature:list
            pair, where the list contains SMARTS string for a given feature.
        :return: list
            For a single molecule, a list of ``[family, atom_indices, x, y, z]`` entries. For a sequence of
            molecules, a list of per-molecule feature lists matching the input order.
        """
        if mol is None:
            raise ValueError("mol cannot be None.")
        if features is None:
            features = self.features

        if isinstance(mol, Chem.Mol):
            pharmacophore = self._calc_single_pharm(mol, features)
            self.features_list = pharmacophore
            self.mol_names = [extract_mol_name(mol, fallback="Mol_0")]
            self._features_is_batch = False
            return pharmacophore

        if isinstance(mol, (list, tuple)):
            if not mol:
                raise ValueError("mol sequence cannot be empty.")
            for idx, m in enumerate(mol):
                if not isinstance(m, Chem.Mol):
                    raise TypeError(f"Expected RDKit Chem.Mol at mol[{idx}], got {type(m).__name__}.")
            all_pharmacophores = [self._calc_single_pharm(m, features) for m in mol]
            self.features_list = all_pharmacophores
            self.mol_names = [extract_mol_name(m, fallback=f"Mol_{idx}") for idx, m in enumerate(mol)]
            self._features_is_batch = True
            return all_pharmacophores

        raise TypeError("mol must be an RDKit Chem.Mol or a sequence of Chem.Mol objects.")

    def add_feats(self, mol: Optional[Chem.Mol] = None, substruct: Optional[str] = None, type: Optional[str] = None):
        """
        Optional method to add specific features if not present using default or RDKit rules.

        :param mol: Optional[Chem.Mol]
            Main molecule in ROMol format.
        :param substruct: Optional[str]
            A SMARTS string for specific substructure to match.
        :param type: Optional[str]
            Set the type of interaction for substructure. Only ``'Donor'``, ``'Acceptor'``, ``'Aromatic'``, and
            ``'Hydrophobe'`` are allowed.
        :return: list
            Updated ``self.features_list`` containing the newly matched custom features.
        """
        if self._features_is_batch:
            raise ValueError(
                "add_feats() operates on a single molecule's feature list. Call calc_pharm() on a single molecule first."
            )
        if mol is None:
            raise ValueError("mol cannot be None.")
        if not isinstance(mol, Chem.Mol):
            raise TypeError(f"mol must be an RDKit Chem.Mol, got {mol.__class__.__name__}.")
        if not isinstance(substruct, str) or not substruct.strip():
            raise ValueError(f"Invalid SMARTS pattern: {substruct!r}")
        pattern = Chem.MolFromSmarts(substruct)
        if pattern is None or pattern.GetNumAtoms() == 0:
            raise ValueError(f"Invalid SMARTS pattern: {substruct!r}")
        if type not in ("Donor", "Acceptor", "Aromatic", "Hydrophobe"):
            raise ValueError(
                f"Type {type} not supported! Only 'Donor', 'Acceptor', 'Aromatic', and 'Hydrophobe' is allowed!"
            )

        # find matches before initializing/mutating self.features_list
        matches = find_matches(mol, [pattern])

        if self.features_list is None:
            self.features_list = []

        # obtain specific data from each match
        for match in matches:
            result = [type, match[0], match[1][0], match[1][1], match[1][2]]
            # add custom feats to self.features_list
            self.features_list.append(result)

        return self.features_list

    def _normalize_feature_batches(
        self,
        feature_list: Optional[list],
        mol_names: Optional[Union[str, list[str], tuple[str, ...]]],
    ) -> tuple[list[list], list[str], bool]:
        """Normalize single or multi-molecule feature inputs and resolve per-molecule names."""
        if feature_list is None:
            if self.features_list is None:
                raise ValueError("No pharmacophore features available. Call calc_pharm() or pass feature_list.")
            if self._features_is_batch:
                batches = [list(feats) for feats in self.features_list]
            else:
                batches = [list(self.features_list)]
            if self.mol_names is not None and len(self.mol_names) == len(batches):
                resolved_names = list(self.mol_names)
            else:
                resolved_names = [f"Mol_{i}" for i in range(len(batches))]
        else:
            if not isinstance(feature_list, (list, tuple)):
                raise ValueError("feature_list must be a list of features or a list of per-molecule feature lists.")
            if len(feature_list) == 0:
                batches = [[]]
            elif all(_is_single_feature_entry(x) for x in feature_list):
                batches = [list(feature_list)]
            elif all(
                isinstance(x, (list, tuple)) and all(_is_single_feature_entry(entry) for entry in x)
                for x in feature_list
            ):
                batches = [list(x) for x in feature_list]
            else:
                raise ValueError(
                    "Invalid feature_list format. Expected [family, atom_indices, x, y, z] entries "
                    "or a sequence of per-molecule feature lists."
                )

            if (
                feature_list is self.features_list
                and self.mol_names is not None
                and len(self.mol_names) == len(batches)
            ):
                resolved_names = list(self.mol_names)
            else:
                resolved_names = [f"Mol_{i}" for i in range(len(batches))]

        if mol_names is not None:
            resolved_names = normalize_mol_names(mol_names, len(batches))

        return batches, resolved_names, len(batches) > 1

    def output_features(
        self,
        feature_list: Optional[list] = None,
        mol_names: Optional[Union[str, list[str]]] = None,
        type: str = "sphere",
        sphere_size: float = 0.7,
        transparency: float = 0.2,
        color: Optional[dict] = None,
        savepath: Optional[Union[str, os.PathLike]] = None,

    ) -> Union[str, list[str]]:
        """
        Output features for one or more molecules as ``.pml`` script(s) for visualization in PyMOL.

        For a single molecule, ``savepath`` may be a ``.pml`` file path or an output directory
        (writing ``<dir>/<mol_name>_pharmacophore.pml``). For multiple molecules, ``savepath`` must be an
        output directory and writes ``<mol_name>_pharmacophore.pml`` per molecule with molecule-prefixed
        PyMOL object and group names.

        :param feature_list: Optional[list]
            A feature list from ``calc_pharm(mol)``, a list of per-molecule feature lists from
            ``calc_pharm(mols)``, or ``None`` to use the last result stored by ``calc_pharm()``.
        :param mol_names: Optional[Union[str, list[str]]]
            Optional molecule name(s) used for ``<mol_name>_pharmacophore.pml`` filenames and PyMOL object prefixes.
            Defaults to names recorded by ``calc_pharm()`` or ``Mol_0``, ``Mol_1``, etc.
        :param type: str
            Set the pharmacophore representation. Can be ``"sphere"`` (default) or ``"surface"``. If surface is used,
            transparency can be set for each pharmacophore.
        :param sphere_size: float
            Set size of spheres. Must be a positive finite number. Defaults to ``0.7``.
        :param transparency: float
            Set the transparency of pharmacophore in ``[0.0, 1.0]``. Only applies when ``type="surface"``.
            Defaults to ``0.2``.
        :param color: Optional[dict]
            Set color for the pharmacophores. Must be given as ``{family: color}`` where color is a tuple for RGB
            or a string for a specific color to be translated into RGB format.
        :param savepath: Optional[Union[str, os.PathLike]]
            Required ``.pml`` file path (single molecule) or output directory path (single or multiple molecules).
        :return: Union[str, list[str]]
            Written ``.pml`` path for a single molecule, or list of written paths for multiple molecules.
        """
        if type not in ("sphere", "surface"):
            raise ValueError(f"Issue with type {type!r}! Only 'sphere' or 'surface' allowed!")
        sphere_size, transparency = _validate_pml_render_params(sphere_size, transparency)

        batches, resolved_names, is_multi = self._normalize_feature_batches(feature_list, mol_names)
        out_paths, safe_names = resolve_pml_output_paths(savepath, resolved_names, suffix="pharmacophore")

        for feats, out_path, mol_prefix in zip(batches, out_paths, safe_names):
            _write_single_features_pml(
                feature_list=feats,
                mol_prefix=mol_prefix,
                savepath=out_path,
                type=type,
                sphere_size=sphere_size,
                transparency=transparency,
                color=color,
                verbose=not is_multi,
            )

        if is_multi:
            print(f"Number of molecules: {len(out_paths)}")
            print(f"Feature visualization scripts written to {str(savepath).strip()}.")

        return out_paths if is_multi else out_paths[0]

    def _calc_pharmacophore(
        self,
        mol: Optional[Chem.Mol] = None,
        features: Optional[dict] = None,
        require_conformer: bool = True,
    ):
        """
        Calculate pharmacophore features from a molecule using SMARTS definitions.

        :param mol: Optional[Chem.Mol]
            Input molecule in ROMol format.
        :param features: Optional[dict]
            Custom ``{family: [SMARTS, ...]}`` mapping. Uses ``FEATURES`` when ``None``.
        :param require_conformer: bool
            When ``True`` (default), require a conformer and compute 3D centroids for each match.
            When ``False``, match SMARTS topologically without requiring conformers (for 2D counts).

        :return: list
            Deduplicated list of ``[family, atom_indices, x, y, z]`` entries (coordinates are
            ``None`` when ``require_conformer=False``).
        """
        if mol is None:
            raise ValueError("mol cannot be None.")

        constant_feats = FEATURES if features is None else features
        if not isinstance(constant_feats, dict):
            raise ValueError("features must be a dictionary mapping feature names to SMARTS lists.")

        if require_conformer and mol.GetNumConformers() == 0:
            raise ValueError(
                "Molecule has no conformer; embed 3D coordinates first (e.g. AllChem.EmbedMolecule)."
            )

        pharmacophore = []
        for key, value in constant_feats.items():
            if isinstance(value, str) or not isinstance(value, (list, tuple)):
                raise ValueError(
                    f"Feature family {key!r} must map to a list or tuple of SMARTS strings."
                )
            query = []
            for smarts in value:
                if not isinstance(smarts, str) or not smarts.strip():
                    raise ValueError(f"Invalid SMARTS pattern {smarts!r} in feature family {key!r}.")
                pattern = Chem.MolFromSmarts(smarts)
                if pattern is None or pattern.GetNumAtoms() == 0:
                    raise ValueError(f"Invalid SMARTS pattern {smarts!r} in feature family {key!r}.")
                query.append(pattern)

            if require_conformer:
                for atom_indices, centroid in find_matches(mol, query, verbose=False):
                    pharmacophore.append([key, atom_indices, centroid[0], centroid[1], centroid[2]])
            else:
                for pattern in query:
                    for atom_indices in mol.GetSubstructMatches(pattern):
                        pharmacophore.append([key, atom_indices, None, None, None])

        # Deduplicate exact (family, atom_indices) matches (preserving dual Donor + Acceptor on the same atom)
        seen_family_indices = set()
        deduped = []
        for entry in pharmacophore:
            dedup_key = (entry[0], frozenset(entry[1]))
            if dedup_key not in seen_family_indices:
                seen_family_indices.add(dedup_key)
                deduped.append(entry)

        # Prefer Aromatic over Hydrophobe when both match the exact same ring
        aromatic_rings = {frozenset(e[1]) for e in deduped if e[0] == "Aromatic"}
        final_pharmacophore = [
            e for e in deduped
            if not (e[0] == "Hydrophobe" and frozenset(e[1]) in aromatic_rings)
        ]

        return final_pharmacophore

    def _calc_rdkit(self, mol: Optional[Chem.Mol] = None):
        """
        Calculate pharmacophore features from a molecule using default RDKit feature definitions.

        :param mol: Optional[Chem.Mol]
            Input molecule in ROMol format. Must contain at least one conformer.

        :return: list
            List of ``[family, atom_indices, x, y, z]`` entries.
        """
        if mol is None:
            raise ValueError("mol cannot be None.")
        if mol.GetNumConformers() == 0:
            raise ValueError(
                "Molecule has no conformer; embed 3D coordinates first (e.g. AllChem.EmbedMolecule)."
            )

        features = feature_factory.GetFeaturesForMol(mol)

        pharmacophore = []
        for feature in features:
            fam = feature.GetFamily()
            pos = feature.GetPos()
            atom_indices = feature.GetAtomIds()
            pharmacophore.append([fam, atom_indices, pos[0], pos[1], pos[2]])

        return pharmacophore


# Support function to fix bond order of molecule
def _write_single_features_pml(
    feature_list: list,
    mol_prefix: str,
    savepath: str,
    type: str = "sphere",
    sphere_size: float = 0.7,
    transparency: float = 0.2,
    color: Optional[dict] = None,
    verbose: bool = True,
) -> None:
    """Write a PyMOL ``.pml`` script for one molecule's pharmacophore features."""
    sphere_size, transparency = _validate_pml_render_params(sphere_size, transparency)
    resolved_colors = resolve_color_palette(FEATURE_COLORS, color)
    with open(savepath, "w") as f:
        if verbose:
            print(f"Number of features: {len(feature_list)}")
        f.write("# Drag-and-drop PyMOL script generated by pharmacophore-toolkit (Pharmacophore)\n")
        f.write("set auto_zoom, off\n\n")

        for feat in feature_list:
            fam = str(feat[0])
            if fam not in resolved_colors:
                resolved_colors[fam] = (0.5, 0.5, 0.5)

        used_color_names_lower: set[str] = set()
        family_color_name: dict[str, str] = {}
        for fam, rgb in resolved_colors.items():
            safe_fam = sanitize_pymol_name(fam, fallback="Feature")
            base_cname = f"{mol_prefix}_{safe_fam.lower()}_color"
            cname = base_cname
            suffix = 2
            while cname.lower() in used_color_names_lower:
                cname = f"{base_cname}_{suffix}"
                suffix += 1
            used_color_names_lower.add(cname.lower())
            family_color_name[fam] = cname
            f.write(f"set_color {cname}, [{rgb[0]:.4f}, {rgb[1]:.4f}, {rgb[2]:.4f}]\n")

        used_obj_prefixes_lower: set[str] = set()
        family_obj_prefix: dict[str, str] = {}
        for feat in feature_list:
            fam = str(feat[0])
            if fam in family_obj_prefix:
                continue
            safe_fam = sanitize_pymol_name(fam, fallback="Feature")
            base_prefix = f"{mol_prefix}_{safe_fam}"
            prefix = base_prefix
            suffix = 2
            while prefix.lower() in used_obj_prefixes_lower:
                prefix = f"{base_prefix}_{suffix}"
                suffix += 1
            used_obj_prefixes_lower.add(prefix.lower())
            family_obj_prefix[fam] = prefix

        feature_counts: dict[str, int] = {}
        wedges = coincident_feature_wedges(feature_list)

        family_single_objects: dict[str, list[str]] = {}
        used_obj_names_lower: set[str] = set()
        group_members: list[str] = []
        split_specs = []

        for feat, (_, group_size, phi0, phi1) in zip(feature_list, wedges):
            feature = str(feat[0])
            feature_counts[feature] = feature_counts.get(feature, 0) + 1
            count = feature_counts[feature]
            pos_x, pos_y, pos_z = feat[2], feat[3], feat[4]
            obj_name = f"{family_obj_prefix[feature]}_{count}"
            while obj_name.lower() in used_obj_names_lower:
                count += 1
                feature_counts[feature] = count
                obj_name = f"{family_obj_prefix[feature]}_{count}"
            used_obj_names_lower.add(obj_name.lower())
            group_members.append(obj_name)
            if group_size == 1:
                f.write(f"pseudoatom {obj_name}, pos=[{pos_x}, {pos_y}, {pos_z}]\n")
                family_single_objects.setdefault(feature, []).append(obj_name)
            else:
                rgb = resolved_colors.get(feature, (0.5, 0.5, 0.5))
                split_specs.append((obj_name, float(pos_x), float(pos_y), float(pos_z), rgb, phi0, phi1))

        f.write("\n")
        for feature, objs in family_single_objects.items():
            cname = family_color_name[feature]
            sel = objs[0] if len(objs) == 1 else " or ".join(objs)
            if type == "sphere":
                f.write(f"show spheres, {sel}\n")
                f.write(f"color {cname}, {sel}\n")
                f.write(f"set sphere_scale, {sphere_size}, {sel}\n\n")
            elif type == "surface":
                f.write(f"show surface, {sel}\n")
                f.write(f"color {cname}, {sel}\n")
                f.write(f"set transparency, {transparency}, {sel}\n\n")

        if split_specs:
            f.write(
                format_pymol_split_spheres_block(
                    split_specs,
                    sphere_scale=(sphere_size if type == "sphere" else None),
                    transparency=(0.0 if type == "sphere" else transparency),
                )
            )

        if group_members:
            f.write(f"group {mol_prefix}_pharmacophore, {' '.join(group_members)}\n")
        f.write("set auto_zoom, on\n")

    if verbose:
        print(f"Feature visualization script written to {savepath}.")


def fix_bond_order(
    mol: Chem.Mol,
    template_smi: str,
    savepath: Optional[Union[str, os.PathLike]] = None,
) -> Chem.Mol:
    """
    Fix bond orders for a molecule using a template SMILES string while preserving 3D coordinates.

    :param mol: Chem.Mol
        Molecule to fix. Must be an RDKit ``Chem.Mol`` object.
    :param template_smi: str
        Template SMILES string for the molecule to fix. A canonical SMILES string is recommended.
    :param savepath: Optional[Union[str, os.PathLike]]
        Optional save path for the fixed molecule in SDF format. When ``None``, no file is written.

    :return: Chem.Mol
        Molecule with explicit hydrogens removed and bond orders assigned from the template,
        preserving atom order, properties, and existing conformers.
    """
    if mol is None:
        raise ValueError("mol cannot be None.")

    if not isinstance(template_smi, str) or not template_smi.strip():
        raise ValueError(f"Invalid template SMILES: {template_smi!r}")

    template = Chem.MolFromSmiles(template_smi)
    if template is None or template.GetNumAtoms() == 0:
        raise ValueError(f"Invalid template SMILES: {template_smi!r}")

    mol_prep = Chem.RemoveHs(mol)
    fixed_mol = AllChem.AssignBondOrdersFromTemplate(template, mol_prep)

    if savepath is not None:
        Chem.MolToMolFile(fixed_mol, str(savepath))

    return fixed_mol


def find_matches(mol: Optional[Chem.Mol] = None, patterns: Optional[list[Chem.Mol]] = None, verbose: bool = True):
    """
    Match SMARTS query patterns against a molecule and compute match centroid coordinates.

    :param mol: Optional[Chem.Mol]
        Query molecule in ROMol format. Must contain at least one conformer.
    :param patterns: Optional[list[Chem.Mol]]
        A list of compiled SMARTS query molecules to match against ``mol``.
    :param verbose: bool
        When ``True``, print a message for any pattern with zero matches.

    :return: list
        List of ``[atom_indices, (x, y, z)]`` entries across all patterns.
    """
    if mol is None:
        raise ValueError("mol cannot be None.")
    if patterns is None:
        raise ValueError("patterns cannot be None.")
    if mol.GetNumConformers() == 0:
        raise ValueError(
            "Molecule has no conformer; embed 3D coordinates first (e.g. AllChem.EmbedMolecule)."
        )

    for idx, pattern in enumerate(patterns):
        if pattern is None:
            raise ValueError(f"Pattern at index {idx} cannot be None.")

    matches = []
    for pattern in patterns:
        matched = mol.GetSubstructMatches(pattern)
        for m in matched:
            centroid = _compute_match_centroid(mol, m)
            matches.append([m, centroid])
        if verbose and not matched:
            print(f"No Matches to {Chem.MolToSmarts(pattern)}!")

    return matches


def _compute_match_centroid(mol, matched_pattern):
    """
    Support function to calculate centroid of matches between query molecule and features.

    :param mol: Chem.Mol
        Query molecule with at least one conformer.
    :param matched_pattern: Sequence[int]
        Matched atom indices in ``mol``.
    :return: tuple[float, float, float]
        3D centroid coordinates ``(x, y, z)``.
    """
    conf = mol.GetConformer()
    positions = [conf.GetAtomPosition(i) for i in matched_pattern]
    center = np.mean(positions, axis=0)
    # convert result to float
    center = center.tolist()
    return tuple(center)


if __name__ == "__main__":
    import doctest

    doctest.testmod()
