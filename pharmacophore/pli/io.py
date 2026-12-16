"""
Receptor/ligand I/O, heavy-atom mapping, pocket extraction, and shared label/color-key helpers
for :mod:`pharmacophore.pli`.
"""

from collections.abc import Iterable
import itertools
import math
import os
from typing import Optional, Union

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase

from pharmacophore.constants import (
    AMINO_ACID_ALIASES,
    METAL_RESIDUES,
    PROTEIN_AROMATIC_RESIDUES,
    PROTEIN_AROMATIC_RING_ATOMS,
    STANDARD_AMINO_ACIDS,
    WATER_RESIDUES,
)
from pharmacophore._utils import strip_hs_with_index_map


def _residue_key(res_entry: dict) -> tuple[str, int, str, str]:
    """Return a unique hashable key for a pocket residue entry."""
    return (
        res_entry["chain"],
        res_entry["residue_number"],
        res_entry["insertion_code"],
        res_entry["pdb_residue_name"],
    )


def _ring_normal(coords: np.ndarray) -> np.ndarray:
    """Compute a unit normal vector for a planar ring via SVD."""
    centered = coords - coords.mean(axis=0)
    _, _, vh = np.linalg.svd(centered)
    normal = vh[-1]
    norm = float(np.linalg.norm(normal))
    return normal / norm if norm > 1e-12 else np.array([0.0, 0.0, 1.0])


def _resolve_show_chain(show_chain: Union[bool, str], chains: Iterable[Optional[str]]) -> bool:
    """Validate ``show_chain`` (strict bool or ``'auto'``) and resolve whether to include chain IDs."""
    if not (isinstance(show_chain, bool) or show_chain == "auto"):
        raise ValueError(f"Invalid show_chain={show_chain!r}. Expected True, False, or 'auto'.")
    if show_chain == "auto":
        distinct_chains = {str(ch or "").strip() for ch in chains}
        return len(distinct_chains) > 1
    return show_chain


def _interaction_color_key(itype: str, split_hbonds: bool) -> str:
    """Resolve the palette key for an interaction type, collapsing H-bond directions unless ``split_hbonds`` is True."""
    if itype in ("HBond_Donor", "HBond_Acceptor"):
        return itype if split_hbonds else "HBond"
    return itype


def _load_protein(protein_pdb: str, add_hs: bool = False) -> Chem.Mol:
    """
    Load a receptor ``.pdb`` structure with RDKit while preserving existing hydrogens and handling minor valence quirks.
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
    Create a heavy-atom-only copy of ``mol`` (removing explicit and isotopic hydrogens) and return
    bidirectional atom index maps ``(mol_no_h, full_to_heavy_idx, heavy_to_full_idx)``.
    """
    return strip_hs_with_index_map(mol, remove_isotopes=True)


def _format_poseview_label(
    residue_name: str,
    residue_number: int,
    chain: str,
    include_chain: bool = True,
    ins_code: str = "",
) -> str:
    """Format a 2D/3D interaction residue label such as ``'Phe97A'`` or ``'HOH12A'``."""
    ch = chain if (include_chain and chain) else ""
    ins = str(ins_code or "").strip()
    canon = AMINO_ACID_ALIASES.get(residue_name.upper(), residue_name.upper())
    if canon in STANDARD_AMINO_ACIDS:
        return f"{canon.capitalize()}{residue_number}{ins}{ch}"
    return f"{residue_name.upper()}{residue_number}{ins}{ch}"


def _index_receptor_residues(
    protein: Chem.Mol,
    protein_pdb: str,
    *,
    keep_waters: bool,
    keep_metals: bool,
) -> dict:
    """
    Parse and cache receptor residue metadata, heavy-atom 3D coordinates, and precomputed aromatic rings
    once per receptor structure.
    """
    prot_positions = protein.GetConformer().GetPositions()
    residue_atoms: dict[tuple[str, int, str, str], dict] = {}
    kept_heavy_atom_indices: list[int] = []
    kept_heavy_res_keys: list[tuple[str, int, str, str]] = []

    for atom in protein.GetAtoms():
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
        is_amino_acid = (raw_res_name in STANDARD_AMINO_ACIDS) or (
            not is_het and not is_water and not is_metal
        )

        if is_water:
            if not keep_waters:
                continue
        elif is_metal:
            if not keep_metals:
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
            f"No valid receptor heavy atoms found in {protein_pdb} after filtering."
        )

    # Precompute receptor aromatic rings (indices, centroid, unit normal) once per receptor
    heavy_idx_to_res_key = dict(zip(kept_heavy_atom_indices, kept_heavy_res_keys))
    aromatic_rings: dict[
        tuple[str, int, str, str], list[tuple[tuple[int, ...], np.ndarray, np.ndarray]]
    ] = {}
    seen_rings: dict[tuple[str, int, str, str], set[frozenset[int]]] = {}

    for ring in protein.GetRingInfo().AtomRings():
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
            protein.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip().upper(): i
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
    receptor_index: dict,
    lig_no_h: Chem.Mol,
    pocket_cutoff: float,
    *,
    validate_alignment: bool = True,
) -> list[dict]:
    """
    Validate 3D coordinate alignment against a heavy-atom ligand and collect all cached receptor residues
    within ``pocket_cutoff`` Å.
    """
    lig_heavy_coords = lig_no_h.GetConformer().GetPositions()
    if len(lig_heavy_coords) == 0:
        raise ValueError("Ligand contains no heavy atoms.")

    prot_heavy_coords = receptor_index["prot_heavy_coords"]
    kept_res_keys = receptor_index["kept_heavy_res_keys"]
    cutoff = float(pocket_cutoff)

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
            _chunked_min_sq_dists(prot_heavy_coords[cand_indices], lig_heavy_coords)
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
        all_min_d2 = _chunked_min_sq_dists(prot_heavy_coords, lig_heavy_coords)
        overall_min_dist = float(math.sqrt(float(all_min_d2.min())))
        raise ValueError(
            f"No receptor atoms found within {cutoff:.1f} Å of the ligand "
            f"(closest heavy-atom distance: {overall_min_dist:.2f} Å). Ensure the protein .pdb "
            f"and ligand .sdf share the same 3D binding-site coordinate frame."
        )

    residue_atoms = receptor_index["residue_atoms"]
    pocket_list = []
    for res_key in sorted(res_min_dist.keys(), key=lambda k: (k[0], k[1], k[2], k[3])):
        entry = dict(residue_atoms[res_key])
        entry["min_distance"] = round(res_min_dist[res_key], 3)
        pocket_list.append(entry)

    return pocket_list


def _collect_pocket_residues(
    ligand_entries: list[dict],
    *,
    mol_idx: Optional[int] = None,
    include_waters: bool = True,
) -> list[dict]:
    """Return shallow-copied pocket residue dicts for one ligand or the deduplicated union across all ligands."""
    if mol_idx is not None:
        entry = ligand_entries[mol_idx]
        return [
            dict(r)
            for r in entry["pocket_residues"]
            if include_waters or not r["is_water"]
        ]

    unique: dict[tuple[str, int, str, str], dict] = {}
    for entry in ligand_entries:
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


def _build_pocket_summary_df(pocket_residues: list[dict]) -> pd.DataFrame:
    """Assemble the tabular summary DataFrame returned by :meth:`PLI.pocket_summary`."""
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
        for r in pocket_residues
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
