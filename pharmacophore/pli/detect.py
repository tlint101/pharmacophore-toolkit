"""
3D chemical typing, geometric criteria, unified contact detection scanners, and pharmacophore
conversion helpers for :mod:`pharmacophore.pli`.
"""

import math
from typing import Optional, Union

import numpy as np
from rdkit import Chem

from pharmacophore.constants import (
    BACKBONE_ATOMS,
    DEFAULT_HBOND_ACCEPTOR_ANGLE,
    DEFAULT_HBOND_H_DIST,
    DEFAULT_HBOND_HEAVY_ANGLE,
    DEFAULT_PLI_CUTOFFS,
    HYDROPHOBIC_RESIDUES,
    METAL_ATOMIC_NUMS,
    METAL_RESIDUES,
    PROTEIN_AROMATIC_RESIDUES,
    PROTEIN_NEG_ATOMS,
    PROTEIN_POS_ATOMS,
    WATER_RESIDUES,
)
from pharmacophore._utils import is_hbond_acceptor_nitrogen
from pharmacophore.pli.io import _residue_key, _ring_normal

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
    """Partition a subset of ligand atom indices into covalently connected components."""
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


def _protein_hbond_role(
    canonical_res: str,
    pdb_res: str,
    atom_name: str,
    atom: Chem.Atom,
) -> tuple[bool, bool, bool]:
    """Return ``(can_donate, can_accept, is_backbone)`` for a protein N/O/S atom."""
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


def _classify_ligand_features(
    lig_full: Chem.Mol,
    lig_no_h: Chem.Mol,
    heavy_to_full: dict[int, int],
) -> dict:
    """
    Identify donors, acceptors, halogen donors, metal centers/acceptors, ionizable groups, aromatic
    rings, and hydrophobic atoms on a ligand.
    """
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


def _extract_protein_aromatic_rings(
    receptor_index: dict,
    res_entry: dict,
) -> list[tuple[tuple[int, ...], np.ndarray, np.ndarray]]:
    """Return cached ``(atom_indices, centroid, unit_normal)`` tuples for aromatic sidechain rings."""
    return list(receptor_index["aromatic_rings"].get(_residue_key(res_entry), ()))


def _collect_protein_hbond_xbond_atoms(
    protein: Chem.Mol,
    ctx: _ScanContext,
    *,
    need_prot_halogens: bool,
) -> tuple[list[tuple], list[tuple], list[tuple]]:
    """Collect protein H-bond donors/acceptors and optional halogen donors in one pocket scan."""
    prot_donors: list[tuple] = []
    prot_acceptors: list[tuple] = []
    prot_halogens: list[tuple] = []
    for res in ctx.pocket_residues:
        res_key = _residue_key(res)
        for p_idx in res["heavy_atom_indices"]:
            p_atom = protein.GetAtomWithIdx(p_idx)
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
    ctx: _ScanContext,
    prot_donors: list[tuple],
    prot_acceptors: list[tuple],
) -> tuple[list[dict], set[tuple[tuple, int, int]]]:
    """Scan hydrogen bonds and collect exact ``(res_key, p_idx, lig_h_idx)`` pairs for clash exemption."""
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
    ctx: _ScanContext,
    prot_acceptors: list[tuple],
    prot_halogens: list[tuple],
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


def _scan_ionic(protein: Chem.Mol, ctx: _ScanContext) -> list[dict]:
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
            atom_name = protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo().GetName().strip().upper()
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


def _scan_metal(
    protein: Chem.Mol,
    ctx: _ScanContext,
) -> tuple[list[dict], set[tuple[tuple, int, int]]]:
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
                atom_name = protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo().GetName().strip().upper()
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
                p_atom = protein.GetAtomWithIdx(p_idx)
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


def _scan_aromatic(
    protein: Chem.Mol,
    receptor_index: dict,
    ctx: _ScanContext,
) -> list[dict]:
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
            for _, p_cent, p_norm in _extract_protein_aromatic_rings(receptor_index, res):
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
                atom_name = protein.GetAtomWithIdx(p_idx).GetPDBResidueInfo().GetName().strip().upper()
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


def _scan_hydrophobic(
    protein: Chem.Mol,
    ctx: _ScanContext,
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
            p_atom = protein.GetAtomWithIdx(p_idx)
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


def _scan_vdw(protein: Chem.Mol, ctx: _ScanContext) -> None:
    """Scan van der Waals heavy-atom contacts into interaction count hits."""
    pt = Chem.GetPeriodicTable()
    lig_rvdw = np.array([pt.GetRvdw(a.GetAtomicNum()) for a in ctx.mol_no_h.GetAtoms()], dtype=float)
    tol = ctx.cutoffs["vdw_tolerance"]
    for res in ctx.pocket_residues:
        res_key = _residue_key(res)
        for p_idx in res["heavy_atom_indices"]:
            p_atom = protein.GetAtomWithIdx(p_idx)
            p_pos = np.array(ctx.prot_conf.GetAtomPosition(p_idx), dtype=float)
            p_r = pt.GetRvdw(p_atom.GetAtomicNum())
            dists = np.linalg.norm(ctx.lig_heavy_pos - p_pos, axis=1)
            for l_idx in np.where(dists <= lig_rvdw + p_r + tol)[0]:
                ctx.hits.setdefault(("VdWContact", res_key), set()).add(int(l_idx))


def _scan_clashes(
    protein: Chem.Mol,
    ctx: _ScanContext,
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
                p_atom = protein.GetAtomWithIdx(p_idx)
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


def _detect_raw_contacts(
    protein: Chem.Mol,
    receptor_index: dict,
    entry: dict,
    lig_feats: dict,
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
        prot_conf=protein.GetConformer(),
        mol_full=entry["ligand"],
        mol_no_h=entry["ligand_no_h"],
        lig_feats=lig_feats,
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
        prot_donors, prot_acceptors, prot_halogens = _collect_protein_hbond_xbond_atoms(
            protein, ctx, need_prot_halogens="XBAcceptor" in active_types
        )
        if active_types & {"HBDonor", "HBAcceptor", "Clash"}:
            hb_rows, hbond_pairs = _scan_hbonds(ctx, prot_donors, prot_acceptors)
            _collect(hb_rows)
        if active_types & {"XBDonor", "XBAcceptor"}:
            _scan_xbonds(ctx, prot_acceptors, prot_halogens)

    if active_types & {"Cationic", "Anionic"}:
        _collect(_scan_ionic(protein, ctx))

    if active_types & {"MetalAcceptor", "MetalDonor", "Clash"}:
        metal_rows, metal_pairs = _scan_metal(protein, ctx)
        _collect(metal_rows)

    if active_types & {"PiStacking", "FaceToFace", "EdgeToFace", "CationPi", "PiCation"}:
        _collect(_scan_aromatic(protein, receptor_index, ctx))

    if "Hydrophobic" in active_types and ctx.lig_feats["hydrophobes"]:
        _collect(
            _scan_hydrophobic(
                protein, ctx, specific_contact_residues, exclude_specific_hydro=exclude_specific_hydro
            ),
            mark_specific=False,
        )

    if "VdWContact" in active_types and len(ctx.lig_heavy_pos) > 0:
        _scan_vdw(protein, ctx)

    if "Clash" in active_types and len(ctx.lig_heavy_pos) > 0:
        _collect(_scan_clashes(protein, ctx, hbond_pairs, metal_pairs), mark_specific=False)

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


def _records_to_pharmacophore(
    interaction_records: list[dict],
    entry: dict,
    lig_feats: dict,
) -> list:
    """Convert detected interaction records into pharmacophore-toolkit's standard feature list."""
    h2f = entry["heavy_to_full_idx"]
    ligand_no_h = entry["ligand_no_h"]
    pos_atoms = set(lig_feats["pos_atoms"])

    features_list: list = []
    seen: set[tuple[str, frozenset[int]]] = set()
    aromatic_atoms: set[int] = set()
    hydrophobic_atoms: set[int] = set()

    for rec in interaction_records:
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
        lig_conf = ligand_no_h.GetConformer()
        for patch in _connected_atom_patches(ligand_no_h, remaining_hydrophobes):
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

    return features_list
