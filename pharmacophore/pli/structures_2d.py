"""
2D chemical residue-fragment diagram layout, relaxation, and rendering (``style='structures'``)
for :mod:`pharmacophore.pli`.
"""

import math
from typing import Optional, Union

from matplotlib.lines import Line2D
import matplotlib.patches as patches
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point3D

from pharmacophore.constants import (
    AMINO_ACID_ALIASES,
    METAL_RESIDUES,
    PLI_COLORS,
    WATER_RESIDUES,
)
from pharmacophore._utils import resolve_color_palette
from pharmacophore.pli.io import _format_poseview_label, _interaction_color_key
from pharmacophore.pli.render_2d import (
    _atom_glyph_radius_px,
    _build_hydrophobic_splines_and_labels,
    _clip_segment_for_glyphs,
    _compute_rdkit_render_scale,
    _count_segment_intersections_batch,
    _create_white_pli_canvas,
    _draw_arrow,
    _draw_hydrophobic_patches,
    _expand_bounds_for_hydro_labels,
    _finalize_matplotlib_figure,
    _pad_bounds_to_aspect,
    _point_to_single_seg_dist,
    _render_rdkit_cairo,
    _resolve_pli_axes_box,
    _segments_intersect_2d,
)

_AROMATIC_2D_SPECS: dict[str, tuple[str, tuple[int, ...]]] = {
    "PHE": ("[*]c1ccccc1", (1, 2, 3, 4, 5, 6)),
    "TYR": ("[*]c1ccc(O)cc1", (1, 2, 3, 4, 6, 7)),
    "HIS": ("[*]c1c[nH]cn1", (1, 2, 3, 4, 5)),
    "TRP": ("[*]c1c[nH]c2ccccc12", (4, 5, 6, 7, 8, 9)),
}

# (smiles, default_contact_idx, aux_contacts) keyed by (canonical_res, donor_variant)
_SIDECHAIN_2D_SPECS: dict[tuple[str, bool], tuple[str, int, dict[str, int]]] = {
    ("LYS", True): ("[*]C[NH2+][H]", 3, {"NZ": 3}),
    ("LYS", False): ("[*]C[NH3+]", 2, {"NZ": 2}),
    ("ARG", True): ("[*]NC(=[NH2+])N[H]", 5, {"NE": 1, "CZ": 2, "NH1": 3, "NH2": 5}),
    ("ARG", False): ("[*]NC(=[NH2+])N", 3, {"NE": 1, "CZ": 2, "NH1": 3, "NH2": 4}),
    ("ASP", True): ("[*]C(=O)O[H]", 4, {"OD1": 2, "OD2": 4}),
    ("ASP", False): ("[*]C(=O)[O-]", 2, {"OD1": 2, "OD2": 3}),
    ("GLU", True): ("[*]C(=O)O[H]", 4, {"OE1": 2, "OE2": 4}),
    ("GLU", False): ("[*]C(=O)[O-]", 2, {"OE1": 2, "OE2": 3}),
    ("ASN", True): ("[*]C(=O)N([H])[H]", 4, {"OD1": 2, "ND2": 4}),
    ("ASN", False): ("[*]C(=O)N", 2, {"OD1": 2, "ND2": 3}),
    ("GLN", True): ("[*]C(=O)N([H])[H]", 4, {"OE1": 2, "NE2": 4}),
    ("GLN", False): ("[*]C(=O)N", 2, {"OE1": 2, "NE2": 3}),
    ("SER", True): ("[*]CO[H]", 3, {"OG": 3}),
    ("SER", False): ("[*]CO", 2, {"OG": 2}),
    ("THR", True): ("[*]CO[H]", 3, {"OG1": 3}),
    ("THR", False): ("[*]CO", 2, {"OG1": 2}),
    ("CYS", True): ("[*]CS[H]", 3, {"SG": 3}),
    ("CYS", False): ("[*]CS", 2, {"SG": 2}),
    ("MET", True): ("[*]CSC", 2, {"SD": 2}),
    ("MET", False): ("[*]CSC", 2, {"SD": 2}),
    ("TYR", True): ("[*]c1ccc(O[H])cc1", 6, {"OH": 6}),
    ("TYR", False): ("[*]c1ccc(O)cc1", 5, {"OH": 5}),
    ("HIS", True): ("[*]c1c[n]([H])cn1", 4, {"NE2": 4, "ND1": 6}),
    ("HIS", False): ("[*]c1c[nH]cn1", 5, {"NE2": 3, "ND1": 5}),
    ("TRP", True): ("[*]c1c[n]([H])c2ccccc12", 4, {"NE1": 4}),
    ("TRP", False): ("[*]c1c[nH]c2ccccc12", 3, {"NE1": 3}),
}


def _build_residue_2d_template(
    residue_name: str,
    res_label: str,
    is_backbone: bool,
    interaction_type: str,
    protein_atom_name: str,
    target_bond_len: float,
) -> dict:
    """Build a 2D RDKit mini-structure template representing an interacting amino acid residue, water, or metal."""
    canon = AMINO_ACID_ALIASES.get(residue_name.upper(), residue_name.upper())
    pname = str(protein_atom_name or "").strip().upper()
    is_prot_donor = interaction_type == "HBond_Acceptor"
    is_arom = interaction_type == "Pi_Stacking" or (
        interaction_type == "Cation_Pi" and pname == "RING"
    )

    contact_idx: Optional[int] = None
    stub_idx: Optional[int] = None
    ring_indices: Optional[tuple[int, ...]] = None
    label_map: dict[int, str] = {}
    wedge_bond: Optional[tuple[int, int]] = None
    aux_contacts: dict[str, int] = {}

    if canon in WATER_RESIDUES:
        smi, contact_idx = ("[H]O[H]", 0) if is_prot_donor else ("O", 0)
    elif canon in METAL_RESIDUES:
        smi, contact_idx, stub_idx = "[*]", 0, 0
        label_map = {0: res_label}
    elif is_backbone:
        label_map = {0: "R", 4: res_label, 6: "R"}
        stub_idx = 4
        wedge_bond = (3, 4)
        if is_prot_donor:
            smi, contact_idx = "[*]C(=O)[CH]([*])N([*])[H]", 7
            aux_contacts = {"N": 7, "O": 2}
        else:
            smi = "[*]C(=O)[CH]([*])N[*]"
            contact_idx = 5 if pname == "N" else 2
            aux_contacts = {"O": 2, "N": 5}
    elif is_arom:
        smi, ring_indices = _AROMATIC_2D_SPECS.get(canon, _AROMATIC_2D_SPECS["PHE"])
        stub_idx = 0
        label_map = {0: res_label}
    else:
        stub_idx = 0
        if is_prot_donor and canon == "ARG" and pname == "NH1":
            smi, contact_idx = "[*]NC(=[NH+][H])N", 4
            aux_contacts = {"NE": 1, "CZ": 2, "NH1": 4, "NH2": 5}
        elif is_prot_donor and canon == "ARG" and pname == "NE":
            smi, contact_idx = "[*]N([H])C(=[NH2+])N", 2
            aux_contacts = {"NE": 2, "CZ": 3, "NH1": 4, "NH2": 5}
        elif is_prot_donor and canon == "HIS" and pname == "ND1":
            smi, contact_idx = "[*]c1cnc[n]1[H]", 6
            aux_contacts = {"NE2": 3, "ND1": 6}
        elif canon == "HIS" and interaction_type == "Ionic":
            smi, contact_idx = "[*]c1c[nH+]c[nH]1", 3
            aux_contacts = {"NE2": 3, "ND1": 5}
        else:
            spec = _SIDECHAIN_2D_SPECS.get((canon, is_prot_donor))
            if spec is not None:
                smi, contact_idx, aux_spec = spec
                aux_contacts = dict(aux_spec)
                if is_prot_donor and canon == "ASP" and pname == "OD1":
                    aux_contacts = {"OD1": 4, "OD2": 2}
                elif is_prot_donor and canon == "GLU" and pname == "OE1":
                    aux_contacts = {"OE1": 4, "OE2": 2}
                elif canon in ("ASP", "GLU") and not is_prot_donor and interaction_type == "Ionic":
                    contact_idx = 3
            else:
                smi, contact_idx = "[*]C", 1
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
    return idx


def _rotate_translate_2d(
    base_pts: np.ndarray,
    origin: np.ndarray,
    src_vec: np.ndarray,
    dst_dir: np.ndarray,
    flip_y: bool,
) -> np.ndarray:
    """Rotate and optionally reflect 2D coordinates around origin so ``src_vec`` aligns with ``dst_dir``."""
    sn = float(np.linalg.norm(src_vec))
    dn = float(np.linalg.norm(dst_dir))
    if sn < 1e-8 or dn < 1e-8:
        return (base_pts - origin).copy()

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


def _atom_outward_vec(mol: Chem.Mol, base: np.ndarray, idx: int) -> np.ndarray:
    """Return the averaged outward unit vector at ``idx`` away from its bonded neighbors."""
    atom = mol.GetAtomWithIdx(idx)
    nbrs = [nb.GetIdx() for nb in atom.GetNeighbors()]
    if atom.GetAtomicNum() != 1:
        # Exclude explicit Hs so heavy-atom outward bisectors align cleanly on donor/ring templates.
        nbrs = [nb for nb in nbrs if mol.GetAtomWithIdx(nb).GetAtomicNum() != 1] or nbrs
    vec = np.zeros(2, dtype=float)
    for nb_idx in nbrs:
        diff = base[idx] - base[nb_idx]
        nrm = float(np.linalg.norm(diff))
        if nrm > 1e-8:
            vec += diff / nrm
    return vec


def _collapse_same_site_contacts(mol: Chem.Mol, contact_idxs: tuple[int, ...]) -> tuple[int, ...]:
    """Drop any heavy atom whose bonded explicit H is already in ``contact_idxs``."""
    h_parents = {
        nb.GetIdx()
        for ci in contact_idxs
        if mol.GetAtomWithIdx(ci).GetAtomicNum() == 1
        for nb in mol.GetAtomWithIdx(ci).GetNeighbors()
    }
    return tuple(ci for ci in contact_idxs if ci not in h_parents) or contact_idxs


def _orient_fragment_coords(
    tpl: dict,
    anchor_xy: np.ndarray,
    theta: float,
    dist: float,
    lig_pts: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Place a 2D residue template at ``(theta, dist)`` around ``anchor_xy``, rotating its resolved
    contact atom(s) toward the ligand and choosing the lateral reflection that maximizes non-contact
    and residue-label clearance while preventing self-crossed multi-contact connectors.
    """
    u = np.array([np.cos(theta), np.sin(theta)], dtype=float)
    w = -u
    q = anchor_xy + dist * u
    base = tpl["base_coords"]
    mol = tpl["mol"]
    stub_idx = tpl.get("stub_idx")

    if len(base) == 1:
        return np.tile(q, (1, 1)), q

    def _pick_best_flip(
        origin: np.ndarray,
        v_cur: np.ndarray,
        dst_dir: np.ndarray,
        eval_idxs: list[int],
        *,
        clr_weight: float = 1.0,
        stub_weight: float = 0.0,
        targets: Optional[list[tuple[int, np.ndarray]]] = None,
    ) -> np.ndarray:
        best_pts = None
        best_score = -1e18
        for flip in (False, True):
            cand = _rotate_translate_2d(base, origin, v_cur, dst_dir, flip_y=flip) + q
            clr = min(
                float(np.linalg.norm(lig_pts - cand[i], axis=1).min())
                for i in eval_idxs
            )
            score = clr_weight * clr
            if stub_weight > 0.0 and stub_idx is not None:
                score += stub_weight * float(np.linalg.norm(lig_pts - cand[stub_idx], axis=1).min())
            if targets:
                score -= float(np.mean([np.linalg.norm(cand[ci] - t_xy) for ci, t_xy in targets]))
                for i_t in range(len(targets)):
                    ci1, t1 = targets[i_t]
                    for j_t in range(i_t + 1, len(targets)):
                        ci2, t2 = targets[j_t]
                        if ci1 != ci2 and _segments_intersect_2d(cand[ci1], t1, cand[ci2], t2):
                            score -= 10.0
            if score > best_score:
                best_score = score
                best_pts = cand
        return best_pts

    if tpl["ring_indices"] is not None:
        c0 = base[list(tpl["ring_indices"])].mean(axis=0)
        v_cur = base[stub_idx] - c0
        return _pick_best_flip(c0, v_cur, u, list(range(len(base)))), q

    resolved = tpl.get("resolved_contacts")
    raw_c = tuple(resolved) if resolved else (int(tpl["contact_idx"]),)
    c_idxs = _collapse_same_site_contacts(mol, raw_c)
    c_set = set(c_idxs)
    non_contact = [i for i in range(len(base)) if i not in c_set]
    eval_idxs = non_contact if non_contact else list(range(len(base)))

    if len(c_idxs) > 1:
        origin = base[list(c_idxs)].mean(axis=0)
        v_cur = np.zeros(2, dtype=float)
        for ci in c_idxs:
            av = _atom_outward_vec(mol, base, ci)
            an = float(np.linalg.norm(av))
            if an > 1e-8:
                v_cur += av / an
        if float(np.linalg.norm(v_cur)) < 1e-5:
            if stub_idx is not None and stub_idx not in c_set:
                v_cur = origin - base[stub_idx]
            else:
                back_pt = base[non_contact].mean(axis=0) if non_contact else base[0]
                v_cur = origin - back_pt
        targets = tpl.get("contact_targets") or []
        use_targets = (
            targets
            if len(targets) >= 2
            and any(float(np.linalg.norm(targets[0][1] - t_xy)) > 1e-4 for _, t_xy in targets[1:])
            else None
        )
        return (
            _pick_best_flip(
                origin,
                v_cur,
                w,
                eval_idxs,
                clr_weight=0.5,
                stub_weight=0.20 if stub_idx not in c_set else 0.0,
                targets=use_targets,
            ),
            q,
        )

    c_idx = c_idxs[0]
    origin = base[c_idx]
    v_cur = _atom_outward_vec(mol, base, c_idx)
    if float(np.linalg.norm(v_cur)) < 1e-5:
        if stub_idx is not None and stub_idx != c_idx:
            v_cur = base[c_idx] - base[stub_idx]
        else:
            v_cur = base[c_idx] - base.mean(axis=0)

    return (
        _pick_best_flip(
            origin,
            v_cur,
            w,
            eval_idxs,
            stub_weight=0.25 if stub_idx != c_idx else 0.0,
        ),
        q,
    )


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
            spec["tpl"], spec["anchor_xy"], spec["theta"], spec["d"], lig_pts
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
                    frag_specs[i]["tpl"], anchors[i], tj, di, lig_pts
                )
                new_pts_j, new_q_j = _orient_fragment_coords(
                    frag_specs[j]["tpl"], anchors[j], ti, dj, lig_pts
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
                        spec["tpl"], anchors[k], cand_th, cand_d, lig_pts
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


def _layout_poseview_scene(
    pli,
    *,
    include_chain: bool = True,
    black_and_white: bool = False,
    records: Optional[list[dict]] = None,
    target_figsize: Optional[tuple[float, float]] = None,
    target_dpi: Optional[Union[int, float]] = None,
    render_scale: Optional[float] = None,
) -> dict:
    """
    Build a crossing-free 2D protein-ligand interaction multi-fragment scene (ligand + surrounding 2D
    residue fragments, explicit donor hydrogens, and hydrophobic contour splines).
    """
    if pli.interactions_df is None:
        pli._detect()

    active_records = pli._interaction_records if records is None else records

    mol_2d = Chem.Mol(pli.ligand_no_h)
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
        if tpl["ring_indices"] is None:
            resolved_list = [_resolve_template_contact_idx(tpl, r) for r in recs_sorted]
            tpl["resolved_contacts"] = tuple(dict.fromkeys(resolved_list))
            tpl["contact_targets"] = [
                (ci, lig_pts[list(r["ligand_atom_indices"])].mean(axis=0))
                for ci, r in zip(resolved_list, recs_sorted)
            ]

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
        other_mask = [i for i in range(n_lig) if i not in lig_idxs]
        ref_pts = lig_pts[other_mask] if other_mask else lig_pts
        best_score = -1e18
        best_theta = theta_0
        for th in thetas:
            u = np.array([np.cos(th), np.sin(th)], dtype=float)
            probe1 = anchor_xy + 1.8 * l_bond * u
            probe2 = anchor_xy + d_0 * u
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
                "tpl": tpl,
                "primary_xy": primary_xy,
                "anchor_xy": anchor_xy,
                "theta_init": best_theta,
                "theta_pref": best_theta if lig_is_ring else theta_0,
                "theta": best_theta,
                "d_0": d_0,
                "d": d_0,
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
        )
        resolved = spec["tpl"].get("resolved_contacts")
        orient_c = _collapse_same_site_contacts(spec["tpl"]["mol"], resolved) if resolved else ()
        if len(spec["records"]) > 1 and len(orient_c) == 1:
            c_idx = orient_c[0]
            atom_c = spec["tpl"]["mol"].GetAtomWithIdx(c_idx)
            if atom_c.GetAtomicNum() == 1:
                nbrs = [nb.GetIdx() for nb in atom_c.GetNeighbors()]
                if len(nbrs) == 1:
                    h_idx = nbrs[0]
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

    for spec in frag_specs:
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

                if spec["tpl"]["ring_indices"] is None:
                    prot_target = spec["coords_2d"][_resolve_template_contact_idx(spec["tpl"], rec)]
                else:
                    prot_target = spec["prot_anchor_2d"]
                out_vec = prot_target - lig_pts[lig_a]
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


def _draw_structures_diagram(
    pli,
    *,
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
    figsize: tuple[float, float],
):
    """Render the 2D chemical residue-fragment interaction diagram (``style='structures'``)."""
    palette = resolve_color_palette(PLI_COLORS, color)
    ax_pos, ax_w_in, ax_h_in = _resolve_pli_axes_box(figsize)
    target_aspect = ax_w_in / ax_h_in

    scene = pli._layout_poseview_scene(
        include_chain=include_chain,
        black_and_white=black_and_white,
        records=draw_records,
        target_figsize=figsize,
        target_dpi=dpi,
    )

    w, h = scene["canvas_size"]
    bond_px = scene["bond_pixel_length"]

    fig, ax = _create_white_pli_canvas(
        figsize, dpi, ax_pos, scene["image"], (w, h), image_zorder=1
    )

    x_min, x_max = 0.0, float(w)
    y_min, y_max = 0.0, float(h)
    present_types: set[str] = set()

    for conn in scene["connectors"]:
        itype = conn["interaction_type"]
        color_key = _interaction_color_key(itype, split_hbonds)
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
            _draw_arrow(ax, start, end, line_color, bond_px)
        elif itype == "Metal":
            start, end = (s0, s1) if conn.get("prot_is_metal", True) else (s1, s0)
            _draw_arrow(ax, start, end, line_color, bond_px)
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

    hydro_patches = scene["hydrophobic_patches"]
    if hydro_patches:
        present_types.add("Hydrophobic")
        hydro_color = palette.get("Hydrophobic", PLI_COLORS["Hydrophobic"])
        x_min, x_max, y_min, y_max = _draw_hydrophobic_patches(
            ax,
            hydro_patches,
            hydro_color,
            arc_zorder=3.0,
            bounds=(x_min, x_max, y_min, y_max),
            arc_pad=12.0,
        )
        x_min, x_max, y_min, y_max = _expand_bounds_for_hydro_labels(
            x_min, x_max, y_min, y_max, hydro_patches, ax_w_in, target_aspect, pad_to_aspect=False
        )

    x_min, x_max, y_min, y_max = _expand_bounds_for_hydro_labels(
        x_min, x_max, y_min, y_max, hydro_patches, ax_w_in, target_aspect, pad_to_aspect=True
    )

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_max, y_min)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    if legend and present_types:
        _draw_pli_legend(ax, present_types, palette)

    return _finalize_matplotlib_figure(
        fig, savefig=savefig, dpi=dpi, show=show, tight_bbox=False
    )
