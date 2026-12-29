"""
2.5D depth-sorted single- or multi-ligand binding-site stick pose renderer (``PLI.draw_pose``)
for :mod:`pharmacophore.pli`.
"""

from collections.abc import Sequence
import math
import os
from typing import Optional, Union

from matplotlib.lines import Line2D
import matplotlib.patches as patches
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem

from pharmacophore._utils import color_convert, resolve_color_palette
from pharmacophore.constants import (
    BACKBONE_ATOMS,
    DEFAULT_PLI_CUTOFFS,
    HYDROPHOBIC_RESIDUES,
    PLI_COLORS,
)
from pharmacophore.pli.export_3d import _write_pose_pml
from pharmacophore.pli.io import (
    _format_poseview_label,
    _interaction_color_key,
    _resolve_show_chain,
)
from pharmacophore.pli.render_2d import (
    DEFAULT_PLI_FIGSIZE,
    _expand_bounds_for_upper_right_legend,
    _finalize_matplotlib_figure,
    _pad_bounds_to_aspect,
    _resolve_pli_axes_box,
    _validate_dpi_and_figsize,
)

# Colorblind-friendly default carbon colors for overlaid ligands (reference ligand first).
_DEFAULT_LIGAND_COLORS: tuple[str, ...] = (
    "#ED9E33",  # warm amber-orange (reference)
    "#29999E",  # teal
    "#9466C7",  # violet
    "#E06C75",  # coral
    "#4A90D9",  # steel blue
    "#7EA64B",  # olive
    "#D97706",  # deep ochre
    "#EC4899",  # magenta-rose
)

# Standard CPK heteroatom RGB colors for 2.5D stick rendering (carbons keep ligand/residue gray).
_ELEMENT_RGB: dict[int, tuple[float, float, float]] = {
    7: color_convert("#2563EB"),   # N (blue)
    8: color_convert("#DC2626"),   # O (red)
    9: color_convert("#16A34A"),   # F (green)
    15: color_convert("#EA580C"),  # P (orange)
    16: color_convert("#EAB308"),  # S (yellow)
    17: color_convert("#16A34A"),  # Cl (green)
    34: color_convert("#D97706"),  # Se (amber-orange)
    35: color_convert("#A0522D"),  # Br (brown)
    53: color_convert("#7E22CE"),  # I (purple)
}
_RES_CARBON_SPECIFIC = color_convert("#8C99AD")
_RES_CARBON_HYDRO = color_convert("#A5AFBF")
_WATER_RGB = color_convert("#38BDF8")
_METAL_RGB = color_convert("#94A3B8")
_OUTLINE_NEAR = color_convert("#1F2933")
_OUTLINE_FAR = color_convert("#7B8794")
_WHITE = (1.0, 1.0, 1.0)

_INTERACTION_LABELS: dict[str, str] = {
    "HBond": "H-Bond",
    "HBond_Donor": "H-Bond (Lig Donor)",
    "HBond_Acceptor": "H-Bond (Lig Acceptor)",
    "Hydrophobic": "Hydrophobic",
    "Pi_Stacking": "π–π Stacking",
    "Cation_Pi": "Cation–π",
    "Ionic": "Ionic / Salt Bridge",
    "Metal": "Metal Coordination",
    "Clash": "Steric Clash",
}

_INTERACTION_STYLES: dict[str, tuple[tuple, float]] = {
    "HBond": ((0, (4.2, 2.6)), 1.9),
    "HBond_Donor": ((0, (4.2, 2.6)), 1.9),
    "HBond_Acceptor": ((0, (4.2, 2.6)), 1.9),
    "Hydrophobic": ((0, (1.5, 2.4)), 1.2),
    "Pi_Stacking": ((0, (4.5, 2.2, 1.4, 2.2)), 1.7),
    "Cation_Pi": ((0, (4.5, 2.2, 1.4, 2.2)), 1.7),
    "Ionic": ((0, (1.4, 2.2)), 2.1),
    "Metal": ((0, (3.2, 2.2)), 1.8),
    "Clash": ((0, (2.4, 1.8)), 2.0),
}


def _blend_rgb(
    base: tuple[float, float, float],
    target: tuple[float, float, float],
    alpha: float,
) -> tuple[float, float, float]:
    """Linearly interpolate ``base`` toward ``target`` by ``alpha`` in ``[0, 1]``."""
    a = float(np.clip(alpha, 0.0, 1.0))
    return (
        base[0] + (target[0] - base[0]) * a,
        base[1] + (target[1] - base[1]) * a,
        base[2] + (target[2] - base[2]) * a,
    )


def _canonical_res_key(entry: dict) -> tuple[str, int, str, str]:
    """Return canonical ``(chain, residue_number, insertion_code, residue_name)`` key."""
    return (
        entry["chain"],
        int(entry["residue_number"]),
        entry.get("insertion_code", ""),
        entry["residue_name"],
    )


def _contact_key(rec: dict, split_hbonds: bool) -> tuple[tuple[str, int, str, str], str]:
    """Return canonical ``(res_key, interaction_kind)`` key for conservation counting."""
    return (_canonical_res_key(rec), _interaction_color_key(rec["interaction_type"], split_hbonds))


def _compute_camera_basis(
    coords_3d: np.ndarray,
    *,
    x_rot: float = 35.0,
    y_rot: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Compute a deterministic right-handed 3x3 camera basis ``(origin, R)`` via PCA on ``coords_3d``
    so the broadest ligand axes span X/Y, then apply rotations around camera Y (``y_rot``) and X
    (``x_rot``). Positive ``x_rot`` leans the top (``+Y``) away from the viewer (``-Z``).
    """
    pts = np.asarray(coords_3d, dtype=float).reshape(-1, 3)
    if len(pts) == 0:
        raise ValueError("coords_3d must contain at least one 3D point.")

    origin = pts.mean(axis=0)
    centered = pts - origin

    if len(pts) >= 3:
        _, _, vt = np.linalg.svd(centered, full_matrices=False)
        ex = vt[0].copy()
        ey = vt[1].copy()
    elif len(pts) == 2:
        diff = pts[1] - pts[0]
        nrm = float(np.linalg.norm(diff))
        ex = diff / nrm if nrm > 1e-8 else np.array([1.0, 0.0, 0.0])
        ref_v = np.array([0.0, 1.0, 0.0]) if abs(ex[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
        ey = np.cross(ref_v, ex)
        ey /= float(np.linalg.norm(ey))
    else:
        ex = np.array([1.0, 0.0, 0.0])
        ey = np.array([0.0, 1.0, 0.0])

    # Deterministic axis signs so repeated runs never flip 180°
    if ex[int(np.argmax(np.abs(ex)))] < 0.0:
        ex = -ex
    if ey[int(np.argmax(np.abs(ey)))] < 0.0:
        ey = -ey
    ez = np.cross(ex, ey)
    ez /= float(np.linalg.norm(ez))
    ey = np.cross(ez, ex)

    basis = np.vstack([ex, ey, ez])

    # Rotate around camera Y (y_rot), then around camera X so positive x_rot leans +Y back into -Z
    yr_rad = math.radians(float(y_rot))
    xr_rad = math.radians(float(x_rot))
    cy, sy = math.cos(yr_rad), math.sin(yr_rad)
    cx, sx = math.cos(xr_rad), math.sin(xr_rad)
    rot_y = np.array([[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]], dtype=float)
    rot_x = np.array([[1.0, 0.0, 0.0], [0.0, cx, sx], [0.0, -sx, cx]], dtype=float)
    rot = rot_x @ rot_y @ basis
    return origin, rot


def _resolve_pose_indices(
    pli,
    mol: Optional[Union[int, str, Sequence[Union[int, str]]]],
    ref: Optional[Union[int, str]],
) -> tuple[list[int], list[int], int]:
    """
    Validate and deduplicate ligand index(es) and resolve the reference ligand index.
    Accepts ``None`` (all loaded ligands), a single index/name, or a sequence of indices/names.
    Returns ``(selected_ref_first, orig_dedup_order, ref_idx)``.
    """
    if mol is None:
        orig_order = list(range(len(pli._ligand_entries)))
    elif isinstance(mol, (bool, np.bool_, bytes, bytearray)):
        raise TypeError("mol must be an index, name string, or sequence of indices/names.")
    elif isinstance(mol, (int, np.integer, str)):
        orig_order = [pli._resolve_ligand_index(mol)]
    elif isinstance(mol, Sequence):
        raw = list(mol)
        if not raw:
            raise ValueError("mol cannot be empty.")
        orig_order = []
        seen: set[int] = set()
        for item in raw:
            idx = pli._resolve_ligand_index(item)
            if idx not in seen:
                seen.add(idx)
                orig_order.append(idx)
    else:
        raise TypeError(
            f"mol must be an index, name string, or sequence of indices/names, got {type(mol).__name__}."
        )

    if ref is None:
        ref_idx = orig_order[0]
        selected = list(orig_order)
    else:
        ref_idx = pli._resolve_ligand_index(ref)
        if ref_idx not in orig_order:
            raise ValueError(
                f"Reference ligand {ref!r} (index {ref_idx}) is not among selected mol {orig_order}."
            )
        selected = [ref_idx] + [i for i in orig_order if i != ref_idx]
    return selected, orig_order, ref_idx


def _extract_residue_sticks(
    protein: Chem.Mol,
    res_entry: dict,
    *,
    include_backbone: bool,
) -> tuple[list[int], list[tuple[int, int]]]:
    """
    Return ``(atom_indices, bond_pairs)`` for a contacting receptor residue: sidechain from Cα
    (preserving Proline's pyrrolidine N), plus backbone heavy atoms when ``include_backbone=True``
    or for Glycine.
    """
    heavy = list(res_entry["heavy_atom_indices"])
    if not heavy:
        return [], []
    if res_entry["is_water"] or res_entry["is_metal"]:
        return heavy, []

    res_name = res_entry["residue_name"]
    keep_bb = bool(include_backbone or res_name == "GLY")
    kept: list[int] = []
    for idx in heavy:
        info = protein.GetAtomWithIdx(idx).GetPDBResidueInfo()
        aname = info.GetName().strip().upper() if info is not None else ""
        if (
            keep_bb
            or aname == "CA"
            or (res_name == "PRO" and aname == "N")
            or aname not in BACKBONE_ATOMS
        ):
            kept.append(idx)
    if not kept:
        kept = heavy

    kept_set = set(kept)
    bonds: list[tuple[int, int]] = []
    seen_bonds: set[tuple[int, int]] = set()
    for idx in kept:
        atom = protein.GetAtomWithIdx(idx)
        for nbr in atom.GetNeighbors():
            nidx = nbr.GetIdx()
            if nidx in kept_set:
                pair = (idx, nidx) if idx < nidx else (nidx, idx)
                if pair not in seen_bonds:
                    seen_bonds.add(pair)
                    bonds.append(pair)

    # Distance fallback for residues lacking perceived PDB CONECT/bond orders
    if not bonds and len(kept) > 1:
        pos = protein.GetConformer().GetPositions()[kept]
        for i in range(len(kept)):
            for j in range(i + 1, len(kept)):
                if float(np.linalg.norm(pos[i] - pos[j])) <= 1.95:
                    bonds.append((kept[i], kept[j]))

    return kept, bonds


def _atom_rgb(
    atom: Chem.Atom,
    carbon_rgb: tuple[float, float, float],
    *,
    is_water: bool = False,
    is_metal: bool = False,
) -> tuple[float, float, float]:
    """Return CPK color for heteroatoms and ``carbon_rgb`` for carbon atoms."""
    if is_water:
        return _WATER_RGB
    if is_metal:
        return _METAL_RGB
    return _ELEMENT_RGB.get(atom.GetAtomicNum(), carbon_rgb)


def _collect_atom_stars(
    mol: Chem.Mol,
    atom_indices: Sequence[int],
    bonds: Sequence[tuple[int, int]],
    coords_cam: dict[int, np.ndarray],
    carbon_rgb: tuple[float, float, float],
    inner_lw: float,
    outline_extra: float,
    priority: int,
    *,
    is_water: bool = False,
    is_metal: bool = False,
) -> list[dict]:
    """
    Build per-atom half-bond star primitives for painter's-algorithm depth sorting.
    Drawing each atom's half-bonds to bond midpoints with butt caps plus a round atom joint cap
    gives clean half-bond color splits and crisp depth occlusion with zero midpoint seams.
    """
    adj: dict[int, list[int]] = {i: [] for i in atom_indices}
    for a, b in bonds:
        if a in adj and b in adj:
            adj[a].append(b)
            adj[b].append(a)

    stars: list[dict] = []
    for idx in atom_indices:
        atom = mol.GetAtomWithIdx(idx)
        p = coords_cam[idx]
        mids = [0.5 * (p + coords_cam[nb]) for nb in adj[idx]]
        stars.append(
            {
                "pos": p,
                "z": float(p[2]),
                "priority": priority,
                "mids": mids,
                "rgb": _atom_rgb(
                    atom,
                    carbon_rgb,
                    is_water=is_water,
                    is_metal=is_metal,
                ),
                "is_hetero": (atom.GetAtomicNum() in _ELEMENT_RGB and not is_water and not is_metal),
                "inner_lw": inner_lw,
                "outline_extra": outline_extra,
                "isolated": len(mids) == 0,
            }
        )
    return stars


def _repel_box_from_points(
    pos: np.ndarray,
    box_w: float,
    box_h: float,
    obs_pts: np.ndarray,
    pad_dist: float,
    span_ang: float,
    push_origin: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, bool]:
    """Push a label AABB away from ``obs_pts`` if closer than ``pad_dist``."""
    if len(obs_pts) == 0:
        return pos, False
    ox = np.maximum(0.0, np.abs(obs_pts[:, 0] - pos[0]) - 0.5 * box_w)
    oy = np.maximum(0.0, np.abs(obs_pts[:, 1] - pos[1]) - 0.5 * box_h)
    dists = np.hypot(ox, oy)
    min_i = int(np.argmin(dists))
    if dists[min_i] >= pad_dist:
        return pos, False
    ref_pt = obs_pts[min_i] if push_origin is None else push_origin
    push = pos - ref_pt
    pn = float(np.linalg.norm(push))
    u_p = push / pn if pn > 1e-6 else np.array([0.0, 1.0])
    return pos + (pad_dist - float(dists[min_i]) + 0.01 * span_ang) * u_p, True


def _place_overlay_labels(
    label_specs: list[dict],
    lig_xy: np.ndarray,
    span_ang: float,
) -> list[dict]:
    """
    Place residue labels outward from each residue's projected atoms and greedily resolve overlaps
    against other labels, ligand atoms, and other residues' atoms.
    """
    if not label_specs:
        return []

    lig_center = lig_xy.mean(axis=0) if len(lig_xy) else np.zeros(2, dtype=float)
    char_w = 0.0155 * span_ang
    box_h = 0.040 * span_ang

    placed: list[dict] = []
    for spec in label_specs:
        pts = spec["res_xy"]
        if len(pts) == 0:
            continue
        dists = np.linalg.norm(pts - lig_center, axis=1)
        anchor = pts[int(np.argmax(dists))].copy()
        out_v = anchor - lig_center
        nrm = float(np.linalg.norm(out_v))
        u_out = out_v / nrm if nrm > 1e-6 else np.array([0.0, 1.0])
        init_pos = anchor + (0.045 * span_ang) * u_out
        box_w = max(len(spec["text"]) * char_w, 0.06 * span_ang)
        placed.append(
            {
                **spec,
                "anchor": anchor,
                "pos": init_pos.copy(),
                "box_w": box_w,
                "box_h": box_h,
            }
        )

    lig_pad = 0.032 * span_ang
    res_pad = 0.026 * span_ang
    for _ in range(35):
        moved = False
        for i in range(len(placed)):
            pi = placed[i]["pos"]
            wi, hi = placed[i]["box_w"], placed[i]["box_h"]
            for j in range(i + 1, len(placed)):
                pj = placed[j]["pos"]
                wj, hj = placed[j]["box_w"], placed[j]["box_h"]
                dx = pi[0] - pj[0]
                dy = pi[1] - pj[1]
                req_x = 0.5 * (wi + wj) + 0.012 * span_ang
                req_y = 0.5 * (hi + hj) + 0.012 * span_ang
                if abs(dx) < req_x and abs(dy) < req_y:
                    ov_x = req_x - abs(dx)
                    ov_y = req_y - abs(dy)
                    if ov_x < ov_y:
                        shift = np.array([0.52 * ov_x * (1.0 if dx >= 0.0 else -1.0), 0.0])
                    else:
                        shift = np.array([0.0, 0.52 * ov_y * (1.0 if dy >= 0.0 else -1.0)])
                    placed[i]["pos"] = pi + shift
                    placed[j]["pos"] = pj - shift
                    pi = placed[i]["pos"]
                    moved = True

            pi, did_move = _repel_box_from_points(pi, wi, hi, lig_xy, lig_pad, span_ang, push_origin=lig_center)
            if did_move:
                placed[i]["pos"] = pi
                moved = True

            for j, other in enumerate(placed):
                if j == i:
                    continue
                pi, did_move = _repel_box_from_points(pi, wi, hi, other["res_xy"], res_pad, span_ang)
                if did_move:
                    placed[i]["pos"] = pi
                    moved = True
        if not moved:
            break

    return placed


def _build_overlay_legend_handles(
    selected_names: list[str],
    lig_rgb_list: list[tuple[float, float, float]],
    present_kinds: list[str],
    palette: dict[str, tuple[float, float, float]],
) -> list[Line2D]:
    """Build compact ``PLI.draw()``-style upper-right legend handles for ligands and present interactions."""
    n_mols = len(selected_names)
    handles: list[Line2D] = []
    for rank, (name, rgb) in enumerate(zip(selected_names, lig_rgb_list)):
        label = f"{name} (ref)" if (rank == 0 and n_mols > 1) else name
        handles.append(
            Line2D(
                [0],
                [0],
                color=rgb,
                lw=3.4 if rank == 0 else 2.2,
                linestyle="-",
                solid_capstyle="round",
                label=label,
            )
        )

    for kind in present_kinds:
        dash_style, base_lw = _INTERACTION_STYLES.get(kind, ((0, (3.6, 2.4)), 1.6))
        col = palette.get(kind, (0.25, 0.25, 0.25))
        handles.append(
            Line2D(
                [0],
                [0],
                color=col,
                lw=min(base_lw, 2.0),
                linestyle=dash_style,
                label=_INTERACTION_LABELS.get(kind, kind),
            )
        )
    return handles


def _catmull_rom_3d(pts: np.ndarray, samples_per_span: int = 12) -> np.ndarray:
    """Interpolate a 3D polyline smoothly through every control point via a Catmull-Rom spline."""
    pts = np.asarray(pts, dtype=float)
    n = len(pts)
    if n < 2:
        return pts.copy()
    ext = np.vstack([2.0 * pts[0] - pts[1], pts, 2.0 * pts[-1] - pts[-2]])
    t = np.linspace(0.0, 1.0, samples_per_span, endpoint=False)[:, None]
    t2 = t * t
    t3 = t2 * t
    chunks = []
    for i in range(n - 1):
        p0, p1, p2, p3 = ext[i], ext[i + 1], ext[i + 2], ext[i + 3]
        chunks.append(
            0.5
            * (
                2.0 * p1
                + (-p0 + p2) * t
                + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t2
                + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * t3
            )
        )
    chunks.append(pts[-1:])
    return np.vstack(chunks)


def _extract_pocket_cartoon_segments(
    protein: Chem.Mol,
    receptor_residues: dict[tuple[str, int, str, str], dict],
    prot_positions: np.ndarray,
    all_lig_3d: np.ndarray,
    res_meta: dict[tuple[str, int, str, str], dict],
    pocket_radius: float = 10.5,
) -> tuple[list[np.ndarray], list[tuple[str, int, str]]]:
    """
    Extract contiguous binding-site ``CA`` backbone segments (splitting at chain breaks > 4.5 Å)
    around the ligand(s) plus ±1 flanking residue so displayed sidechains sprout from the ribbon.
    """
    chains: dict[str, list[tuple[int, str, tuple[str, int, str, str], np.ndarray]]] = {}
    for rk, res_entry in receptor_residues.items():
        if res_entry["is_water"] or res_entry["is_metal"]:
            continue
        ca_idx = None
        for aid in res_entry["heavy_atom_indices"]:
            info = protein.GetAtomWithIdx(aid).GetPDBResidueInfo()
            if info is not None and info.GetName().strip().upper() == "CA":
                ca_idx = aid
                break
        if ca_idx is None:
            continue
        ch, rnum, icode, _ = rk
        chains.setdefault(ch, []).append((rnum, icode, rk, prot_positions[ca_idx]))

    rad2 = float(pocket_radius) ** 2
    segments_3d: list[np.ndarray] = []
    kept_res_keys: set[tuple[str, int, str]] = set()

    for ch in sorted(chains):
        ordered = sorted(chains[ch], key=lambda item: (item[0], item[1]))
        n_ch = len(ordered)
        if n_ch < 2:
            continue
        ca_coords = np.array([item[3] for item in ordered], dtype=float)
        diff = ca_coords[:, None, :] - all_lig_3d[None, :, :]
        min_d2 = np.einsum("ijk,ijk->ij", diff, diff).min(axis=1)
        keep = [
            (ordered[i][2] in res_meta) or (float(min_d2[i]) <= rad2)
            for i in range(n_ch)
        ]

        # Expand by ±2 contiguous neighbors along the chain so local pocket helices/loops flow cleanly.
        expanded = list(keep)
        for _ in range(2):
            nxt = list(expanded)
            for i, flag in enumerate(expanded):
                if not flag:
                    continue
                if i > 0 and float(np.linalg.norm(ca_coords[i] - ca_coords[i - 1])) <= 4.5:
                    nxt[i - 1] = True
                if i + 1 < n_ch and float(np.linalg.norm(ca_coords[i + 1] - ca_coords[i])) <= 4.5:
                    nxt[i + 1] = True
            expanded = nxt

        run_idxs: list[int] = []
        for i in range(n_ch):
            if not expanded[i]:
                if len(run_idxs) >= 2:
                    segments_3d.append(ca_coords[run_idxs])
                    for idx_r in run_idxs:
                        kept_res_keys.add((ch, ordered[idx_r][0], ordered[idx_r][1]))
                run_idxs = []
                continue
            if run_idxs and float(np.linalg.norm(ca_coords[i] - ca_coords[run_idxs[-1]])) > 4.5:
                if len(run_idxs) >= 2:
                    segments_3d.append(ca_coords[run_idxs])
                    for idx_r in run_idxs:
                        kept_res_keys.add((ch, ordered[idx_r][0], ordered[idx_r][1]))
                run_idxs = [i]
            else:
                run_idxs.append(i)
        if len(run_idxs) >= 2:
            segments_3d.append(ca_coords[run_idxs])
            for idx_r in run_idxs:
                kept_res_keys.add((ch, ordered[idx_r][0], ordered[idx_r][1]))

    return segments_3d, sorted(kept_res_keys)


def _build_cartoon_quads(
    segments_cam: list[np.ndarray],
    *,
    z_min: float,
    z_span: float,
    tube_half_w_pt: float,
    pt_per_ang: float,
) -> list[dict]:
    """Build seamless depth-sorted mitered ribbon quads along projected 2.5D backbone splines."""
    quads: list[dict] = []
    inv_pt = 1.0 / max(pt_per_ang, 1e-6)

    for pts in segments_cam:
        k_pts = len(pts)
        if k_pts < 2:
            continue
        tangents = np.zeros((k_pts, 2), dtype=float)
        tangents[0] = pts[1, :2] - pts[0, :2]
        tangents[-1] = pts[-1, :2] - pts[-2, :2]
        if k_pts > 2:
            tangents[1:-1] = pts[2:, :2] - pts[:-2, :2]

        normals = np.zeros((k_pts, 2), dtype=float)
        last_n = np.array([0.0, 1.0], dtype=float)
        for k in range(k_pts):
            tn = float(np.hypot(tangents[k, 0], tangents[k, 1]))
            if tn > 1e-6:
                last_n = np.array([-tangents[k, 1] / tn, tangents[k, 0] / tn], dtype=float)
            normals[k] = last_n

        t_depths = (
            np.ones(k_pts, dtype=float)
            if z_span < 1e-6
            else np.clip((pts[:, 2] - z_min) / z_span, 0.0, 1.0)
        )
        half_w = (tube_half_w_pt * (0.72 + 0.28 * t_depths)) * inv_pt
        left = pts[:, :2] + half_w[:, None] * normals
        right = pts[:, :2] - half_w[:, None] * normals

        for k in range(k_pts - 1):
            seg_v = pts[k + 1, :2] - pts[k, :2]
            seg_len = float(np.hypot(seg_v[0], seg_v[1]))
            if seg_len < 1e-5:
                continue
            if float(np.dot(normals[k], normals[k + 1])) > 0.2:
                l0, r0, r1, l1 = left[k], right[k], right[k + 1], left[k + 1]
            else:
                # Guard sharp 2D hairpin bends from twisting into bowties.
                sn = np.array([-seg_v[1] / seg_len, seg_v[0] / seg_len], dtype=float)
                l0 = pts[k, :2] + half_w[k] * sn
                r0 = pts[k, :2] - half_w[k] * sn
                l1 = pts[k + 1, :2] + half_w[k + 1] * sn
                r1 = pts[k + 1, :2] - half_w[k + 1] * sn

            quads.append(
                {
                    "z": 0.5 * float(pts[k, 2] + pts[k + 1, 2]),
                    "priority": -1,
                    "verts": np.array([l0, r0, r1, l1], dtype=float),
                    "edge_l": (l0, l1),
                    "edge_r": (r0, r1),
                }
            )
    return quads


def _draw_overlay_diagram(
    pli,
    *,
    mol: Optional[Union[int, str, Sequence[Union[int, str]]]] = None,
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
    """Render a 2.5D depth-sorted single- or multi-ligand binding-site stick pose diagram."""
    for pname, pval in (("x_rot", x_rot), ("y_rot", y_rot)):
        if (
            isinstance(pval, bool)
            or not isinstance(pval, (int, float, np.integer, np.floating))
            or not math.isfinite(float(pval))
        ):
            raise ValueError(f"{pname} must be a finite number in degrees, got {pval!r}.")

    if not isinstance(cartoon, (bool, np.bool_)):
        raise TypeError(f"cartoon must be a bool, got {type(cartoon).__name__}.")
    cartoon_flag = bool(cartoon)

    if (
        isinstance(cartoon_trans, (bool, np.bool_))
        or not isinstance(cartoon_trans, (int, float, np.integer, np.floating))
        or not math.isfinite(float(cartoon_trans))
        or not (0.0 <= float(cartoon_trans) <= 1.0)
    ):
        raise ValueError(f"cartoon_trans must be a finite number in [0.0, 1.0], got {cartoon_trans!r}.")
    cartoon_trans_val = float(cartoon_trans)
    cartoon_rgb = _RES_CARBON_SPECIFIC if cartoon_color is None else color_convert(cartoon_color)

    pml_path_str: Optional[str] = None
    if pml_output is not None:
        if not isinstance(pml_output, (str, os.PathLike)):
            raise TypeError("pml_output must be a file path string or os.PathLike when provided.")
        raw_pml = os.fspath(pml_output)
        if not isinstance(raw_pml, str):
            raise TypeError("pml_output must resolve to a string path, not bytes.")
        pml_path_str = raw_pml.strip()
        if not pml_path_str:
            raise ValueError("pml_output must be a non-empty file path when provided.")
        if os.path.isdir(pml_path_str):
            raise ValueError(f"pml_output must be a file path, not an existing directory: {pml_path_str!r}.")

    if savefig is not None and not str(savefig).strip():
        raise ValueError("savefig must be a non-empty file path when provided.")

    _resolve_show_chain(show_chain, ())
    dpi_val, plot_figsize = _validate_dpi_and_figsize(dpi, figsize, default_figsize=DEFAULT_PLI_FIGSIZE)

    selected_indices, orig_order, ref_idx = _resolve_pose_indices(pli, mol=mol, ref=ref)
    n_mols = len(selected_indices)
    palette = resolve_color_palette(PLI_COLORS, color)

    if ligand_colors is not None:
        if isinstance(ligand_colors, (str, bytes, bytearray)):
            raise TypeError("ligand_colors must be a sequence of color specifications, not a string/bytes.")
        custom_cols = [color_convert(c) for c in ligand_colors]
        if len(custom_cols) < n_mols:
            raise ValueError(
                f"ligand_colors has {len(custom_cols)} entries, but {n_mols} ligand(s) are selected."
            )
        # Pair user colors against original mol order before promoting ref to index 0
        color_by_idx = dict(zip(orig_order, custom_cols))
        lig_rgb_list = [color_by_idx[idx] for idx in selected_indices]
    else:
        lig_rgb_list = [
            color_convert(_DEFAULT_LIGAND_COLORS[i % len(_DEFAULT_LIGAND_COLORS)])
            for i in range(n_mols)
        ]

    # Run 3D contact detection across every selected ligand and preserve active selection on exit.
    prev_idx = pli._active_idx
    records_by_idx: dict[int, list[dict]] = {}
    include_hydro = bool(detect_kwargs.get("include_hydrophobic", True))
    hydro_cutoffs = {
        **DEFAULT_PLI_CUTOFFS,
        "hydrophobic_dist": float(detect_kwargs.get("hydrophobic_dist", DEFAULT_PLI_CUTOFFS["hydrophobic_dist"])),
    }
    raw_res_atoms = pli._receptor_index["residue_atoms"]
    unmasked_hydro_by_idx: dict[int, set[tuple[str, int, str, str]]] = {}

    try:
        for idx in selected_indices:
            pli._select_ligand(idx)
            pli._ensure_detected(**detect_kwargs)
            records_by_idx[idx] = list(pli._interaction_records)
            if include_hydro:
                hits = pli._detect_raw_contacts(
                    entry=pli._ligand_entries[idx],
                    active_types={"Hydrophobic"},
                    cutoffs=hydro_cutoffs,
                    mode="counts",
                    exclude_specific_hydro=False,
                )
                hydro_rks: set[tuple[str, int, str, str]] = set()
                for _, raw_rk in hits:
                    res_entry = raw_res_atoms.get(raw_rk)
                    if res_entry is not None and res_entry["residue_name"] in HYDROPHOBIC_RESIDUES:
                        hydro_rks.add(_canonical_res_key(res_entry))
                for rec in records_by_idx[idx]:
                    if rec["interaction_type"] == "Hydrophobic":
                        hydro_rks.add(_canonical_res_key(rec))
                unmasked_hydro_by_idx[idx] = hydro_rks
    finally:
        if prev_idx >= 0:
            pli._select_ligand(prev_idx)

    # Conservation counting per (res_key, canonical_interaction_kind) across all N ligands.
    conservation: dict[tuple[tuple, str], int] = {}
    for idx in selected_indices:
        seen_in_mol: set[tuple[tuple, str]] = set()
        for rec in records_by_idx[idx]:
            ckey = _contact_key(rec, split_hbonds)
            if ckey not in seen_in_mol:
                seen_in_mol.add(ckey)
                conservation[ckey] = conservation.get(ckey, 0) + 1
        for hrk in unmasked_hydro_by_idx.get(idx, ()):
            ckey = (hrk, "Hydrophobic")
            if ckey not in seen_in_mol:
                seen_in_mol.add(ckey)
                conservation[ckey] = conservation.get(ckey, 0) + 1

    ref_records = records_by_idx[ref_idx]

    # Deduplicate drawn reference contacts to shortest contact per (res_key, kind_key)
    drawn_contacts_map: dict[tuple[tuple, str], dict] = {}
    for rec in ref_records:
        ckey = _contact_key(rec, split_hbonds)
        if ckey not in drawn_contacts_map or rec["distance"] < drawn_contacts_map[ckey]["distance"]:
            drawn_contacts_map[ckey] = rec
    drawn_contacts = list(drawn_contacts_map.values())

    # Displayed residues: those contacting ref (fallback to union across ligands if ref has none)
    display_records = ref_records if ref_records else [r for idx in selected_indices for r in records_by_idx[idx]]
    res_meta: dict[tuple[str, int, str, str], dict] = {}
    for rec in display_records:
        rk = _canonical_res_key(rec)
        info = res_meta.setdefault(rk, {"has_backbone": False, "has_specific": False})
        if rec["is_backbone"]:
            info["has_backbone"] = True
        if rec["interaction_type"] != "Hydrophobic":
            info["has_specific"] = True

    include_chain = _resolve_show_chain(
        show_chain,
        (r["chain"] for recs in records_by_idx.values() for r in recs),
    )

    # Compute deterministic PCA + x_rot/y_rot camera basis from overlaid ligand heavy atoms
    all_lig_3d = np.vstack(
        [
            pli._ligand_entries[idx]["ligand_no_h"].GetConformer().GetPositions()
            for idx in selected_indices
        ]
    )
    origin, rot = _compute_camera_basis(all_lig_3d, x_rot=x_rot, y_rot=y_rot)

    def _project(pts_3d: np.ndarray) -> np.ndarray:
        return (np.asarray(pts_3d, dtype=float) - origin) @ rot.T

    # Build 2.5D stick stars for ligands and contacting residues
    stars: list[dict] = []
    all_lig_xy_list: list[np.ndarray] = []

    for rank, idx in enumerate(selected_indices):
        mol_nh = pli._ligand_entries[idx]["ligand_no_h"]
        pos_cam = _project(mol_nh.GetConformer().GetPositions())
        all_lig_xy_list.append(pos_cam[:, :2])
        atom_ids = list(range(mol_nh.GetNumAtoms()))
        coords_map = {i: pos_cam[i] for i in atom_ids}
        bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol_nh.GetBonds()]
        is_ref = rank == 0
        stars.extend(
            _collect_atom_stars(
                mol_nh,
                atom_ids,
                bonds,
                coords_map,
                carbon_rgb=lig_rgb_list[rank],
                inner_lw=4.4 if is_ref else 2.8,
                outline_extra=1.9 if is_ref else 1.5,
                priority=3 if is_ref else 2,
            )
        )

    prot_positions = pli.protein.GetConformer().GetPositions()
    receptor_residues: dict[tuple[str, int, str, str], dict] = {}
    for entry in raw_res_atoms.values():
        receptor_residues.setdefault(_canonical_res_key(entry), entry)

    raw_label_specs: list[dict] = []

    for rk, meta in res_meta.items():
        res_entry = receptor_residues.get(rk)
        if res_entry is None:
            continue
        atom_ids, bonds = _extract_residue_sticks(
            pli.protein,
            res_entry,
            include_backbone=meta["has_backbone"],
        )
        if not atom_ids:
            continue
        pos_cam = _project(prot_positions[atom_ids])
        coords_map = {aid: pos_cam[k] for k, aid in enumerate(atom_ids)}
        is_spec = meta["has_specific"]
        is_water = bool(res_entry["is_water"])
        is_metal = bool(res_entry["is_metal"])

        stars.extend(
            _collect_atom_stars(
                pli.protein,
                atom_ids,
                bonds,
                coords_map,
                carbon_rgb=_RES_CARBON_SPECIFIC if is_spec else _RES_CARBON_HYDRO,
                inner_lw=3.2 if is_spec else 2.3,
                outline_extra=1.6 if is_spec else 1.3,
                priority=1 if is_spec else 0,
                is_water=is_water,
                is_metal=is_metal,
            )
        )
        ch, rnum, icode, rname = rk
        raw_label_specs.append(
            {
                "text": _format_poseview_label(rname, rnum, ch, include_chain=include_chain, ins_code=icode),
                "res_xy": pos_cam[:, :2],
                "is_specific": is_spec,
            }
        )

    # Pre-collect present interaction kinds in deterministic drawn order
    present_kinds: list[str] = []
    seen_kinds: set[str] = set()
    for rec in drawn_contacts:
        kind = _interaction_color_key(rec["interaction_type"], split_hbonds)
        if kind not in seen_kinds:
            seen_kinds.add(kind)
            present_kinds.append(kind)

    all_pts = np.array([s["pos"] for s in stars], dtype=float)
    z_min = float(all_pts[:, 2].min())
    z_max = float(all_pts[:, 2].max())
    z_span = z_max - z_min

    cartoon_segments_cam: list[np.ndarray] = []
    cartoon_res_keys: list[tuple[str, int, str]] = []
    if cartoon_flag:
        pocket_rad = max(7.5, float(pli.pocket_cutoff) + 1.5)
        segs_3d, cartoon_res_keys = _extract_pocket_cartoon_segments(
            pli.protein,
            receptor_residues,
            prot_positions,
            all_lig_3d,
            res_meta,
            pocket_radius=pocket_rad,
        )
        cartoon_segments_cam = [_project(_catmull_rom_3d(seg)) for seg in segs_3d]

    if pml_path_str is not None:
        scene_radius = float(np.linalg.norm(all_pts, axis=1).max()) if len(all_pts) else 6.0
        _write_pose_pml(
            pml_path_str,
            ref_name=pli.mol_names[ref_idx],
            res_meta=res_meta,
            drawn_contacts=drawn_contacts,
            palette=palette,
            carbon_specific_rgb=_RES_CARBON_SPECIFIC,
            carbon_hydro_rgb=_RES_CARBON_HYDRO,
            split_hbonds=split_hbonds,
            show_distances=show_distances,
            origin=origin,
            rot=rot,
            scene_radius=scene_radius,
            cartoon=cartoon_flag,
            cartoon_trans=cartoon_trans_val,
            cartoon_color_rgb=cartoon_rgb,
            cartoon_res_keys=cartoon_res_keys,
        )

    x_min, x_max = float(all_pts[:, 0].min()), float(all_pts[:, 0].max())
    y_min, y_max = float(all_pts[:, 1].min()), float(all_pts[:, 1].max())
    span_ang = max(x_max - x_min, y_max - y_min, 4.0)

    all_lig_xy = np.vstack(all_lig_xy_list)
    placed_labels = _place_overlay_labels(raw_label_specs, all_lig_xy, span_ang)
    for lbl in placed_labels:
        lx, ly = float(lbl["pos"][0]), float(lbl["pos"][1])
        x_min = min(x_min, lx - 0.55 * lbl["box_w"])
        x_max = max(x_max, lx + 0.55 * lbl["box_w"])
        y_min = min(y_min, ly - 0.65 * lbl["box_h"])
        y_max = max(y_max, ly + 0.65 * lbl["box_h"])

    pad = 0.08 * span_ang
    x_min -= pad
    x_max += pad
    y_min -= pad
    y_max += pad

    ax_pos, ax_w_in, ax_h_in = _resolve_pli_axes_box(plot_figsize)
    target_aspect = ax_w_in / max(ax_h_in, 1e-3)

    legend_handles: list[Line2D] = []
    if legend:
        legend_handles = _build_overlay_legend_handles(
            [pli.mol_names[idx] for idx in selected_indices],
            lig_rgb_list,
            present_kinds,
            palette,
        )

    # Expand x_max / y_max cleanly if the upper-right boxed legend would overlap sticks or labels.
    if legend_handles:
        atom_pad = 0.025 * span_ang
        obs_boxes: list[tuple[float, float, float, float]] = [
            (
                float(s["pos"][0]) - atom_pad,
                float(s["pos"][0]) + atom_pad,
                float(s["pos"][1]) - atom_pad,
                float(s["pos"][1]) + atom_pad,
            )
            for s in stars
        ]
        for lbl in placed_labels:
            lx, ly = float(lbl["pos"][0]), float(lbl["pos"][1])
            obs_boxes.append(
                (
                    lx - 0.55 * lbl["box_w"],
                    lx + 0.55 * lbl["box_w"],
                    ly - 0.65 * lbl["box_h"],
                    ly + 0.65 * lbl["box_h"],
                )
            )
        x_min, x_max, y_min, y_max = _expand_bounds_for_upper_right_legend(
            x_min,
            x_max,
            y_min,
            y_max,
            legend_handles,
            obs_boxes,
            ax_w_in,
            ax_h_in,
            0.03 * span_ang,
            y_down=False,
        )

    x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
        x_min, x_max, y_min, y_max, target_aspect
    )
    pt_per_ang = (ax_w_in * 72.0) / max(x_max - x_min, 1e-6)

    fig = plt.figure(figsize=plot_figsize, dpi=dpi_val, facecolor="white")
    ax = fig.add_axes(ax_pos)
    ax.set_facecolor("white")

    # Sort pocket cartoon quads and atom stars together back-to-front by Z with priority tie-breaking
    cartoon_alpha = 1.0 - cartoon_trans_val
    cartoon_quads = (
        _build_cartoon_quads(
            cartoon_segments_cam,
            z_min=z_min,
            z_span=z_span,
            tube_half_w_pt=4.0,
            pt_per_ang=pt_per_ang,
        )
        if (cartoon_flag and cartoon_alpha > 1e-6 and cartoon_segments_cam)
        else []
    )
    render_items = cartoon_quads + stars
    render_items.sort(key=lambda item: (round(item["z"], 5), item["priority"]))
    base_zorder = 2.0
    z_step = 3.0 / max(len(render_items), 1)
    rim_alpha = min(1.0, cartoon_alpha * 1.15)

    for rank_i, item in enumerate(render_items):
        zo_out = base_zorder + rank_i * z_step
        zo_in = zo_out + 0.45 * z_step

        if "verts" in item:
            t_depth = 1.0 if z_span < 1e-6 else float(np.clip((item["z"] - z_min) / z_span, 0.0, 1.0))
            fill_col = _blend_rgb(cartoon_rgb, _WHITE, 0.28 * (1.0 - t_depth))
            rim_col = _blend_rgb(_OUTLINE_NEAR, _OUTLINE_FAR, 0.45 * (1.0 - t_depth))
            ax.add_patch(
                patches.Polygon(
                    item["verts"],
                    closed=True,
                    facecolor=fill_col,
                    edgecolor="none",
                    alpha=cartoon_alpha,
                    zorder=zo_out,
                )
            )
            for p0, p1 in (item["edge_l"], item["edge_r"]):
                ax.add_line(
                    Line2D(
                        [float(p0[0]), float(p1[0])],
                        [float(p0[1]), float(p1[1])],
                        color=rim_col,
                        linewidth=0.75,
                        alpha=rim_alpha,
                        solid_capstyle="butt",
                        zorder=zo_in,
                    )
                )
            continue

        star = item
        t_depth = 1.0 if z_span < 1e-6 else (star["z"] - z_min) / z_span
        width_scale = 0.72 + 0.28 * t_depth
        # Milder depth fog on heteroatoms keeps CPK O/N/S clearly legible on back-plane sidechains.
        fog_inner = (0.14 if star["is_hetero"] else 0.36) * (1.0 - t_depth)
        fog_out = 0.55 * (1.0 - t_depth)

        inner_w = star["inner_lw"] * width_scale
        outer_w = inner_w + star["outline_extra"] * width_scale
        inner_col = _blend_rgb(star["rgb"], _WHITE, fog_inner)
        outer_col = _blend_rgb(_OUTLINE_NEAR, _OUTLINE_FAR, fog_out)

        px, py = float(star["pos"][0]), float(star["pos"][1])
        iso_mul = 1.35 if star["isolated"] else 1.0

        rad_out_ang = (0.5 * outer_w * iso_mul) / max(pt_per_ang, 1e-6)
        rad_in_ang = (0.5 * inner_w * iso_mul) / max(pt_per_ang, 1e-6)

        ax.add_patch(
            patches.Circle((px, py), radius=rad_out_ang, facecolor=outer_col, edgecolor="none", zorder=zo_out)
        )
        for col, lw, zo in ((outer_col, outer_w, zo_out), (inner_col, inner_w, zo_in)):
            for mid in star["mids"]:
                ax.add_line(
                    Line2D(
                        [px, float(mid[0])],
                        [py, float(mid[1])],
                        color=col,
                        linewidth=lw,
                        solid_capstyle="butt",
                        zorder=zo,
                    )
                )
        ax.add_patch(
            patches.Circle((px, py), radius=rad_in_ang, facecolor=inner_col, edgecolor="none", zorder=zo_in)
        )

    # Draw reference-ligand interaction connectors weighted by conservation (k / N)
    halo = [path_effects.withStroke(linewidth=3.4, foreground="white", alpha=0.95)]
    dot_r_ang = 1.6 / max(pt_per_ang, 1e-6)
    contact_label_positions: list[np.ndarray] = []

    for rec in drawn_contacts:
        ckey = _contact_key(rec, split_hbonds)
        kind = ckey[1]
        k_cons = conservation[ckey]
        frac = k_cons / float(n_mols)
        line_col = palette.get(kind, (0.25, 0.25, 0.25))
        dash_style, base_lw = _INTERACTION_STYLES.get(kind, ((0, (3.6, 2.4)), 1.6))
        lw = base_lw * (0.65 + 0.55 * frac)
        alpha = 0.52 + 0.48 * frac

        p_lig = _project(np.array(rec["ligand_coords"], dtype=float))[:2]
        p_prot = _project(np.array(rec["protein_coords"], dtype=float))[:2]

        ax.add_line(
            Line2D(
                [p_lig[0], p_prot[0]],
                [p_lig[1], p_prot[1]],
                color=line_col,
                linestyle=dash_style,
                linewidth=lw,
                alpha=alpha,
                solid_capstyle="round",
                zorder=6.0,
            )
        )
        for pt in (p_lig, p_prot):
            ax.add_patch(
                patches.Circle(
                    (float(pt[0]), float(pt[1])),
                    radius=dot_r_ang,
                    facecolor="white",
                    edgecolor=line_col,
                    linewidth=1.0,
                    alpha=alpha,
                    zorder=6.2,
                )
            )

        if show_distances and kind != "Hydrophobic":
            mid_xy = 0.5 * (p_lig + p_prot)
            seg = p_prot - p_lig
            sn = float(np.linalg.norm(seg))
            perp = np.array([-seg[1], seg[0]]) / sn if sn > 1e-6 else np.array([0.0, 1.0])
            for _ in range(6):
                if not any(float(np.linalg.norm(mid_xy - p)) < 0.055 * span_ang for p in contact_label_positions):
                    break
                mid_xy = mid_xy + (0.045 * span_ang) * perp
            contact_label_positions.append(mid_xy)

            lbl_txt = f"{rec['distance']:.1f} · {k_cons}/{n_mols}" if n_mols > 1 else f"{rec['distance']:.1f} Å"
            ax.text(
                float(mid_xy[0]),
                float(mid_xy[1]),
                lbl_txt,
                color=line_col,
                fontsize=8.0,
                fontweight="bold",
                ha="center",
                va="center",
                path_effects=halo,
                zorder=6.5,
            )

    # Draw residue labels and short leader lines where displaced
    leader_thresh = 0.068 * span_ang
    for lbl in placed_labels:
        lx, ly = float(lbl["pos"][0]), float(lbl["pos"][1])
        ax_pt, ay_pt = float(lbl["anchor"][0]), float(lbl["anchor"][1])
        if math.hypot(lx - ax_pt, ly - ay_pt) > leader_thresh:
            ax.add_line(Line2D([ax_pt, lx], [ay_pt, ly], color="#64748B", linewidth=0.75, zorder=6.7))
        ax.text(
            lx,
            ly,
            lbl["text"],
            color="#1E293B" if lbl["is_specific"] else "#52606D",
            fontsize=9.2,
            fontweight="bold" if lbl["is_specific"] else "normal",
            ha="center",
            va="center",
            path_effects=halo,
            zorder=7.0,
        )

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    if legend_handles:
        leg = ax.legend(
            handles=legend_handles,
            loc="upper right",
            fontsize=8.5,
            frameon=True,
            facecolor="white",
            edgecolor="#CBD5E1",
            framealpha=0.95,
        )
        leg.set_zorder(9)

    return _finalize_matplotlib_figure(
        fig, savefig=savefig, dpi=dpi_val, show=show, tight_bbox=False
    )
