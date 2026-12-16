"""
2D schematic residue-circle diagram layout, relaxation, palette resolution, and rendering
(``style='circles'``) for :mod:`pharmacophore.pli`.
"""

import math
from typing import Optional, Union

from matplotlib.lines import Line2D
import matplotlib.patches as patches
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor

from pharmacophore.constants import (
    METAL_RESIDUES,
    PLI_CIRCLE_COLORS,
    PLI_RESIDUE_COLORS,
    RESIDUE_PROPERTY_GROUPS,
    WATER_RESIDUES,
)
from pharmacophore._utils import color_convert
from pharmacophore.pli.io import _interaction_color_key
from pharmacophore.pli.render_2d import (
    DEFAULT_PLI_FIGSIZE,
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
    _patch_hydro_label_bounds,
    _point_to_segments_min_dist,
    _point_to_segs_min_dist_packed,
    _point_to_single_seg_dist,
    _point_to_single_seg_dist_scalar,
    _render_rdkit_cairo,
    _resolve_pli_axes_box,
    _segments_intersect_2d,
)

_CIRCLE_EXPLICIT_RES_KEYS: dict[str, str] = {
    "Hydrophobic_Residue": "Hydrophobic",
    "Metal_Residue": "Metal",
}
_CIRCLE_EXPLICIT_CONN_KEYS: dict[str, str] = {
    "Hydrophobic_Contact": "Hydrophobic",
    "Metal_Coordination": "Metal",
}


def _compute_circle_label_fontsize(label: str, diam_pt: float) -> float:
    """Scale bold residue-circle label fontsize to target ~65–75% circle width fill."""
    lines = label.split("\n")
    n_lines = max(len(lines), 1)
    max_chars = max((len(line) for line in lines), default=3)
    f_width = (0.70 * float(diam_pt)) / max(max_chars * 0.72, 1.0)
    f_height = (0.54 * float(diam_pt)) / (2.20 if n_lines >= 2 else 1.15)
    return float(np.clip(min(f_width, f_height), 5.0, 14.0))


def _resolve_circle_palettes(
    color: Optional[dict],
) -> tuple[dict[str, tuple[tuple[float, float, float], tuple[float, float, float]]], dict[str, tuple[float, float, float]]]:
    """
    Resolve residue circle ``(fill, border)`` RGB pairs and interaction connector RGB tuples for
    ``PLI.draw(style='circles')``, supporting overrides for both residue-property and interaction keys.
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
    """Classify a pocket residue into its physicochemical badge category for ``style='circles'``."""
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
    """Format centered badge text for ``style='circles'`` (two-line residue/number, H₂O, or metal symbol)."""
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


def _build_circle_legend_handles(
    present_res_props: list[str],
    present_conn_specs: list[tuple[str, str]],
    res_palette: dict,
    conn_palette: dict,
) -> list[Line2D]:
    """Build ordered Matplotlib legend handles for present residue classes and interactions in ``style='circles'``."""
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
    """Render a compact upper-right vertical legend matching ``style='structures'`` for ``PLI.draw(style='circles')``."""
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


def _layout_circle_scene(
    pli,
    *,
    include_chain: bool = True,
    black_and_white: bool = False,
    records: Optional[list[dict]] = None,
    render_scale: float = 1.0,
) -> dict:
    """
    Render the heavy-atom ligand on a transparent Cairo canvas, deduplicate interacting residues to
    one circle per residue, and compute a collision- and crossing-minimized 2D circle layout.
    """
    if pli.interactions_df is None:
        pli._detect()
    active_records = pli._interaction_records if records is None else records

    mol_2d = Chem.Mol(pli.ligand_no_h)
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
    for pres in pli.pocket_residues:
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


def _draw_circle_diagram(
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
    figsize: Optional[tuple[float, float]],
):
    """Render the schematic residue-circle 2D interaction diagram (``style='circles'``)."""
    plot_figsize = (
        DEFAULT_PLI_FIGSIZE
        if figsize is None
        else (float(figsize[0]), float(figsize[1]))
    )
    ax_pos, ax_w_in, ax_h_in = _resolve_pli_axes_box(plot_figsize)
    target_aspect = ax_w_in / ax_h_in

    res_palette, conn_palette = _resolve_circle_palettes(color)
    scene = pli._layout_circle_scene(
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
        color_key = _interaction_color_key(itype, split_hbonds)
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
    x_min, x_max, y_min, y_max = _expand_bounds_for_hydro_labels(
        x_min, x_max, y_min, y_max, hydro_patches, ax_w_in, target_aspect, pad_to_aspect=False
    )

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
            obs_boxes.append(_patch_hydro_label_bounds(patch_info, obs_px_per_pt))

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

    x_min, x_max, y_min, y_max = _expand_bounds_for_hydro_labels(
        x_min, x_max, y_min, y_max, hydro_patches, ax_w_in, target_aspect, pad_to_aspect=True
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

    fig, ax = _create_white_pli_canvas(
        plot_figsize, dpi, ax_pos, lig_image, (lig_w, lig_h), image_zorder=3
    )

    hydro_color = conn_palette.get("Hydrophobic", PLI_CIRCLE_COLORS["Hydrophobic"])
    _draw_hydrophobic_patches(ax, hydro_patches, hydro_color, arc_zorder=3.5)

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
            color_key = _interaction_color_key(itype, split_hbonds)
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
                    _draw_arrow(ax, start, end, line_color, bond_px, linestyle="-")
                else:
                    _draw_arrow(ax, start, end, line_color, bond_px)
            elif itype == "Metal":
                start, end = (s0, s1) if conn.get("prot_is_metal", True) else (s1, s0)
                _draw_arrow(ax, start, end, line_color, bond_px)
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
