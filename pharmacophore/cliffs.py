"""
3D volumetric activity-cliff analysis, field-based SAR modeling,
binding-site cliff attribution, drag-and-drop PyMOL export, and interactive 3D viewers.
"""

from __future__ import annotations

import base64
import math
import os
import re
import struct
import warnings
import zlib
from typing import Optional, Union

import numpy as np
import pandas as pd
import py3Dmol
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign, rdMolDescriptors, rdMolTransforms

from pharmacophore.constants import (
    FIELD_COLORS,
    FIELD_HEX_COLORS,
)
from pharmacophore._utils import (
    coerce_activity_array,
    extract_mol_name,
    import_marimo,
    json_for_script,
    normalize_mol_names,
    pymol_resi_expr,
    resolve_color_palette,
    resolve_mol_index,
    resolve_pml_output_paths,
    rgb_to_hex,
    sanitize_pymol_name,
    strip_hs_with_index_map,
    to_pscale,
)
from pharmacophore._view3d import (
    THREEDMOL_SCRIPT_TAG,
    marimo_export_controls_html,
    marimo_snapshot_and_pan_js,
)
from pharmacophore.sar import _calculate_fingerprints, _resolve_name_col

_CLIFF_LAYERS = ("ElecPos", "ElecNeg", "HydroFav", "StericUnfav")
_ACTIVE_LAYERS = ("ActiveNeg", "ActivePos", "ActiveHydrophobic")
_EXPLORED_LAYERS = ("ExploredShape", "ExploredHydrophobic", "ExploredNeg", "ExploredPos")
_ALL_FIELD_LAYERS = _CLIFF_LAYERS + _ACTIVE_LAYERS + _EXPLORED_LAYERS
_CLIFF_PLI_CONTACT_INTERACTIONS = (
    "HBDonor",
    "HBAcceptor",
    "PiStacking",
    "Cationic",
    "Anionic",
    "Hydrophobic",
)

_MAX_GRID_VOXELS = 2_000_000
_HYDRO_SCALE_FLOOR = 0.15
_STERIC_SCALE_FLOOR = 0.20


def _validate_finite_float(
    val,
    name: str,
    *,
    gt: Optional[float] = None,
    ge: Optional[float] = None,
    le: Optional[float] = None,
) -> float:
    """Validate a finite numeric scalar (rejecting booleans) with optional bounds."""
    if isinstance(val, (bool, np.bool_)):
        raise ValueError(f"{name} must be a finite number, not bool (got {val!r}).")
    try:
        out = float(val)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite number, got {val!r}.") from exc
    if not math.isfinite(out):
        raise ValueError(f"{name} must be a finite number, got {val!r}.")
    if gt is not None and not (out > gt):
        raise ValueError(f"{name} must be > {gt}, got {val!r}.")
    if ge is not None and not (out >= ge):
        raise ValueError(f"{name} must be >= {ge}, got {val!r}.")
    if le is not None and not (out <= le):
        raise ValueError(f"{name} must be <= {le}, got {val!r}.")
    return out


def _validate_window(window) -> tuple[int, int]:
    """Validate a ``(width, height)`` 3D viewer window tuple of two positive integers."""
    if not isinstance(window, (tuple, list)) or len(window) != 2:
        raise ValueError(f"window must be a 2-tuple of positive integers, got {window!r}.")
    dims: list[int] = []
    for dim in window:
        if isinstance(dim, (bool, np.bool_)) or not isinstance(dim, (int, np.integer)) or int(dim) <= 0:
            raise ValueError(f"window dimensions must be positive integers, got {window!r}.")
        dims.append(int(dim))
    return dims[0], dims[1]


def _grid_axes(
    origin: np.ndarray,
    shape: tuple[int, int, int],
    spacing: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(xs, ys, zs)`` 1D coordinate arrays for a regular 3D voxel grid."""
    nx, ny, nz = shape
    return (
        origin[0] + np.arange(nx, dtype=np.float64) * spacing,
        origin[1] + np.arange(ny, dtype=np.float64) * spacing,
        origin[2] + np.arange(nz, dtype=np.float64) * spacing,
    )


def _grid_yz_plane(ys: np.ndarray, zs: np.ndarray) -> np.ndarray:
    """Return flattened ``(ny * nz, 2)`` ``(y, z)`` coordinates for x-slice grid evaluation."""
    yy, zz = np.meshgrid(ys, zs, indexing="ij")
    return np.column_stack([yy.ravel(), zz.ravel()])


def _sigmoid_vdw_occupancy(
    dists: np.ndarray,
    radii: np.ndarray,
    steepness: float,
) -> np.ndarray:
    """Combine per-atom smooth sigmoid vdW occupancies into a union occupancy in ``[0, 1]``."""
    occ_atom = 1.0 / (1.0 + np.exp(np.clip(steepness * (dists - radii[None, :]), -40.0, 40.0)))
    return 1.0 - np.prod(1.0 - occ_atom, axis=1)


def _symmetric_chamfer_distance(pts_a: np.ndarray, pts_b: np.ndarray) -> float:
    """Compute symmetric mean nearest-neighbor (Chamfer) distance between two 3D point sets."""
    diff = pts_a[:, None, :] - pts_b[None, :, :]
    d = np.sqrt(np.einsum("ijk,ijk->ij", diff, diff))
    return 0.5 * (float(d.min(axis=1).mean()) + float(d.min(axis=0).mean()))


def _pairwise_disparity_weights(
    activities: np.ndarray,
    sim_comb: np.ndarray,
    eps: float,
) -> np.ndarray:
    """Precompute symmetric ``(n, n)`` pairwise disparity weights ``w[i, j] >= 0``."""
    n = len(activities)
    w_mat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            delta = abs(float(activities[i] - activities[j]))
            if delta <= 1e-12:
                continue
            w = delta / (1.0 - float(sim_comb[i, j]) + eps)
            w_mat[i, j] = w
            w_mat[j, i] = w
    return w_mat


def _normalize_cliff_layers(
    net_e: np.ndarray,
    net_h: np.ndarray,
    net_s: np.ndarray,
    scale_e: float,
    scale_h: float,
    scale_s: float,
) -> dict[str, np.ndarray]:
    """Normalize signed net electrostatic/hydrophobic/shape grids into the 4 cliff field layers."""
    elec_pos = np.clip(np.maximum(net_e, 0.0) / scale_e, 0.0, 1.0)
    elec_neg = np.clip(np.maximum(-net_e, 0.0) / scale_e, 0.0, 1.0)
    hf_norm = np.clip(np.maximum(net_h, 0.0) / scale_h, 0.0, 1.0)
    su_norm = np.clip(np.maximum(-net_s, 0.0) / scale_s, 0.0, 1.0)
    hydro_fav = np.where(hf_norm >= su_norm, hf_norm, 0.0)
    steric_unfav = np.where(su_norm > hf_norm, su_norm, 0.0)
    return {
        "ElecPos": elec_pos,
        "ElecNeg": elec_neg,
        "HydroFav": hydro_fav,
        "StericUnfav": steric_unfav,
    }


_DEFAULT_CLIFF_CHECKBOX_LABELS: dict[str, str] = {
    "ElecPos": "ElecPos (Blue)",
    "ElecNeg": "ElecNeg (Red)",
    "HydroFav": "HydroFav (Green)",
    "StericUnfav": "StericUnfav (Gold)",
}


def _cliff_checkbox_label(layer_name: str, hex_map: dict[str, str]) -> str:
    """Return default cliff checkbox label, or ``'<Layer> (<HEX>)'`` when color is overridden."""
    current_hex = hex_map.get(layer_name, FIELD_HEX_COLORS[layer_name]).upper()
    default_hex = FIELD_HEX_COLORS[layer_name].upper()
    if current_hex == default_hex:
        return _DEFAULT_CLIFF_CHECKBOX_LABELS[layer_name]
    return f"{layer_name} ({current_hex})"


def _resolve_viewer_layer_groups(init_layers: list[str]) -> tuple[list[str], list[str]]:
    """Return ``(active_group, explored_group)`` layer lists bound to the Active/Explored checkboxes."""
    active_sel = [l for l in init_layers if l in _ACTIVE_LAYERS]
    explored_sel = [l for l in init_layers if l in _EXPLORED_LAYERS]
    return (
        active_sel if active_sel else list(_ACTIVE_LAYERS),
        explored_sel if explored_sel else ["ExploredShape", "ExploredHydrophobic"],
    )


def _encode_u8_zrle(q: np.ndarray) -> bytes:
    """Losslessly zero-RLE encode a 1D ``uint8`` array (``0`` followed by run length ``1..255``)."""
    flat = np.asarray(q, dtype=np.uint8).ravel(order="C")
    n = flat.size
    if n == 0:
        return b""
    out = bytearray()
    nz = np.flatnonzero(flat)
    pos = 0
    for idx in nz.tolist():
        zrun = idx - pos
        while zrun > 0:
            chunk = 255 if zrun > 255 else zrun
            out.append(0)
            out.append(chunk)
            zrun -= chunk
        out.append(int(flat[idx]))
        pos = idx + 1
    zrun = n - pos
    while zrun > 0:
        chunk = 255 if zrun > 255 else zrun
        out.append(0)
        out.append(chunk)
        zrun -= chunk
    return bytes(out)


def _decode_u8_zrle(raw: bytes) -> np.ndarray:
    """Decode bytes produced by :func:`_encode_u8_zrle` back to a 1D ``uint8`` array."""
    out = bytearray()
    i = 0
    n = len(raw)
    while i < n:
        b = raw[i]
        if b == 0:
            if i + 1 >= n:
                raise ValueError("Truncated zero-RLE stream.")
            out.extend(bytes(raw[i + 1]))
            i += 2
        else:
            out.append(b)
            i += 1
    return np.frombuffer(bytes(out), dtype=np.uint8)


def _normalize_color_overrides(color: Optional[dict]) -> tuple[dict[str, tuple[float, float, float]], dict[str, str]]:
    rgb_map = resolve_color_palette(FIELD_COLORS, color)
    hex_map = dict(FIELD_HEX_COLORS)
    if color is not None:
        hex_map.update({k: rgb_to_hex(rgb_map[k], uppercase=True) for k in color})
    return rgb_map, hex_map


def _build_pocket_sels(residues) -> list[dict]:
    """Build deduplicated 3Dmol pocket residue selectors preserving non-empty insertion codes."""
    seen: set[tuple[str, int, str]] = set()
    pocket_sels: list[dict] = []
    for res in residues:
        if res["is_water"]:
            continue
        icode = res.get("insertion_code", "")
        rk = (res["chain"], int(res["residue_number"]), icode)
        if rk in seen:
            continue
        seen.add(rk)
        sel: dict[str, Union[str, int]] = {"model": 0, "resi": rk[1]}
        if rk[0]:
            sel["chain"] = rk[0]
        if icode:
            sel["icode"] = icode
        pocket_sels.append(sel)
    return pocket_sels


def _gaussian_kernel_1d(sigma_vox: float) -> np.ndarray:
    if sigma_vox <= 1e-6:
        return np.array([1.0], dtype=np.float64)
    radius = max(1, int(math.ceil(3.0 * sigma_vox)))
    x = np.arange(-radius, radius + 1, dtype=np.float64)
    k = np.exp(-0.5 * (x / sigma_vox) ** 2)
    return k / k.sum()


def _gaussian_smooth_3d(grid: np.ndarray, sigma_angstrom: float, spacing: float) -> np.ndarray:
    """Separable 3-pass 1D Gaussian smoothing implemented in pure NumPy."""
    sigma_vox = float(sigma_angstrom) / float(spacing)
    if sigma_vox <= 0.15:
        return grid.copy()
    kernel = _gaussian_kernel_1d(sigma_vox)
    pad = len(kernel) // 2
    out = np.asarray(grid, dtype=np.float64)
    for axis in range(3):
        moved = np.moveaxis(out, axis, -1)
        padded = np.pad(moved, [(0, 0)] * (moved.ndim - 1) + [(pad, pad)], mode="edge")
        flat = padded.reshape(-1, padded.shape[-1])
        res = np.empty((flat.shape[0], moved.shape[-1]), dtype=np.float64)
        for idx, weight in enumerate(kernel):
            if idx == 0:
                res[:] = weight * flat[:, : moved.shape[-1]]
            else:
                res += weight * flat[:, idx : idx + moved.shape[-1]]
        out = np.moveaxis(res.reshape(moved.shape), -1, axis)
    return out


def _build_shared_grid(
    mols: list[Chem.Mol],
    spacing: float = 0.5,
    padding: float = 3.5,
) -> tuple[np.ndarray, tuple[int, int, int], float]:
    """Compute a shared 3D bounding-box grid covering all molecules plus padding."""
    spacing_val = _validate_finite_float(spacing, "spacing", gt=0.0)
    padding_val = _validate_finite_float(padding, "padding", ge=0.0)

    all_coords = []
    for mol in mols:
        conf = mol.GetConformer()
        pts = np.asarray(conf.GetPositions(), dtype=np.float64)
        if pts.size:
            all_coords.append(pts)
    if not all_coords:
        raise ValueError("Cannot construct 3D field grid: molecules contain no atomic coordinates.")

    stacked = np.vstack(all_coords)
    mins = stacked.min(axis=0) - padding_val
    maxs = stacked.max(axis=0) + padding_val
    shape = tuple(int(math.ceil((maxs[k] - mins[k]) / spacing_val)) + 1 for k in range(3))
    n_voxels = shape[0] * shape[1] * shape[2]
    if n_voxels > _MAX_GRID_VOXELS:
        raise ValueError(
            f"Shared 3D field grid has {n_voxels:,} voxels (shape={shape}, spacing={spacing_val} Å), "
            f"exceeding the safety limit ({_MAX_GRID_VOXELS:,}). Ensure all molecules are aligned in "
            "the same coordinate frame (or pass align='o3a' / align='mcs') or increase spacing."
        )
    return mins, shape, spacing_val


def _ensure_complete_hs(mol: Chem.Mol) -> Chem.Mol:
    """Return a copy of ``mol`` with any missing implicit hydrogens added in 3D."""
    mol_copy = Chem.Mol(mol)
    if any(a.GetNumImplicitHs() > 0 for a in mol_copy.GetAtoms()):
        return Chem.AddHs(mol_copy, addCoords=True)
    return mol_copy


def _mmff94_charges(mol_h: Chem.Mol) -> Optional[np.ndarray]:
    """Return finite MMFF94 partial charges for ``mol_h``, or ``None`` if unavailable."""
    try:
        mmff_props = AllChem.MMFFGetMoleculeProperties(mol_h)
        if mmff_props is None:
            return None
        n_all = mol_h.GetNumAtoms()
        raw_q = [float(mmff_props.GetMMFFPartialCharge(i)) for i in range(n_all)]
        if all(math.isfinite(v) for v in raw_q):
            return np.array(raw_q, dtype=np.float64)
        return None
    except Exception:
        return None


def _compute_charges_and_lipophilicity(
    mol: Chem.Mol,
    charge_method: str = "auto",
) -> tuple[Chem.Mol, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute MMFF94 / Gasteiger atomic partial charges and Wildman-Crippen group logP.

    Returns ``(mol_h, pos_all, q_all, rvdw_all, pos_heavy, rvdw_heavy, signed_logp_weights)``.
    """
    if not isinstance(charge_method, str) or charge_method.lower() not in ("auto", "mmff", "gasteiger"):
        raise ValueError(
            f"Unsupported charge_method={charge_method!r}. Expected 'auto', 'mmff', or 'gasteiger'."
        )
    method = charge_method.lower()

    mol_h = _ensure_complete_hs(mol)

    n_all = mol_h.GetNumAtoms()
    charges = _mmff94_charges(mol_h) if method in ("auto", "mmff") else None
    if charges is None:
        if method == "mmff":
            mol_name = (
                mol_h.GetProp("_Name").strip()
                if mol_h.HasProp("_Name") and mol_h.GetProp("_Name").strip()
                else "molecule"
            )
            warnings.warn(
                f"MMFF94 partial charges unavailable for {mol_name!r}; falling back to Gasteiger charges.",
                UserWarning,
                stacklevel=2,
            )
        charges = np.zeros(n_all, dtype=np.float64)
        AllChem.ComputeGasteigerCharges(mol_h)
        for i in range(n_all):
            atom = mol_h.GetAtomWithIdx(i)
            val = float(atom.GetProp("_GasteigerCharge")) if atom.HasProp("_GasteigerCharge") else 0.0
            charges[i] = val if math.isfinite(val) else 0.0

    crippen = rdMolDescriptors._CalcCrippenContribs(mol_h)
    atom_logp = np.array([float(c[0]) if math.isfinite(c[0]) else 0.0 for c in crippen], dtype=np.float64)

    # Fold explicit H Crippen logP onto bonded heavy atoms for clean group lipophilicity
    group_logp = atom_logp.copy()
    heavy_indices: list[int] = []
    for atom in mol_h.GetAtoms():
        idx = atom.GetIdx()
        if atom.GetAtomicNum() == 1:
            nbrs = atom.GetNeighbors()
            if nbrs:
                group_logp[nbrs[0].GetIdx()] += atom_logp[idx]
        else:
            heavy_indices.append(idx)

    pt = Chem.GetPeriodicTable()
    conf = mol_h.GetConformer()
    pos_all = np.asarray(conf.GetPositions(), dtype=np.float64)
    rvdw_all = np.array([float(pt.GetRvdw(a.GetAtomicNum())) for a in mol_h.GetAtoms()], dtype=np.float64)

    heavy_idx_arr = np.array(heavy_indices, dtype=int)
    pos_heavy = pos_all[heavy_idx_arr]
    rvdw_heavy = rvdw_all[heavy_idx_arr]
    lip_weights = group_logp[heavy_idx_arr]

    return mol_h, pos_all, charges, rvdw_all, pos_heavy, rvdw_heavy, lip_weights


_ELEC_LAYERS = frozenset({"ElecPos", "ElecNeg", "ActivePos", "ActiveNeg", "ExploredPos", "ExploredNeg"})
_DEFAULT_ELEC_TRANSPARENCY = 0.28
_DEFAULT_CORE_TRANSPARENCY = 0.48


def _prune_small_components(
    grid: np.ndarray,
    isolevel: float,
    spacing: float,
    min_blob_volume: float = 2.5,
) -> np.ndarray:
    """Zero out disconnected isosurface islands smaller than ``min_blob_volume`` Å³."""
    if min_blob_volume <= 0.0 or isolevel <= 0.0:
        return grid
    min_voxels = max(1, int(math.ceil(float(min_blob_volume) / (float(spacing) ** 3))))
    if min_voxels <= 1:
        return grid
    above = np.argwhere(grid >= isolevel)
    if len(above) == 0:
        return grid

    pts = set(map(tuple, above))
    small_voxels: list[tuple[int, int, int]] = []
    while pts:
        seed = pts.pop()
        comp = [seed]
        stack = [seed]
        while stack:
            x, y, z = stack.pop()
            for dx, dy, dz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                nb = (x + dx, y + dy, z + dz)
                if nb in pts:
                    pts.remove(nb)
                    comp.append(nb)
                    stack.append(nb)
        if len(comp) < min_voxels:
            small_voxels.extend(comp)

    if not small_voxels:
        return grid
    cleaned = grid.copy()
    idx = tuple(np.array(small_voxels, dtype=int).T)
    cleaned[idx] = 0.0
    return cleaned


def _compute_molecule_fields(
    mol: Chem.Mol,
    origin: np.ndarray,
    shape: tuple[int, int, int],
    spacing: float,
    smooth_sigma: float = 0.50,
    charge_method: str = "auto",
) -> dict[str, np.ndarray]:
    """
    Compute 3D outer-shell electrostatic, compact hydrophobic, and smooth vdW shape grids for one molecule.
    """
    _, pos_all, charges, rvdw_all, pos_heavy, _, lip_weights = _compute_charges_and_lipophilicity(
        mol, charge_method=charge_method
    )
    _, ny, nz = shape
    xs, ys, zs = _grid_axes(origin, shape, spacing)
    yz_flat = _grid_yz_plane(ys, zs)  # (ny*nz, 2)

    elec_grid = np.zeros(shape, dtype=np.float64)
    hydro_grid = np.zeros(shape, dtype=np.float64)
    shape_grid = np.zeros(shape, dtype=np.float64)

    lip_mask = np.abs(lip_weights) > 1e-6
    pos_lip = pos_heavy[lip_mask]
    w_lip = lip_weights[lip_mask]

    # Push electrostatic inner cutoff outside vdW surface so +/- electrostatics form crisp outer crescent shells
    inner_elec_radii = 1.18 * rvdw_all
    inv_2sig_h2 = 1.0 / (2.0 * (0.95 ** 2))
    inv_2sig_taper2 = 1.0 / (2.0 * (0.85 ** 2))
    coulomb_scale = 332.0637 / 4.0  # distance-screened kcal/mol/e scale

    pts = np.empty((yz_flat.shape[0], 3), dtype=np.float64)
    pts[:, 1:] = yz_flat
    for ix, xval in enumerate(xs):
        pts[:, 0] = xval

        # All-atom distances: (M, N_all)
        diff_all = pts[:, None, :] - pos_all[None, :, :]
        d2_all = np.einsum("ijk,ijk->ij", diff_all, diff_all)
        d_all = np.sqrt(d2_all)

        # Smooth vdW shape occupancy in [0, 1]
        shape_grid[ix] = _sigmoid_vdw_occupancy(d_all, rvdw_all, 4.0).reshape(ny, nz)

        # Exterior interaction-shell mask for electrostatics (cupped crescents outside vdW surface)
        s_core = _sigmoid_vdw_occupancy(d_all, inner_elec_radii, 5.5)
        d_min = d_all.min(axis=1)
        outer_taper = np.exp(-np.maximum(d_min - 2.3, 0.0) ** 2 * inv_2sig_taper2)
        shell_mask = (1.0 - s_core) * outer_taper

        # Softened screened Coulomb potential
        inv_r = 1.0 / np.sqrt(d2_all + 1.0)
        pot = (inv_r * np.exp(-d_all / 6.0)) @ charges
        elec_grid[ix] = (coulomb_scale * pot * shell_mask).reshape(ny, nz)

        # Compact Wildman-Crippen hydrophobic Gaussian density hugging lipophilic atoms
        if len(w_lip) > 0:
            diff_lip = pts[:, None, :] - pos_lip[None, :, :]
            d2_lip = np.einsum("ijk,ijk->ij", diff_lip, diff_lip)
            h_slice = np.exp(-d2_lip * inv_2sig_h2) @ w_lip
            hydro_grid[ix] = h_slice.reshape(ny, nz)

    elec_grid = _gaussian_smooth_3d(elec_grid, smooth_sigma, spacing)
    hydro_grid = _gaussian_smooth_3d(np.maximum(hydro_grid, 0.0), smooth_sigma, spacing)

    return {
        "electrostatic": elec_grid,
        "hydrophobic": hydro_grid,
        "shape": shape_grid,
    }


def _compute_protein_occupancy_grid(
    prot_coords: np.ndarray,
    prot_radii: np.ndarray,
    origin: np.ndarray,
    shape: tuple[int, int, int],
    spacing: float,
) -> np.ndarray:
    """Compute smooth receptor steric occupancy [0, 1] on the shared ligand grid."""
    if len(prot_coords) == 0:
        return np.zeros(shape, dtype=np.float64)

    nx, ny, nz = shape
    upper = origin + np.array([nx - 1, ny - 1, nz - 1], dtype=np.float64) * spacing
    margin = 3.5
    in_box = np.all((prot_coords >= origin - margin) & (prot_coords <= upper + margin), axis=1)
    p_coords = prot_coords[in_box]
    p_radii = np.maximum(prot_radii[in_box] - 0.35, 0.8)
    if len(p_coords) == 0:
        return np.zeros(shape, dtype=np.float64)

    xs, ys, zs = _grid_axes(origin, shape, spacing)
    yz_flat = _grid_yz_plane(ys, zs)

    occ_grid = np.zeros(shape, dtype=np.float64)
    pts = np.empty((yz_flat.shape[0], 3), dtype=np.float64)
    pts[:, 1:] = yz_flat
    for ix, xval in enumerate(xs):
        near_x = np.abs(p_coords[:, 0] - xval) <= 4.0
        if not np.any(near_x):
            continue
        sub_c = p_coords[near_x]
        sub_r = p_radii[near_x]
        pts[:, 0] = xval
        diff = pts[:, None, :] - sub_c[None, :, :]
        d = np.sqrt(np.einsum("ijk,ijk->ij", diff, diff))
        occ_grid[ix] = _sigmoid_vdw_occupancy(d, sub_r, 5.0).reshape(ny, nz)
    return occ_grid


def grid_to_opendx(
    grid: np.ndarray,
    origin: np.ndarray,
    spacing: float,
    label: str = "field",
) -> str:
    """
    Serialize a 3D NumPy grid ``(nx, ny, nz)`` into standard OpenDX (``.dx``) text format.

    OpenDX iterates ``x`` outermost, ``y`` middle, and ``z`` innermost (matching C-order flatten).

    :param grid: np.ndarray
        3D scalar grid of shape ``(nx, ny, nz)``.
    :param origin: np.ndarray
        Grid origin ``(ox, oy, oz)`` in Ångströms.
    :param spacing: float
        Uniform voxel spacing in Ångströms.
    :param label: str
        Optional field comment label.
    :return: str
        OpenDX volumetric grid text compatible with PyMOL and 3Dmol.js.
    """
    arr = np.asarray(grid, dtype=np.float64)
    nx, ny, nz = arr.shape
    n_items = nx * ny * nz
    flat = arr.ravel(order="C")

    lines = [
        f"# OpenDX volumetric field ({label}) generated by pharmacophore-toolkit",
        f"object 1 class gridpositions counts {nx} {ny} {nz}",
        f"origin {origin[0]:.5f} {origin[1]:.5f} {origin[2]:.5f}",
        f"delta {spacing:.5f} 0.00000 0.00000",
        f"delta 0.00000 {spacing:.5f} 0.00000",
        f"delta 0.00000 0.00000 {spacing:.5f}",
        f"object 2 class gridconnections counts {nx} {ny} {nz}",
        f"object 3 class array type double rank 0 items {n_items} data follows",
    ]
    for i in range(0, n_items, 3):
        chunk = flat[i : i + 3]
        lines.append(" ".join(f"{v:.5f}" for v in chunk))
    lines.append('attribute "dep" string "positions"')
    lines.append('object "regular positions regular connections" class field')
    lines.append('component "positions" value 1')
    lines.append('component "connections" value 2')
    lines.append('component "data" value 3')
    return "\n".join(lines) + "\n"


def encode_grid_compact(grid: np.ndarray) -> dict[str, Union[list[int], float, str]]:
    """
    Encode a 3D NumPy grid using 16-bit uniform quantization, zlib compression, and base64.

    :param grid: np.ndarray
        3D scalar grid of shape ``(nx, ny, nz)``.
    :return: dict
        Dictionary with ``shape``, ``vmin``, ``vmax``, and ``b64`` payload.
    """
    arr = np.asarray(grid, dtype=np.float64)
    if arr.size and not np.all(np.isfinite(arr)):
        raise ValueError("Grid contains non-finite values (NaN or Inf).")
    vmin = float(arr.min()) if arr.size else 0.0
    vmax = float(arr.max()) if arr.size else 0.0
    span = vmax - vmin
    if span <= 1e-12:
        q = np.zeros(arr.size, dtype=">u2")
    else:
        scaled = np.clip((arr.ravel(order="C") - vmin) / span, 0.0, 1.0)
        q = np.round(scaled * 65535.0).astype(">u2")
    compressed = zlib.compress(q.tobytes(), level=9)
    return {
        "shape": [int(d) for d in arr.shape],
        "vmin": round(vmin, 6),
        "vmax": round(vmax, 6),
        "b64": base64.b64encode(compressed).decode("ascii"),
    }


def decode_grid_compact(payload: dict) -> np.ndarray:
    """Decode a payload created by :func:`encode_grid_compact` back to a float64 3D array."""
    shape = tuple(int(d) for d in payload["shape"])
    vmin = float(payload["vmin"])
    vmax = float(payload["vmax"])
    raw = zlib.decompress(base64.b64decode(payload["b64"].encode("ascii")))
    n_items = shape[0] * shape[1] * shape[2]
    ints = struct.unpack(f">{n_items}H", raw)
    arr = np.asarray(ints, dtype=np.float64)
    if vmax > vmin:
        arr = vmin + (arr / 65535.0) * (vmax - vmin)
    else:
        arr.fill(vmin)
    return arr.reshape(shape)


def _shape_tanimoto_matrix(shape_grids: list[np.ndarray]) -> np.ndarray:
    """Compute pairwise 3D continuous shape Tanimoto similarity from voxel grids."""
    vecs = np.vstack([g.ravel() for g in shape_grids])  # (n, V)
    dots = vecs @ vecs.T
    norms = np.diag(dots)
    denom = norms[:, None] + norms[None, :] - dots
    sim = np.where(denom > 1e-12, dots / np.maximum(denom, 1e-12), 1.0)
    sim = np.clip(sim, 0.0, 1.0)
    np.fill_diagonal(sim, 1.0)
    return sim


def _align_3d_series(
    mols: list[Chem.Mol],
    method: str,
    ref_idx: int = 0,
) -> list[Chem.Mol]:
    """Return 3D-aligned copies of ``mols`` onto ``mols[ref_idx]`` via 'o3a' or 'mcs'."""
    mode = method.strip().lower()
    if mode not in ("o3a", "mcs"):
        raise ValueError(f"Unsupported align={method!r}. Expected None, 'o3a', or 'mcs'.")
    if not (0 <= ref_idx < len(mols)):
        raise IndexError(f"align_ref={ref_idx} out of range for {len(mols)} molecules.")

    aligned = [Chem.Mol(m) for m in mols]
    ref_mol = aligned[ref_idx]

    if mode == "o3a":
        for i, mol in enumerate(aligned):
            if i == ref_idx:
                continue
            try:
                o3a = rdMolAlign.GetO3A(mol, ref_mol)
                o3a.Align()
            except Exception:
                o3a = rdMolAlign.GetCrippenO3A(mol, ref_mol)
                o3a.Align()
        return aligned

    # MCS-based 3D Kabsch alignment (matching heavy atoms cleanly even with explicit Hs)
    no_h_mols = []
    h2f_maps = []
    for mol in aligned:
        stripped, _, h2f = strip_hs_with_index_map(mol)
        no_h_mols.append(stripped)
        h2f_maps.append(h2f)

    mcs_res = rdFMCS.FindMCS(no_h_mols, ringMatchesRingOnly=True, completeRingsOnly=True)
    if mcs_res.numAtoms < 3:
        warnings.warn(
            f"MCS has only {mcs_res.numAtoms} atoms; falling back to O3A 3D alignment.",
            RuntimeWarning,
            stacklevel=3,
        )
        return _align_3d_series(mols, method="o3a", ref_idx=ref_idx)

    mcs_smarts = Chem.MolFromSmarts(mcs_res.smartsString)
    ref_match_no_h = no_h_mols[ref_idx].GetSubstructMatch(mcs_smarts)
    if not ref_match_no_h:
        return _align_3d_series(mols, method="o3a", ref_idx=ref_idx)
    ref_match = [h2f_maps[ref_idx][idx] for idx in ref_match_no_h]
    ref_heavy_indices = list(h2f_maps[ref_idx].values())
    ref_heavy_pts = np.asarray(ref_mol.GetConformer().GetPositions(), dtype=np.float64)[ref_heavy_indices]

    for i, mol in enumerate(aligned):
        if i == ref_idx:
            continue
        matches_no_h = no_h_mols[i].GetSubstructMatches(mcs_smarts, uniquify=False, maxMatches=256)
        valid_matches = [m for m in matches_no_h if len(m) == len(ref_match) and len(m) >= 3]
        if not valid_matches:
            o3a = rdMolAlign.GetCrippenO3A(mol, ref_mol)
            o3a.Align()
            continue

        candidates: list[tuple[float, np.ndarray]] = []
        for match_no_h in valid_matches:
            prb_match = [h2f_maps[i][idx] for idx in match_no_h]
            atom_map = list(zip(prb_match, ref_match))
            try:
                rmsd, mat = rdMolAlign.GetAlignmentTransform(mol, ref_mol, atomMap=atom_map)
                candidates.append((float(rmsd), np.asarray(mat, dtype=np.float64)))
            except RuntimeError:
                continue

        if not candidates:
            o3a = rdMolAlign.GetCrippenO3A(mol, ref_mol)
            o3a.Align()
            continue

        min_rmsd = min(r for r, _ in candidates)
        near_optimal = [(r, m) for r, m in candidates if r <= min_rmsd + 0.05]
        if len(near_optimal) == 1:
            best_mat = near_optimal[0][1]
        else:
            prb_heavy_indices = list(h2f_maps[i].values())
            prb_heavy_pts = np.asarray(mol.GetConformer().GetPositions(), dtype=np.float64)[prb_heavy_indices]
            best_score = (float("inf"), float("inf"))
            best_mat = near_optimal[0][1]
            for rmsd, mat in near_optimal:
                transformed = prb_heavy_pts @ mat[:3, :3].T + mat[:3, 3]
                chamfer = _symmetric_chamfer_distance(transformed, ref_heavy_pts)
                score = (chamfer, rmsd)
                if score < best_score:
                    best_score = score
                    best_mat = mat

        rdMolTransforms.TransformConformer(mol.GetConformer(), best_mat)
    return aligned


def _load_mols_input(
    mols: Union[str, os.PathLike, list[Chem.Mol], tuple[Chem.Mol, ...]],
) -> list[Chem.Mol]:
    if isinstance(mols, (str, os.PathLike)):
        path_str = os.fspath(mols)
        if not os.path.isfile(path_str):
            raise FileNotFoundError(f"3D ligand file not found: {path_str!r}")
        supplier = Chem.SDMolSupplier(path_str, removeHs=False)
        loaded = [Chem.Mol(m) for m in supplier if m is not None]
        if not loaded:
            raise ValueError(f"No valid molecules could be parsed from {path_str!r}.")
        return loaded
    if isinstance(mols, (list, tuple)):
        loaded = []
        for idx, m in enumerate(mols):
            if not isinstance(m, Chem.Mol):
                raise TypeError(f"Expected RDKit Chem.Mol at mols[{idx}], got {type(m).__name__}.")
            loaded.append(Chem.Mol(m))
        if not loaded:
            raise ValueError("mols sequence cannot be empty.")
        return loaded
    raise TypeError("mols must be a path to a 3D .sdf file or a sequence of RDKit Chem.Mol objects.")


_POSE_SUFFIX_RE = re.compile(r"(?:_(?:pose|conf)_?|_)\d+$", flags=re.IGNORECASE)


def _match_mols_to_data(
    df: pd.DataFrame,
    raw_mols: list[Chem.Mol],
    smi_col: str,
    name_col: Optional[str],
) -> tuple[list[Chem.Mol], list[str]]:
    """Match loaded 3D molecules to ``df`` rows via exact ``_Name``, canonical SMILES, pose stem, or row order."""
    n_rows = len(df)
    if name_col is not None and name_col in df.columns:
        row_names = [str(v).strip() for v in df[name_col].tolist()]
    else:
        row_names = [f"Mol_{i}" for i in range(n_rows)]

    has_smi_col = smi_col in df.columns
    ref_mols: Optional[list[Optional[Chem.Mol]]] = None
    df_can_iso: Optional[list[Optional[str]]] = None
    if has_smi_col:
        ref_mols = [Chem.MolFromSmiles(str(smi)) for smi in df[smi_col].tolist()]
        df_can_iso = [
            Chem.MolToSmiles(r, canonical=True, isomericSmiles=True) if r is not None else None
            for r in ref_mols
        ]

    raw_no_h = [Chem.RemoveHs(Chem.Mol(m)) for m in raw_mols]
    raw_can_iso = [Chem.MolToSmiles(m, canonical=True, isomericSmiles=True) for m in raw_no_h]

    def _finalize(src_indices: list[int]) -> tuple[list[Chem.Mol], list[str]]:
        matched = []
        for rn, idx in zip(row_names, src_indices):
            mc = Chem.Mol(raw_mols[idx])
            mc.SetProp("_Name", rn)
            matched.append(mc)
        return matched, row_names

    def _has_conflicting_duplicate(src_indices: list[int]) -> bool:
        seen_src: dict[int, int] = {}
        for row_idx, src_idx in enumerate(src_indices):
            prev_row = seen_src.get(src_idx)
            if prev_row is None:
                seen_src[src_idx] = row_idx
                continue
            if (
                df_can_iso is not None
                and df_can_iso[row_idx] is not None
                and df_can_iso[prev_row] is not None
            ):
                if df_can_iso[row_idx] != df_can_iso[prev_row]:
                    return True
            elif row_names[row_idx] != row_names[prev_row]:
                return True
        return False

    # Build exact, case-insensitive, and strict pose-suffix stem lookup indices
    idx_by_name: dict[str, int] = {}
    idx_by_lower: dict[str, int] = {}
    idx_by_stem: dict[str, int] = {}
    stem_smiles: dict[str, str] = {}
    ambiguous_stems: set[str] = set()
    for idx, (m, can) in enumerate(zip(raw_mols, raw_can_iso)):
        nm = extract_mol_name(m)
        if not nm:
            continue
        idx_by_name.setdefault(nm, idx)
        idx_by_lower.setdefault(nm.lower(), idx)
        if _POSE_SUFFIX_RE.search(nm):
            stem = _POSE_SUFFIX_RE.sub("", nm).rstrip("_").lower()
            if stem and stem not in ambiguous_stems:
                if stem not in idx_by_stem:
                    idx_by_stem[stem] = idx
                    stem_smiles[stem] = can
                elif stem_smiles[stem] != can:
                    ambiguous_stems.add(stem)
                    idx_by_stem.pop(stem, None)

    # 1. Exact or case-insensitive match via SDF _Name
    if idx_by_name:
        tier1 = [
            idx_by_name[rn] if rn in idx_by_name else idx_by_lower.get(rn.lower())
            for rn in row_names
        ]
        if all(i is not None for i in tier1) and not _has_conflicting_duplicate(tier1):
            return _finalize(tier1)

    # 2. Match by canonical SMILES (isomeric first, then non-isomeric if all rows map uniquely)
    if ref_mols is not None and all(r is not None for r in ref_mols):
        for isomeric in (True, False):
            df_cans = (
                df_can_iso
                if isomeric
                else [Chem.MolToSmiles(r, canonical=True, isomericSmiles=False) for r in ref_mols]
            )
            if not isomeric and len(set(df_cans)) != len(df_cans):
                continue
            raw_cans = (
                raw_can_iso
                if isomeric
                else [Chem.MolToSmiles(m, canonical=True, isomericSmiles=False) for m in raw_no_h]
            )
            idx_by_smi: dict[str, int] = {}
            for idx, can in enumerate(raw_cans):
                idx_by_smi.setdefault(can, idx)
            if all(can in idx_by_smi for can in df_cans):
                return _finalize([idx_by_smi[can] for can in df_cans])

    # 3. Strict pose-suffix stem fallback (exact -> lower -> unambiguous stem)
    if idx_by_stem:
        tier3 = [
            idx_by_name[rn]
            if rn in idx_by_name
            else (
                idx_by_lower[rn.lower()]
                if rn.lower() in idx_by_lower
                else idx_by_stem.get(rn.lower())
            )
            for rn in row_names
        ]
        if all(i is not None for i in tier3) and not _has_conflicting_duplicate(tier3):
            return _finalize(tier3)

    # 4. Fallback: match by row order when counts agree
    if len(raw_mols) == n_rows:
        if has_smi_col:
            warnings.warn(
                "Could not align 3D molecules to data by SDF _Name or canonical SMILES; "
                "falling back to row-order matching. Ensure SDF _Name headers match the "
                "compound ID column (or verify row order) to avoid activity/structure mismatches.",
                RuntimeWarning,
                stacklevel=3,
            )
        return _finalize(list(range(n_rows)))

    raise ValueError(
        f"Could not match {len(raw_mols)} 3D molecules to {n_rows} rows in data. "
        "Ensure SDF _Name titles match the compound ID column, canonical SMILES match, "
        "or provide molecules in exact table order."
    )


class Cliffs:
    """
    3D volumetric activity-cliff analysis and binding-site field SAR for aligned ligand series.

    Computes 3D molecular interaction fields (MMFF94/Gasteiger electrostatics, Wildman-Crippen
    hydrophobicity, and vdW shape occupancy) across 2+ aligned 3D ligands with bioactivity values,
    producing:

    - Activity cliff volumetric fields (``ElecPos``, ``ElecNeg``, ``HydroFav``, ``StericUnfav``) in both
      consensus (``mode='consensus'``) and focus-scaled (``mode='molecule'``) modes,
    - Active-ligand fields (``ActiveNeg``, ``ActivePos``, ``ActiveHydrophobic``),
    - Regions-explored envelopes (``ExploredShape``, ``ExploredHydrophobic``, ``ExploredNeg``,
      ``ExploredPos``) and quantitative ``novelty_scores()``,
    - Optional receptor binding-site cavity sculpting and ranked residue cliff attribution
      (``pocket_summary()``) bridged with :class:`pharmacophore.PLI`,
    - Self-contained drag-and-drop PyMOL ``.pml`` isosurface scripts (``output_cliffs()``), and
    - Interactive 3D volumetric viewers for Jupyter and Marimo (``view_cliffs()``).
    """

    def __init__(
        self,
        data: pd.DataFrame,
        mols: Union[str, os.PathLike, list[Chem.Mol], tuple[Chem.Mol, ...]],
        smi_col: str = "smiles",
        act_col: str = "activity",
        name_col: Optional[str] = None,
        units: str = "nM",
        protein_path: Optional[Union[str, os.PathLike]] = None,
        align: Optional[str] = None,
        align_ref: int = 0,
        spacing: float = 0.5,
        padding: float = 3.5,
        type: str = "jupyter",
    ):
        """
        Initialize a 3D volumetric :class:`Cliffs` analyzer.

        :param data: pd.DataFrame
            DataFrame containing compound identifiers, SMILES strings, and activity measurements.
        :param mols: Union[str, os.PathLike, list[Chem.Mol], tuple[Chem.Mol, ...]]
            Path to a multi-molecule 3D ``.sdf`` file or sequence of 3D RDKit ``Chem.Mol`` objects.
        :param smi_col: str
            Column name in ``data`` containing SMILES strings. Defaults to ``'smiles'``.
        :param act_col: str
            Column name in ``data`` containing activity values. Defaults to ``'activity'``.
        :param name_col: Optional[str]
            Column name containing compound names/IDs. Auto-detects ``'name'``, ``'chembl_id'``,
            ``'mol_name'``, ``'compound'``, or ``'id'`` when omitted.
        :param units: str
            Units for ``act_col``. Accepts ``'nM'``, ``'uM'``/``'µM'``, ``'mM'``, ``'%'``, or
            higher-is-better scales (``'pIC50'``, ``'pKi'``, ``'pEC50'``, ``'pKd'``, ``'raw'``).
        :param protein_path: Optional[Union[str, os.PathLike]]
            Optional receptor ``.pdb`` file path in the same coordinate frame as ``mols``.
        :param align: Optional[str]
            Optional 3D alignment mode (``'o3a'`` or ``'mcs'``) applied to copies of ``mols`` when
            starting from unaligned conformers. Defaults to ``None`` (preserve docked/aligned poses).
        :param align_ref: int
            0-based reference molecule index used when ``align`` is not ``None``. Defaults to ``0``.
        :param spacing: float
            Uniform 3D voxel spacing in Ångströms. Defaults to ``0.5``.
        :param padding: float
            Bounding-box margin around all ligands in Ångströms. Defaults to ``3.5``.
        :param type: str
            Notebook viewer backend: ``'jupyter'`` (default) or ``'marimo'``.
        """
        if not isinstance(type, str) or type.strip().lower() not in ("jupyter", "marimo"):
            raise ValueError("Only 'jupyter' or 'marimo' accepted for type!")
        if not isinstance(data, pd.DataFrame) or len(data) < 2:
            raise ValueError("data must be a pandas DataFrame with at least 2 compounds.")
        if act_col not in data.columns:
            raise KeyError(f"Activity column {act_col!r} not found in data.")

        self.type = type.strip().lower()
        self.smi_col = smi_col
        self.act_col = act_col
        self.units = units
        self.spacing = _validate_finite_float(spacing, "spacing", gt=0.0)
        self.padding = _validate_finite_float(padding, "padding", ge=0.0)
        self.protein_path = os.fspath(protein_path) if protein_path is not None else None

        df = data.copy().reset_index(drop=True)
        self.name_col = _resolve_name_col(df, name_col)

        coerced = coerce_activity_array(df[act_col])
        df[act_col] = coerced

        potency = to_pscale(coerced.tolist(), units)
        df["pActivity"] = potency
        if "pIC50" not in df.columns:
            df["pIC50"] = potency
        self.data = df
        self._activities = np.asarray(potency, dtype=np.float64)

        raw_mols = _load_mols_input(mols)
        matched_mols, mol_names = _match_mols_to_data(df, raw_mols, smi_col=smi_col, name_col=self.name_col)
        if len(matched_mols) < 2:
            raise ValueError("At least 2 3D molecules are required for Cliffs analysis.")

        # Validate 3D conformers
        for idx, m in enumerate(matched_mols):
            if m.GetNumConformers() == 0:
                raise ValueError(
                    f"Molecule {mol_names[idx]!r} (index {idx}) has no 3D conformer. "
                    "Load docked 3D poses or embed 3D coordinates before initializing Cliffs."
                )
            conf = m.GetConformer()
            pos = np.asarray(conf.GetPositions(), dtype=np.float64)
            if pos.shape[0] > 0 and not conf.Is3D() and float(np.ptp(pos[:, 2])) < 1e-4:
                raise ValueError(
                    f"Molecule {mol_names[idx]!r} (index {idx}) appears to have only 2D coordinates (flat z=0)."
                )

        if align is not None:
            matched_mols = _align_3d_series(matched_mols, method=align, ref_idx=align_ref)
        else:
            # Warn when poses look severely unaligned
            centroids = np.array(
                [np.asarray(m.GetConformer().GetPositions(), dtype=np.float64).mean(axis=0) for m in matched_mols]
            )
            max_sep = float(np.max(np.linalg.norm(centroids[:, None, :] - centroids[None, :, :], axis=2)))
            if max_sep > 18.0:
                warnings.warn(
                    f"Ligand centroids span {max_sep:.1f} Å; poses may not be aligned in a common frame. "
                    "Pass align='o3a' or align='mcs' if starting from unaligned conformers.",
                    RuntimeWarning,
                    stacklevel=2,
                )

        self.mols: list[Chem.Mol] = matched_mols
        self.mol_names: list[str] = mol_names
        self._mols_no_h: list[Chem.Mol] = [Chem.RemoveHs(Chem.Mol(m)) for m in self.mols]

        # Optional receptor context via PLI
        self._pli = None
        self._prot_coords = np.empty((0, 3), dtype=np.float64)
        self._prot_radii = np.empty((0,), dtype=np.float64)
        if self.protein_path is not None:
            from pharmacophore.pli import PLI

            self._pli = PLI(self.protein_path, self.mols, add_hs=False)
            prot = self._pli.protein
            prot_conf = prot.GetConformer()
            pt = Chem.GetPeriodicTable()
            seen_atoms: set[int] = set()
            coords_list = []
            radii_list = []
            for res in self._pli._get_pocket_residues(include_waters=False):
                for a_idx in res["heavy_atom_indices"]:
                    if a_idx in seen_atoms:
                        continue
                    seen_atoms.add(a_idx)
                    p = prot_conf.GetAtomPosition(a_idx)
                    coords_list.append([float(p.x), float(p.y), float(p.z)])
                    radii_list.append(float(pt.GetRvdw(prot.GetAtomWithIdx(a_idx).GetAtomicNum())))
            if coords_list:
                self._prot_coords = np.asarray(coords_list, dtype=np.float64)
                self._prot_radii = np.asarray(radii_list, dtype=np.float64)

        # Lazy caches
        self.origin: Optional[np.ndarray] = None
        self.grid_shape: Optional[tuple[int, int, int]] = None
        self._charge_method: str = "mmff"
        self._mol_fields: Optional[list[dict[str, np.ndarray]]] = None
        self._protein_occ_grid: Optional[np.ndarray] = None
        self._protein_pdb_data: Optional[str] = None
        self._pocket_sels_cache: Optional[list[dict]] = None
        self._sim_cache: dict[tuple, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        self._fields_cache: dict[tuple, dict[str, np.ndarray]] = {}
        self._base_fields_cache: dict[bool, dict[str, np.ndarray]] = {}
        self._pli_contact_cache: dict[float, pd.DataFrame] = {}

    def _resolve_mol_index(self, mol: Union[int, str]) -> int:
        return resolve_mol_index(
            mol,
            self.mol_names,
            allow_negative=False,
            not_found_exc=ValueError,
            label="Molecule",
        )

    def _ensure_mol_fields(self) -> None:
        if self._mol_fields is not None:
            return
        mols_h = [_ensure_complete_hs(m) for m in self.mols]
        failed_names = [
            nm for nm, mh in zip(self.mol_names, mols_h) if _mmff94_charges(mh) is None
        ]
        if failed_names:
            self._charge_method = "gasteiger"
            warnings.warn(
                "MMFF94 partial charges unavailable for "
                f"{', '.join(repr(n) for n in failed_names)}; using Gasteiger charges "
                "consistently for all molecules in the series.",
                UserWarning,
                stacklevel=2,
            )
        else:
            self._charge_method = "mmff"
        self.origin, self.grid_shape, self.spacing = _build_shared_grid(
            mols_h, spacing=self.spacing, padding=self.padding
        )
        self._mol_fields = [
            _compute_molecule_fields(
                mh,
                self.origin,
                self.grid_shape,
                self.spacing,
                charge_method=self._charge_method,
            )
            for mh in mols_h
        ]
        if self.protein_path is not None and len(self._prot_coords) > 0:
            self._protein_occ_grid = _compute_protein_occupancy_grid(
                self._prot_coords, self._prot_radii, self.origin, self.grid_shape, self.spacing
            )
        else:
            self._protein_occ_grid = np.zeros(self.grid_shape, dtype=np.float64)

    def _get_similarity_matrices(
        self,
        similarity: str = "hybrid",
        fp_type: str = "morgan",
        bits: int = 1024,
        radius: int = 2,
        shape_weight: float = 0.5,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if not isinstance(similarity, str):
            raise ValueError(f"Invalid similarity={similarity!r}. Expected '2d', '3d', or 'hybrid'.")
        sim_mode = similarity.strip().lower()
        if sim_mode not in ("2d", "3d", "hybrid"):
            raise ValueError(f"Invalid similarity={similarity!r}. Expected '2d', '3d', or 'hybrid'.")
        w_val = _validate_finite_float(shape_weight, "shape_weight", ge=0.0, le=1.0)

        if sim_mode == "3d":
            key = (sim_mode, None, None, None, w_val)
        else:
            fp_key = fp_type.strip().lower() if isinstance(fp_type, str) else fp_type
            key = (sim_mode, fp_key, int(bits), int(radius), w_val)
        if key in self._sim_cache:
            return self._sim_cache[key]

        n = len(self.mols)
        if sim_mode in ("2d", "hybrid"):
            fps = _calculate_fingerprints(self._mols_no_h, fp_type=fp_type, radius=radius, fpSize=bits)
            sim_2d = np.ones((n, n), dtype=np.float64)
            for i in range(1, n):
                vals = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
                sim_2d[i, :i] = vals
                sim_2d[:i, i] = vals
        else:
            sim_2d = np.full((n, n), np.nan, dtype=np.float64)

        if sim_mode in ("3d", "hybrid"):
            self._ensure_mol_fields()
            sim_3d = _shape_tanimoto_matrix([f["shape"] for f in self._mol_fields])
        else:
            sim_3d = np.full((n, n), np.nan, dtype=np.float64)

        if sim_mode == "2d":
            sim_comb = sim_2d
        elif sim_mode == "3d":
            sim_comb = sim_3d
        else:
            sim_comb = (1.0 - w_val) * sim_2d + w_val * sim_3d

        self._sim_cache[key] = (sim_2d, sim_3d, sim_comb)
        return sim_2d, sim_3d, sim_comb

    def disparity_matrix(
        self,
        similarity: str = "hybrid",
        fp_type: str = "morgan",
        bits: int = 1024,
        radius: int = 2,
        shape_weight: float = 0.5,
        eps: float = 0.05,
    ) -> pd.DataFrame:
        """
        Compute pairwise structure-activity disparity (activity-cliff) metrics across the series of molecules.

        :param similarity: str
            Similarity metric: ``'hybrid'`` (default, 2D + 3D shape Tanimoto), ``'2d'``, or ``'3d'``.
        :param fp_type: str
            RDKit fingerprint type used for 2D similarity (default ``'morgan'``).
        :param bits: int
            Fingerprint length in bits (default ``1024``).
        :param radius: int
            Morgan fingerprint radius (default ``2``).
        :param shape_weight: float
            Weight on 3D shape similarity when ``similarity='hybrid'`` (default ``0.5``).
        :param eps: float
            Stabilizer added to ``1 - similarity`` in the disparity denominator (default ``0.05``).
        :return: pd.DataFrame
            Pairwise table sorted by descending ``disparity`` with ``mol_1`` always >= ``mol_2`` potency.
        """
        eps_val = _validate_finite_float(eps, "eps", gt=0.0)
        sim_2d, sim_3d, sim_comb = self._get_similarity_matrices(
            similarity=similarity,
            fp_type=fp_type,
            bits=bits,
            radius=radius,
            shape_weight=shape_weight,
        )
        smiles_list = (
            [str(s) for s in self.data[self.smi_col].tolist()]
            if self.smi_col in self.data.columns
            else [Chem.MolToSmiles(m, canonical=True) for m in self._mols_no_h]
        )

        rows = []
        n = len(self.mols)
        for i in range(n):
            for j in range(i + 1, n):
                if self._activities[i] >= self._activities[j]:
                    hi, lo = i, j
                else:
                    hi, lo = j, i
                delta = float(self._activities[hi] - self._activities[lo])
                s_val = float(sim_comb[hi, lo])
                disp = delta / (1.0 - s_val + eps_val)
                rows.append(
                    {
                        "mol_1": self.mol_names[hi],
                        "mol_2": self.mol_names[lo],
                        "activity_1": round(float(self._activities[hi]), 4),
                        "activity_2": round(float(self._activities[lo]), 4),
                        "delta_activity": round(delta, 4),
                        "sim_2d": round(float(sim_2d[hi, lo]), 4) if math.isfinite(sim_2d[hi, lo]) else np.nan,
                        "sim_3d": round(float(sim_3d[hi, lo]), 4) if math.isfinite(sim_3d[hi, lo]) else np.nan,
                        "similarity": round(s_val, 4),
                        "disparity": round(disp, 4),
                        "smiles_1": smiles_list[hi],
                        "smiles_2": smiles_list[lo],
                    }
                )

        df_disp = pd.DataFrame(rows)
        if not df_disp.empty:
            df_disp = df_disp.sort_values("disparity", ascending=False).reset_index(drop=True)
        return df_disp

    def _pocket_attenuation(self, clip_to_pocket: bool) -> Optional[np.ndarray]:
        """Return receptor-cavity attenuation grid when pocket clipping is active, else ``None``."""
        if clip_to_pocket and self.protein_path is not None and self._protein_occ_grid is not None:
            return 1.0 - 0.85 * self._protein_occ_grid
        return None

    def _get_base_fields(self, clip_to_pocket: bool) -> dict[str, np.ndarray]:
        """Compute and cache ``Active*`` and ``Explored*`` grids keyed only by ``clip_to_pocket``."""
        clip_flag = bool(clip_to_pocket)
        if clip_flag in self._base_fields_cache:
            return self._base_fields_cache[clip_flag]

        self._ensure_mol_fields()
        n = len(self.mols)
        shape = self.grid_shape
        e_list = [f["electrostatic"] for f in self._mol_fields]
        h_list = [f["hydrophobic"] for f in self._mol_fields]
        s_list = [f["shape"] for f in self._mol_fields]
        pocket_att = self._pocket_attenuation(clip_flag)

        # Active Fields (potency-weighted average emphasizing most active compounds)
        a_min = float(self._activities.min())
        a_max = float(self._activities.max())
        a_span = a_max - a_min
        if a_span > 1e-9:
            a_norm = (self._activities - a_min) / a_span
            act_weights = np.exp(3.0 * (a_norm - 1.0))
        else:
            act_weights = np.ones(n, dtype=np.float64)
        act_weights /= act_weights.sum()

        avg_e = np.zeros(shape, dtype=np.float64)
        avg_h = np.zeros(shape, dtype=np.float64)
        for idx, wt in enumerate(act_weights):
            avg_e += wt * e_list[idx]
            avg_h += wt * h_list[idx]
        if pocket_att is not None:
            avg_e = avg_e * pocket_att

        scale_ae = max(float(np.abs(avg_e).max()), 1e-8)
        scale_ah = max(float(avg_h.max()), 1e-8)
        active_pos = np.clip(np.maximum(avg_e, 0.0) / scale_ae, 0.0, 1.0)
        active_neg = np.clip(np.maximum(-avg_e, 0.0) / scale_ae, 0.0, 1.0)
        active_hyd = np.clip(avg_h / scale_ah, 0.0, 1.0)

        # Regions Explored (activity-independent envelopes across the entire series)
        exp_shape = np.max(np.stack(s_list, axis=0), axis=0)
        exp_hyd_raw = np.max(np.stack(h_list, axis=0), axis=0)
        exp_pos_raw = np.max(np.stack([np.maximum(e, 0.0) for e in e_list], axis=0), axis=0)
        exp_neg_raw = np.max(np.stack([np.maximum(-e, 0.0) for e in e_list], axis=0), axis=0)
        if pocket_att is not None:
            exp_pos_raw = exp_pos_raw * pocket_att
            exp_neg_raw = exp_neg_raw * pocket_att

        exp_hyd = np.clip(exp_hyd_raw / max(float(exp_hyd_raw.max()), 1e-8), 0.0, 1.0)
        exp_e_scale = max(float(exp_pos_raw.max()), float(exp_neg_raw.max()), 1e-8)
        exp_pos = np.clip(exp_pos_raw / exp_e_scale, 0.0, 1.0)
        exp_neg = np.clip(exp_neg_raw / exp_e_scale, 0.0, 1.0)

        base = {
            "ActivePos": active_pos,
            "ActiveNeg": active_neg,
            "ActiveHydrophobic": active_hyd,
            "ExploredShape": np.clip(exp_shape, 0.0, 1.0),
            "ExploredHydrophobic": exp_hyd,
            "ExploredPos": exp_pos,
            "ExploredNeg": exp_neg,
        }
        self._base_fields_cache[clip_flag] = base
        return base

    def _compute_consensus_cliff_fields(
        self,
        w_mat: np.ndarray,
        pocket_att: Optional[np.ndarray],
    ) -> dict[str, np.ndarray]:
        """Compute global consensus cliff layers in exact ``O(N * V)`` linear-combination form."""
        n = len(self.mols)
        shape = self.grid_shape
        e_list = [f["electrostatic"] for f in self._mol_fields]
        h_list = [f["hydrophobic"] for f in self._mol_fields]
        s_list = [f["shape"] for f in self._mol_fields]

        # Collapse sum_{i<j} w_ij * (F_hi - F_lo) = sum_k c_k * F_k
        c = np.zeros(n, dtype=np.float64)
        total_w = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                w = w_mat[i, j]
                if w <= 0.0:
                    continue
                if self._activities[i] >= self._activities[j]:
                    c[i] += w
                    c[j] -= w
                else:
                    c[j] += w
                    c[i] -= w
                total_w += w

        net_e = np.zeros(shape, dtype=np.float64)
        net_h = np.zeros(shape, dtype=np.float64)
        net_s = np.zeros(shape, dtype=np.float64)
        if total_w > 1e-12:
            c_norm = c / total_w
            for k in range(n):
                ck = float(c_norm[k])
                if ck != 0.0:
                    net_e += ck * e_list[k]
                    net_h += ck * h_list[k]
                    net_s += ck * s_list[k]

        if pocket_att is not None:
            net_e = net_e * pocket_att
            net_h = np.where(net_h > 0.0, net_h * pocket_att, net_h)

        net_e = _gaussian_smooth_3d(net_e, 0.55, self.spacing)
        net_h = _gaussian_smooth_3d(net_h, 0.55, self.spacing)
        net_s = _gaussian_smooth_3d(net_s, 0.55, self.spacing)

        scale_e = max(float(np.abs(net_e).max()), 1e-8)
        scale_h = max(float(np.maximum(net_h, 0.0).max()), _HYDRO_SCALE_FLOOR)
        scale_s = max(float(np.maximum(-net_s, 0.0).max()), _STERIC_SCALE_FLOOR)
        return _normalize_cliff_layers(net_e, net_h, net_s, scale_e, scale_h, scale_s)

    def _populate_molecule_cliff_fields(
        self,
        w_mat: np.ndarray,
        pocket_att: Optional[np.ndarray],
        param_key: tuple,
    ) -> None:
        """
        Compute focus-molecule cliff layers for all compounds in a single smoothed pass and
        cache each molecule's 4 cliff layers under ``("molecule", k, *param_key)``.
        """
        n = len(self.mols)
        shape = self.grid_shape
        e_list = [f["electrostatic"] for f in self._mol_fields]
        h_list = [f["hydrophobic"] for f in self._mol_fields]
        s_list = [f["shape"] for f in self._mol_fields]

        signed_w = np.zeros((n, n), dtype=np.float64)
        for i in range(n):
            for j in range(n):
                if i == j or w_mat[i, j] <= 0.0:
                    continue
                signed_w[i, j] = w_mat[i, j] if self._activities[i] >= self._activities[j] else -w_mat[i, j]
        w_row_scale = max(float(w_mat.sum(axis=1).max()), 1e-12)
        coef = (np.diag(signed_w.sum(axis=1)) - signed_w) / w_row_scale  # (n, n) in consensus units

        e_mat = np.stack([e.ravel() for e in e_list], axis=0)  # (n, V)
        h_mat = np.stack([h.ravel() for h in h_list], axis=0)  # (n, V)
        s_mat = np.stack([s.ravel() for s in s_list], axis=0)  # (n, V)

        all_net_e = (coef @ e_mat).reshape((n,) + shape)
        all_net_h = (coef @ h_mat).reshape((n,) + shape)
        all_net_s = (coef @ s_mat).reshape((n,) + shape)
        # Preserve nonlinear pocket attenuation on positive net_h BEFORE Gaussian smoothing
        if pocket_att is not None:
            all_net_e = all_net_e * pocket_att[None, ...]
            all_net_h = np.where(all_net_h > 0.0, all_net_h * pocket_att[None, ...], all_net_h)

        mol_scale_e = 1e-8
        mol_scale_h = _HYDRO_SCALE_FLOOR
        mol_scale_s = _STERIC_SCALE_FLOOR
        smoothed: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
        for k in range(n):
            se_k = _gaussian_smooth_3d(all_net_e[k], 0.55, self.spacing)
            sh_k = _gaussian_smooth_3d(all_net_h[k], 0.55, self.spacing)
            ss_k = _gaussian_smooth_3d(all_net_s[k], 0.55, self.spacing)
            mol_scale_e = max(mol_scale_e, float(np.abs(se_k).max()))
            mol_scale_h = max(mol_scale_h, float(np.maximum(sh_k, 0.0).max()))
            mol_scale_s = max(mol_scale_s, float(np.maximum(-ss_k, 0.0).max()))
            smoothed.append((se_k, sh_k, ss_k))

        for k, (se_k, sh_k, ss_k) in enumerate(smoothed):
            self._fields_cache[("molecule", k, *param_key)] = _normalize_cliff_layers(
                se_k, sh_k, ss_k, mol_scale_e, mol_scale_h, mol_scale_s
            )

    def calc_fields(
        self,
        focus: Optional[Union[int, str]] = None,
        mode: str = "consensus",
        similarity: str = "hybrid",
        fp_type: str = "morgan",
        bits: int = 1024,
        radius: int = 2,
        shape_weight: float = 0.5,
        eps: float = 0.05,
        clip_to_pocket: bool = True,
    ) -> dict[str, np.ndarray]:
        """
        Compute 3D volumetric activity-cliff, active-ligand, and explored-space fields across molecules.

        Returned grid keys:

        - Activity Cliff Fields: ``'ElecPos'`` (Electrostatic Positive), ``'ElecNeg'`` (Electrostatic
          Negative), ``'HydroFav'`` (Favorable Hydrophobic), ``'StericUnfav'`` (Unfavorable Steric,
          computed as the negative component of the combined hydrophobic + vdW-shape difference field).
        - Active Fields: ``'ActiveNeg'``, ``'ActivePos'``, ``'ActiveHydrophobic'``
          (potency-weighted average of active ligands' own 3D fields; highlights shared/conserved
          features of potent binders rather than active-minus-inactive cliff differences).
        - Regions Explored Fields: ``'ExploredShape'``, ``'ExploredHydrophobic'``, ``'ExploredNeg'``,
          ``'ExploredPos'``.

        :param focus: Optional[Union[int, str]]
            Focus compound index or name required when ``mode='molecule'``.
        :param mode: str
            Sets the output mode. Defaults to ``'consensus'``, which computes one fixed global consensus SAR map across
            all compound pairs. Recommended for multi-compound comparison figures and for small or skewed activity
            distributions. Also supports ``'molecule'``, which sums pairs involving ``focus`` and scales against the
            single dataset-wide peak so lobe sizes grow and shrink dynamically with each compound's cliff strength.
            Recommended for spotlighting extreme actives or steric-cliff outliers in a well-spread continuous potency
            series (e.g., ``pIC50``/``pKi``).
        :param similarity: str
            Similarity metric for disparity weighting: ``'hybrid'`` (default), ``'2d'``, or ``'3d'``.
        :param fp_type: str
            RDKit fingerprint type for 2D similarity (default ``'morgan'``).
        :param bits: int
            Fingerprint bit length (default ``1024``).
        :param radius: int
            Morgan fingerprint radius (default ``2``).
        :param shape_weight: float
            3D shape weight in ``'hybrid'`` similarity (default ``0.5``).
        :param eps: float
            Disparity denominator stabilizer (default ``0.05``).
        :param clip_to_pocket: bool
            When ``protein_path`` is set, attenuate electrostatic spillover inside receptor heavy
            atoms while preserving ``StericUnfav`` overlap on pocket walls. Defaults to ``True``.
        :return: dict[str, np.ndarray]
            Dictionary mapping field layer names to 3D float64 voxel grids of shape ``self.grid_shape``.
        """
        if not isinstance(mode, str):
            raise ValueError(f"Invalid mode={mode!r}. Expected 'consensus' or 'molecule'.")
        mode_clean = mode.strip().lower()
        if mode_clean not in ("consensus", "molecule"):
            raise ValueError(f"Invalid mode={mode!r}. Expected 'consensus' or 'molecule'.")
        if not isinstance(similarity, str):
            raise ValueError(f"Invalid similarity={similarity!r}. Expected '2d', '3d', or 'hybrid'.")
        sim_mode = similarity.strip().lower()
        if sim_mode not in ("2d", "3d", "hybrid"):
            raise ValueError(f"Invalid similarity={similarity!r}. Expected '2d', '3d', or 'hybrid'.")

        w_val = _validate_finite_float(shape_weight, "shape_weight", ge=0.0, le=1.0)
        eps_val = _validate_finite_float(eps, "eps", gt=0.0)
        clip_flag = bool(clip_to_pocket)

        focus_idx: Optional[int] = None
        if mode_clean == "molecule":
            focus_idx = 0 if focus is None else self._resolve_mol_index(focus)

        if sim_mode == "3d":
            param_key = (sim_mode, None, None, None, w_val, eps_val, clip_flag)
        else:
            fp_key = fp_type.strip().lower() if isinstance(fp_type, str) else fp_type
            param_key = (sim_mode, fp_key, int(bits), int(radius), w_val, eps_val, clip_flag)
        cache_key = (mode_clean, focus_idx, *param_key)

        if cache_key not in self._fields_cache:
            self._ensure_mol_fields()
            _, _, sim_comb = self._get_similarity_matrices(
                similarity=sim_mode,
                fp_type=fp_type,
                bits=bits,
                radius=radius,
                shape_weight=w_val,
            )
            w_mat = _pairwise_disparity_weights(self._activities, sim_comb, eps_val)
            pocket_att = self._pocket_attenuation(clip_flag)
            if mode_clean == "consensus":
                self._fields_cache[cache_key] = self._compute_consensus_cliff_fields(w_mat, pocket_att)
            else:
                self._populate_molecule_cliff_fields(w_mat, pocket_att, param_key)

        base_layers = self._get_base_fields(clip_flag)
        return {**self._fields_cache[cache_key], **base_layers}

    def novelty_scores(
        self,
        query_mols: Optional[Union[Chem.Mol, str, os.PathLike, list[Chem.Mol], tuple[Chem.Mol, ...]]] = None,
        mol_names: Optional[Union[str, list[str]]] = None,
    ) -> pd.DataFrame:
        """
        Quantify how much 3D shape, hydrophobic, and sign-aware electrostatic volume extends
        outside the already-explored series envelope.

        When ``query_mols=None``, evaluates each series compound using a leave-one-out envelope
        built from the remaining compounds in the dataset. When ``query_mols`` extend beyond the
        training bounding box, the evaluation grid is expanded by integer voxel multiples with
        zero-padded reference envelopes so out-of-box regions are never truncated.

        :param query_mols: Optional[Union[Chem.Mol, str, os.PathLike, list[Chem.Mol], tuple[Chem.Mol, ...]]]
            Optional new aligned 3D molecule(s) (single ``Chem.Mol``, SDF path, or sequence of
            ``Chem.Mol`` objects) to score against the full series envelope.
        :param mol_names: Optional[Union[str, list[str]]]
            Optional display name(s) corresponding to ``query_mols``.

        :return: pd.DataFrame
            Ranked table with shape, hydrophobic, electrostatic, and overall novelty fractions plus
            unexplored 3D volume in Å³.
        """
        self._ensure_mol_fields()
        voxel_vol = self.spacing ** 3
        s_all = np.stack([f["shape"] for f in self._mol_fields], axis=0)
        h_all = np.stack([f["hydrophobic"] for f in self._mol_fields], axis=0)
        e_pos_all = np.stack([np.maximum(f["electrostatic"], 0.0) for f in self._mol_fields], axis=0)
        e_neg_all = np.stack([np.maximum(-f["electrostatic"], 0.0) for f in self._mol_fields], axis=0)

        def _score_novelty_record(
            mol_name: str,
            s_grid: np.ndarray,
            h_grid: np.ndarray,
            e_pos: np.ndarray,
            e_neg: np.ndarray,
            ref_s: np.ndarray,
            ref_h: np.ndarray,
            ref_e_pos: np.ndarray,
            ref_e_neg: np.ndarray,
        ) -> dict[str, Union[str, float]]:
            s_excess = float(np.maximum(s_grid - ref_s, 0.0).sum())
            s_nov = float(s_excess / max(float(s_grid.sum()), 1e-8))
            h_nov = float(np.maximum(h_grid - ref_h, 0.0).sum() / max(float(h_grid.sum()), 1e-8))
            e_excess = float(
                np.maximum(e_pos - ref_e_pos, 0.0).sum() + np.maximum(e_neg - ref_e_neg, 0.0).sum()
            )
            e_nov = float(e_excess / max(float(e_pos.sum() + e_neg.sum()), 1e-8))
            return {
                "mol_name": mol_name,
                "shape_novelty": round(s_nov, 4),
                "hydrophobic_novelty": round(h_nov, 4),
                "electrostatic_novelty": round(e_nov, 4),
                "overall_novelty": round((s_nov + h_nov + e_nov) / 3.0, 4),
                "unexplored_volume_A3": round(s_excess * voxel_vol, 2),
            }

        records = []
        if query_mols is None:
            n = len(self.mols)
            for i in range(n):
                mask = np.ones(n, dtype=bool)
                mask[i] = False
                records.append(
                    _score_novelty_record(
                        self.mol_names[i],
                        s_all[i],
                        h_all[i],
                        e_pos_all[i],
                        e_neg_all[i],
                        s_all[mask].max(axis=0),
                        h_all[mask].max(axis=0),
                        e_pos_all[mask].max(axis=0),
                        e_neg_all[mask].max(axis=0),
                    )
                )
        else:
            if isinstance(query_mols, Chem.Mol):
                q_mols = [Chem.Mol(query_mols)]
            else:
                q_mols = _load_mols_input(query_mols)

            if mol_names is not None:
                q_names = normalize_mol_names(mol_names, len(q_mols), item_label="query_mols")
            else:
                q_names = [
                    extract_mol_name(m, fallback=f"Query_{i}")
                    for i, m in enumerate(q_mols)
                ]

            q_mols_h: list[Chem.Mol] = []
            q_coords_list: list[np.ndarray] = []
            for nm, qm in zip(q_names, q_mols):
                if qm.GetNumConformers() == 0:
                    raise ValueError(f"Query molecule {nm!r} has no 3D conformer.")
                qm_h = _ensure_complete_hs(qm)
                q_mols_h.append(qm_h)
                pos = np.asarray(qm_h.GetConformer().GetPositions(), dtype=np.float64)
                if pos.size:
                    q_coords_list.append(pos)

            ref_s = s_all.max(axis=0)
            ref_h = h_all.max(axis=0)
            ref_e_pos = e_pos_all.max(axis=0)
            ref_e_neg = e_neg_all.max(axis=0)

            eval_origin = self.origin
            eval_shape = self.grid_shape
            if q_coords_list:
                all_q_coords = np.vstack(q_coords_list)
                q_min = all_q_coords.min(axis=0) - self.padding
                q_max = all_q_coords.max(axis=0) + self.padding
                train_max = self.origin + (np.asarray(self.grid_shape, dtype=np.float64) - 1.0) * self.spacing
                pad_lo = np.maximum(0, np.ceil((self.origin - q_min - 1e-9) / self.spacing).astype(int))
                pad_hi = np.maximum(0, np.ceil((q_max - train_max - 1e-9) / self.spacing).astype(int))
                if np.any(pad_lo > 0) or np.any(pad_hi > 0):
                    eval_origin = self.origin - pad_lo * self.spacing
                    eval_shape = tuple(
                        int(s + lo + hi) for s, lo, hi in zip(self.grid_shape, pad_lo, pad_hi)
                    )
                    n_eval_voxels = eval_shape[0] * eval_shape[1] * eval_shape[2]
                    if n_eval_voxels > _MAX_GRID_VOXELS:
                        raise ValueError(
                            f"Expanded novelty evaluation grid has {n_eval_voxels:,} voxels "
                            f"(shape={eval_shape}, spacing={self.spacing} Å), exceeding the safety limit "
                            f"({_MAX_GRID_VOXELS:,}). Ensure query molecules are aligned in the same "
                            "coordinate frame as the series or increase spacing."
                        )
                    pad_width = [(int(lo), int(hi)) for lo, hi in zip(pad_lo, pad_hi)]
                    ref_s = np.pad(ref_s, pad_width, mode="constant", constant_values=0.0)
                    ref_h = np.pad(ref_h, pad_width, mode="constant", constant_values=0.0)
                    ref_e_pos = np.pad(ref_e_pos, pad_width, mode="constant", constant_values=0.0)
                    ref_e_neg = np.pad(ref_e_neg, pad_width, mode="constant", constant_values=0.0)

            for nm, qm_h in zip(q_names, q_mols_h):
                qf = _compute_molecule_fields(
                    qm_h,
                    eval_origin,
                    eval_shape,
                    self.spacing,
                    charge_method=self._charge_method,
                )
                qe = qf["electrostatic"]
                records.append(
                    _score_novelty_record(
                        nm,
                        qf["shape"],
                        qf["hydrophobic"],
                        np.maximum(qe, 0.0),
                        np.maximum(-qe, 0.0),
                        ref_s,
                        ref_h,
                        ref_e_pos,
                        ref_e_neg,
                    )
                )

        return pd.DataFrame(records).sort_values("overall_novelty", ascending=False).reset_index(drop=True)

    def pocket_summary(
        self,
        mode: str = "consensus",
        focus: Optional[Union[int, str]] = None,
        contact_cutoff: float = 4.5,
        clash_dist: float = 2.2,
        **field_kwargs,
    ) -> pd.DataFrame:
        """
        Rank receptor binding-site residues by their proximity to 3D activity-cliff lobes
        (``ElecPos``, ``ElecNeg``, ``HydroFav``, ``StericUnfav``), differential protein–ligand contacts, and steric
        clashes.

        Requires ``protein_path`` to have been supplied during initialization.

        :param mode: str
            Sets the field mode used for pocket attribution. Defaults to ``'consensus'``, which evaluates one fixed
            global consensus SAR map across all compound pairs and is recommended for general pocket summaries and
            small or skewed activity distributions. Also supports ``'molecule'``, which evaluates focus-compound
            cliff fields scaled against the dataset-wide peak and is recommended for spotlighting extreme actives or
            steric-cliff outliers in a well-spread continuous potency series (e.g., ``pIC50``/``pKi``).
        :param focus: Optional[Union[int, str]]
            Focus molecule index or name when ``mode='molecule'``.
        :param contact_cutoff: float
            Radius (Å) around each pocket residue's heavy atoms sampled for cliff-field overlap.
        :param clash_dist: float
            Heavy-atom steric clash distance threshold (Å) forwarded to :meth:`PLI.to_df`.
        :param field_kwargs: dict
            Additional keyword arguments forwarded to :meth:`calc_fields`.
        :return: pd.DataFrame
            Ranked pocket cliff attribution table including ``residue``, ``residue_number``, ``insertion_code``,
            ``chain``, field overlap scores, contact/clash fractions, and ``cliff_score``.
        """
        if self._pli is None:
            raise ValueError(
                "pocket_summary() requires a receptor PDB structure. Pass protein_path when initializing Cliffs."
            )
        cutoff_val = _validate_finite_float(contact_cutoff, "contact_cutoff", gt=0.0)
        clash_val = _validate_finite_float(clash_dist, "clash_dist", gt=0.0)

        fields = self.calc_fields(focus=focus, mode=mode, **field_kwargs)
        nx, ny, nz = self.grid_shape
        xs, ys, zs = _grid_axes(self.origin, self.grid_shape, self.spacing)

        # Collect unique pocket residues across the ligand series via PLI pocket interface
        pocket_res = self._pli._get_pocket_residues(include_waters=False)

        # Differential PLI interactions between upper-half actives and lower-half less-actives (cached)
        if clash_val not in self._pli_contact_cache:
            self._pli_contact_cache[clash_val] = self._pli.to_df(
                mol_names=self.mol_names,
                interactions=[*_CLIFF_PLI_CONTACT_INTERACTIONS, "Clash"],
                count=False,
                show_chain=True,
                drop_empty=False,
                clash_dist=clash_val,
            )
        pli_df = self._pli_contact_cache[clash_val]
        res_tags = self._pli._format_residue_tags(pocket_res, show_chain=True)
        n = len(self.mols)
        order = np.argsort(self._activities)
        n_group = max(1, n // 3) if n >= 3 else 1
        inactive_idx = set(int(i) for i in order[:n_group])
        active_idx = set(int(i) for i in order[-n_group:])

        prot = self._pli.protein
        prot_conf = prot.GetConformer()
        cut2 = cutoff_val ** 2

        rows = []
        for res, res_tag in zip(pocket_res, res_tags):
            chain = res["chain"]
            rnum = int(res["residue_number"])
            icode = res["insertion_code"]
            rname = res["residue_name"]
            res_pts = np.array(
                [
                    [
                        float(prot_conf.GetAtomPosition(i).x),
                        float(prot_conf.GetAtomPosition(i).y),
                        float(prot_conf.GetAtomPosition(i).z),
                    ]
                    for i in res["heavy_atom_indices"]
                ],
                dtype=np.float64,
            )
            if len(res_pts) == 0:
                continue

            # Bounding subgrid around residue
            rmin = res_pts.min(axis=0) - cutoff_val
            rmax = res_pts.max(axis=0) + cutoff_val
            ix0 = max(0, int(np.searchsorted(xs, rmin[0], side="left")))
            ix1 = min(nx, int(np.searchsorted(xs, rmax[0], side="right")))
            iy0 = max(0, int(np.searchsorted(ys, rmin[1], side="left")))
            iy1 = min(ny, int(np.searchsorted(ys, rmax[1], side="right")))
            iz0 = max(0, int(np.searchsorted(zs, rmin[2], side="left")))
            iz1 = min(nz, int(np.searchsorted(zs, rmax[2], side="right")))

            scores = {"ElecPos": 0.0, "ElecNeg": 0.0, "HydroFav": 0.0, "StericUnfav": 0.0}
            if ix0 < ix1 and iy0 < iy1 and iz0 < iz1:
                gx, gy, gz = np.meshgrid(xs[ix0:ix1], ys[iy0:iy1], zs[iz0:iz1], indexing="ij")
                sub_pts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
                d2 = np.min(
                    np.sum((sub_pts[:, None, :] - res_pts[None, :, :]) ** 2, axis=2),
                    axis=1,
                )
                within = d2 <= cut2
                if np.any(within):
                    for lname in _CLIFF_LAYERS:
                        sub_vals = fields[lname][ix0:ix1, iy0:iy1, iz0:iz1].ravel()[within]
                        scores[lname] = float(sub_vals.max())

            # Aggregate PLI contacts & clashes for this residue tag
            contact_cols = [
                col
                for itype in _CLIFF_PLI_CONTACT_INTERACTIONS
                if (col := f"{itype}_{res_tag}") in pli_df.columns
            ]
            clash_col = f"Clash_{res_tag}"

            act_contacts = 0.0
            inact_contacts = 0.0
            if contact_cols:
                mat = pli_df[contact_cols].to_numpy(dtype=float)
                has_contact = (mat.sum(axis=1) > 0).astype(float)
                act_contacts = float(np.mean([has_contact[i] for i in active_idx]))
                inact_contacts = float(np.mean([has_contact[i] for i in inactive_idx]))

            act_clashes = 0.0
            inact_clashes = 0.0
            if clash_col in pli_df.columns:
                cvec = pli_df[clash_col].to_numpy(dtype=float)
                act_clashes = float(np.mean([cvec[i] for i in active_idx]))
                inact_clashes = float(np.mean([cvec[i] for i in inactive_idx]))

            dominant = max(scores, key=lambda k: scores[k])
            max_field = scores[dominant]
            diff_contact = abs(act_contacts - inact_contacts)
            clash_bonus = max(0.0, inact_clashes - act_clashes) * 0.5
            cliff_score = max_field + 0.35 * diff_contact + clash_bonus

            res_label = f"{rname.capitalize()}{rnum}{icode}"
            rows.append(
                {
                    "residue": res_label,
                    "residue_number": rnum,
                    "insertion_code": icode,
                    "chain": chain,
                    "dominant_field": dominant if max_field > 1e-4 else "None",
                    "elec_pos_score": round(scores["ElecPos"], 4),
                    "elec_neg_score": round(scores["ElecNeg"], 4),
                    "hydro_fav_score": round(scores["HydroFav"], 4),
                    "steric_unfav_score": round(scores["StericUnfav"], 4),
                    "active_contact_frac": round(act_contacts, 3),
                    "inactive_contact_frac": round(inact_contacts, 3),
                    "active_clash_frac": round(act_clashes, 3),
                    "inactive_clash_frac": round(inact_clashes, 3),
                    "cliff_score": round(cliff_score, 4),
                }
            )

        out = pd.DataFrame(rows)
        if not out.empty:
            out = out.sort_values(
                ["cliff_score", "residue_number", "insertion_code"],
                ascending=[False, True, True],
            ).reset_index(drop=True)
        return out

    def output_cliffs(
        self,
        savepath: Union[str, os.PathLike],
        mol: Optional[Union[int, str, list[Union[int, str]], tuple[Union[int, str], ...]]] = None,
        mode: Optional[str] = None,
        layers: Optional[list[str]] = None,
        include_active: bool = False,
        include_explored: bool = False,
        isolevel: float = 0.50,
        transparency: Optional[Union[float, dict[str, float]]] = None,
        style: str = "surface",
        min_blob_volume: float = 2.5,
        embed_ligand: bool = False,
        export_dx: bool = False,
        pocket_repr: Optional[str] = None,
        show_pocket_labels: bool = False,
        top_residues: int = 8,
        color: Optional[dict] = None,
        **field_kwargs,
    ) -> Union[str, list[str]]:
        """
        Export self-contained drag-and-drop PyMOL (``.pml``) volumetric field script(s).

        Scripts style only the generated volumetric field objects (leaving the active PyMOL
        session's background color, lighting, camera, and existing protein/ligand styles intact).
        When exporting one script (``mol=None`` for consensus cliff fields, or a single molecule),
        ``savepath`` may be an explicit ``.pml`` path or an output directory. When exporting
        multiple molecules (``mol='all'`` or a sequence of indices/names), ``savepath`` must be an
        output directory and writes ``<mol_name>_fields.pml`` per molecule with molecule-prefixed
        PyMOL object and group names.

        :param savepath: Union[str, os.PathLike]
            Required ``.pml`` file path (single script) or output directory path.
        :param mol: Optional[Union[int, str, list[Union[int, str]], tuple[Union[int, str], ...]]]
            ``None`` (default: single consensus cliff script), ``'all'`` (one script per molecule),
            a single molecule index/name, or a sequence of indices/names.
        :param mode: Optional[str]
            Sets the output mode to ``'consensus'`` or ``'molecule'``. Defaults to ``'consensus'`` when
            ``mol is None`` and ``'molecule'`` when specific molecule(s) are selected. ``'consensus'`` exports
            one fixed global consensus SAR map across all compound pairs and is recommended for multi-compound
            comparison figures and for small or skewed activity distributions. ``'molecule'`` scales lobe sizes
            dynamically against the single dataset-wide peak for each compound and is recommended for
            spotlighting extreme actives or steric-cliff outliers in a well-spread continuous potency series
            (e.g., ``pIC50``/``pKi``); mid-potency or flat-SAR compounds may fall below ``isolevel`` and export
            no cliff lobes.
        :param layers: Optional[list[str]]
            Explicit list of field layer names to export (subset of ``ElecPos``, ``ElecNeg``,
            ``HydroFav``, ``StericUnfav``, ``ActivePos``, ``ActiveNeg``, ``ActiveHydrophobic``,
            ``ExploredShape``, ``ExploredHydrophobic``, ``ExploredPos``, ``ExploredNeg``). Defaults
            to the 4 cliff layers plus optional active/explored flags.
        :param include_active: bool
            Include ``ActiveNeg``, ``ActivePos``, and ``ActiveHydrophobic`` layers (potency-weighted
            average of the active ligands' own fields showing conserved favorable features of potent
            binders, loaded in a disabled ``<prefix>_ActiveFields`` PyMOL group so you can toggle them
            cleanly on demand).
        :param include_explored: bool
            Include ``ExploredShape`` and ``ExploredHydrophobic`` layers (loaded in a disabled
            ``<prefix>_RegionsExplored`` PyMOL group so you can toggle them cleanly on demand).
        :param isolevel: float
            Isosurface/isomesh contour threshold in normalized field units (default ``0.50``).
        :param transparency: Optional[Union[float, dict[str, float]]]
            Per-field PyMOL surface transparency in ``[0.0, 1.0]``. When ``None`` (default), uses
            layered defaults: ``0.28`` for outer electrostatic shells and ``0.48`` for inner
            hydrophobic/shape cores. Pass a float for uniform transparency or a dict mapping layer
            names to custom values.
        :param style: str
            Volumetric rendering style: ``'surface'`` (default, smooth translucent PyMOL
            ``isosurface``), ``'mesh'`` (unobstructed wireframe ``isomesh``), or ``'hybrid'``
            (subtle translucent fill plus crisp contour mesh).
        :param min_blob_volume: float
            Minimum connected lobe volume in Å³ retained above ``isolevel``; tiny stray speckles
            below this threshold are pruned (default ``2.5``; set ``0`` to disable).
        :param embed_ligand: bool
            If ``True``, embed the focus/reference ligand coordinates directly inside the ``.pml``
            via ``cmd.read_molstr()``. Defaults to ``False`` (object-name-agnostic overlay onto an
            already-open PyMOL session).
        :param export_dx: bool
            If ``True``, also write raw OpenDX ``.dx`` files alongside the ``.pml`` script(s).
        :param pocket_repr: Optional[str]
            Optional PyMOL representation for top cliff-attributed pocket residues when
            ``protein_path`` is set (``None`` default to leave protein styling untouched, or
            ``'lines'`` / ``'sticks'``).
        :param show_pocket_labels: bool
            Label top cliff-attributed pocket residues when ``pocket_repr`` is enabled. Defaults to ``False``.
        :param top_residues: int
            Maximum number of top cliff-attributed pocket residues selected when ``pocket_repr`` is set.
        :param color: Optional[dict]
            Optional mapping overriding default :data:`pharmacophore.constants.FIELD_COLORS`.
        :param field_kwargs: dict
            Additional keyword arguments forwarded to :meth:`calc_fields`.
        :return: Union[str, list[str]]
            Written ``.pml`` file path (single script) or list of written paths (batch export).
        """
        if pocket_repr not in ("lines", "sticks", None):
            raise ValueError(f"Invalid pocket_repr={pocket_repr!r}. Expected 'lines', 'sticks', or None.")
        if not isinstance(style, str):
            raise ValueError(f"Invalid style={style!r}. Expected 'surface', 'mesh', or 'hybrid'.")
        style_clean = style.strip().lower()
        if style_clean not in ("surface", "mesh", "hybrid"):
            raise ValueError(f"Invalid style={style!r}. Expected 'surface', 'mesh', or 'hybrid'.")
        iso_val = _validate_finite_float(isolevel, "isolevel", gt=0.0)
        min_vol_val = _validate_finite_float(min_blob_volume, "min_blob_volume", ge=0.0)

        if layers is not None:
            selected_layers = list(layers)
            unknown = [l for l in selected_layers if l not in _ALL_FIELD_LAYERS]
            if unknown:
                raise ValueError(f"Unknown field layer(s): {unknown}. Supported: {list(_ALL_FIELD_LAYERS)}.")
        else:
            selected_layers = list(_CLIFF_LAYERS)
            if include_active:
                selected_layers.extend(_ACTIVE_LAYERS)
            if include_explored:
                selected_layers.extend(("ExploredShape", "ExploredHydrophobic"))

        rgb_map, _ = _normalize_color_overrides(color)

        # Validate & resolve per-layer transparencies
        transp_map: dict[str, float] = {}
        if transparency is None:
            for lname in selected_layers:
                transp_map[lname] = (
                    _DEFAULT_ELEC_TRANSPARENCY if lname in _ELEC_LAYERS else _DEFAULT_CORE_TRANSPARENCY
                )
        elif isinstance(transparency, dict):
            validated_transp = {
                k: _validate_finite_float(v, f"transparency[{k!r}]", ge=0.0, le=1.0)
                for k, v in transparency.items()
            }
            for lname in selected_layers:
                default_t = _DEFAULT_ELEC_TRANSPARENCY if lname in _ELEC_LAYERS else _DEFAULT_CORE_TRANSPARENCY
                transp_map[lname] = validated_transp.get(lname, default_t)
        else:
            scalar_t = _validate_finite_float(transparency, "transparency", ge=0.0, le=1.0)
            for lname in selected_layers:
                transp_map[lname] = scalar_t

        # Determine export targets
        if mol is None:
            resolved_mode = mode if mode is not None else "consensus"
            targets: list[tuple[Optional[int], str]] = [(None, "Consensus")]
        elif isinstance(mol, str) and mol.strip().lower() == "all":
            resolved_mode = mode if mode is not None else "molecule"
            targets = [(i, self.mol_names[i]) for i in range(len(self.mols))]
        elif isinstance(mol, (list, tuple)):
            if not mol:
                raise ValueError("mol sequence cannot be empty.")
            resolved_mode = mode if mode is not None else "molecule"
            targets = []
            for m in mol:
                idx = self._resolve_mol_index(m)
                targets.append((idx, self.mol_names[idx]))
        else:
            idx = self._resolve_mol_index(mol)
            resolved_mode = mode if mode is not None else "molecule"
            targets = [(idx, self.mol_names[idx])]

        out_paths, safe_names = resolve_pml_output_paths(
            savepath, [nm for _, nm in targets], suffix="fields"
        )
        is_multi = len(out_paths) > 1
        explicit_layers_mode = layers is not None

        for (focus_idx, _), out_path, prefix in zip(targets, out_paths, safe_names):
            raw_fields = self.calc_fields(focus=focus_idx, mode=resolved_mode, **field_kwargs)
            fields = {
                lname: _prune_small_components(
                    raw_fields[lname], iso_val, self.spacing, min_vol_val
                )
                for lname in selected_layers
            }
            lig_mol = self.mols[focus_idx if focus_idx is not None else int(np.argmax(self._activities))]

            pocket_res_rows: list[dict] = []
            if self._pli is not None and pocket_repr is not None:
                ps_df = self.pocket_summary(mode=resolved_mode, focus=focus_idx, **field_kwargs)
                if not ps_df.empty:
                    top_df = ps_df[ps_df["cliff_score"] > 0.05].head(int(top_residues))
                    pocket_res_rows = top_df.to_dict(orient="records")

            if export_dx:
                dx_base = os.path.splitext(out_path)[0]
                for lname in selected_layers:
                    dx_path = f"{dx_base}_{lname}.dx"
                    with open(dx_path, "w") as dfh:
                        dfh.write(grid_to_opendx(fields[lname], self.origin, self.spacing, label=lname))

            _write_single_field_pml(
                savepath=out_path,
                prefix=prefix,
                fields=fields,
                selected_layers=selected_layers,
                origin=self.origin,
                spacing=self.spacing,
                isolevel=iso_val,
                transp_map=transp_map,
                style=style_clean,
                rgb_map=rgb_map,
                embed_ligand=bool(embed_ligand),
                ligand_mol=lig_mol,
                pocket_residues=pocket_res_rows,
                pocket_repr=pocket_repr,
                show_pocket_labels=bool(show_pocket_labels),
                disable_secondary_groups=not explicit_layers_mode,
                verbose=not is_multi,
            )

        if is_multi:
            print(f"Number of molecules: {len(out_paths)}")
            print(f"Volumetric activity-cliff scripts written to {str(savepath).strip()}.")

        return out_paths if is_multi else out_paths[0]

    def view_cliffs(
        self,
        mol: Optional[Union[int, str]] = None,
        mode: str = "consensus",
        layers: Optional[list[str]] = None,
        isolevel: float = 0.50,
        opacity: float = 0.60,
        window: tuple[int, int] = (720, 560),
        prefix: str = "cliffs",
        color: Optional[dict] = None,
        **field_kwargs,
    ):
        """
        Render an interactive 3D volumetric activity-cliff viewer in Jupyter or Marimo.

        :param mol: Optional[Union[int, str]]
            Initial molecule index or name displayed in the viewer (defaults to highest-potency molecule).
        :param mode: str
            Sets the initial field mode to ``'consensus'`` (default, Consensus) or ``'molecule'``
            (Per-Molecule Cliffs). ``'consensus'`` shows one fixed global consensus SAR map across all
            compound pairs and is recommended for comparing multiple ligands or small/skewed activity
            distributions. ``'molecule'`` scales lobe sizes dynamically against the single dataset-wide
            peak and is recommended for spotlighting extreme actives or steric-cliff outliers in a
            well-spread continuous potency series (e.g., ``pIC50``/``pKi``); mid-potency or flat-SAR
            compounds may fall below ``isolevel``.
        :param layers: Optional[list[str]]
            Initial visible field layers (defaults to ``['ElecPos', 'ElecNeg', 'HydroFav', 'StericUnfav']``).
        :param isolevel: float
            Initial isosurface contour threshold (default ``0.50``).
        :param opacity: float
            Initial isosurface opacity in ``[0.0, 1.0]`` (default ``0.60``).
        :param window: tuple[int, int]
            Viewer ``(width, height)`` in pixels.
        :param prefix: str
            Filename prefix for PNG snapshot downloads in Marimo notebooks.
        :param color: Optional[dict]
            Optional mapping overriding default :data:`pharmacophore.constants.FIELD_COLORS`.
        :param field_kwargs: dict
            Additional keyword arguments forwarded to :meth:`calc_fields`.
        """
        if not isinstance(mode, str):
            raise ValueError(f"Invalid mode={mode!r}. Expected 'consensus' or 'molecule'.")
        mode_clean = mode.strip().lower()
        if mode_clean not in ("consensus", "molecule"):
            raise ValueError(f"Invalid mode={mode!r}. Expected 'consensus' or 'molecule'.")
        iso_val = _validate_finite_float(isolevel, "isolevel", gt=0.0)
        opa_val = _validate_finite_float(opacity, "opacity", ge=0.0, le=1.0)
        win = _validate_window(window)

        _, hex_map = _normalize_color_overrides(color)
        init_idx = (
            self._resolve_mol_index(mol)
            if mol is not None
            else int(np.argmax(self._activities))
        )
        init_layers = list(layers) if layers is not None else list(_CLIFF_LAYERS)
        unknown = [l for l in init_layers if l not in _ALL_FIELD_LAYERS]
        if unknown:
            raise ValueError(f"Unknown field layer(s): {unknown}. Supported: {list(_ALL_FIELD_LAYERS)}.")

        if self.type == "jupyter":
            return self._view_jupyter(
                init_idx=init_idx,
                init_mode=mode_clean,
                init_layers=init_layers,
                init_isolevel=iso_val,
                init_opacity=opa_val,
                window=win,
                hex_map=hex_map,
                field_kwargs=field_kwargs,
            )
        return self._view_marimo(
            init_idx=init_idx,
            init_mode=mode_clean,
            init_layers=init_layers,
            init_isolevel=iso_val,
            init_opacity=opa_val,
            window=win,
            prefix=prefix,
            hex_map=hex_map,
            field_kwargs=field_kwargs,
        )

    def _get_protein_pdb_text(self) -> Optional[str]:
        """Read and cache receptor PDB text once when ``protein_path`` is configured."""
        if self.protein_path is None:
            return None
        if self._protein_pdb_data is None:
            with open(self.protein_path, "r") as f:
                self._protein_pdb_data = f.read()
        return self._protein_pdb_data

    def _get_series_pocket_sels(self) -> list[dict]:
        """Build and cache deduplicated 3Dmol pocket selectors across the full ligand series."""
        if self.protein_path is None or self._pli is None:
            return []
        if self._pocket_sels_cache is None:
            self._pocket_sels_cache = _build_pocket_sels(
                self._pli._get_pocket_residues(include_waters=False)
            )
        return self._pocket_sels_cache

    def _build_viewer_scene_spec(
        self,
        mol_idx: int,
        mode: str,
        visible_layers: list[str],
        isolevel: float,
        opacity: float,
        hex_map: dict[str, str],
        field_kwargs: dict,
    ) -> dict:
        fields = self.calc_fields(focus=mol_idx, mode=mode, **field_kwargs)
        mol_block = Chem.MolToMolBlock(self._mols_no_h[mol_idx])
        dx_layers = []
        for lname in visible_layers:
            grid = fields[lname]
            if float(grid.max()) <= isolevel:
                continue
            dx_layers.append(
                {
                    "name": lname,
                    "dx": grid_to_opendx(grid, self.origin, self.spacing, label=lname),
                    "color": hex_map.get(lname, FIELD_HEX_COLORS[lname]),
                    "isoval": float(isolevel),
                    "opacity": float(opacity),
                }
            )
        pdb_text = self._get_protein_pdb_text() if self._pli is not None else None
        pocket_sels = list(self._get_series_pocket_sels())

        return {
            "mol_name": self.mol_names[mol_idx],
            "mol_block": mol_block,
            "pdb_text": pdb_text,
            "pocket_sels": pocket_sels,
            "layers": dx_layers,
        }

    def _view_jupyter(
        self,
        init_idx: int,
        init_mode: str,
        init_layers: list[str],
        init_isolevel: float,
        init_opacity: float,
        window: tuple[int, int],
        hex_map: dict[str, str],
        field_kwargs: dict,
    ):
        import ipywidgets as widgets
        from IPython.display import display

        active_group, explored_group = _resolve_viewer_layer_groups(init_layers)
        iso_min = min(0.01, float(init_isolevel))
        iso_max = max(0.99, float(init_isolevel))

        mol_dd = widgets.Dropdown(
            options=[(f"{nm} ({self._activities[i]:.2f})", i) for i, nm in enumerate(self.mol_names)],
            value=init_idx,
            description="Molecule:",
            style={"description_width": "initial"},
        )
        mode_dd = widgets.Dropdown(
            options=[("Consensus", "consensus"), ("Per-Molecule Cliffs", "molecule")],
            value=init_mode if init_mode in ("consensus", "molecule") else "consensus",
            description="Mode:",
            style={"description_width": "initial"},
        )
        iso_slider = widgets.FloatSlider(
            value=init_isolevel, min=iso_min, max=iso_max, step=0.01, description="Isolevel:"
        )
        opa_slider = widgets.FloatSlider(
            value=init_opacity, min=0.0, max=1.0, step=0.01, description="Opacity:"
        )
        cb_layout = widgets.Layout(width="auto", margin="0 10px 0 0")
        cb_epos = widgets.Checkbox(
            value="ElecPos" in init_layers,
            description=_cliff_checkbox_label("ElecPos", hex_map),
            indent=False,
            layout=cb_layout,
        )
        cb_eneg = widgets.Checkbox(
            value="ElecNeg" in init_layers,
            description=_cliff_checkbox_label("ElecNeg", hex_map),
            indent=False,
            layout=cb_layout,
        )
        cb_hfav = widgets.Checkbox(
            value="HydroFav" in init_layers,
            description=_cliff_checkbox_label("HydroFav", hex_map),
            indent=False,
            layout=cb_layout,
        )
        cb_sunf = widgets.Checkbox(
            value="StericUnfav" in init_layers,
            description=_cliff_checkbox_label("StericUnfav", hex_map),
            indent=False,
            layout=cb_layout,
        )
        cb_act = widgets.Checkbox(
            value=any(l in init_layers for l in _ACTIVE_LAYERS),
            description="Active Fields",
            indent=False,
            layout=cb_layout,
        )
        cb_exp = widgets.Checkbox(
            value=any(l in init_layers for l in _EXPLORED_LAYERS),
            description="Regions Explored",
            indent=False,
            layout=cb_layout,
        )
        has_protein = self.protein_path is not None and self._pli is not None
        cb_prot = (
            widgets.Checkbox(value=True, description="Protein", indent=False, layout=cb_layout)
            if has_protein
            else None
        )
        out = widgets.Output()

        def _render(*_):
            vis: list[str] = []
            if cb_epos.value:
                vis.append("ElecPos")
            if cb_eneg.value:
                vis.append("ElecNeg")
            if cb_hfav.value:
                vis.append("HydroFav")
            if cb_sunf.value:
                vis.append("StericUnfav")
            if cb_act.value:
                vis.extend(active_group)
            if cb_exp.value:
                vis.extend(explored_group)

            scene = self._build_viewer_scene_spec(
                mol_idx=mol_dd.value,
                mode=mode_dd.value,
                visible_layers=vis,
                isolevel=iso_slider.value,
                opacity=opa_slider.value,
                hex_map=hex_map,
                field_kwargs=field_kwargs,
            )
            viewer = py3Dmol.view(width=window[0], height=window[1])
            viewer.setBackgroundColor("white")
            if scene["pdb_text"] and (cb_prot is None or cb_prot.value):
                viewer.addModel(scene["pdb_text"], "pdb")
                viewer.setStyle({"model": 0}, {"cartoon": {"color": "#CBD5E1", "opacity": 0.55}})
                for psel in scene["pocket_sels"]:
                    viewer.addStyle(psel, {"line": {"colorscheme": "grayCarbon", "linewidth": 1.8}})
            viewer.addModel(scene["mol_block"], "mol")
            viewer.setStyle({"model": -1}, {"stick": {"colorscheme": "grayCarbon", "radius": 0.18}})
            for layer in scene["layers"]:
                viewer.addVolumetricData(
                    layer["dx"],
                    "dx",
                    {
                        "isoval": layer["isoval"],
                        "color": layer["color"],
                        "opacity": layer["opacity"],
                        "smoothness": 1,
                    },
                )
            viewer.zoomTo({"model": -1})
            with out:
                out.clear_output(wait=True)
                viewer.show()

        cb_list = [cb_epos, cb_eneg, cb_hfav, cb_sunf, cb_act, cb_exp]
        if cb_prot is not None:
            cb_list.append(cb_prot)

        for ctrl in (mol_dd, mode_dd, iso_slider, opa_slider, *cb_list):
            ctrl.observe(_render, names="value")

        controls = widgets.VBox(
            [
                widgets.HBox([mol_dd, mode_dd], layout=widgets.Layout(flex_flow="row wrap")),
                widgets.HBox([iso_slider, opa_slider], layout=widgets.Layout(flex_flow="row wrap")),
                widgets.HBox(cb_list, layout=widgets.Layout(flex_flow="row wrap")),
            ]
        )
        display(controls, out)
        _render()

    def _build_marimo_html(
        self,
        init_idx: int,
        init_mode: str,
        init_layers: list[str],
        init_isolevel: float,
        init_opacity: float,
        window: tuple[int, int],
        prefix: str,
        hex_map: dict[str, str],
        field_kwargs: dict,
    ) -> str:
        """Build self-contained HTML/JS volumetric viewer payload for Marimo notebooks."""
        self._ensure_mol_fields()
        consensus_fields = self.calc_fields(mode="consensus", **field_kwargs)
        layers_to_pack = list(_ALL_FIELD_LAYERS)
        active_group, explored_group = _resolve_viewer_layer_groups(init_layers)
        iso_min = min(0.01, float(init_isolevel))
        iso_max = max(0.99, float(init_isolevel))

        def _pack_u8(arr: np.ndarray) -> dict:
            arr = np.asarray(arr, dtype=np.float64)
            if arr.size and not np.all(np.isfinite(arr)):
                raise ValueError("Grid contains non-finite values (NaN or Inf).")
            vmin = float(arr.min()) if arr.size else 0.0
            vmax = float(arr.max()) if arr.size else 0.0
            if vmax - vmin <= 1e-12:
                q = np.zeros(arr.size, dtype=np.uint8)
            else:
                q = np.round(np.clip((arr.ravel(order="C") - vmin) / (vmax - vmin), 0.0, 1.0) * 255.0).astype(
                    np.uint8
                )
            return {
                "vmin": round(vmin, 5),
                "vmax": round(vmax, 5),
                "enc": "zrle",
                "b64": base64.b64encode(_encode_u8_zrle(q)).decode("ascii"),
            }

        consensus_packed = {lname: _pack_u8(consensus_fields[lname]) for lname in layers_to_pack}
        mols_payload = []
        for i in range(len(self.mols)):
            mf = self.calc_fields(focus=i, mode="molecule", **field_kwargs)
            mols_payload.append(
                {
                    "name": self.mol_names[i],
                    "label": f"{self.mol_names[i]} ({self._activities[i]:.2f})",
                    "mol": Chem.MolToMolBlock(self._mols_no_h[i]),
                    "cliffs": {lname: _pack_u8(mf[lname]) for lname in _CLIFF_LAYERS},
                }
            )

        pdb_text = self._get_protein_pdb_text() if self._pli is not None else None
        pocket_sels = self._get_series_pocket_sels()

        grid_meta = {
            "shape": [int(d) for d in self.grid_shape],
            "origin": [round(float(v), 5) for v in self.origin],
            "spacing": round(float(self.spacing), 5),
        }
        width, height = window
        safe_prefix = sanitize_pymol_name(prefix, fallback="cliffs")
        export_controls_html = marimo_export_controls_html(icon_button=False)
        controls_js = marimo_snapshot_and_pan_js(
            r'PREFIX + "_" + MOLS[+molSel.value].name.replace(/\s+/g, "_") + ".png"',
            recenter_target="{model: -1}",
        )

        return f"""
        {THREEDMOL_SCRIPT_TAG}
        <div style="font:13px sans-serif;display:flex;flex-direction:column;gap:6px;margin-bottom:8px">
          <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center">
            <select id="molSel"></select>
            <select id="modeSel">
              <option value="consensus">Consensus</option>
              <option value="molecule">Per-Molecule Cliffs</option>
            </select>
            <label>Iso <input id="iso" type="range" min="{iso_min:g}" max="{iso_max:g}" step="0.01" value="{init_isolevel:g}" style="width:85px"><span id="isoVal">{init_isolevel:.2f}</span></label>
            <label>Opacity <input id="opa" type="range" min="0" max="1" step="0.01" value="{init_opacity:g}" style="width:75px"><span id="opaVal">{init_opacity:.2f}</span></label>
            {export_controls_html}
          </div>
          <div style="display:flex;flex-wrap:wrap;gap:10px;align-items:center">
            <label><input type="checkbox" class="lyr" value="ElecPos" {"checked" if "ElecPos" in init_layers else ""}> <span style="color:{hex_map['ElecPos']}">&#9632;</span> ElecPos</label>
            <label><input type="checkbox" class="lyr" value="ElecNeg" {"checked" if "ElecNeg" in init_layers else ""}> <span style="color:{hex_map['ElecNeg']}">&#9632;</span> ElecNeg</label>
            <label><input type="checkbox" class="lyr" value="HydroFav" {"checked" if "HydroFav" in init_layers else ""}> <span style="color:{hex_map['HydroFav']}">&#9632;</span> HydroFav</label>
            <label><input type="checkbox" class="lyr" value="StericUnfav" {"checked" if "StericUnfav" in init_layers else ""}> <span style="color:{hex_map['StericUnfav']}">&#9632;</span> StericUnfav</label>
            <label><input type="checkbox" id="cbAct" {"checked" if any(l in init_layers for l in _ACTIVE_LAYERS) else ""}> Active Fields</label>
            <label><input type="checkbox" id="cbExp" {"checked" if any(l in init_layers for l in _EXPLORED_LAYERS) else ""}> Regions Explored</label>
            {('<label><input type="checkbox" id="cbProt" checked> Protein</label>' if pdb_text is not None else '')}
          </div>
        </div>
        <div id="viewer" style="width:{width}px;height:{height}px;position:relative;border:1px solid #e2e8f0"></div>
        <script>
        const GRID = {json_for_script(grid_meta)};
        const COLORS = {json_for_script(hex_map)};
        const DEFAULT_COLORS = {json_for_script(FIELD_HEX_COLORS)};
        const ACTIVE_GROUP = {json_for_script(active_group)};
        const EXPLORED_GROUP = {json_for_script(explored_group)};
        const CONSENSUS = {json_for_script(consensus_packed)};
        const MOLS = {json_for_script(mols_payload)};
        const PROTEIN = {json_for_script(pdb_text)};
        const POCKET_SELS = {json_for_script(pocket_sels)};
        const PREFIX = {json_for_script(str(safe_prefix))};
        const box = document.getElementById("viewer");
        const molSel = document.getElementById("molSel");
        const modeSel = document.getElementById("modeSel");
        const isoEl = document.getElementById("iso");
        const opaEl = document.getElementById("opa");
        MOLS.forEach((m, i) => molSel.add(new Option(m.label, i)));
        molSel.value = "{init_idx}";
        modeSel.value = "{init_mode if init_mode in ('consensus', 'molecule') else 'consensus'}";
        const viewer = $3Dmol.createViewer(box, {{backgroundColor: "white"}});
        const dxCache = Object.create(null);

        function decodeBytes(packed) {{
          const bin = atob(packed.b64);
          const [nx, ny, nz] = GRID.shape;
          const total = nx * ny * nz;
          if (packed.enc !== "zrle") {{
            const raw = new Uint8Array(bin.length);
            for (let i = 0; i < bin.length; i++) raw[i] = bin.charCodeAt(i);
            return raw;
          }}
          const out = new Uint8Array(total);
          let p = 0;
          for (let i = 0; i < bin.length; ) {{
            const b = bin.charCodeAt(i++);
            if (b === 0) {{
              p += bin.charCodeAt(i++);
            }} else {{
              out[p++] = b;
            }}
          }}
          return out;
        }}

        function unpackToDX(packed, cacheKey) {{
          if (cacheKey && dxCache[cacheKey]) return dxCache[cacheKey];
          const bytes = decodeBytes(packed);
          const n = bytes.length;
          const [nx, ny, nz] = GRID.shape;
          const [ox, oy, oz] = GRID.origin;
          const sp = GRID.spacing;
          const span = packed.vmax - packed.vmin;
          const lines = [
            `object 1 class gridpositions counts ${{nx}} ${{ny}} ${{nz}}`,
            `origin ${{ox}} ${{oy}} ${{oz}}`,
            `delta ${{sp}} 0 0`,
            `delta 0 ${{sp}} 0`,
            `delta 0 0 ${{sp}}`,
            `object 2 class gridconnections counts ${{nx}} ${{ny}} ${{nz}}`,
            `object 3 class array type double rank 0 items ${{n}} data follows`
          ];
          for (let i = 0; i < n; i += 3) {{
            const row = [];
            for (let k = 0; k < 3 && (i + k) < n; k++) {{
              const v = packed.vmin + (bytes[i + k] / 255.0) * span;
              row.push(v.toFixed(4));
            }}
            lines.push(row.join(" "));
          }}
          lines.push('attribute "dep" string "positions"');
          lines.push('object "regular positions regular connections" class field');
          lines.push('component "positions" value 1');
          lines.push('component "connections" value 2');
          lines.push('component "data" value 3');
          const dx = lines.join("\\n") + "\\n";
          if (cacheKey) dxCache[cacheKey] = dx;
          return dx;
        }}

        function render(recenter=false) {{
          const idx = +molSel.value;
          const mode = modeSel.value;
          const iso = +isoEl.value;
          const opa = +opaEl.value;
          document.getElementById("isoVal").textContent = iso.toFixed(2);
          document.getElementById("opaVal").textContent = opa.toFixed(2);
          viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllSurfaces(); viewer.removeAllLabels();
          const cbProt = document.getElementById("cbProt");
          if (PROTEIN && (!cbProt || cbProt.checked)) {{
            viewer.addModel(PROTEIN, "pdb");
            viewer.setStyle({{model: 0}}, {{cartoon: {{color: "#CBD5E1", opacity: 0.55}}}});
            POCKET_SELS.forEach(s => viewer.addStyle(s, {{line: {{colorscheme: "grayCarbon", linewidth: 1.8}}}}));
          }}
          viewer.addModel(MOLS[idx].mol, "mol");
          viewer.setStyle({{model: -1}}, {{stick: {{colorscheme: "grayCarbon", radius: 0.18}}}});

          const active = [];
          document.querySelectorAll(".lyr:checked").forEach(el => active.push(el.value));
          if (document.getElementById("cbAct").checked) active.push(...ACTIVE_GROUP);
          if (document.getElementById("cbExp").checked) active.push(...EXPLORED_GROUP);

          active.forEach(lname => {{
            const isMolCliff = (mode === "molecule" && Boolean(MOLS[idx].cliffs[lname]));
            const packed = isMolCliff ? MOLS[idx].cliffs[lname] : CONSENSUS[lname];
            if (!packed || packed.vmax <= iso) return;
            const cacheKey = isMolCliff ? `m:${{idx}}:${{lname}}` : `c:${{lname}}`;
            const dx = unpackToDX(packed, cacheKey);
            viewer.addVolumetricData(dx, "dx", {{isoval: iso, color: COLORS[lname] || DEFAULT_COLORS[lname], opacity: opa, smoothness: 1}});
          }});
          if (recenter) viewer.zoomTo({{model: -1}});
          viewer.render();
        }}

        {controls_js}
        [molSel, modeSel, isoEl, opaEl, document.getElementById("cbAct"), document.getElementById("cbExp"), document.getElementById("cbProt")].forEach(
          el => el && el.addEventListener("change", () => render(false))
        );
        document.querySelectorAll(".lyr").forEach(el => el.addEventListener("change", () => render(false)));
        render(true);
        </script>"""

    def _view_marimo(
        self,
        init_idx: int,
        init_mode: str,
        init_layers: list[str],
        init_isolevel: float,
        init_opacity: float,
        window: tuple[int, int],
        prefix: str,
        hex_map: dict[str, str],
        field_kwargs: dict,
    ):
        mo = import_marimo()
        html = self._build_marimo_html(
            init_idx=init_idx,
            init_mode=init_mode,
            init_layers=init_layers,
            init_isolevel=init_isolevel,
            init_opacity=init_opacity,
            window=window,
            prefix=prefix,
            hex_map=hex_map,
            field_kwargs=field_kwargs,
        )
        return mo.iframe(html, height=f"{window[1] + 135}px")


def _write_single_field_pml(
    savepath: str,
    prefix: str,
    fields: dict[str, np.ndarray],
    selected_layers: list[str],
    origin: np.ndarray,
    spacing: float,
    isolevel: float,
    transp_map: dict[str, float],
    style: str,
    rgb_map: dict[str, tuple[float, float, float]],
    embed_ligand: bool,
    ligand_mol: Chem.Mol,
    pocket_residues: list[dict],
    pocket_repr: Optional[str],
    show_pocket_labels: bool,
    disable_secondary_groups: bool = True,
    verbose: bool = True,
) -> None:
    """Write a self-contained drag-and-drop PyMOL ``.pml`` script styling only the volumetric fields."""
    if not np.isfinite(float(isolevel)):
        raise ValueError(f"isolevel must be a finite number, got {isolevel!r}.")
    encoded_layers: list[dict] = []
    for lname in selected_layers:
        arr = np.asarray(fields[lname], dtype=np.float64)
        if arr.size and not np.all(np.isfinite(arr)):
            raise ValueError(f"Field layer {lname!r} contains non-finite values (NaN or Inf).")
        if not arr.size or float(arr.max()) < float(isolevel):
            continue
        enc = encode_grid_compact(arr)
        rgb = rgb_map.get(lname, FIELD_COLORS[lname])
        if lname in _CLIFF_LAYERS:
            group_tag = "CliffFields"
        elif lname in _ACTIVE_LAYERS:
            group_tag = "ActiveFields"
        else:
            group_tag = "RegionsExplored"
        encoded_layers.append(
            {
                "name": lname,
                "group": group_tag,
                "rgb": [round(float(c), 4) for c in rgb],
                "level": round(float(isolevel), 4),
                "transp": round(float(transp_map.get(lname, _DEFAULT_CORE_TRANSPARENCY)), 3),
                **enc,
            }
        )

    mol_block = Chem.MolToMolBlock(ligand_mol) if embed_ligand else ""
    origin_list = [round(float(v), 5) for v in origin]

    lines = [
        "# Self-contained drag-and-drop PyMOL script generated by pharmacophore-toolkit (Cliffs)",
        "set auto_zoom, off",
        "",
        "python",
        "import base64 as _b64, os as _os, struct as _struct, tempfile as _tf, zlib as _zlib",
        "from pymol import cmd as _cmd, util as _util",
        f"_cf_prefix = {prefix!r}",
        f"_cf_origin = {origin_list!r}",
        f"_cf_spacing = {round(float(spacing), 5)!r}",
        f"_cf_style = {style!r}",
        f"_cf_disable_secondary = {bool(disable_secondary_groups)!r}",
        f"_cf_layers = {encoded_layers!r}",
        "def _cf_write_dx(path, shape, vmin, vmax, b64_str, origin, sp):",
        "    nx, ny, nz = shape",
        "    n_items = nx * ny * nz",
        "    raw = _zlib.decompress(_b64.b64decode(b64_str.encode('ascii')))",
        "    ints = _struct.unpack(f'>{n_items}H', raw)",
        "    span = vmax - vmin",
        "    with open(path, 'w') as fh:",
        "        fh.write(f'object 1 class gridpositions counts {nx} {ny} {nz}\\n')",
        "        fh.write(f'origin {origin[0]:.5f} {origin[1]:.5f} {origin[2]:.5f}\\n')",
        "        fh.write(f'delta {sp:.5f} 0.00000 0.00000\\n')",
        "        fh.write(f'delta 0.00000 {sp:.5f} 0.00000\\n')",
        "        fh.write(f'delta 0.00000 0.00000 {sp:.5f}\\n')",
        "        fh.write(f'object 2 class gridconnections counts {nx} {ny} {nz}\\n')",
        "        fh.write(f'object 3 class array type double rank 0 items {n_items} data follows\\n')",
        "        if span > 1e-12:",
        "            scale = span / 65535.0",
        "            for i in range(0, n_items, 3):",
        "                chunk = ints[i:i+3]",
        "                fh.write(' '.join(f'{vmin + v * scale:.5f}' for v in chunk) + '\\n')",
        "        else:",
        "            for i in range(0, n_items, 3):",
        "                chunk = ints[i:i+3]",
        "                fh.write(' '.join(f'{vmin:.5f}' for _ in chunk) + '\\n')",
        "        fh.write('attribute \"dep\" string \"positions\"\\n')",
        "        fh.write('object \"regular positions regular connections\" class field\\n')",
        "        fh.write('component \"positions\" value 1\\n')",
        "        fh.write('component \"connections\" value 2\\n')",
        "        fh.write('component \"data\" value 3\\n')",
        "_cf_groups = {}",
        "for _ly in _cf_layers:",
        "    _ln = _ly['name']",
        "    _map_name = f'{_cf_prefix}_{_ln}_map'",
        "    _surf_name = f'{_cf_prefix}_{_ln}'",
        "    _mesh_name = f'{_cf_prefix}_{_ln}_mesh'",
        "    _col_name = f'{_cf_prefix}_col_{_ln}'",
        "    _fd, _tmp_dx = _tf.mkstemp(suffix='.dx')",
        "    _os.close(_fd)",
        "    try:",
        "        _cf_write_dx(_tmp_dx, _ly['shape'], _ly['vmin'], _ly['vmax'], _ly['b64'], _cf_origin, _cf_spacing)",
        "        _cmd.load(_tmp_dx, _map_name, format='dx', quiet=1)",
        "    finally:",
        "        if _os.path.exists(_tmp_dx):",
        "            _os.remove(_tmp_dx)",
        "    _cmd.set_color(_col_name, _ly['rgb'])",
        "    _members = [_map_name]",
        "    if _cf_style in ('surface', 'hybrid'):",
        "        _cmd.isosurface(_surf_name, _map_name, float(_ly['level']))",
        "        _cmd.color(_col_name, _surf_name)",
        "        _tval = min(0.78, float(_ly['transp']) + 0.20) if _cf_style == 'hybrid' else float(_ly['transp'])",
        "        _cmd.set('transparency', _tval, _surf_name)",
        "        _cmd.set('surface_quality', 2, _surf_name)",
        "        _members.append(_surf_name)",
        "    if _cf_style in ('mesh', 'hybrid'):",
        "        _target_mesh = _surf_name if _cf_style == 'mesh' else _mesh_name",
        "        _cmd.isomesh(_target_mesh, _map_name, float(_ly['level']))",
        "        _cmd.color(_col_name, _target_mesh)",
        "        _cmd.set('mesh_width', 0.9, _target_mesh)",
        "        _members.append(_target_mesh)",
        "    _cmd.disable(_map_name)",
        "    _cf_groups.setdefault(_ly['group'], []).extend(_members)",
        "for _gname, _members in _cf_groups.items():",
        "    _full_g = f'{_cf_prefix}_{_gname}'",
        "    _cmd.group(_full_g, ' '.join(_members))",
        "    if _cf_disable_secondary and _gname in ('ActiveFields', 'RegionsExplored'):",
        "        _cmd.disable(_full_g)",
    ]

    if embed_ligand and mol_block:
        lig_obj = f"{prefix}_ligand"
        lines.extend(
            [
                f"_cf_mol = {mol_block!r}",
                f"_cmd.read_molstr(_cf_mol, {lig_obj!r})",
                f"_cmd.show('sticks', {lig_obj!r})",
                f"_cmd.hide('everything', '({lig_obj} and elem H)')",
                f"_cmd.set('stick_radius', 0.16, {lig_obj!r})",
                f"_util.cbag({lig_obj!r})",
            ]
        )

    lines.append("python end")
    lines.append("")

    # Optional object-name-agnostic pocket residue selection (only when explicitly requested via pocket_repr)
    if pocket_residues and pocket_repr is not None:
        sel_parts = []
        for row in pocket_residues:
            resi_expr = pymol_resi_expr(row["residue_number"], row.get("insertion_code", ""))
            ch = str(row.get("chain", "")).strip()
            if ch:
                sel_parts.append(f"(chain {ch} and resi {resi_expr})")
            else:
                sel_parts.append(f"(resi {resi_expr})")
        if sel_parts:
            sel_name = f"{prefix}_cliff_pocket"
            expr = f"polymer.protein and ({' or '.join(sel_parts)})"
            lines.append(f"select {sel_name}, {expr}")
            lines.append(f"show {pocket_repr}, {sel_name}")
            lines.append(f"util.cnc {sel_name}")
            if show_pocket_labels:
                lines.append(f"label {sel_name} and name CA, '%s%s' % (resn.capitalize(), resi)")
            lines.append("deselect")
            lines.append("")

    lines.append("set auto_zoom, on")
    if encoded_layers:
        lines.append(f"zoom {prefix}_{encoded_layers[0]['name']}, buffer=4.0")

    with open(savepath, "w") as f:
        f.write("\n".join(lines) + "\n")

    if verbose:
        print(f"Volumetric activity-cliff script written to {savepath}.")
