"""
Shared internal utilities for color conversion, PyMOL script generation, and atom-role checks.
"""

import json
import math
import os
import re
from collections.abc import Sequence
from typing import Optional, Union

import matplotlib.colors as mcolors
import numpy as np
from rdkit import Chem


def _contains_bool(value) -> bool:
    """Return True if ``value`` is a boolean or a sequence/array containing any boolean element."""
    if isinstance(value, (bool, np.bool_)):
        return True
    if isinstance(value, np.ndarray):
        return value.dtype == np.bool_ or any(_contains_bool(x) for x in value.flat)
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
        return any(_contains_bool(x) for x in value)
    return False


def color_convert(color: Union[str, Sequence[float]]) -> tuple[float, float, float]:
    """
    Convert a CSS color name, hex string, or RGB(A) sequence to a normalized ``(r, g, b)`` float tuple.

    :param color: Union[str, Sequence[float]]
        Color to convert to RGB. Accepts a CSS color name, hex string, or 3-/4-element sequence/array
        with finite channel values in ``[0.0, 1.0]``.

    :return: tuple[float, float, float]
        Normalized RGB tuple with channel values in ``[0.0, 1.0]``.
    """
    if color is None or _contains_bool(color):
        raise ValueError(f"{color!r} is not a valid color!")
    try:
        rgba = mcolors.to_rgba(color)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{color!r} is not a valid color!") from exc
    if any(not math.isfinite(float(c)) or not (0.0 <= float(c) <= 1.0) for c in rgba):
        raise ValueError(f"{color!r} is not a valid color!")
    return (float(rgba[0]), float(rgba[1]), float(rgba[2]))


def resolve_color_palette(
    base_palette: dict,
    color: Optional[dict],
    *,
    normalize_base: bool = True,
) -> dict:
    """
    Copy ``base_palette`` and merge optional validated color overrides without mutating inputs.

    :param base_palette: dict
        Default mapping of names to colors.
    :param color: Optional[dict]
        Optional mapping of names to CSS color names, hex strings, or RGB(A) sequences.
    :param normalize_base: bool
        If True (default), normalize ``base_palette`` values to ``(r, g, b)`` float tuples;
        if False, preserve ``base_palette`` values as-is.

    :return: dict
        Resolved color palette dictionary.
    """
    palette = (
        {k: color_convert(v) for k, v in base_palette.items()}
        if normalize_base
        else dict(base_palette)
    )
    if color is None:
        return palette
    if not isinstance(color, dict):
        raise ValueError("color must be a dict mapping names to colors.")
    for key, val in color.items():
        palette[key] = color_convert(val)
    return palette


def rgb_to_hex(rgb: tuple[float, float, float], uppercase: bool = False) -> str:
    """
    Convert a normalized (0..1) RGB tuple into a CSS ``#rrggbb`` hex color string.
    :param rgb: tuple[float, float, float]
        RGB color tuple with channel values in [0.0, 1.0].
    :param uppercase: bool
        If True, return uppercase hex digits (e.g. ``'#1D4ED8'``); otherwise lowercase.
    :return: str
        Hex color string prefixed with ``'#'``.
    """
    fmt = "#{:02X}{:02X}{:02X}" if uppercase else "#{:02x}{:02x}{:02x}"
    return fmt.format(
        *(max(0, min(255, int(round(255.0 * float(c))))) for c in rgb[:3])
    )


def import_marimo():
    """Import and return ``marimo``, raising ``ModuleNotFoundError`` with an install hint if unavailable."""
    try:
        import marimo as mo
    except ImportError as exc:
        raise ModuleNotFoundError(
            'marimo is required for type="marimo". Install it with: pip install "pharmacophore-toolkit[marimo]"'
        ) from exc
    return mo


def json_for_script(obj) -> str:
    """Serialize ``obj`` to JSON safe for embedding inside an HTML ``<script>`` block."""
    return json.dumps(obj).replace("</", r"<\/").replace("<!--", r"<\!--")


def sanitize_pymol_name(name: Optional[str], fallback: str = "Mol") -> str:
    """
    Sanitize a molecule or feature name for safe use in PyMOL object identifiers and filenames.
    :param name: Optional[str]
        Raw name string.
    :param fallback: str
        Fallback identifier returned when sanitization yields an empty string. Defaults to ``'Mol'``.
    :return: str
        Identifier containing only ASCII letters, digits, and underscores.
    """
    text = "" if name is None else str(name).strip()
    cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", text).strip("_")
    return cleaned or fallback


def pymol_resi_expr(res_num: int, ins_code: str = "") -> str:
    """
    Format a PDB residue number and optional insertion code for PyMOL ``resi`` selection syntax,
    escaping negative residue indices.

    :param res_num: int
        PDB residue sequence number (may be negative).
    :param ins_code: str
        Optional PDB insertion code (e.g., ``'A'``). Non-alphanumeric characters are stripped.

    :return: str
        PyMOL ``resi`` token such as ``'60'``, ``'60A'``, ``r'\\-5'``, or ``r'\\-5A'``.
    """
    rnum = int(res_num)
    base = rf"\-{abs(rnum)}" if rnum < 0 else str(rnum)
    ins = "".join(ch for ch in str(ins_code or "").strip() if ch.isalnum())
    return f"{base}{ins}"


def unique_pymol_names(names: list[str]) -> list[str]:
    """
    Sanitize a list of molecule names and disambiguate case-insensitive duplicates so PyMOL
    objects and output filenames never collide.
    :param names: list[str]
        Sequence of raw molecule names.
    :return: list[str]
        Unique sanitized identifiers preserving the input order.
    """
    sanitized = [sanitize_pymol_name(n, fallback=f"Mol_{i}") for i, n in enumerate(names)]
    counts: dict[str, int] = {}
    for s in sanitized:
        key = s.lower()
        counts[key] = counts.get(key, 0) + 1

    used_lower: set[str] = set()
    unique: list[str] = []
    for i, s in enumerate(sanitized):
        candidate = s
        if counts[s.lower()] > 1 or candidate.lower() in used_lower:
            candidate = f"{s}_{i}"
            k = 1
            while candidate.lower() in used_lower:
                candidate = f"{s}_{i}_{k}"
                k += 1
        used_lower.add(candidate.lower())
        unique.append(candidate)
    return unique


def resolve_pml_output_paths(
    savepath: Optional[Union[str, os.PathLike]],
    mol_names: list[str],
    suffix: str,
) -> tuple[list[str], list[str]]:
    """
    Resolve one or more PyMOL ``.pml`` output paths from ``savepath`` and molecule names.

    For a single molecule, ``savepath`` may be either an explicit ``.pml`` file path or an output
    directory (writing ``<dir>/<mol_name>_<suffix>.pml``). For multiple molecules, ``savepath`` must
    be an output directory and produces one ``<mol_name>_<suffix>.pml`` file per molecule.
    :param savepath: Optional[Union[str, os.PathLike]]
        Required ``.pml`` file path (single molecule) or output directory path.
    :param mol_names: list[str]
        Molecule names corresponding to the items being exported.
    :param suffix: str
        Filename suffix placed before ``.pml`` when writing inside a directory (e.g. ``'pli'``,
        ``'cliffs'``, or ``'pharmacophore'``).
    :return: tuple[list[str], list[str]]
        Tuple of ``(output_paths, safe_names)`` aligned with ``mol_names``.
    """
    if savepath is None or not isinstance(savepath, (str, os.PathLike)):
        raise ValueError("savepath must be a non-empty .pml file path or output directory.")
    raw_path = os.fspath(savepath)
    if not isinstance(raw_path, str):
        raise ValueError("savepath must be a non-empty .pml file path or output directory.")
    savepath_str = raw_path.strip()
    if not savepath_str:
        raise ValueError("savepath must be a non-empty .pml file path or output directory.")
    if not mol_names:
        raise ValueError("At least one molecule is required to export a .pml script.")

    safe_names = unique_pymol_names(mol_names)
    is_pml_file = savepath_str.lower().endswith(".pml")

    if len(safe_names) == 1:
        if is_pml_file:
            if os.path.isdir(savepath_str):
                raise ValueError(
                    f"savepath {savepath_str!r} is an existing directory; expected a .pml file path."
                )
            parent_dir = os.path.dirname(savepath_str)
            if parent_dir:
                os.makedirs(parent_dir, exist_ok=True)
            return [savepath_str], safe_names
        if os.path.isfile(savepath_str):
            raise ValueError(
                f"savepath {savepath_str!r} is an existing file; expected a .pml file path or output directory."
            )
        os.makedirs(savepath_str, exist_ok=True)
        return [os.path.join(savepath_str, f"{safe_names[0]}_{suffix}.pml")], safe_names

    if is_pml_file:
        raise ValueError(
            f"Multiple molecules ({len(safe_names)}) require an output directory for savepath, "
            f"got .pml file path {savepath_str!r}."
        )
    if os.path.isfile(savepath_str):
        raise ValueError(
            f"savepath {savepath_str!r} is an existing file; expected an output directory for "
            f"{len(safe_names)} molecules."
        )
    os.makedirs(savepath_str, exist_ok=True)
    return [os.path.join(savepath_str, f"{name}_{suffix}.pml") for name in safe_names], safe_names


def is_hbond_acceptor_nitrogen(atom: Chem.Atom) -> bool:
    """
    Return True when a nitrogen atom can act as a hydrogen-bond acceptor (works with both explicit
    and implicit hydrogens). Excludes positively charged/4-coordinate N, pyrrole/indole-like
    aromatic [nX3], conjugated arylamines ([NX3]-a), and neutral amide/sulfonamide/phosphoramide/
    amidine nitrogens while preserving deprotonated anions (e.g. sulfonamide [N-]), pyridines,
    imines, nitriles, and neutral aliphatic amines.
    :param atom: Chem.Atom
        RDKit atom to inspect.
    :return: bool
        True if the atom is a valid hydrogen-bond acceptor nitrogen.
    """
    if atom.GetAtomicNum() != 7:
        return False
    chg = atom.GetFormalCharge()
    if chg > 0:
        return False
    if chg < 0:
        return True
    total_deg = atom.GetTotalDegree()
    if total_deg >= 4:
        return False
    if atom.GetIsAromatic():
        return total_deg < 3
    if total_deg == 3:
        for bond in atom.GetBonds():
            if bond.GetBondTypeAsDouble() != 1.0:
                continue
            nb = bond.GetOtherAtom(atom)
            if nb.GetIsAromatic():
                return False
            if nb.GetAtomicNum() in (6, 15, 16) and any(
                b.GetBondTypeAsDouble() == 2.0 and b.GetOtherAtom(nb).GetAtomicNum() in (7, 8, 16)
                for b in nb.GetBonds()
            ):
                return False
    return True


def format_pymol_split_spheres_block(
    split_specs: list[tuple[str, float, float, float, tuple[float, float, float], float, float]],
    sphere_scale: Optional[float] = None,
    transparency: float = 0.0,
) -> str:
    """
    Generate a PyMOL python...python end CGO block rendering multi-color spherical
    wedges for coincident pharmacophore features so PyMOL matches 3D View split spheres.
    :param split_specs: list
        Entries of (obj_name, x, y, z, (r, g, b), phi0, phi1).
    :param sphere_scale: Optional[float]
        Multiplier applied to PyMOL's pseudoatom base VdW radius (None uses 1.0x base VdW).
    :param transparency: float
        CGO transparency in [0.0, 1.0] (0.0 opaque).
    :return: str
        PyMOL python...python end script block, or '' when split_specs is empty.
    """
    if not split_specs:
        return ""

    scale_expr = f"_ph_base_r * {float(sphere_scale)}" if sphere_scale is not None else "_ph_base_r"
    transp_val = round(float(transparency), 3)
    lines = [
        "python",
        "import math as _math",
        "from pymol import cmd as _cmd, cgo as _cgo",
        "_ph_prev_az = _cmd.get('auto_zoom')",
        "_cmd.set('auto_zoom', 0, quiet=1)",
        "_cmd.pseudoatom('_ph_vdw_probe', pos=[0.0, 0.0, 0.0], quiet=1)",
        "_ph_mdl = _cmd.get_model('_ph_vdw_probe')",
        "_ph_base_r = float(_ph_mdl.atom[0].vdw) if (_ph_mdl.atom and float(_ph_mdl.atom[0].vdw) > 0) else 1.0",
        "_cmd.delete('_ph_vdw_probe')",
        "_cmd.set('auto_zoom', _ph_prev_az, quiet=1)",
        f"_ph_r = {scale_expr}",
        "def _ph_load_wedge(name, cx, cy, cz, r, rgb, phi0, phi1, transp):",
        "    n_lat, n_lon = 20, 16",
        "    stride = n_lon + 1",
        "    verts, norms = [], []",
        "    for i in range(n_lat + 1):",
        "        th = _math.pi * i / n_lat",
        "        st, ct = _math.sin(th), _math.cos(th)",
        "        for j in range(n_lon + 1):",
        "            ph = phi0 + (phi1 - phi0) * j / n_lon",
        "            nx, ny, nz = st * _math.sin(ph), ct, st * _math.cos(ph)",
        "            verts.append((cx + r * nx, cy + r * ny, cz + r * nz))",
        "            norms.append((nx, ny, nz))",
        "    obj = [_cgo.BEGIN, _cgo.TRIANGLES, _cgo.COLOR, rgb[0], rgb[1], rgb[2]]",
        "    for i in range(n_lat):",
        "        for j in range(n_lon):",
        "            v00 = i * stride + j",
        "            v10 = (i + 1) * stride + j",
        "            v11 = (i + 1) * stride + (j + 1)",
        "            v01 = i * stride + (j + 1)",
        "            if i > 0:",
        "                for k in (v00, v11, v01):",
        "                    obj.extend([_cgo.NORMAL, *norms[k], _cgo.VERTEX, *verts[k]])",
        "            if i < n_lat - 1:",
        "                for k in (v00, v10, v11):",
        "                    obj.extend([_cgo.NORMAL, *norms[k], _cgo.VERTEX, *verts[k]])",
        "    obj.append(_cgo.END)",
        "    _cmd.load_cgo(obj, name)",
        "    if transp > 0.0:",
        "        _cmd.set('cgo_transparency', transp, name)",
    ]
    for obj_name, x, y, z, rgb, phi0, phi1 in split_specs:
        r_c, g_c, b_c = float(rgb[0]), float(rgb[1]), float(rgb[2])
        lines.append(
            f"_ph_load_wedge({obj_name!r}, {x:.5f}, {y:.5f}, {z:.5f}, _ph_r, "
            f"({r_c:.4f}, {g_c:.4f}, {b_c:.4f}), {phi0:.6f}, {phi1:.6f}, {transp_val})"
        )
    lines.append("python end")
    return "\n".join(lines) + "\n"
