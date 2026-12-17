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
        if value.dtype == np.bool_:
            return True
        return value.dtype == object and any(_contains_bool(x) for x in value.flat)
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
        return any(_contains_bool(x) for x in value)
    if hasattr(value, "to_numpy") and callable(value.to_numpy):
        return _contains_bool(value.to_numpy())
    return False


CONCENTRATION_OFFSETS: dict[str, float] = {
    "nM": 9.0,
    "uM": 6.0,
    "µM": 6.0,
    "mM": 3.0,
}

_HIGHER_IS_BETTER_UNITS = frozenset(
    {"%", "pct", "percent", "pic50", "pki", "pec50", "pkd", "pac50", "pgi50", "pkb", "raw"}
)


def coerce_activity_array(values) -> np.ndarray:
    """
    Coerce numeric or comma-formatted string activity values to a 1D ``float64`` NumPy array.

    Rejects boolean values (``bool`` / ``np.bool_``) with ``ValueError``.

    :param values: Sequence
        Iterable or array of numeric or comma-formatted string activity values.

    :return: np.ndarray
        1D ``float64`` NumPy array of coerced activity values.
    """
    if _contains_bool(values):
        raise ValueError("Activity values cannot contain boolean values.")
    arr = np.asarray(values)
    if np.issubdtype(arr.dtype, np.number):
        return arr.astype(np.float64)
    cleaned = [str(v).replace(",", "") for v in arr.tolist()]
    return np.asarray(cleaned, dtype=np.float64)


def to_pscale(activity: Optional[Sequence], units: str = "nM") -> list[float]:
    """
    Convert activity values to a higher-is-better numeric potency scale.

    Molar concentration units (``'nM'``, ``'uM'``/``'µM'``, ``'mM'``) are converted via
    ``-log10(c_M)``. Higher-is-better scales (``'%'``, ``'pIC50'``, ``'pKi'``, ``'pEC50'``,
    ``'pKd'``, ``'pAC50'``, ``'pGI50'``, ``'pKb'``, ``'raw'``) are returned as floats directly.

    :param activity: Optional[Sequence]
        Activity values to convert.
    :param units: str
        Activity unit identifier. Defaults to ``'nM'``.

    :return: list[float]
        Converted higher-is-better potency values.
    """
    if units is None or not isinstance(units, str):
        raise ValueError(f"Invalid units={units!r}.")
    if _contains_bool(activity):
        raise ValueError("Error! Input Activity cannot contain boolean values!")
    unit_clean = units.strip()
    unit_lower = unit_clean.lower()

    if unit_clean in CONCENTRATION_OFFSETS:
        arr = np.asarray(activity, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise ValueError("Error! Input Activity must be finite numbers!")
        if np.any(arr <= 0):
            raise ValueError("Error! Input Activity must be greater than 0!")
        offset = CONCENTRATION_OFFSETS[unit_clean]
        return [float(offset - np.log10(v)) for v in arr]

    if unit_lower in _HIGHER_IS_BETTER_UNITS:
        arr = np.asarray(activity, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise ValueError("Error! Input Activity must be finite numbers!")
        return [float(v) for v in arr]

    raise ValueError(
        f"Unsupported units={units!r}. Expected 'nM', 'uM'/'µM', 'mM', '%', "
        "'pIC50', 'pKi', 'pEC50', 'pKd', 'pAC50', 'pGI50', 'pKb', or 'raw'."
    )


def resolve_mol_index(
    mol: Union[int, str],
    names: Sequence[str],
    *,
    allow_negative: bool = False,
    not_found_exc: type[Exception] = ValueError,
    label: str = "Molecule",
) -> int:
    """
    Resolve a 0-based integer index or molecule name string into a validated index in ``names``.

    Rejects booleans (``bool`` / ``np.bool_``) with ``TypeError``, accepts ``int`` and
    ``np.integer``, and matches strings by exact match first, then stripped case-insensitive match.

    :param mol: Union[int, str]
        0-based integer index or molecule name string.
    :param names: Sequence[str]
        Ordered sequence of molecule names.
    :param allow_negative: bool
        When ``True``, allow negative Python-style indices (e.g. ``-1``). Defaults to ``False``.
    :param not_found_exc: type[Exception]
        Exception type raised when a string name is not found. Defaults to ``ValueError``.
    :param label: str
        Human-readable entity label used in error messages (e.g. ``'Molecule'`` or ``'Ligand'``).

    :return: int
        Validated 0-based index into ``names``.
    """
    n_items = len(names)
    if isinstance(mol, (bool, np.bool_)):
        raise TypeError(f"mol must be a 0-based integer index or a {label.lower()} name string.")
    if isinstance(mol, (int, np.integer)):
        idx = int(mol)
        if allow_negative and idx < 0:
            idx += n_items
        if not (0 <= idx < n_items):
            raise IndexError(f"{label} index {mol} out of range for {n_items} {label.lower()}(s).")
        return idx
    if isinstance(mol, str):
        for i, name in enumerate(names):
            if name == mol:
                return i
        mol_ci = mol.strip().lower()
        for i, name in enumerate(names):
            if name.lower() == mol_ci:
                return i
        raise not_found_exc(f"{label} {mol!r} not found. Available: {list(names)}")
    raise TypeError(f"mol must be a 0-based integer index or a {label.lower()} name string.")


def extract_mol_name(mol: Chem.Mol, fallback: str = "") -> str:
    """
    Return a molecule's stripped ``_Name`` property when non-empty, else ``fallback``.

    :param mol: Chem.Mol
        RDKit molecule to inspect.
    :param fallback: str
        Fallback string returned when ``_Name`` is absent or blank. Defaults to ``''``.

    :return: str
        Extracted molecule name or ``fallback``.
    """
    prop_name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
    return prop_name or fallback


def normalize_mol_names(
    mol_names: Union[str, Sequence],
    count: int,
    *,
    item_label: str = "molecules",
) -> list[str]:
    """
    Validate and normalize ``mol_names`` against ``count`` items.

    Accepts a single string (when ``count == 1``) or a sequence of length ``count``.
    ``None`` entries are normalized to ``''``; other entries are converted via ``str``.

    :param mol_names: Union[str, Sequence]
        Single molecule name string or sequence of names.
    :param count: int
        Expected number of names.
    :param item_label: str
        Label describing the items in length-mismatch errors (e.g. ``'molecules'`` or ``'query_mols'``).

    :return: list[str]
        Normalized list of ``count`` strings.
    """
    if isinstance(mol_names, str):
        names_list: list = [mol_names]
    elif isinstance(mol_names, np.ndarray) and mol_names.ndim == 1:
        names_list = mol_names.tolist()
    elif isinstance(mol_names, Sequence) and not isinstance(mol_names, (bytes, bytearray)):
        names_list = list(mol_names)
    else:
        raise TypeError("mol_names must be a string or a sequence of strings.")

    if len(names_list) != count:
        raise ValueError(
            f"Length of mol_names ({len(names_list)}) must match number of {item_label} ({count})."
        )
    return ["" if n is None else str(n) for n in names_list]


def coincident_feature_wedges(
    feats: Sequence,
    *,
    decimals: int = 3,
) -> list[tuple[int, int, Optional[float], Optional[float]]]:
    """
    Group pharmacophore features sharing identical rounded 3D coordinates into equal spherical wedges.

    :param feats: Sequence
        Sequence of feature entries ``[family, atom_indices, x, y, z, ...]``.
    :param decimals: int
        Coordinate rounding precision used to detect coincident positions. Defaults to ``3``.

    :return: list[tuple[int, int, Optional[float], Optional[float]]]
        Per-feature ``(rank, group_size, phi0, phi1)`` tuples aligned with ``feats``.
        Standalone features have ``rank=0, group_size=1, phi0=None, phi1=None``; coincident
        features partition ``[0, 2*pi)`` evenly across ``group_size`` wedges.
    """
    keys = [
        (round(float(feat[2]), decimals), round(float(feat[3]), decimals), round(float(feat[4]), decimals))
        for feat in feats
    ]
    coord_groups: dict[tuple[float, float, float], list[int]] = {}
    for idx, key in enumerate(keys):
        coord_groups.setdefault(key, []).append(idx)

    result: list[tuple[int, int, Optional[float], Optional[float]]] = []
    for idx, key in enumerate(keys):
        group = coord_groups[key]
        k = len(group)
        if k == 1:
            result.append((0, 1, None, None))
        else:
            rank = group.index(idx)
            phi0 = 2.0 * math.pi * rank / k
            phi1 = 2.0 * math.pi * (rank + 1) / k
            result.append((rank, k, phi0, phi1))
    return result


def strip_hs_with_index_map(
    mol: Chem.Mol,
    *,
    remove_isotopes: bool = False,
) -> tuple[Chem.Mol, dict[int, int], dict[int, int]]:
    """
    Remove explicit hydrogens from a copy of ``mol`` and return bidirectional atom-index maps.

    Temporary tagging properties are cleared from the returned heavy-atom molecule.

    :param mol: Chem.Mol
        Input RDKit molecule (not modified in place).
    :param remove_isotopes: bool
        When ``True``, also remove isotopic hydrogens (e.g. ``[2H]`` / ``[3H]``). Defaults to ``False``.

    :return: tuple[Chem.Mol, dict[int, int], dict[int, int]]
        Tuple of ``(mol_no_h, full_to_heavy_idx, heavy_to_full_idx)``.
    """
    prop_key = "_ph_full_idx"
    tagged = Chem.Mol(mol)
    for atom in tagged.GetAtoms():
        atom.SetIntProp(prop_key, atom.GetIdx())

    if remove_isotopes:
        params = Chem.RemoveHsParameters()
        params.removeIsotopes = True
        mol_no_h = Chem.RemoveHs(tagged, params)
    else:
        mol_no_h = Chem.RemoveHs(tagged)

    full_to_heavy: dict[int, int] = {}
    heavy_to_full: dict[int, int] = {}
    for atom in mol_no_h.GetAtoms():
        full_idx = atom.GetIntProp(prop_key)
        heavy_idx = atom.GetIdx()
        full_to_heavy[full_idx] = heavy_idx
        heavy_to_full[heavy_idx] = full_idx
        atom.ClearProp(prop_key)

    return mol_no_h, full_to_heavy, heavy_to_full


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


def import_py3dmol():
    """Import and return ``py3Dmol``, raising ``ModuleNotFoundError`` with an install hint if unavailable."""
    try:
        import py3Dmol
    except ImportError as exc:
        raise ModuleNotFoundError(
            'py3Dmol is required for interactive Jupyter 3D views (type="jupyter"). '
            "Install it with: pip install py3Dmol"
        ) from exc
    return py3Dmol


def import_ipywidgets():
    """Import and return ``ipywidgets``, raising ``ModuleNotFoundError`` with an install hint if unavailable."""
    try:
        import ipywidgets as widgets
    except ImportError as exc:
        raise ModuleNotFoundError(
            'ipywidgets is required for interactive Jupyter widget controls (type="jupyter"). '
            "Install it with: pip install ipywidgets"
        ) from exc
    return widgets


def import_ipython_display():
    """Import and return ``IPython.display.display``, raising ``ModuleNotFoundError`` with an install hint if unavailable."""
    try:
        from IPython.display import display
    except ImportError as exc:
        raise ModuleNotFoundError(
            'IPython is required to display interactive Jupyter widgets (type="jupyter"). '
            "Install it with: pip install ipython"
        ) from exc
    return display


def json_for_script(obj) -> str:
    """Serialize ``obj`` to JSON safe for embedding inside an HTML ``<script>`` block."""
    return json.dumps(obj).replace("</", r"<\/").replace("<!--", r"<\!--")


def create_cairo_drawer(width: int, height: int):
    """
    Create an RDKit ``MolDraw2DCairo`` instance or raise a clear ``RuntimeError`` on Cairo-less builds.

    :param width: int
        Canvas width in pixels.
    :param height: int
        Canvas height in pixels.

    :return: rdkit.Chem.Draw.rdMolDraw2D.MolDraw2DCairo
        Initialized RDKit Cairo 2D drawing surface.
    """
    from rdkit.Chem.Draw import rdMolDraw2D

    cairo_cls = getattr(rdMolDraw2D, "MolDraw2DCairo", None)
    if cairo_cls is None:
        raise RuntimeError(
            "RDKit was built without Cairo support (rdMolDraw2D.MolDraw2DCairo is unavailable). "
            "Install a Cairo-enabled RDKit build to render 2D PNG depictions."
        )
    return cairo_cls(int(width), int(height))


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
    raw_path = os.fspath(savepath) if isinstance(savepath, (str, os.PathLike)) else None
    savepath_str = raw_path.strip() if isinstance(raw_path, str) else ""
    if not savepath_str:
        raise ValueError("savepath must be a non-empty .pml file path or output directory.")
    if not mol_names:
        raise ValueError("At least one molecule is required to export a .pml script.")

    safe_names = unique_pymol_names(mol_names)
    is_pml_file = savepath_str.lower().endswith(".pml")

    if is_pml_file:
        if len(safe_names) > 1:
            raise ValueError(
                f"Multiple molecules ({len(safe_names)}) require an output directory for savepath, "
                f"got .pml file path {savepath_str!r}."
            )
        if os.path.isdir(savepath_str):
            raise ValueError(
                f"savepath {savepath_str!r} is an existing directory; expected a .pml file path."
            )
        parent_dir = os.path.dirname(savepath_str)
        if parent_dir:
            os.makedirs(parent_dir, exist_ok=True)
        return [savepath_str], safe_names

    if os.path.isfile(savepath_str):
        expected = (
            "a .pml file path or output directory"
            if len(safe_names) == 1
            else f"an output directory for {len(safe_names)} molecules"
        )
        raise ValueError(f"savepath {savepath_str!r} is an existing file; expected {expected}.")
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
