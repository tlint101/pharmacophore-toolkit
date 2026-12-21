"""
Interaction table generation (``PLI.to_df``), residue tag formatting/parsing, and categorical
interaction fingerprint barcode plotting (``PLI.plot_barcode``) for :mod:`pharmacophore.pli`.
"""

from collections.abc import Sequence
import math
import re
from typing import Optional, Union

from matplotlib.colors import BoundaryNorm, ListedColormap, is_color_like
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from tqdm import tqdm

from pharmacophore.constants import (
    DEFAULT_PLI_CUTOFFS,
    METAL_RESIDUES,
    PROLIG_COLORS,
    PROLIG_DEFAULT_INTERACTIONS,
    PROLIG_INTERACTION_ORDER,
)
from pharmacophore._utils import resolve_color_palette
from pharmacophore.pli.io import _residue_key, _resolve_show_chain
from pharmacophore.pli.render_2d import _finalize_matplotlib_figure, _validate_dpi_and_figsize

_SHORT_RESIDUE_NAMES = frozenset(
    METAL_RESIDUES | {"DA", "DG", "DC", "DT", "DI", "DU", "A", "C", "G", "U", "T", "I"}
)
_RES_TAG_PATTERNS = (
    # Standard 3+ letter residue names (ASP173A, SER-5A, LEU60AA, GLY42)
    re.compile(r"^([A-Za-z]{3,})(-?\d+)([A-Za-z]*)$"),
    # Leading- or middle-digit 2-3 char CCD names (2MG105A, 1MA42A, H2O501A, 5MU12)
    re.compile(r"^([0-9][A-Za-z]{1,2}|[A-Za-z][0-9][A-Za-z])(-?\d+)([A-Za-z]*)$"),
    # Negative residue numbers with any 1-3 char residue name (SO4-5A, ZN-1A)
    re.compile(r"^([A-Za-z0-9]{1,3})(-\d+)([A-Za-z]*)$"),
)
_RES_TAG_SHORT_RE = re.compile(r"^([A-Za-z]{1,2})(\d+)([A-Za-z]*)$")
_RES_TAG_ALNUM3_RE = re.compile(r"^([A-Za-z][A-Za-z0-9]{2})(\d+)([A-Za-z]*)$")
_RES_TAG_FALLBACK_RE = re.compile(r"^([A-Za-z0-9]{1,3}?)(-?\d+)([A-Za-z]*)$")


def _parse_residue_tag_sort_key(res_tag: str) -> tuple:
    """
    Parse a residue tag (e.g. ``'ASP173A'``, ``'SER-5A'``, ``'SO4105A'``, ``'2MG105A'``,
    ``'ZN401A'``, ``'LEU60A:A'``, or ``'ASP10:1'``) into ``(res_num, ins_code, chain, res_name, res_tag)``.
    """
    tag = str(res_tag)
    if ":" in tag:
        head, explicit_chain = tag.rsplit(":", 1)
    else:
        head, explicit_chain = tag, None

    match = None
    for pat in _RES_TAG_PATTERNS:
        match = pat.match(head)
        if match is not None:
            break

    if match is None:
        m_short = _RES_TAG_SHORT_RE.match(head)
        if m_short is not None and m_short.group(1).upper() in _SHORT_RESIDUE_NAMES:
            match = m_short
        else:
            match = _RES_TAG_ALNUM3_RE.match(head) or _RES_TAG_FALLBACK_RE.match(head)

    if match is None:
        return (float("inf"), "", "", tag, tag)

    res_name, res_num_str, suffix = match.groups()
    if explicit_chain is not None:
        ins_code, chain = suffix, explicit_chain
    elif len(suffix) >= 2:
        ins_code, chain = suffix[0], suffix[1:]
    else:
        ins_code, chain = "", suffix

    return (int(res_num_str), ins_code, chain, res_name, tag)


def _format_table_residue_tags(
    residues: Sequence[dict],
    *,
    show_chain: Union[bool, str] = True,
) -> list[str]:
    """
    Format uppercase residue header tags aligned 1-to-1 with ``residues``.

    When ``include_chain`` resolves to ``True``, keeps compact legacy tags (e.g. ``'ASP173A'``,
    ``'LEU60AA'``) whenever unambiguous, and inserts a ``':'`` chain delimiter (e.g. ``'ASP10:1'``,
    ``'LEU60:A'``) for numeric chains or whenever two distinct residues would otherwise share the
    same raw tag.
    """
    res_list = list(residues)
    include_chain = _resolve_show_chain(show_chain, (r.get("chain", "") for r in res_list))
    if not res_list:
        return []
    if not include_chain:
        return [
            f"{r['residue_name']}{int(r['residue_number'])}{str(r.get('insertion_code', '') or '').strip()}"
            for r in res_list
        ]

    parsed = [
        (
            str(r["residue_name"]),
            int(r["residue_number"]),
            str(r.get("insertion_code", "") or "").strip(),
            str(r.get("chain", "") or "").strip(),
        )
        for r in res_list
    ]
    raw_to_identities: dict[str, set[tuple[str, int, str, str]]] = {}
    for ident in parsed:
        res_name, res_num, ins, ch = ident
        raw_tag = f"{res_name}{res_num}{ins}{ch}"
        raw_to_identities.setdefault(raw_tag, set()).add(ident)

    tags: list[str] = []
    for res_name, res_num, ins, ch in parsed:
        raw_tag = f"{res_name}{res_num}{ins}{ch}"
        needs_colon = bool(ch) and (ch[0].isdigit() or len(raw_to_identities[raw_tag]) > 1)
        if needs_colon:
            tags.append(f"{res_name}{res_num}{ins}:{ch}")
        else:
            tags.append(raw_tag)
    return tags


def _prepare_barcode_rows(
    df: pd.DataFrame,
    group_by: str,
) -> tuple[list[tuple[str, str, str]], list[float], list[str], list[float]]:
    """Parse, sort, and compute tick centers and divider lines for ``PLI.plot_barcode()``."""
    raw_cols = [
        c
        for c in df.columns
        if c not in ("name", "mol_name", "smiles")
        and (pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_bool_dtype(df[c]))
    ]
    parsed: list[tuple[str, str, str]] = []
    for col in raw_cols:
        col_str = str(col)
        if "_" in col_str:
            itype, res_tag = col_str.split("_", 1)
        else:
            itype, res_tag = col_str, col_str
        parsed.append((col, itype, res_tag))

    if not parsed:
        return [], [], [], []

    order_map = {name: i for i, name in enumerate(PROLIG_INTERACTION_ORDER)}
    if group_by == "residue":
        parsed.sort(
            key=lambda item: (
                _parse_residue_tag_sort_key(item[2]),
                order_map.get(item[1], len(order_map)),
                item[1],
            )
        )
        ytick_pos: list[float] = []
        ytick_labels: list[str] = []
        dividers: list[float] = []
        start = 0
        while start < len(parsed):
            tag = parsed[start][2]
            end = start + 1
            while end < len(parsed) and parsed[end][2] == tag:
                end += 1
            ytick_pos.append(0.5 * (start + end))
            ytick_labels.append(tag)
            if end < len(parsed):
                dividers.append(float(end))
            start = end
        return parsed, ytick_pos, ytick_labels, dividers

    parsed.sort(
        key=lambda item: (
            order_map.get(item[1], len(order_map)),
            item[1],
            _parse_residue_tag_sort_key(item[2]),
        )
    )
    ytick_pos = [r + 0.5 for r in range(len(parsed))]
    ytick_labels = [item[2] for item in parsed]
    dividers = [float(r) for r in range(1, len(parsed)) if parsed[r][1] != parsed[r - 1][1]]
    return parsed, ytick_pos, ytick_labels, dividers


def _build_interaction_df(
    pli,
    *,
    mol_names: Optional[list[str]] = None,
    interactions: Union[str, list[str]] = "default",
    count: bool = True,
    show_chain: Union[bool, str] = "auto",
    drop_empty: bool = True,
    show_progress: bool = False,
    **cutoffs,
) -> pd.DataFrame:
    """Build the protein–ligand interaction count DataFrame for ``PLI.to_df()``."""
    if not isinstance(count, bool):
        raise TypeError(
            f"count must be a bool (True for ligand-atom counts, False for binary 0/1), got {count!r}."
        )

    if not isinstance(show_progress, bool):
        raise TypeError(f"show_progress must be a bool, got {show_progress!r}.")

    _resolve_show_chain(show_chain, ())

    if isinstance(interactions, str):
        preset = interactions.strip().lower()
        if preset == "default":
            active = list(PROLIG_DEFAULT_INTERACTIONS)
        elif preset == "all":
            active = [
                name
                for name in PROLIG_INTERACTION_ORDER
                if name not in ("FaceToFace", "EdgeToFace")
            ]
        else:
            raise ValueError(
                f"Unknown interactions preset {interactions!r}. Use 'default', 'all', or a list from "
                f"{list(PROLIG_INTERACTION_ORDER)}."
            )
    else:
        req = list(interactions)
        unknown = [name for name in req if name not in PROLIG_INTERACTION_ORDER]
        if unknown:
            raise ValueError(
                f"Unknown interaction type(s): {unknown}. Supported: {list(PROLIG_INTERACTION_ORDER)}."
            )
        req_set = set(req)
        active = [name for name in PROLIG_INTERACTION_ORDER if name in req_set]

    unknown_cutoffs = sorted(set(cutoffs.keys()) - set(DEFAULT_PLI_CUTOFFS.keys()))
    if unknown_cutoffs:
        raise ValueError(
            f"Unknown cutoff argument(s): {unknown_cutoffs}. Supported: {sorted(DEFAULT_PLI_CUTOFFS.keys())}."
        )
    resolved_cutoffs = dict(DEFAULT_PLI_CUTOFFS)
    for key, val in cutoffs.items():
        resolved_cutoffs[key] = float(val)

    if mol_names is not None:
        names_list = [str(n) for n in mol_names]
        if len(names_list) != len(pli._ligand_entries):
            raise ValueError(
                f"Length of mol_names ({len(names_list)}) must match number of ligands ({len(pli._ligand_entries)})."
            )
    else:
        names_list = list(pli.mol_names)

    per_mol_hits: list[dict[tuple[str, tuple], set]] = []
    per_mol_meta: list[tuple[str, str]] = []
    res_meta: dict[tuple, dict] = {}
    active_pairs: set[tuple[str, tuple]] = set()

    ligand_iter = zip(names_list, pli._ligand_entries)
    if show_progress:
        ligand_iter = tqdm(
            ligand_iter,
            total=len(pli._ligand_entries),
            desc="Calculating Interactions",
        )

    active_set = set(active)
    for mol_name, entry in ligand_iter:
        mol_no_h = entry["ligand_no_h"]
        pocket_res = entry["pocket_residues"]
        smiles = Chem.MolToSmiles(mol_no_h)
        per_mol_meta.append((mol_name, smiles))
        for r in pocket_res:
            res_meta.setdefault(_residue_key(r), r)
        raw_hits = pli._detect_raw_contacts(
            entry=entry,
            active_types=active_set,
            cutoffs=resolved_cutoffs,
            mode="counts",
            exclude_specific_hydro=False,
        )
        non_empty_hits = {k: v for k, v in raw_hits.items() if v}
        per_mol_hits.append(non_empty_hits)
        active_pairs.update(non_empty_hits.keys())

    if drop_empty:
        pairs_to_emit = active_pairs
        chain_pool = {rk for _, rk in active_pairs}
    else:
        pairs_to_emit = {
            (itype, rk)
            for itype in active
            for rk in res_meta
        }
        chain_pool = set(res_meta.keys())

    pool_keys = sorted(
        chain_pool,
        key=lambda rk: (
            res_meta[rk]["residue_number"],
            res_meta[rk]["insertion_code"],
            res_meta[rk]["chain"],
            res_meta[rk]["residue_name"],
            res_meta[rk]["pdb_residue_name"],
        ),
    )
    pool_tags = pli._format_residue_tags(
        [res_meta[rk] for rk in pool_keys],
        show_chain=show_chain,
    )
    rk_to_tag = dict(zip(pool_keys, pool_tags))

    order_idx = {name: i for i, name in enumerate(PROLIG_INTERACTION_ORDER)}
    sorted_pairs = sorted(
        pairs_to_emit,
        key=lambda item: (
            order_idx[item[0]],
            res_meta[item[1]]["residue_number"],
            res_meta[item[1]]["insertion_code"],
            res_meta[item[1]]["chain"],
            res_meta[item[1]]["residue_name"],
        ),
    )

    col_names: list[str] = []
    pair_to_col: dict[tuple[str, tuple], str] = {}
    seen_cols: set[str] = set()
    for itype, rk in sorted_pairs:
        col = f"{itype}_{rk_to_tag[rk]}"
        pair_to_col[(itype, rk)] = col
        if col not in seen_cols:
            seen_cols.add(col)
            col_names.append(col)

    records = []
    for (mol_name, smiles), hits in zip(per_mol_meta, per_mol_hits):
        row: dict[str, Union[str, int]] = {"name": mol_name, "smiles": smiles}
        for col in col_names:
            row[col] = 0
        col_units: dict[str, set] = {}
        for pair, units in hits.items():
            col = pair_to_col.get(pair)
            if col is not None and units:
                if not count:
                    row[col] = 1
                else:
                    col_units.setdefault(col, set()).update(units)
        if count:
            for col, units in col_units.items():
                row[col] = len(units)
        records.append(row)

    df = pd.DataFrame(records, columns=["name", "smiles", *col_names])
    for col in col_names:
        df[col] = df[col].astype(int)
    return df


def _compute_horiz_legend_ncol(
    fig_width_in: float,
    labels: Sequence[str],
    *,
    fontsize: float = 8.5,
) -> int:
    """Estimate legend columns fitting inside ``fig_width_in`` (refined against rendered bbox)."""
    usable_w = max(float(fig_width_in) - 0.30, 0.8)
    avg_chars = sum(len(str(lbl)) for lbl in labels) / max(len(labels), 1)
    # Approximate mean single-column legend width in inches (patch + padding + text + columnspacing).
    est_col_w = 0.42 + avg_chars * (fontsize / 8.5) * 0.068
    return max(1, min(len(labels), int(usable_w // est_col_w)))


def _plot_barcode(
    pli,
    *,
    data: Optional[pd.DataFrame] = None,
    group_by: str = "interaction",
    show_counts: bool = False,
    legend: bool = True,
    color: Optional[dict] = None,
    xlabel: Optional[str] = None,
    dpi: int = 300,
    show: bool = True,
    savefig: Optional[str] = None,
    figsize: Optional[tuple[float, float]] = None,
    orient: str = "y",
    divider_color: Union[str, tuple, None] = "#94A3B8",
    **to_df_kwargs,
):
    """Render the categorical interaction fingerprint barcode plot for ``PLI.plot_barcode()``."""
    if group_by not in ("residue", "interaction"):
        raise ValueError(f"Invalid group_by={group_by!r}. Expected 'residue' or 'interaction'.")
    if not isinstance(orient, str) or orient.strip().lower() not in ("x", "y"):
        raise ValueError(f"Invalid orient={orient!r}. Expected 'x' or 'y'.")
    orient_norm = orient.strip().lower()
    if divider_color is not None and not is_color_like(divider_color):
        raise ValueError(
            f"Invalid divider_color={divider_color!r}. Expected a valid Matplotlib color or None."
        )

    dpi_val, plot_figsize = _validate_dpi_and_figsize(dpi, figsize, default_figsize=None)

    if data is None:
        data = pli.to_df(**to_df_kwargs)
    else:
        if to_df_kwargs:
            raise ValueError("Cannot specify both data and to_df keyword arguments.")
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame.")

    palette = resolve_color_palette(PROLIG_COLORS, color)
    if "name" in data.columns:
        mol_labels = data["name"].astype(str).tolist()
    elif "mol_name" in data.columns:
        mol_labels = data["mol_name"].astype(str).tolist()
    else:
        mol_labels = [str(i) for i in data.index]
    parsed, tick_pos, tick_labels, dividers = _prepare_barcode_rows(data, group_by)

    n_mols = len(data)
    n_rows = len(parsed)
    counts = (
        np.nan_to_num(data[[col for col, _, _ in parsed]].to_numpy(dtype=float).T, nan=0.0)
        if n_mols > 0 and n_rows > 0
        else np.empty((0, 0), dtype=float)
    )

    if n_mols == 0 or n_rows == 0 or not np.any(counts > 0):
        fig, ax = plt.subplots(figsize=plot_figsize or (5.0, 2.5), dpi=dpi_val)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")
        ax.text(0.5, 0.5, "No interactions detected", ha="center", va="center", fontsize=11, color="#475569")
        ax.axis("off")
        return _finalize_matplotlib_figure(fig, savefig=savefig, dpi=dpi_val, show=show)

    present_set = {parsed[r][1] for r in range(n_rows) if np.any(counts[r] > 0)}
    present_interactions = [it for it in PROLIG_INTERACTION_ORDER if it in present_set]
    for _, itype, _ in parsed:
        if itype in present_set and itype not in present_interactions:
            present_interactions.append(itype)

    cat_id = {itype: idx + 1 for idx, itype in enumerate(present_interactions)}
    z_mat = np.zeros((n_rows, n_mols), dtype=int)
    for r, (_, itype, _) in enumerate(parsed):
        cid = cat_id.get(itype)
        if cid is not None:
            z_mat[r, counts[r] > 0] = cid

    cmap = ListedColormap(
        [(1.0, 1.0, 1.0)] + [palette.get(it, (0.45, 0.45, 0.45)) for it in present_interactions]
    )
    norm = BoundaryNorm(np.arange(-0.5, len(present_interactions) + 1.5, 1.0), cmap.N)

    max_mol_len = max((len(lbl) for lbl in mol_labels), default=0)
    max_tag_len = max((len(lbl) for lbl in tick_labels), default=0)
    is_horiz = orient_norm == "x"
    mat = z_mat.T if is_horiz else z_mat
    n_x, n_y = (n_rows, n_mols) if is_horiz else (n_mols, n_rows)

    leg_fontsize = 8.5
    leg_title_fontsize = 9.0
    leg_ncol = 1
    if is_horiz:
        if plot_figsize is None:
            left_pad_in = min(2.8, max(0.65, max_mol_len * 0.075 + 0.30))
            data_w = max(2.8, min(18.0, 0.32 * n_rows + 0.6))
            fig_w = data_w + left_pad_in + 0.3
            data_h = max(0.55, min(14.0, 0.42 * n_mols + 0.20))
            x_lbl_h = min(1.6, max(0.55, max_tag_len * 0.058 + 0.25))
            xlabel_h = 0.32 if xlabel else 0.0
            leg_h = 0.0
            if legend and present_interactions:
                leg_ncol = _compute_horiz_legend_ncol(fig_w, present_interactions, fontsize=leg_fontsize)
                leg_rows = math.ceil(len(present_interactions) / leg_ncol)
                leg_h = 0.34 + 0.22 * leg_rows + 0.14
            plot_figsize = (fig_w, data_h + x_lbl_h + xlabel_h + leg_h + 0.24)
        elif legend and present_interactions:
            leg_ncol = _compute_horiz_legend_ncol(plot_figsize[0], present_interactions, fontsize=leg_fontsize)
    elif plot_figsize is None:
        height = max(2.8, min(18.0, 0.30 * n_rows + 1.2))
        base_w = max(2.4, min(14.0, 0.70 * n_mols + 1.2))
        legend_pad = 1.8 if legend else 0.4
        plot_figsize = (base_w + legend_pad, height)

    fig, ax = plt.subplots(figsize=plot_figsize, dpi=dpi_val)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    ax.pcolormesh(
        np.arange(n_x + 1),
        np.arange(n_y + 1),
        mat,
        cmap=cmap,
        norm=norm,
        edgecolors="white",
        linewidth=0.8,
        shading="flat",
    )
    ax.set_xlim(0.0, float(n_x))
    ax.set_ylim(float(n_y), 0.0)

    if divider_color is not None:
        div_fn = ax.axvline if is_horiz else ax.axhline
        for div in dividers:
            div_fn(div, color=divider_color, linewidth=0.9, zorder=3)

    y_pos, y_lbls = (
        (np.arange(n_mols, dtype=float) + 0.5, mol_labels)
        if is_horiz
        else (tick_pos, tick_labels)
    )
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_lbls, fontsize=8.5, color="#1E293B")
    ax.tick_params(axis="y", length=0, pad=6)

    if is_horiz:
        ax.set_xticks(tick_pos)
        ax.set_xticklabels(
            tick_labels,
            fontsize=8.5,
            color="#1E293B",
            rotation=45,
            ha="right",
            rotation_mode="anchor",
        )
        if group_by == "residue":
            ax.tick_params(axis="x", length=0, pad=6)
        else:
            ax.tick_params(axis="x", length=3, color="#CBD5E1", pad=4)
    else:
        if n_mols <= 5 and max_mol_len <= 14:
            x_rot, x_ha, rot_mode = 0, "center", "default"
        elif n_mols <= 30:
            x_rot, x_ha, rot_mode = 45, "right", "anchor"
        else:
            x_rot, x_ha, rot_mode = 90, "center", "default"

        ax.set_xticks(np.arange(n_mols, dtype=float) + 0.5)
        tick_kw = {"fontsize": 8.5, "color": "#1E293B", "rotation": x_rot, "ha": x_ha}
        if rot_mode == "anchor":
            tick_kw["rotation_mode"] = "anchor"
        ax.set_xticklabels(mol_labels, **tick_kw)
        ax.tick_params(axis="x", length=3, color="#CBD5E1", pad=4)

    for spine in ax.spines.values():
        spine.set_edgecolor("#CBD5E1")
        spine.set_linewidth(0.8)

    if xlabel:
        ax.set_xlabel(str(xlabel), fontsize=9.5, color="#1E293B", labelpad=6)

    if show_counts:
        for r in range(n_rows):
            rgb = palette.get(parsed[r][1], (0.45, 0.45, 0.45))
            lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
            txt_color = "#1E293B" if lum > 0.62 else "#FFFFFF"
            for c in range(n_mols):
                val = counts[r, c]
                if val > 0:
                    tx, ty = (r + 0.5, c + 0.5) if is_horiz else (c + 0.5, r + 0.5)
                    ax.text(
                        tx,
                        ty,
                        f"{int(round(val))}",
                        ha="center",
                        va="center",
                        fontsize=7.8,
                        fontweight="normal",
                        color=txt_color,
                        zorder=4,
                    )

    top_rect = 1.0
    if legend and present_interactions:
        handles = [
            patches.Patch(
                facecolor=palette.get(it, (0.45, 0.45, 0.45)),
                edgecolor="#94A3B8",
                linewidth=0.5,
                label=it,
            )
            for it in present_interactions
        ]
        legend_kw = {
            "handles": handles,
            "frameon": True,
            "facecolor": "white",
            "edgecolor": "#CBD5E1",
            "framealpha": 0.95,
            "fontsize": leg_fontsize,
            "title": "Interaction",
            "title_fontsize": leg_title_fontsize,
        }
        if is_horiz:
            legend_kw.update(
                loc="upper center",
                bbox_to_anchor=(0.5, 0.99),
                columnspacing=1.2,
                handletextpad=0.5,
            )
            while True:
                leg = fig.legend(ncol=leg_ncol, **legend_kw)
                fig.canvas.draw()
                renderer = fig.canvas.get_renderer()
                if leg_ncol == 1 or leg.get_window_extent(renderer=renderer).width <= float(fig.bbox.width) - 8.0:
                    break
                leg.remove()
                leg_ncol -= 1
            leg_bbox = leg.get_window_extent(renderer=renderer)
            fig_h_in = max(float(plot_figsize[1]), 1e-3)
            gap_frac = min(0.03, 0.08 / fig_h_in)
            top_rect = max(0.05, min(0.98, (leg_bbox.y0 / float(fig.bbox.height)) - gap_frac))
        else:
            ax.legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", borderaxespad=0.0, **legend_kw)

    if top_rect == 1.0:
        fig.tight_layout()
    else:
        fig.tight_layout(rect=(0.0, 0.0, 1.0, top_rect))
    return _finalize_matplotlib_figure(fig, savefig=savefig, dpi=dpi_val, show=show)
