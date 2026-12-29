"""
Shared 2D Cairo rasterization, Matplotlib canvas/figure lifecycle, 2D segment geometry,
directional arrow rendering, and hydrophobic contour spline helpers for :mod:`pharmacophore.pli`.
"""

import io
import math
import os
from typing import Optional, Union

import contourpy
from matplotlib.lines import Line2D
import matplotlib.patches as patches
from matplotlib.path import Path as MplPath
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from rdkit import Chem

from pharmacophore._utils import create_cairo_drawer
from pharmacophore.pli.io import _format_poseview_label

#: Default Matplotlib ``(width, height)`` figure size in inches shared by ``PLI.draw()`` styles.
DEFAULT_PLI_FIGSIZE = (7.5, 6.0)
_PLI_MAX_RENDER_SCALE = 4.0
_PLI_MAX_CANVAS_DIM = 6000


def _resolve_pli_axes_box(
    figsize: tuple[float, float],
) -> tuple[list[float], float, float]:
    """Return Matplotlib axes ``[left, bottom, width, height]`` fractions and usable ``(ax_w_in, ax_h_in)`` inches."""
    fig_w, fig_h = float(figsize[0]), float(figsize[1])
    margin_in = min(0.1, 0.05 * min(fig_w, fig_h))
    ax_w_in = max(fig_w - 2.0 * margin_in, 1e-3)
    ax_h_in = max(fig_h - 2.0 * margin_in, 1e-3)
    return (
        [margin_in / fig_w, margin_in / fig_h, ax_w_in / fig_w, ax_h_in / fig_h],
        ax_w_in,
        ax_h_in,
    )


def _pad_bounds_to_aspect(
    x_min: float,
    x_max: float,
    y_min: float,
    y_max: float,
    target_aspect: float,
) -> tuple[float, float, float, float]:
    """Symmetrically expand x or y bounds so ``(x_max - x_min) / (y_max - y_min)`` matches ``target_aspect``."""
    span_w = max(float(x_max) - float(x_min), 1e-6)
    span_h = max(float(y_max) - float(y_min), 1e-6)
    aspect = max(float(target_aspect), 1e-6)
    cur_aspect = span_w / span_h
    if cur_aspect < aspect:
        pad_x = 0.5 * (span_h * aspect - span_w)
        x_min -= pad_x
        x_max += pad_x
    elif cur_aspect > aspect:
        pad_y = 0.5 * (span_w / aspect - span_h)
        y_min -= pad_y
        y_max += pad_y
    return float(x_min), float(x_max), float(y_min), float(y_max)


def _hydro_label_bounds(
    lx: float,
    ly: float,
    ha: str,
    labels: list[str],
    est_w: float,
    est_h: float,
    px_per_pt: float,
) -> tuple[float, float, float, float]:
    """Return data-coordinate bounding box ``(bx0, bx1, by0, by1)`` enclosing a 9.5 pt hydrophobic label."""
    max_chars = max((len(s) for s in labels), default=1)
    n_lines = max(len(labels), 1)
    phys_w = max_chars * 0.65 * 9.5 * px_per_pt + 6.0 * px_per_pt
    phys_h = n_lines * 1.30 * 9.5 * px_per_pt + 4.0 * px_per_pt
    box_w = max(float(est_w), phys_w)
    box_h = max(float(est_h), phys_h)
    if ha == "left":
        bx0, bx1 = lx - 8.0, lx + box_w + 10.0
    elif ha == "right":
        bx0, bx1 = lx - box_w - 10.0, lx + 8.0
    else:
        bx0, bx1 = lx - 0.5 * box_w - 8.0, lx + 0.5 * box_w + 8.0
    by0 = ly - 0.5 * box_h - 10.0
    by1 = ly + 0.5 * box_h + 10.0
    return float(bx0), float(bx1), float(by0), float(by1)


def _patch_hydro_label_bounds(patch_info: dict, px_per_pt: float) -> tuple[float, float, float, float]:
    """Return data-coordinate bounding box ``(bx0, bx1, by0, by1)`` for a hydrophobic patch label."""
    lx, ly = patch_info["label_pos"]
    est_w, est_h = patch_info["label_box_size"]
    return _hydro_label_bounds(
        lx, ly, patch_info["label_ha"], patch_info["labels"], est_w, est_h, px_per_pt
    )


def _expand_bounds_for_hydro_labels(
    x_min: float,
    x_max: float,
    y_min: float,
    y_max: float,
    hydro_patches: list[dict],
    ax_w_in: float,
    target_aspect: float,
    *,
    pad_to_aspect: bool = False,
) -> tuple[float, float, float, float]:
    """
    Expand ``(x_min, x_max, y_min, y_max)`` so all hydrophobic label text boxes fit at ``ax_w_in``.

    When ``pad_to_aspect=True``, first pads bounds to ``target_aspect``, verifies labels against the
    resulting physical scale, and re-pads if any label required expansion.
    """
    if pad_to_aspect:
        x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
            x_min, x_max, y_min, y_max, target_aspect
        )
    if not hydro_patches:
        return float(x_min), float(x_max), float(y_min), float(y_max)

    if pad_to_aspect:
        px_per_pt = (x_max - x_min) / max(ax_w_in * 72.0, 1.0)
    else:
        p0, p1, _, _ = _pad_bounds_to_aspect(x_min, x_max, y_min, y_max, target_aspect)
        px_per_pt = (p1 - p0) / max(ax_w_in * 72.0, 1.0)

    expanded = False
    for patch_info in hydro_patches:
        bx0, bx1, by0, by1 = _patch_hydro_label_bounds(patch_info, px_per_pt)
        if bx0 < x_min or bx1 > x_max or by0 < y_min or by1 > y_max:
            x_min = min(x_min, bx0)
            x_max = max(x_max, bx1)
            y_min = min(y_min, by0)
            y_max = max(y_max, by1)
            expanded = True

    if pad_to_aspect and expanded:
        x_min, x_max, y_min, y_max = _pad_bounds_to_aspect(
            x_min, x_max, y_min, y_max, target_aspect
        )
    return float(x_min), float(x_max), float(y_min), float(y_max)


def _expand_bounds_for_upper_right_legend(
    x_min: float,
    x_max: float,
    y_min: float,
    y_max: float,
    legend_handles: list[Line2D],
    obs_boxes: list[tuple[float, float, float, float]],
    ax_w_in: float,
    ax_h_in: float,
    margin: float,
    *,
    y_down: bool = False,
) -> tuple[float, float, float, float]:
    """
    Expand plot bounds cleanly when an upper-right boxed Matplotlib legend would overlap obstacle
    boxes ``(bx0, bx1, by0, by1)``. Set ``y_down=True`` for inverted pixel-space y axes.
    """
    if not legend_handles or not obs_boxes:
        return float(x_min), float(x_max), float(y_min), float(y_max)

    n_leg = len(legend_handles)
    max_chars = max(len(h.get_label()) for h in legend_handles)
    leg_w_in = 0.72 + 0.065 * max_chars
    leg_h_in = 0.19 * n_leg + 0.28
    if leg_w_in >= 0.55 * ax_w_in or leg_h_in >= 0.55 * ax_h_in:
        return float(x_min), float(x_max), float(y_min), float(y_max)

    target_aspect = ax_w_in / max(ax_h_in, 1e-3)
    init_x0, init_x1, init_y0, init_y1 = _pad_bounds_to_aspect(
        x_min, x_max, y_min, y_max, target_aspect
    )
    init_span_w = max(init_x1 - init_x0, 1e-6)
    init_span_h = max(init_y1 - init_y0, 1e-6)
    max_x_cap = init_x1 + 0.65 * init_span_w
    y_cap = (init_y0 - 0.65 * init_span_h) if y_down else (init_y1 + 0.65 * init_span_h)

    for _ in range(3):
        cur_x0, cur_x1, cur_y0, cur_y1 = _pad_bounds_to_aspect(
            x_min, x_max, y_min, y_max, target_aspect
        )
        units_per_in = max(
            (cur_x1 - cur_x0) / max(ax_w_in, 1e-3),
            (cur_y1 - cur_y0) / max(ax_h_in, 1e-3),
        )
        leg_w = leg_w_in * units_per_in
        leg_h = leg_h_in * units_per_in

        if y_down:
            intruding = [b for b in obs_boxes if b[1] > (cur_x1 - leg_w) and b[2] < (cur_y0 + leg_h)]
        else:
            intruding = [b for b in obs_boxes if b[1] > (cur_x1 - leg_w) and b[3] > (cur_y1 - leg_h)]
        if not intruding:
            break

        if y_down:
            top_band_max_x = max(b[1] for b in obs_boxes if b[2] < (cur_y0 + leg_h))
            right_band_edge = min(b[2] for b in obs_boxes if b[1] > (cur_x1 - leg_w))
            dy_needed = max(0.0, cur_y0 - (right_band_edge - leg_h - margin))
            can_y = y_min > y_cap + 1e-9
        else:
            top_band_max_x = max(b[1] for b in obs_boxes if b[3] > (cur_y1 - leg_h))
            right_band_edge = max(b[3] for b in obs_boxes if b[1] > (cur_x1 - leg_w))
            dy_needed = max(0.0, right_band_edge + leg_h + margin - cur_y1)
            can_y = y_max < y_cap - 1e-9

        dx_needed = max(0.0, top_band_max_x + leg_w + margin - cur_x1)
        can_x = x_max < max_x_cap - 1e-9
        if not can_x and not can_y:
            break
        if can_x and (not can_y or dx_needed <= 1.35 * dy_needed):
            x_max = min(max_x_cap, max(x_max, cur_x1 + dx_needed))
        elif y_down:
            y_min = max(y_cap, min(y_min, cur_y0 - dy_needed))
        else:
            y_max = min(y_cap, max(y_max, cur_y1 + dy_needed))

    return float(x_min), float(x_max), float(y_min), float(y_max)


def _compute_rdkit_render_scale(
    canvas_w: int,
    canvas_h: int,
    span_w: float,
    span_h: float,
    ax_w_in: float,
    ax_h_in: float,
    dpi: Union[int, float],
) -> float:
    """
    Compute the Cairo supersampling factor ``s >= 1.0`` needed so an embedded RDKit raster achieves
    ``>= 1:1`` native pixel density at ``(ax_w_in, ax_h_in, dpi)``, bounded by safety caps.
    """
    px_per_data = min(
        (float(ax_w_in) * float(dpi)) / max(float(span_w), 1e-6),
        (float(ax_h_in) * float(dpi)) / max(float(span_h), 1e-6),
    )
    max_dim_scale = _PLI_MAX_CANVAS_DIM / max(float(canvas_w), float(canvas_h), 1.0)
    scale_cap = max(1.0, min(_PLI_MAX_RENDER_SCALE, max_dim_scale))
    return float(np.clip(px_per_data, 1.0, scale_cap))


def _render_rdkit_cairo(
    mol: Chem.Mol,
    logical_size: tuple[int, int],
    padding: float,
    bond_line_width: float = 2.1,
    render_scale: float = 1.0,
    transparent_bg: bool = False,
    black_and_white: bool = False,
    atom_palette: Optional[dict] = None,
) -> tuple[np.ndarray, dict[int, tuple[float, float]], float]:
    """
    Render a 2D RDKit molecule on a ``MolDraw2DCairo`` surface supersampled by ``render_scale`` and
    return ``(rgba_image, atom_pixels_in_logical_coords, effective_scale)``.
    """
    w, h = int(logical_size[0]), int(logical_size[1])
    max_dim_scale = _PLI_MAX_CANVAS_DIM / max(float(w), float(h), 1.0)
    scale_cap = max(1.0, min(_PLI_MAX_RENDER_SCALE, max_dim_scale))
    s = float(np.clip(float(render_scale), 1.0, scale_cap))
    px_w = max(1, int(round(w * s)))
    px_h = max(1, int(round(h * s)))
    sx = px_w / float(w)
    sy = px_h / float(h)
    eff_s = 0.5 * (sx + sy)

    drawer = create_cairo_drawer(px_w, px_h)
    opts = drawer.drawOptions()
    opts.padding = float(padding)
    opts.bondLineWidth = float(bond_line_width) * eff_s
    if eff_s > 1.0 + 1e-6:
        base_max = opts.maxFontSize if opts.maxFontSize > 0 else 40
        base_min = opts.minFontSize if opts.minFontSize > 0 else 6
        opts.maxFontSize = int(round(base_max * eff_s))
        opts.minFontSize = max(6, int(round(base_min * eff_s)))
    if transparent_bg:
        opts.setBackgroundColour((1.0, 1.0, 1.0, 0.0))
    if black_and_white:
        opts.useBWAtomPalette()
    elif atom_palette is not None:
        opts.updateAtomPalette(atom_palette)

    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    png_bytes = drawer.GetDrawingText()
    image = np.array(Image.open(io.BytesIO(png_bytes)).convert("RGBA"))

    atom_pixels: dict[int, tuple[float, float]] = {}
    for idx in range(mol.GetNumAtoms()):
        pt = drawer.GetDrawCoords(idx)
        atom_pixels[idx] = (float(pt.x) / sx, float(pt.y) / sy)

    return image, atom_pixels, eff_s


def _validate_dpi_and_figsize(
    dpi: Union[int, float],
    figsize: Optional[tuple[float, float]],
    default_figsize: Optional[tuple[float, float]] = None,
) -> tuple[Union[int, float], Optional[tuple[float, float]]]:
    """Validate Matplotlib ``dpi`` and optional ``figsize`` parameters."""
    if (
        isinstance(dpi, bool)
        or not isinstance(dpi, (int, float))
        or not math.isfinite(float(dpi))
        or float(dpi) <= 0
    ):
        raise ValueError(f"dpi must be a positive finite number, got {dpi!r}.")
    dpi_val: Union[int, float] = int(dpi) if float(dpi).is_integer() else float(dpi)

    if figsize is not None:
        if (
            not isinstance(figsize, (tuple, list))
            or len(figsize) != 2
            or any(
                isinstance(dim, bool)
                or not isinstance(dim, (int, float))
                or not math.isfinite(float(dim))
                or float(dim) <= 0
                for dim in figsize
            )
        ):
            raise ValueError(
                f"figsize must be a (width, height) tuple of positive finite numbers, got {figsize!r}."
            )
        plot_figsize: Optional[tuple[float, float]] = (float(figsize[0]), float(figsize[1]))
    else:
        plot_figsize = default_figsize
    return dpi_val, plot_figsize


def _finalize_matplotlib_figure(
    fig,
    savefig: Optional[str],
    dpi: Union[int, float],
    show: bool,
    tight_bbox: bool = True,
):
    """Save a Matplotlib figure when ``savefig`` is set and either display+close or return it."""
    if savefig is not None:
        savefig_str = str(savefig).strip()
        if not savefig_str:
            raise ValueError("savefig must be a non-empty file path when provided.")
        parent_dir = os.path.dirname(savefig_str)
        if parent_dir:
            os.makedirs(parent_dir, exist_ok=True)
        save_kwargs = {"dpi": dpi, "facecolor": "white"}
        if tight_bbox:
            save_kwargs["bbox_inches"] = "tight"
            save_kwargs["pad_inches"] = 0.1
        fig.savefig(savefig_str, **save_kwargs)

    if show:
        plt.show()
        plt.close(fig)
        return None
    return fig


def _create_white_pli_canvas(
    figsize: tuple[float, float],
    dpi: Union[int, float],
    ax_pos: list[float],
    image: np.ndarray,
    canvas_size: tuple[int, int],
    *,
    image_zorder: int = 1,
):
    """Create a white-backed Matplotlib figure/axes and display an RDKit 2D raster onto it."""
    w, h = canvas_size
    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_position(ax_pos)
    ax.add_patch(
        patches.Rectangle(
            (0.0, 0.0),
            1.0,
            1.0,
            transform=ax.transAxes,
            facecolor="white",
            edgecolor="none",
            zorder=0,
        )
    )
    ax.imshow(
        image,
        extent=(0.0, float(w), float(h), 0.0),
        interpolation="antialiased",
        zorder=image_zorder,
    )
    return fig, ax


def _draw_hydrophobic_patches(
    ax,
    hydro_patches: list[dict],
    hydro_color,
    *,
    arc_zorder: float = 3.0,
    bounds: Optional[tuple[float, float, float, float]] = None,
    arc_pad: float = 12.0,
) -> Optional[tuple[float, float, float, float]]:
    """Draw hydrophobic contour splines and stacked unboxed residue labels onto ``ax``."""
    x_min, x_max, y_min, y_max = bounds if bounds is not None else (0.0, 0.0, 0.0, 0.0)
    for patch_info in hydro_patches:
        for arc_pts in patch_info["arcs"]:
            if len(arc_pts) < 2:
                continue
            verts = np.asarray(arc_pts, dtype=float)
            ax.add_patch(
                patches.PathPatch(
                    MplPath(verts),
                    facecolor="none",
                    edgecolor=hydro_color,
                    linewidth=1.85,
                    capstyle="round",
                    joinstyle="round",
                    zorder=arc_zorder,
                )
            )
            if bounds is not None:
                x_min = min(x_min, float(verts[:, 0].min()) - arc_pad)
                x_max = max(x_max, float(verts[:, 0].max()) + arc_pad)
                y_min = min(y_min, float(verts[:, 1].min()) - arc_pad)
                y_max = max(y_max, float(verts[:, 1].max()) + arc_pad)

        lx, ly = patch_info["label_pos"]
        ax.text(
            lx,
            ly,
            "\n".join(patch_info["labels"]),
            color=hydro_color,
            fontsize=9.5,
            fontweight="normal",
            linespacing=1.25,
            ha=patch_info["label_ha"],
            va="center",
            zorder=6,
        )
    return (x_min, x_max, y_min, y_max) if bounds is not None else None


def _segments_intersect_2d(a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray) -> bool:
    """Return True if two closed 2D line segments a0-a1 and b0-b1 intersect cleanly in their interiors."""
    def _cross(o: np.ndarray, p: np.ndarray, q: np.ndarray) -> float:
        return float((p[0] - o[0]) * (q[1] - o[1]) - (p[1] - o[1]) * (q[0] - o[0]))

    if (
        max(a0[0], a1[0]) < min(b0[0], b1[0])
        or max(b0[0], b1[0]) < min(a0[0], a1[0])
        or max(a0[1], a1[1]) < min(b0[1], b1[1])
        or max(b0[1], b1[1]) < min(a0[1], a1[1])
    ):
        return False

    c1 = _cross(a0, a1, b0)
    c2 = _cross(a0, a1, b1)
    c3 = _cross(b0, b1, a0)
    c4 = _cross(b0, b1, a1)
    return (c1 * c2 < -1e-6) and (c3 * c4 < -1e-6)


def _count_segment_intersections_batch(
    a0: np.ndarray, a1: np.ndarray, b0_arr: np.ndarray, b1_arr: np.ndarray
) -> int:
    """Count strict 2D intersections between segment (a0, a1) and packed segments (b0_arr, b1_arr)."""
    if len(b0_arr) == 0:
        return 0
    ax0, ay0 = float(a0[0]), float(a0[1])
    ax1, ay1 = float(a1[0]), float(a1[1])
    adx, ady = ax1 - ax0, ay1 - ay0
    bx0, by0 = b0_arr[:, 0], b0_arr[:, 1]
    bx1, by1 = b1_arr[:, 0], b1_arr[:, 1]
    c1 = adx * (by0 - ay0) - ady * (bx0 - ax0)
    c2 = adx * (by1 - ay0) - ady * (bx1 - ax0)
    bdx = bx1 - bx0
    bdy = by1 - by0
    c3 = bdx * (ay0 - by0) - bdy * (ax0 - bx0)
    c4 = bdx * (ay1 - by0) - bdy * (ax1 - bx0)
    return int(np.count_nonzero((c1 * c2 < -1e-6) & (c3 * c4 < -1e-6)))


def _point_to_single_seg_dist(points: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Compute Euclidean distance from each (M, 2) point to one 2D line segment (a, b)."""
    ax, ay = float(a[0]), float(a[1])
    abx = float(b[0]) - ax
    aby = float(b[1]) - ay
    ab2 = abx * abx + aby * aby
    dx = points[:, 0] - ax
    dy = points[:, 1] - ay
    if ab2 < 1e-12:
        return np.hypot(dx, dy)
    t = np.clip((dx * abx + dy * aby) / ab2, 0.0, 1.0)
    return np.hypot(dx - t * abx, dy - t * aby)


def _point_to_single_seg_dist_scalar(pt: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    """Compute Euclidean distance from one 2D point to one 2D line segment (a, b)."""
    ax, ay = float(a[0]), float(a[1])
    abx = float(b[0]) - ax
    aby = float(b[1]) - ay
    ab2 = abx * abx + aby * aby
    dx = float(pt[0]) - ax
    dy = float(pt[1]) - ay
    if ab2 < 1e-12:
        return math.hypot(dx, dy)
    t = (dx * abx + dy * aby) / ab2
    if t < 0.0:
        t = 0.0
    elif t > 1.0:
        t = 1.0
    return math.hypot(dx - t * abx, dy - t * aby)


def _point_to_segs_min_dist_packed(
    pt: np.ndarray, b0_arr: np.ndarray, ab_arr: np.ndarray, ab2_arr: np.ndarray
) -> float:
    """Compute minimum Euclidean distance from one 2D point to packed segments (b0, b1-b0, |b1-b0|^2)."""
    dx = float(pt[0]) - b0_arr[:, 0]
    dy = float(pt[1]) - b0_arr[:, 1]
    safe_ab2 = np.where(ab2_arr < 1e-12, 1.0, ab2_arr)
    t = np.where(ab2_arr < 1e-12, 0.0, np.clip((dx * ab_arr[:, 0] + dy * ab_arr[:, 1]) / safe_ab2, 0.0, 1.0))
    d2 = (dx - t * ab_arr[:, 0]) ** 2 + (dy - t * ab_arr[:, 1]) ** 2
    return float(math.sqrt(float(d2.min())))


def _point_to_segments_min_dist(points: np.ndarray, segs: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Compute the minimum Euclidean distance from each (M, 2) point to a list of 2D line segments."""
    if not segs:
        return np.full(len(points), np.inf, dtype=float)
    min_d2 = np.full(len(points), np.inf, dtype=float)
    for a, b in segs:
        ab = b - a
        ab2 = float(np.dot(ab, ab))
        if ab2 < 1e-12:
            d2 = np.sum((points - a) ** 2, axis=1)
        else:
            t = np.clip(((points - a) @ ab) / ab2, 0.0, 1.0)
            proj = a + t[:, None] * ab
            d2 = np.sum((points - proj) ** 2, axis=1)
        min_d2 = np.minimum(min_d2, d2)
    return np.sqrt(min_d2)


def _extract_kept_runs(
    poly: np.ndarray,
    keep: np.ndarray,
) -> list[np.ndarray]:
    """Split a contourpy polyline into contiguous kept point runs, merging closed-loop wrap-arounds."""
    n = len(poly)
    if n < 2 or not keep.any():
        return []

    is_closed = n >= 3 and bool(np.allclose(poly[0], poly[-1], atol=1e-3))
    pts = poly[:-1] if is_closed else poly
    mask = keep[:-1] if is_closed else keep

    if mask.all():
        return [poly.copy()]

    runs: list[list[int]] = []
    cur: list[int] = []
    for idx, flag in enumerate(mask):
        if flag:
            cur.append(idx)
        elif cur:
            runs.append(cur)
            cur = []
    if cur:
        runs.append(cur)

    if is_closed and len(runs) >= 2 and runs[0][0] == 0 and runs[-1][-1] == len(pts) - 1:
        merged = runs[-1] + runs[0]
        runs = [merged] + runs[1:-1]

    return [pts[np.array(r)] for r in runs if len(r) >= 3]


def _smooth_polyline(pts: np.ndarray, passes: int = 2) -> np.ndarray:
    """Smooth an open 2D polyline lightly via a 3-point binomial filter while keeping endpoints fixed."""
    out = pts.copy()
    if len(out) < 4:
        return out
    for _ in range(passes):
        nxt = out.copy()
        nxt[1:-1] = 0.25 * out[:-2] + 0.5 * out[1:-1] + 0.25 * out[2:]
        out = nxt
    return out


def _build_hydrophobic_splines_and_labels(
    records: list[dict],
    mol_2d: Chem.Mol,
    n_heavy_lig: int,
    atom_pixels: dict[int, tuple[float, float]],
    frag_atom_pixels: list[tuple[float, float]],
    connectors: list[dict],
    polar_lig_heavy_atoms: set[int],
    bond_px: float,
    canvas_size: tuple[int, int],
    include_chain: bool,
    circle_obstacles: Optional[list[dict]] = None,
) -> list[dict]:
    """
    Group contacting hydrophobic residues into spatial ligand bays, extract smooth offset contour splines
    via contourpy, and place non-overlapping stacked unboxed residue labels outside each curve.
    """
    hydro_rows = [r for r in records if r["interaction_type"] == "Hydrophobic"]
    if not hydro_rows or n_heavy_lig == 0:
        return []
    bond_px = max(float(bond_px), 1e-6)

    row_pts = [
        np.array([atom_pixels[i] for i in r["ligand_atom_indices"]], dtype=float)
        for r in hydro_rows
    ]

    # Connected components grouping hydrophobic rows whose contacted atoms lie within 2.5 * bond_px
    n_rows = len(hydro_rows)
    visited = [False] * n_rows
    components: list[list[int]] = []
    merge_dist = 2.5 * bond_px

    for start in range(n_rows):
        if visited[start]:
            continue
        comp = []
        stack = [start]
        visited[start] = True
        while stack:
            cur = stack.pop()
            comp.append(cur)
            pts_c = row_pts[cur]
            for nxt in range(n_rows):
                if visited[nxt]:
                    continue
                dmin = float(np.linalg.norm(pts_c[:, None, :] - row_pts[nxt][None, :, :], axis=2).min())
                if dmin <= merge_dist:
                    visited[nxt] = True
                    stack.append(nxt)
        components.append(comp)

    lig_heavy_pts = np.array([atom_pixels[i] for i in range(n_heavy_lig)], dtype=float)
    lig_segs = [
        (
            np.array(atom_pixels[b.GetBeginAtomIdx()], dtype=float),
            np.array(atom_pixels[b.GetEndAtomIdx()], dtype=float),
        )
        for b in mol_2d.GetBonds()
        if b.GetBeginAtomIdx() < n_heavy_lig and b.GetEndAtomIdx() < n_heavy_lig
    ]
    conn_segs = [
        (np.array(c["lig_point"], dtype=float), np.array(c["prot_point"], dtype=float))
        for c in connectors
    ]
    frag_pts_arr = np.array(frag_atom_pixels, dtype=float) if frag_atom_pixels else np.empty((0, 2))
    lig_all_pts = np.array([atom_pixels[i] for i in range(mol_2d.GetNumAtoms())], dtype=float)
    circle_centers = (
        np.array([c["center"] for c in circle_obstacles], dtype=float)
        if circle_obstacles
        else np.empty((0, 2), dtype=float)
    )
    circle_radii = (
        np.array([c["radius"] for c in circle_obstacles], dtype=float)
        if circle_obstacles
        else np.empty((0,), dtype=float)
    )

    step = 4.0
    pad_g = 2.0 * bond_px
    x0 = math.floor((float(lig_heavy_pts[:, 0].min()) - pad_g) / step) * step
    x1 = math.ceil((float(lig_heavy_pts[:, 0].max()) + pad_g) / step) * step + step
    y0 = math.floor((float(lig_heavy_pts[:, 1].min()) - pad_g) / step) * step
    y1 = math.ceil((float(lig_heavy_pts[:, 1].max()) + pad_g) / step) * step + step
    xs = np.arange(x0, x1, step, dtype=float)
    ys = np.arange(y0, y1, step, dtype=float)
    X, Y = np.meshgrid(xs, ys)
    grid_pts = np.column_stack([X.ravel(), Y.ravel()])

    if lig_segs:
        d_grid = _point_to_segments_min_dist(grid_pts, lig_segs).reshape(X.shape)
    else:
        d_grid = np.linalg.norm(grid_pts[:, None, :] - lig_heavy_pts[None, :, :], axis=2).min(axis=1).reshape(X.shape)

    r_arc = 0.72 * bond_px
    cg = contourpy.contour_generator(x=xs, y=ys, z=d_grid)
    contour_polys = cg.lines(r_arc)

    placed_label_boxes: list[tuple[float, float, float, float]] = []
    patches_out: list[dict] = []

    for comp in components:
        labels: list[str] = []
        seen_lbls: set[str] = set()
        patch_atoms: set[int] = set()
        for r_idx in comp:
            rec = hydro_rows[r_idx]
            patch_atoms.update(rec["ligand_atom_indices"])
            lbl = _format_poseview_label(
                rec["residue_name"],
                rec["residue_number"],
                rec["chain"],
                include_chain=include_chain,
                ins_code=rec.get("insertion_code", ""),
            )
            if lbl not in seen_lbls:
                seen_lbls.add(lbl)
                labels.append(lbl)

        h_pts = np.array([atom_pixels[i] for i in sorted(patch_atoms)], dtype=float)
        other_polar = sorted(polar_lig_heavy_atoms - patch_atoms)
        other_polar_pts = np.array([atom_pixels[i] for i in other_polar], dtype=float) if other_polar else np.empty((0, 2))

        kept_arcs: list[np.ndarray] = []
        for poly in contour_polys:
            d_h = np.linalg.norm(poly[:, None, :] - h_pts[None, :, :], axis=2).min(axis=1)
            keep = d_h <= 1.25 * r_arc
            if len(other_polar_pts):
                d_pol = np.linalg.norm(poly[:, None, :] - other_polar_pts[None, :, :], axis=2).min(axis=1)
                keep &= d_h <= 1.15 * d_pol
            if len(frag_pts_arr):
                d_frag = np.linalg.norm(poly[:, None, :] - frag_pts_arr[None, :, :], axis=2).min(axis=1)
                keep &= d_frag >= 0.78 * bond_px
            if len(circle_centers):
                d_circ_rim = (
                    np.linalg.norm(poly[:, None, :] - circle_centers[None, :, :], axis=2)
                    - circle_radii[None, :]
                )
                keep &= d_circ_rim.min(axis=1) >= 0.25 * bond_px
            if conn_segs:
                d_conn = _point_to_segments_min_dist(poly, conn_segs)
                keep &= d_conn >= 0.55 * bond_px

            for run in _extract_kept_runs(poly, keep):
                arc_len = float(np.sum(np.linalg.norm(np.diff(run, axis=0), axis=1)))
                if arc_len >= 0.55 * bond_px:
                    kept_arcs.append(_smooth_polyline(run, passes=4))

        # Keep up to the 2 longest distinct runs in a patch to keep visual style clean
        kept_arcs.sort(
            key=lambda a: float(np.sum(np.linalg.norm(np.diff(a, axis=0), axis=1))),
            reverse=True,
        )
        kept_arcs = kept_arcs[:2]

        # Fallback outward circular arc if tight crowding removed every contour run
        if not kept_arcs:
            lig_center = lig_heavy_pts.mean(axis=0)
            out_dir = h_pts.mean(axis=0) - lig_center
            nrm = float(np.linalg.norm(out_dir))
            if nrm < 1e-6:
                out_dir = np.array([0.0, 1.0])
            else:
                out_dir /= nrm
            ang0 = float(np.arctan2(out_dir[1], out_dir[0]))
            angs = np.linspace(ang0 - 0.55, ang0 + 0.55, 16)
            most_exp = h_pts[int(np.argmax((h_pts - lig_center) @ out_dir))]
            arc_r = 0.78 * bond_px
            fb_poly = np.column_stack([most_exp[0] + arc_r * np.cos(angs), most_exp[1] + arc_r * np.sin(angs)])
            if len(circle_centers):
                d_fb_circ = (
                    np.linalg.norm(fb_poly[:, None, :] - circle_centers[None, :, :], axis=2)
                    - circle_radii[None, :]
                )
                keep_fb = d_fb_circ.min(axis=1) >= 0.16 * bond_px
                if conn_segs:
                    keep_fb &= _point_to_segments_min_dist(fb_poly, conn_segs) >= 0.35 * bond_px
                fb_runs = _extract_kept_runs(fb_poly, keep_fb)
                if fb_runs:
                    kept_arcs = [max(fb_runs, key=len)]
                else:
                    # Crowded fallback: keep the least-colliding arc around h_pts so the patch/label never drops
                    best_fb = fb_poly
                    best_clr = -1e18
                    for k_ang in range(12):
                        cand_ang = ang0 + k_ang * (2.0 * math.pi / 12.0)
                        cand_dir = np.array([math.cos(cand_ang), math.sin(cand_ang)], dtype=float)
                        cand_exp = h_pts[int(np.argmax((h_pts - lig_center) @ cand_dir))]
                        cand_angs = np.linspace(cand_ang - 0.45, cand_ang + 0.45, 14)
                        cand_poly = np.column_stack(
                            [cand_exp[0] + arc_r * np.cos(cand_angs), cand_exp[1] + arc_r * np.sin(cand_angs)]
                        )
                        d_c = (
                            np.linalg.norm(cand_poly[:, None, :] - circle_centers[None, :, :], axis=2)
                            - circle_radii[None, :]
                        )
                        clr = float(d_c.min())
                        if conn_segs:
                            clr = min(clr, float(_point_to_segments_min_dist(cand_poly, conn_segs).min()))
                        ang_bias = 0.05 * bond_px * math.cos(cand_ang - ang0)
                        if clr + ang_bias > best_clr:
                            best_clr = clr + ang_bias
                            best_fb = cand_poly
                    kept_arcs = [best_fb]
            else:
                kept_arcs = [fb_poly]

        if not kept_arcs:
            continue

        primary_arc = kept_arcs[0]
        mid_idx = len(primary_arc) // 2
        arc_mid = primary_arc[mid_idx]
        nearest_h = h_pts[int(np.argmin(np.linalg.norm(h_pts - arc_mid, axis=1)))]
        n_vec = arc_mid - nearest_h
        nn = float(np.linalg.norm(n_vec))
        n_out = n_vec / nn if nn > 1e-6 else np.array([0.0, 1.0])

        max_chars = max(len(lbl) for lbl in labels)
        est_w = max_chars * 0.17 * bond_px + 12.0
        est_h = len(labels) * 0.34 * bond_px + 8.0

        if n_out[0] > 0.25:
            ha = "left"
        elif n_out[0] < -0.25:
            ha = "right"
        else:
            ha = "center"

        base_offset = 0.50 * bond_px + 0.5 * est_h * abs(n_out[1]) + 0.15 * est_w * abs(n_out[0])
        best_pos = arc_mid + base_offset * n_out

        # Nudge stacked label outward / sideways if it would overlap fragments, connectors, or earlier labels
        t_vec = np.array([-n_out[1], n_out[0]], dtype=float)
        best_score = -1e18
        for radial_mul in (1.0, 1.25, 1.55, 1.9, 2.3):
            for tang_shift in (0.0, -0.8 * bond_px, 0.8 * bond_px, -1.6 * bond_px, 1.6 * bond_px):
                cand = arc_mid + (base_offset * radial_mul) * n_out + tang_shift * t_vec
                if ha == "left":
                    cx0, cx1 = cand[0], cand[0] + est_w
                elif ha == "right":
                    cx0, cx1 = cand[0] - est_w, cand[0]
                else:
                    cx0, cx1 = cand[0] - 0.5 * est_w, cand[0] + 0.5 * est_w
                cy0, cy1 = cand[1] - 0.5 * est_h, cand[1] + 0.5 * est_h

                pen = 0.0
                for obs_pts in (lig_all_pts, frag_pts_arr):
                    if not len(obs_pts):
                        continue
                    ox = np.maximum(0.0, np.maximum(cx0 - obs_pts[:, 0], obs_pts[:, 0] - cx1))
                    oy = np.maximum(0.0, np.maximum(cy0 - obs_pts[:, 1], obs_pts[:, 1] - cy1))
                    min_box_d = float(np.hypot(ox, oy).min())
                    if min_box_d < 0.65 * bond_px:
                        pen += (0.65 * bond_px - min_box_d) * 5.0
                if len(circle_centers):
                    ox = np.maximum(0.0, np.maximum(cx0 - circle_centers[:, 0], circle_centers[:, 0] - cx1))
                    oy = np.maximum(0.0, np.maximum(cy0 - circle_centers[:, 1], circle_centers[:, 1] - cy1))
                    min_circ_d = float((np.hypot(ox, oy) - circle_radii).min())
                    if min_circ_d < 0.35 * bond_px:
                        pen += (0.35 * bond_px - min_circ_d) * 18.0
                for arc in kept_arcs:
                    ox = np.maximum(0.0, np.maximum(cx0 - arc[:, 0], arc[:, 0] - cx1))
                    oy = np.maximum(0.0, np.maximum(cy0 - arc[:, 1], arc[:, 1] - cy1))
                    min_arc_d = float(np.hypot(ox, oy).min())
                    if min_arc_d < 0.22 * bond_px:
                        pen += (0.22 * bond_px - min_arc_d) * 8.0
                for px0, px1, py0, py1 in placed_label_boxes:
                    if not (cx1 < px0 - 6.0 or cx0 > px1 + 6.0 or cy1 < py0 - 6.0 or cy0 > py1 + 6.0):
                        pen += 100.0
                if conn_segs:
                    box_samples = np.array(
                        [[cand[0], cand[1]], [cx0, cy0], [cx1, cy0], [cx0, cy1], [cx1, cy1]],
                        dtype=float,
                    )
                    d_c = float(_point_to_segments_min_dist(box_samples, conn_segs).min())
                    if d_c < 0.5 * bond_px:
                        pen += (0.5 * bond_px - d_c) * 4.0

                score = -pen - 0.15 * radial_mul - 0.05 * abs(tang_shift / bond_px)
                if score > best_score:
                    best_score = score
                    best_pos = cand

        if ha == "left":
            placed_label_boxes.append((best_pos[0], best_pos[0] + est_w, best_pos[1] - 0.5 * est_h, best_pos[1] + 0.5 * est_h))
        elif ha == "right":
            placed_label_boxes.append((best_pos[0] - est_w, best_pos[0], best_pos[1] - 0.5 * est_h, best_pos[1] + 0.5 * est_h))
        else:
            placed_label_boxes.append((best_pos[0] - 0.5 * est_w, best_pos[0] + 0.5 * est_w, best_pos[1] - 0.5 * est_h, best_pos[1] + 0.5 * est_h))

        patches_out.append(
            {
                "arcs": kept_arcs,
                "labels": labels,
                "label_pos": (float(best_pos[0]), float(best_pos[1])),
                "label_ha": ha,
                "label_box_size": (est_w, est_h),
            }
        )

    return patches_out


def _atom_glyph_radius_px(atom: Chem.Atom, bond_px: float) -> float:
    """Estimate pixel clearance radius around an atom symbol so connectors stop outside glyphs."""
    anum = atom.GetAtomicNum()
    if anum == 1:
        return 0.28 * bond_px
    if anum == 0:
        lbl = atom.GetProp("atomLabel") if atom.HasProp("atomLabel") else "*"
        return (0.48 if len(lbl) > 2 else 0.32) * bond_px
    if atom.GetTotalNumHs() > 0 or atom.GetFormalCharge() != 0:
        return 0.36 * bond_px
    if anum == 6:
        return 0.14 * bond_px
    return 0.28 * bond_px


def _clip_segment_for_glyphs(
    p0: np.ndarray,
    p1: np.ndarray,
    pad0_px: float,
    pad1_px: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Clip segment endpoints inward along its unit direction without reversing short connectors."""
    vec = p1 - p0
    length = float(np.linalg.norm(vec))
    if length < 1e-6:
        return p0, p1
    u = vec / length
    total_pad = pad0_px + pad1_px
    if total_pad >= 0.8 * length:
        scale = 0.8 * length / max(total_pad, 1e-6)
        pad0_px *= scale
        pad1_px *= scale
    return p0 + pad0_px * u, p1 - pad1_px * u


def _draw_arrow(
    ax,
    start: np.ndarray,
    end: np.ndarray,
    color,
    bond_px: float,
    *,
    linestyle: Union[str, tuple] = (0, (4.2, 2.8)),
) -> None:
    """Draw a connector from ``start`` to ``end`` with a filled directional arrowhead at ``end``."""
    vec = end - start
    seg_len = float(np.linalg.norm(vec))
    if seg_len < 1e-6:
        return
    u = vec / seg_len
    perp = np.array([-u[1], u[0]], dtype=float)

    head_len = min(0.24 * bond_px, 0.35 * seg_len)
    head_half_w = 0.40 * head_len
    shaft_end = end - 0.85 * head_len * u

    ax.add_line(
        Line2D(
            [start[0], shaft_end[0]],
            [start[1], shaft_end[1]],
            linestyle=linestyle,
            linewidth=1.9,
            color=color,
            solid_capstyle="butt",
            zorder=4,
        )
    )
    base_center = end - head_len * u
    tri = np.array(
        [
            end,
            base_center + head_half_w * perp,
            base_center - head_half_w * perp,
        ],
        dtype=float,
    )
    ax.add_patch(
        patches.Polygon(
            tri,
            closed=True,
            facecolor=color,
            edgecolor="none",
            zorder=5,
        )
    )
