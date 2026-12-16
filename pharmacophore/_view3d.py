"""
Shared 3D visualization geometry builders and composable Marimo 3Dmol.js HTML/JS helpers.
"""

import math
from typing import Any

from pharmacophore._utils import coincident_feature_wedges, rgb_to_hex

THREEDMOL_SCRIPT_TAG = '<script src="https://3Dmol.org/build/3Dmol-min.js"></script>'

ADD_WEDGE_JS = """function addWedge(viewer, f) {
  const nLat = 14, nLon = 12, stride = nLon + 1;
  const verts = [], norms = [], faces = [];
  for (let i = 0; i <= nLat; i++) {
    const th = Math.PI * i / nLat, st = Math.sin(th), ct = Math.cos(th);
    for (let j = 0; j <= nLon; j++) {
      const ph = f.phi0 + (f.phi1 - f.phi0) * j / nLon;
      const nx = st * Math.sin(ph), ny = ct, nz = st * Math.cos(ph);
      verts.push(new $3Dmol.Vector3(f.x + f.radius * nx, f.y + f.radius * ny, f.z + f.radius * nz));
      norms.push(new $3Dmol.Vector3(nx, ny, nz));
    }
  }
  for (let i = 0; i < nLat; i++) {
    for (let j = 0; j < nLon; j++) {
      const v00 = i * stride + j, v10 = (i + 1) * stride + j;
      const v11 = (i + 1) * stride + (j + 1), v01 = i * stride + (j + 1);
      if (i > 0) faces.push(v00, v11, v01);
      if (i < nLat - 1) faces.push(v00, v10, v11);
    }
  }
  viewer.addCustom({vertexArr: verts, normalArr: norms, faceArr: faces, color: f.color, opacity: f.opacity});
}"""

_SHOT_SVG_BUTTON_HTML = (
    '<button id="shot" title="Save PNG" style="display:flex;align-items:center;justify-content:center;'
    'width:28px;height:28px;padding:0;cursor:pointer;border:1px solid #ccc;border-radius:4px;background:#fff">'
    '<svg width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" '
    'stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
    '<path d="M19 21H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2h11l5 5v11a2 2 0 0 1-2 2z"/>'
    '<polyline points="17 21 17 13 7 13 7 21"/><polyline points="7 3 7 8 15 8"/>'
    "</svg></button>"
)

_SHOT_TEXT_BUTTON_HTML = (
    '<button id="shot" title="Save PNG" style="cursor:pointer;padding:2px 8px;'
    'border:1px solid #ccc;border-radius:4px;background:#fff">PNG</button>'
)


def marimo_export_controls_html(*, icon_button: bool = True) -> str:
    """
    Build shared Marimo 3Dmol resolution, transparency, pan/recenter, and PNG-export controls.

    :param icon_button: bool
        When ``True`` (default), render the compact SVG save icon button; when ``False``, render a
        compact ``PNG`` text button.

    :return: str
        HTML snippet containing the export and navigation toolbar controls.
    """
    shot_btn = _SHOT_SVG_BUTTON_HTML if icon_button else _SHOT_TEXT_BUTTON_HTML
    return (
        '<select id="scale" title="Export resolution">'
        '<option value="1">1x</option><option value="2" selected>2x</option><option value="4">4x</option>'
        "</select>\n"
        '<label><input type="checkbox" id="transparent"> transparent</label>\n'
        '<span style="display:inline-flex;gap:2px">'
        '<button data-pan="-20,0">&larr;</button><button data-pan="20,0">&rarr;</button>'
        '<button data-pan="0,-20">&uarr;</button><button data-pan="0,20">&darr;</button>'
        '<button id="recenter" title="Recenter">&#8982;</button>'
        "</span>\n"
        f"{shot_btn}"
    )


def marimo_standard_toolbar_html(*, hide_selector: bool = False) -> str:
    """
    Build the standard single-row Marimo 3Dmol toolbar with molecule selector and export controls.

    :param hide_selector: bool
        When ``True``, hide ``<select id="sel">`` (for single-molecule views).

    :return: str
        HTML toolbar ``<div>`` snippet.
    """
    sel_style = ' style="display:none"' if hide_selector else ""
    return (
        '<div style="font:13px sans-serif;display:flex;gap:8px;align-items:center;margin-bottom:8px">\n'
        f'  <select id="sel"{sel_style}></select>\n'
        f"  {marimo_export_controls_html(icon_button=True)}\n"
        "</div>"
    )


def marimo_snapshot_and_pan_js(download_expr: str, *, recenter_target: str = "") -> str:
    """
    Build shared Marimo 3Dmol PNG snapshot, pan, and recenter JavaScript handlers.

    :param download_expr: str
        JavaScript expression evaluating to the downloaded PNG filename.
    :param recenter_target: str
        Optional 3Dmol selection expression passed to ``viewer.zoomTo(...)`` on ``#recenter`` click
        (e.g. ``'{model: -1}'`` or ``'{model: 1}'``). Defaults to ``''`` (full scene).

    :return: str
        JavaScript snippet defining ``snapshot()`` and binding ``[data-pan]``, ``#recenter``, and ``#shot``.
    """
    zoom_arg = recenter_target.strip()
    return f"""function snapshot() {{
  const scale = +document.getElementById("scale").value;
  const transparent = document.getElementById("transparent").checked;
  const w = box.style.width, h = box.style.height;
  if (transparent) viewer.setBackgroundColor(0xffffff, 0);
  if (scale !== 1) {{
    box.style.width = parseInt(w) * scale + "px";
    box.style.height = parseInt(h) * scale + "px";
    viewer.resize();
  }}
  viewer.render();
  const uri = viewer.pngURI();
  if (transparent) viewer.setBackgroundColor("white");
  if (scale !== 1) {{ box.style.width = w; box.style.height = h; viewer.resize(); }}
  viewer.render();
  const a = document.createElement("a");
  a.href = uri;
  a.download = {download_expr};
  document.body.appendChild(a); a.click(); a.remove();
}}
document.querySelectorAll("[data-pan]").forEach(b => b.onclick = () => {{
  const [dx, dy] = b.dataset.pan.split(",").map(Number);
  viewer.translate(dx, dy, 200);
}});
document.getElementById("recenter").onclick = () => viewer.zoomTo({zoom_arg});
document.getElementById("shot").onclick = snapshot;"""


def build_sphere_wedge_mesh(
    cx: float,
    cy: float,
    cz: float,
    radius: float,
    phi0: float,
    phi1: float,
    n_lat: int = 14,
    n_lon: int = 12,
) -> dict[str, Any]:
    """Build vertex, normal, and outward triangle face arrays for a spherical wedge."""
    verts: list[dict[str, float]] = []
    norms: list[dict[str, float]] = []
    faces: list[int] = []
    stride = n_lon + 1
    for i in range(n_lat + 1):
        theta = math.pi * i / n_lat
        st, ct = math.sin(theta), math.cos(theta)
        for j in range(n_lon + 1):
            phi = phi0 + (phi1 - phi0) * j / n_lon
            nx, ny, nz = st * math.sin(phi), ct, st * math.cos(phi)
            verts.append({
                "x": round(cx + radius * nx, 5),
                "y": round(cy + radius * ny, 5),
                "z": round(cz + radius * nz, 5),
            })
            norms.append({"x": round(nx, 5), "y": round(ny, 5), "z": round(nz, 5)})

    for i in range(n_lat):
        for j in range(n_lon):
            v00 = i * stride + j
            v10 = (i + 1) * stride + j
            v11 = (i + 1) * stride + (j + 1)
            v01 = i * stride + (j + 1)
            if i > 0:
                faces.extend([v00, v11, v01])
            if i < n_lat - 1:
                faces.extend([v00, v10, v11])

    return {"vertexArr": verts, "normalArr": norms, "faceArr": faces}


def _css_color(c: Any) -> Any:
    """Convert a CSS color name, hex string, or normalized ``(r, g, b)`` tuple to a CSS color string."""
    if isinstance(c, (tuple, list)):
        return rgb_to_hex(c)
    return c


def build_view_feature_specs(
    feats: list,
    colors: dict,
    *,
    radius: float = 0.5,
    opacity: float = 0.9,
) -> list[dict[str, Any]]:
    """
    Build sphere/wedge parameters and screen-space label offsets for 3D pharmacophore rendering.

    Coincident features at the same rounded 3D coordinate are partitioned into equal spherical
    wedges with vertically stacked ``screenOffsetY`` label offsets.

    :param feats: list
        Feature entries ``[family, atom_indices, x, y, z, ...]``.
    :param colors: dict
        Mapping of feature family names to CSS color strings or normalized RGB tuples.
    :param radius: float
        Sphere/wedge radius in Ångströms. Defaults to ``0.5``.
    :param opacity: float
        Sphere/wedge opacity in ``[0.0, 1.0]``. Defaults to ``0.9``.

    :return: list[dict]
        List of 3Dmol-ready feature specification dictionaries.
    """
    wedges = coincident_feature_wedges(feats)
    rad = float(radius)
    opa = float(opacity)

    specs: list[dict[str, Any]] = []
    for feat, (rank, k, phi0, phi1) in zip(feats, wedges):
        label = str(feat[0])
        x, y, z = float(feat[2]), float(feat[3]), float(feat[4])
        offset_y = 0 if k == 1 else int(round((rank - 0.5 * (k - 1)) * 26))

        raw_color = colors.get(label)
        if raw_color is None:
            raw_color = "gray"

        specs.append({
            "label": label,
            "x": x,
            "y": y,
            "z": z,
            "color": _css_color(raw_color),
            "radius": rad,
            "opacity": opa,
            "phi0": phi0,
            "phi1": phi1,
            "screenOffsetY": offset_y,
        })
    return specs
