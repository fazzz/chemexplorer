"""Annotated chemical space plot (spec section 14).

Combines the outputs of the earlier pipeline stages — descriptors,
fingerprints, filtering, clustering, representative selection, and 2D
embedding — into one figure: every molecule as a point in 2D chemical
space (from ``chem embed``), colored by cluster (from ``chem
cluster``), with each cluster's representative structure (chosen by
``chem cluster``'s medoid selection) rendered as a small 2D structure
image, plus optional point labels (compound ID / name / cluster ID).
Exports to SVG, PNG, or PDF via matplotlib.

Two representative-structure layouts (``representative_style``):

- ``"overlay"`` (default) — the structure image is centered directly
  on its point. Simple, but with many representatives close together
  in chemical space the images can overlap each other or the point
  cloud.
- ``"leader"`` — structure images are pushed out around the perimeter
  of the data, each connected back to its actual point by a thin
  leader line (like a figure callout). Reduces clutter in the crowded
  middle of the plot at the cost of a busier border; better when
  ``"overlay"`` is hard to read.

:func:`save_plot_data_csv` writes the plot's underlying data (id,
name, x, y, cluster_id, cluster_representative) as a plain CSV, for
restyling or replotting the same chemical space in another tool.

Requires ``chem embed`` (``space_x``/``space_y`` tags) to have been
run first. ``cluster_id``/``cluster_representative`` tags from ``chem
cluster`` are used if present, but aren't required — molecules
without them are plotted as a single grey "unclustered" group.

Needs the optional ``viz`` extra (``pip install -e ".[viz]"``,
matplotlib) plus RDKit's Cairo drawing backend (already required by
``chemexplorer.viz.draw2d``) for the representative-structure images.
"""

from __future__ import annotations

import csv
import io
import math
from pathlib import Path

from chemexplorer.core.molecule import MoleculeSet
from chemexplorer.viz import mol_to_png_bytes

LABEL_CHOICES = ["none", "id", "name", "cluster_id"]
REPRESENTATIVE_STYLE_CHOICES = ["overlay", "leader"]
_NOISE_GREY = (0.6, 0.6, 0.6, 1.0)


class PlottingError(Exception):
    """Raised for missing embedding coordinates, bad parameters, or a missing optional dependency."""


def plot_annotated_space(
    mset: MoleculeSet,
    output_path: str | Path,
    *,
    label: str = "none",
    show_representatives: bool = True,
    representative_style: str = "overlay",
    representative_image_px: int = 120,
    figsize: tuple[float, float] = (10.0, 8.0),
    dpi: int = 150,
    title: str | None = None,
) -> None:
    """Render the annotated chemical space plot and save it to ``output_path``.

    ``output_path``'s extension (``.svg``/``.png``/``.pdf``) selects
    the output format.
    """
    try:
        import matplotlib
        matplotlib.use("Agg")  # headless-safe backend, no display needed
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise PlottingError(
            "Plotting requires the optional 'viz' extra (pip install -e '.[viz]')."
        ) from exc

    if label not in LABEL_CHOICES:
        raise PlottingError(f"Unknown label '{label}'. Choose from {LABEL_CHOICES}.")
    if representative_style not in REPRESENTATIVE_STYLE_CHOICES:
        raise PlottingError(
            f"Unknown representative_style '{representative_style}'. "
            f"Choose from {REPRESENTATIVE_STYLE_CHOICES}."
        )

    molecules = list(mset)
    if not molecules:
        raise PlottingError("Nothing to plot: the project has no molecules.")

    missing = [m.id for m in molecules if "space_x" not in m.tags or "space_y" not in m.tags]
    if missing:
        raise PlottingError(
            f"{len(missing)} molecule(s) have no embedding coordinates. Run 'chem embed' first."
        )

    xs = [float(m.tags["space_x"]) for m in molecules]
    ys = [float(m.tags["space_y"]) for m in molecules]
    cluster_ids = [m.tags.get("cluster_id", "unclustered") for m in molecules]

    color_by_cluster = _build_cluster_colors(cluster_ids)
    point_colors = [color_by_cluster[cid] for cid in cluster_ids]

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    ax.scatter(xs, ys, c=point_colors, s=30, edgecolors="white", linewidths=0.5, zorder=2)
    _add_cluster_legend(ax, color_by_cluster)

    if show_representatives:
        _draw_representative_overlays(
            ax, molecules, xs, ys, representative_image_px, style=representative_style
        )

    if label != "none":
        _add_point_labels(ax, molecules, xs, ys, cluster_ids, label)

    ax.set_xlabel("dimension 1")
    ax.set_ylabel("dimension 2")
    ax.set_title(title or "Chemical space")
    fig.tight_layout()

    output_path = Path(output_path)
    fmt = output_path.suffix.lstrip(".").lower()
    if fmt not in ("svg", "png", "pdf"):
        raise PlottingError(f"Unsupported plot format '{fmt}'. Use svg, png, or pdf.")
    fig.savefig(output_path, format=fmt)
    plt.close(fig)


def save_plot_data_csv(mset: MoleculeSet, path: str | Path) -> None:
    """Write the plot's underlying data — id, name, x, y, cluster_id,
    cluster_representative — as a plain CSV, so the chemical space can
    be restyled or replotted in another tool (Excel, a notebook, ...).
    Requires 'chem embed' to have been run first.
    """
    path = Path(path)
    molecules = list(mset)
    missing = [m.id for m in molecules if "space_x" not in m.tags or "space_y" not in m.tags]
    if missing:
        raise PlottingError(
            f"{len(missing)} molecule(s) have no embedding coordinates. Run 'chem embed' first."
        )
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["id", "name", "x", "y", "cluster_id", "cluster_representative"])
        for m in molecules:
            writer.writerow([
                m.id, m.name or "", m.tags["space_x"], m.tags["space_y"],
                m.tags.get("cluster_id", ""), m.tags.get("cluster_representative", ""),
            ])


def _build_cluster_colors(cluster_ids: list[str]) -> dict[str, tuple]:
    import matplotlib.pyplot as plt

    unique_clusters = sorted(set(cluster_ids), key=lambda c: (c in ("-1", "unclustered"), c))
    cmap = plt.get_cmap("tab20")
    colors: dict[str, tuple] = {}
    palette_index = 0
    for cid in unique_clusters:
        if cid in ("-1", "unclustered"):
            colors[cid] = _NOISE_GREY
        else:
            colors[cid] = cmap(palette_index % 20)
            palette_index += 1
    return colors


def _add_cluster_legend(ax, color_by_cluster: dict[str, tuple]) -> None:
    import matplotlib.pyplot as plt

    real_clusters = [cid for cid in color_by_cluster if cid not in ("-1", "unclustered")]
    if not real_clusters:
        return
    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="", color=color,
                   label=("noise" if cid == "-1" else cid))
        for cid, color in color_by_cluster.items()
    ]
    ax.legend(handles=handles, title="cluster", loc="best", fontsize="small")


def _draw_representative_overlays(ax, molecules, xs, ys, image_px: int, *, style: str) -> None:
    reps = [
        (m, x, y) for m, x, y in zip(molecules, xs, ys)
        if m.tags.get("cluster_representative") == "true"
    ]
    if not reps:
        return
    if style == "overlay":
        _draw_overlay_style(ax, reps, image_px)
    else:
        _draw_leader_style(ax, xs, ys, reps, image_px)


def _render_offset_image(mol, image_px: int):
    from matplotlib.offsetbox import OffsetImage
    import matplotlib.pyplot as plt

    png_bytes = mol_to_png_bytes(mol, size=(image_px, image_px))
    image_array = plt.imread(io.BytesIO(png_bytes), format="png")
    return OffsetImage(image_array, zoom=1.0)


def _draw_overlay_style(ax, reps, image_px: int) -> None:
    from matplotlib.offsetbox import AnnotationBbox

    for m, x, y in reps:
        offset_image = _render_offset_image(m.mol, image_px)
        box = AnnotationBbox(offset_image, (x, y), frameon=True, pad=0.1, zorder=3)
        ax.add_artist(box)


def _draw_leader_style(ax, all_xs, all_ys, reps, image_px: int) -> None:
    """Place each representative's image around the perimeter of the
    data extent, connected to its actual point by a leader line, so
    images don't cover the point cloud. Representatives are ordered by
    angle from the data centroid before being spaced evenly around the
    perimeter, which keeps roughly the same left-to-right/top-to-bottom
    arrangement as the data and cuts down on crossing leader lines.
    """
    from matplotlib.offsetbox import AnnotationBbox

    x_min, x_max = min(all_xs), max(all_xs)
    y_min, y_max = min(all_ys), max(all_ys)
    cx, cy = (x_min + x_max) / 2, (y_min + y_max) / 2
    half_dx = max((x_max - x_min) / 2, 1e-6)
    half_dy = max((y_max - y_min) / 2, 1e-6)
    margin = 1.6  # how far outside the data extent the callout ring sits
    radius_x, radius_y = half_dx * margin, half_dy * margin

    ordered = sorted(reps, key=lambda item: math.atan2(item[2] - cy, item[1] - cx))
    n = len(ordered)
    for i, (m, x, y) in enumerate(ordered):
        angle = 2 * math.pi * i / n
        ox = cx + radius_x * math.cos(angle)
        oy = cy + radius_y * math.sin(angle)
        offset_image = _render_offset_image(m.mol, image_px)
        box = AnnotationBbox(
            offset_image, (x, y), xybox=(ox, oy), xycoords="data", boxcoords="data",
            frameon=True, pad=0.1, zorder=3,
            arrowprops=dict(arrowstyle="-", color="gray", lw=0.8, shrinkA=0, shrinkB=5),
        )
        ax.add_artist(box)

    pad_x = radius_x * 0.35 + half_dx * 0.05
    pad_y = radius_y * 0.35 + half_dy * 0.05
    ax.set_xlim(cx - radius_x - pad_x, cx + radius_x + pad_x)
    ax.set_ylim(cy - radius_y - pad_y, cy + radius_y + pad_y)


def _add_point_labels(ax, molecules, xs, ys, cluster_ids, label: str) -> None:
    for m, x, y, cid in zip(molecules, xs, ys, cluster_ids):
        text = {"id": m.id, "name": m.name or m.id, "cluster_id": cid}[label]
        ax.annotate(text, (x, y), fontsize=6, xytext=(3, 3), textcoords="offset points")
