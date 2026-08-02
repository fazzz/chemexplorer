"""Annotated chemical space plot (spec section 14).

Combines the outputs of the earlier pipeline stages — descriptors,
fingerprints, filtering, clustering, representative selection, and 2D
embedding — into one figure: every molecule as a point in 2D chemical
space (from ``chem embed``), colored by cluster (from ``chem
cluster``), with each cluster's representative structure (chosen by
``chem cluster``'s medoid selection) rendered as a small 2D structure
image next to its point, plus optional point labels (compound ID /
name / cluster ID). Exports to SVG, PNG, or PDF via matplotlib.

Requires ``chem embed`` (``space_x``/``space_y`` tags) to have been
run first. ``cluster_id``/``cluster_representative`` tags from ``chem
cluster`` are used if present, but aren't required — molecules
without them are plotted as a single grey "unclustered" group.

Needs the optional ``viz`` extra (``pip install -e ".[viz]"``,
matplotlib) plus RDKit's Cairo drawing backend (already required by
``chemexplorer.viz.draw2d``) for the representative-structure images.
"""

from __future__ import annotations

import io
from pathlib import Path

from chemexplorer.core.molecule import MoleculeSet
from chemexplorer.viz import mol_to_png_bytes

LABEL_CHOICES = ["none", "id", "name", "cluster_id"]
_NOISE_GREY = (0.6, 0.6, 0.6, 1.0)


class PlottingError(Exception):
    """Raised for missing embedding coordinates, bad parameters, or a missing optional dependency."""


def plot_annotated_space(
    mset: MoleculeSet,
    output_path: str | Path,
    *,
    label: str = "none",
    show_representatives: bool = True,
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
        from matplotlib.offsetbox import AnnotationBbox, OffsetImage
    except ImportError as exc:
        raise PlottingError(
            "Plotting requires the optional 'viz' extra (pip install -e '.[viz]')."
        ) from exc

    if label not in LABEL_CHOICES:
        raise PlottingError(f"Unknown label '{label}'. Choose from {LABEL_CHOICES}.")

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
        _draw_representative_overlays(ax, molecules, xs, ys, representative_image_px)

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


def _draw_representative_overlays(ax, molecules, xs, ys, image_px: int) -> None:
    from matplotlib.offsetbox import AnnotationBbox, OffsetImage
    import matplotlib.pyplot as plt

    for m, x, y in zip(molecules, xs, ys):
        if m.tags.get("cluster_representative") != "true":
            continue
        png_bytes = mol_to_png_bytes(m.mol, size=(image_px, image_px))
        image_array = plt.imread(io.BytesIO(png_bytes), format="png")
        offset_image = OffsetImage(image_array, zoom=1.0)
        box = AnnotationBbox(offset_image, (x, y), frameon=True, pad=0.1, zorder=3)
        ax.add_artist(box)


def _add_point_labels(ax, molecules, xs, ys, cluster_ids, label: str) -> None:
    for m, x, y, cid in zip(molecules, xs, ys, cluster_ids):
        text = {"id": m.id, "name": m.name or m.id, "cluster_id": cid}[label]
        ax.annotate(text, (x, y), fontsize=6, xytext=(3, 3), textcoords="offset points")
