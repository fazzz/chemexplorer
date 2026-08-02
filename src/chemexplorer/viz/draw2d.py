"""2D structure rendering (spec sections 9-10, Molecular Visualization).

Three drawing modes, matching the spec:

- **Single molecule** (:func:`draw_single`)
- **Molecule grid** (:func:`draw_grid`)
- **Representative structures** (:func:`draw_representatives` — a grid
  restricted to molecules tagged ``cluster_representative=true`` by
  ``chem cluster``; see :mod:`chemexplorer.clustering`)

All three write SVG, PNG, or PDF, selected by the output path's
extension:

- **SVG** — RDKit's native vector SVG drawer.
- **PNG** — RDKit's native Cairo raster drawer.
- **PDF** — RDKit has no native PDF backend, so this renders SVG and
  converts it to vector PDF via ``cairosvg``. Needs the optional
  ``viz`` extra (``pip install -e ".[viz]"``).

``mol_to_png_bytes`` (used by ``chemexplorer.space.plot``'s
representative-structure overlay) lives here too, unchanged.
"""

from __future__ import annotations

from pathlib import Path

from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.rdchem import Mol

from chemexplorer.core.molecule import Molecule, MoleculeSet

SUPPORTED_FORMATS = ("svg", "png", "pdf")
LEGEND_CHOICES = ["name", "id", "cluster_id", "none"]


class DrawingError(Exception):
    """Raised for unsupported formats, missing molecules, or a missing optional dependency."""


# ---------------------------------------------------------------------------
# Single-molecule rendering primitives
# ---------------------------------------------------------------------------


def mol_to_png_bytes(mol: Mol, size: tuple[int, int] = (200, 200)) -> bytes:
    """Render a single molecule to PNG bytes via RDKit's Cairo backend."""
    drawer = rdMolDraw2D.MolDraw2DCairo(size[0], size[1])
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def mol_to_svg_text(mol: Mol, size: tuple[int, int] = (400, 400)) -> str:
    """Render a single molecule to SVG text via RDKit's native SVG backend."""
    drawer = rdMolDraw2D.MolDraw2DSVG(size[0], size[1])
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def _svg_to_pdf_bytes(svg_text: str) -> bytes:
    try:
        import cairosvg
    except ImportError as exc:
        raise DrawingError(
            "PDF output requires the optional 'viz' extra (pip install -e '.[viz]')."
        ) from exc
    return cairosvg.svg2pdf(bytestring=svg_text.encode())


def _detect_format(path: Path) -> str:
    fmt = path.suffix.lstrip(".").lower()
    if fmt not in SUPPORTED_FORMATS:
        raise DrawingError(f"Unsupported output format '{fmt}'. Use one of {SUPPORTED_FORMATS}.")
    return fmt


def draw_single(mol: Mol, output_path: str | Path, *, size: tuple[int, int] = (400, 400)) -> None:
    """Render one molecule to ``output_path`` (spec section 9: single molecule)."""
    output_path = Path(output_path)
    fmt = _detect_format(output_path)
    if fmt == "png":
        output_path.write_bytes(mol_to_png_bytes(mol, size=size))
    elif fmt == "svg":
        output_path.write_text(mol_to_svg_text(mol, size=size))
    else:  # pdf
        output_path.write_bytes(_svg_to_pdf_bytes(mol_to_svg_text(mol, size=size)))


# ---------------------------------------------------------------------------
# Grid rendering
# ---------------------------------------------------------------------------


def draw_grid(
    mols: list[Mol],
    output_path: str | Path,
    *,
    legends: list[str] | None = None,
    mols_per_row: int = 4,
    cell_size: tuple[int, int] = (200, 200),
) -> None:
    """Render a grid of molecules to ``output_path`` (spec section 9:
    molecule grid; also the basis for :func:`draw_representatives`).
    """
    if not mols:
        raise DrawingError("Nothing to draw: no molecules given.")
    output_path = Path(output_path)
    fmt = _detect_format(output_path)

    if fmt == "png":
        image = Draw.MolsToGridImage(
            mols, molsPerRow=mols_per_row, subImgSize=cell_size, legends=legends
        )
        image.save(output_path)
        return

    svg_text = Draw.MolsToGridImage(
        mols, molsPerRow=mols_per_row, subImgSize=cell_size, legends=legends, useSVG=True
    )
    if fmt == "svg":
        output_path.write_text(svg_text)
    else:  # pdf
        output_path.write_bytes(_svg_to_pdf_bytes(svg_text))


def build_legends(molecules: list[Molecule], legend: str) -> list[str] | None:
    """Build a grid's legend strings from a molecule list and a legend kind."""
    if legend == "none":
        return None
    if legend == "id":
        return [m.id for m in molecules]
    if legend == "cluster_id":
        return [m.tags.get("cluster_id", "") for m in molecules]
    if legend == "name":
        return [m.name or m.id for m in molecules]
    raise DrawingError(f"Unknown legend option '{legend}'. Choose from {LEGEND_CHOICES}.")


# ---------------------------------------------------------------------------
# Representative structures (spec section 9/10, using chem cluster's medoids)
# ---------------------------------------------------------------------------


def draw_representatives(
    mset: MoleculeSet,
    output_path: str | Path,
    *,
    legend: str = "cluster_id",
    mols_per_row: int = 4,
    cell_size: tuple[int, int] = (200, 200),
) -> None:
    """Grid of each cluster's representative structure (spec section 9/10).

    Draws molecules tagged ``cluster_representative=true`` by
    ``chem cluster``'s medoid selection.
    """
    representatives = [m for m in mset if m.tags.get("cluster_representative") == "true"]
    if not representatives:
        raise DrawingError(
            "No representative structures found. Run 'chem cluster' first."
        )
    legends = build_legends(representatives, legend)
    draw_grid(
        [m.mol for m in representatives],
        output_path,
        legends=legends,
        mols_per_row=mols_per_row,
        cell_size=cell_size,
    )


# ---------------------------------------------------------------------------
# Molecule lookup (for 'chem draw single <ref>')
# ---------------------------------------------------------------------------


def find_molecule(mset: MoleculeSet, ref: str) -> Molecule:
    """Resolve a CLI molecule reference to one Molecule: exact ID match
    first, then exact name match (case-insensitive), then unique name
    substring match. Raises DrawingError with a clear reason otherwise.
    """
    by_id = mset.get(ref)
    if by_id is not None:
        return by_id

    exact_name_matches = [m for m in mset if (m.name or "").lower() == ref.lower()]
    if len(exact_name_matches) == 1:
        return exact_name_matches[0]
    if len(exact_name_matches) > 1:
        raise DrawingError(
            f"{len(exact_name_matches)} molecules are named '{ref}'; use an ID instead."
        )

    substring_matches = [m for m in mset if ref.lower() in (m.name or "").lower()]
    if len(substring_matches) == 1:
        return substring_matches[0]
    if len(substring_matches) > 1:
        raise DrawingError(
            f"{len(substring_matches)} molecules match '{ref}'; use an ID or a more specific name."
        )

    raise DrawingError(f"No molecule found matching '{ref}' (checked ID and name).")
