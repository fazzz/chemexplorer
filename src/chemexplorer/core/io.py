"""Input/output for ChemExplorer.

Handles reading molecules from the input formats listed in the spec
(SMILES, CSV, TSV, MOL, MOL2, SDF) into a :class:`MoleculeSet`, and
writing tabular data (descriptors/tags/metadata) out to CSV, TSV, or
Parquet. Structure image export (SVG/PNG/PDF) lives in the ``viz``
module, not here — this module is only concerned with molecular
connectivity/coordinates and tabular data, not rendering.

Format dispatch is by file extension unless the caller passes an
explicit ``fmt``.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from rdkit import Chem, DataStructs, rdBase

from chemexplorer.core.molecule import Molecule, MoleculeSet

_SUPPORTED_STRUCTURE_FORMATS = {"smi", "smiles", "csv", "tsv", "mol", "mol2", "sdf"}

# SD-property name prefixes used to round-trip a Molecule's descriptors/tags/
# fingerprints distinctly from plain metadata when writing/reading SDF (see
# write_sdf / _read_sdf). Plain SDF properties with no prefix are metadata.
_DESCRIPTOR_PREFIX = "descriptor::"
_TAG_PREFIX = "tag::"
_FINGERPRINT_PREFIX = "fingerprint::"


def _deserialize_number(raw: str) -> Any:
    """Best-effort restore of int/float from an SDF property string.

    Descriptor values are numeric before serialization; SDF properties
    are always strings, so this undoes str() on read. Falls back to
    the raw string if it isn't numeric (e.g. boolean-ish descriptors).
    """
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw


class ChemExplorerIOError(Exception):
    """Raised for unreadable/unwritable files or unsupported formats."""


def _detect_format(path: Path, fmt: str | None) -> str:
    if fmt is not None:
        return fmt.lower().lstrip(".")
    ext = path.suffix.lower().lstrip(".")
    if ext == "smi":
        ext = "smiles"
    return ext


def read_molecules(
    path: str | Path,
    fmt: str | None = None,
    *,
    smiles_column: str = "smiles",
    name_column: str | None = "name",
    id_column: str | None = None,
) -> MoleculeSet:
    """Read molecules from ``path`` into a :class:`MoleculeSet`.

    Parameters
    ----------
    path:
        File to read.
    fmt:
        Explicit format override (``"smiles"``, ``"csv"``, ``"tsv"``,
        ``"mol"``, ``"mol2"``, ``"sdf"``). Inferred from the file
        extension if omitted.
    smiles_column, name_column, id_column:
        Column names to use when reading CSV/TSV. Any other columns
        are stored as metadata on each :class:`Molecule`.
    """
    path = Path(path)
    detected = _detect_format(path, fmt)
    if detected not in _SUPPORTED_STRUCTURE_FORMATS:
        raise ChemExplorerIOError(
            f"Unsupported input format '{detected}' for {path}. "
            f"Supported: {sorted(_SUPPORTED_STRUCTURE_FORMATS)}"
        )

    if detected == "smiles":
        return _read_smiles_file(path)
    if detected in ("csv", "tsv"):
        delimiter = "," if detected == "csv" else "\t"
        return _read_delimited(
            path,
            delimiter=delimiter,
            smiles_column=smiles_column,
            name_column=name_column,
            id_column=id_column,
        )
    if detected == "sdf":
        return _read_sdf(path)
    if detected == "mol":
        return _read_single_mol(path, Chem.MolFromMolFile)
    if detected == "mol2":
        return _read_single_mol(path, Chem.MolFromMol2File)

    raise ChemExplorerIOError(f"Unhandled format '{detected}'")  # pragma: no cover


def read_molecules_from_paths(
    paths: list[str | Path],
    fmt: str | None = None,
    *,
    smiles_column: str = "smiles",
    name_column: str | None = "name",
    id_column: str | None = None,
    recursive: bool = False,
) -> MoleculeSet:
    """Read molecules from one or more files and/or directories,
    combining them into a single :class:`MoleculeSet` in the order
    given.

    Each directory in ``paths`` is expanded to its matching files
    (sorted by name) and each is read individually — this is the way
    to import a "one molecule per file" dataset, e.g. a directory
    full of separate .mol2 files (MOL/MOL2 files hold exactly one
    molecule each; there's no multi-record supplier for them the way
    SDF has). Pass ``fmt`` to restrict a directory scan to just that
    extension (e.g. ``fmt="mol2"`` to read every ``.mol2`` file in a
    directory and ignore anything else there); omit it to pick up
    every recognized structure extension.

    A MOL/MOL2 file with no internal name falls back to its filename
    (see :func:`_read_single_mol`), so a directory of
    ``compound_001.mol2``, ``compound_002.mol2``, ... gets sensible
    names automatically.
    """
    combined = MoleculeSet()
    for raw_path in paths:
        path = Path(raw_path)
        if path.is_dir():
            sub = _read_directory(
                path, fmt=fmt, recursive=recursive,
                smiles_column=smiles_column, name_column=name_column, id_column=id_column,
            )
        else:
            sub = read_molecules(
                path, fmt=fmt,
                smiles_column=smiles_column, name_column=name_column, id_column=id_column,
            )
        for m in sub:
            combined.add(m)
    return combined


def _read_directory(
    dir_path: Path,
    *,
    fmt: str | None,
    recursive: bool,
    smiles_column: str,
    name_column: str | None,
    id_column: str | None,
) -> MoleculeSet:
    if fmt:
        allowed = {fmt.lower().lstrip(".")}
    else:
        allowed = set(_SUPPORTED_STRUCTURE_FORMATS)
    if "smiles" in allowed:
        allowed.add("smi")

    pattern = "**/*" if recursive else "*"
    files = sorted(
        f for f in dir_path.glob(pattern)
        if f.is_file() and f.suffix.lstrip(".").lower() in allowed
    )
    if not files:
        raise ChemExplorerIOError(
            f"No recognized structure files found in {dir_path} "
            f"(looked for extensions: {sorted(allowed)}"
            f"{', recursively' if recursive else ''})."
        )

    combined = MoleculeSet()
    for f in files:
        sub = read_molecules(
            f, smiles_column=smiles_column, name_column=name_column, id_column=id_column
        )
        for m in sub:
            combined.add(m)
    return combined


def _read_smiles_file(path: Path) -> MoleculeSet:
    """Read a .smi file: one molecule per line, two whitespace-separated
    fields where one is a SMILES string and the other an optional name.

    Both common conventions are accepted and auto-detected per line:
    ``SMILES name`` and ``name SMILES``. Detection tries the first
    field as SMILES first; if that fails to parse and there's a second
    field, it tries the second field as SMILES instead (i.e. treats
    the line as ``name SMILES``). A line with only one field is always
    treated as SMILES-only (no name).
    """
    mset = MoleculeSet()
    with path.open() as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 1)
            smiles, name = _resolve_smiles_and_name(parts)
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ChemExplorerIOError(
                    f"{path}:{lineno}: could not parse SMILES (tried '{parts[0]}'"
                    + (f" and '{parts[1].strip()}'" if len(parts) > 1 else "") + ")"
                )
            mset.add(Molecule(mol=mol, name=name, source=str(path)))
    return mset


def _resolve_smiles_and_name(parts: list[str]) -> tuple[str, str | None]:
    """Given a .smi line's whitespace-split fields, decide which is the
    SMILES and which is the name (see _read_smiles_file's docstring).
    """
    if len(parts) == 1:
        return parts[0], None
    first, second = parts[0], parts[1].strip()
    with rdBase.BlockLogs():  # silence RDKit's parse-error logging for these trial parses
        first_is_smiles = Chem.MolFromSmiles(first) is not None
        second_is_smiles = Chem.MolFromSmiles(second) is not None
    if first_is_smiles:
        return first, second
    if second_is_smiles:
        return second, first
    # neither parses; fall through to the SMILES-first convention so the
    # caller's error message reports the field actually meant as SMILES
    return first, second


def _read_delimited(
    path: Path,
    *,
    delimiter: str,
    smiles_column: str,
    name_column: str | None,
    id_column: str | None,
) -> MoleculeSet:
    mset = MoleculeSet()
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None or smiles_column not in reader.fieldnames:
            raise ChemExplorerIOError(
                f"{path}: missing required column '{smiles_column}'. "
                f"Found columns: {reader.fieldnames}"
            )
        for rownum, row in enumerate(reader, start=2):
            smiles = row.get(smiles_column, "")
            mol = Chem.MolFromSmiles(smiles) if smiles else None
            if mol is None:
                raise ChemExplorerIOError(
                    f"{path}:{rownum}: could not parse SMILES '{smiles}'"
                )
            name = row.get(name_column) if name_column else None
            explicit_id = row.get(id_column) if id_column else None
            metadata: dict[str, Any] = {
                k: v
                for k, v in row.items()
                if k not in (smiles_column, name_column, id_column)
            }
            kwargs = dict(mol=mol, name=name, source=str(path), metadata=metadata)
            if explicit_id:
                kwargs["id"] = explicit_id
            mset.add(Molecule(**kwargs))
    return mset


def _read_sdf(path: Path) -> MoleculeSet:
    mset = MoleculeSet()
    if path.stat().st_size == 0:
        # A MoleculeSet with zero molecules writes out as a 0-byte SDF
        # (see write_sdf). RDKit's SDMolSupplier can't open an empty
        # file at all (raises OSError), so short-circuit here instead
        # of treating that as a parse error.
        return mset
    supplier = Chem.SDMolSupplier(str(path))
    for i, mol in enumerate(supplier):
        if mol is None:
            raise ChemExplorerIOError(f"{path}: record {i} could not be parsed")
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else None
        descriptors: dict[str, Any] = {}
        tags: dict[str, Any] = {}
        fingerprints: dict[str, Any] = {}
        metadata: dict[str, Any] = {}
        for prop in mol.GetPropNames():
            if prop in ("_Name", "_chemexplorer_id"):
                continue
            raw = mol.GetProp(prop)
            if prop.startswith(_DESCRIPTOR_PREFIX):
                descriptors[prop[len(_DESCRIPTOR_PREFIX):]] = _deserialize_number(raw)
            elif prop.startswith(_TAG_PREFIX):
                tags[prop[len(_TAG_PREFIX):]] = raw
            elif prop.startswith(_FINGERPRINT_PREFIX):
                fingerprints[prop[len(_FINGERPRINT_PREFIX):]] = DataStructs.CreateFromBitString(raw)
            else:
                metadata[prop] = raw
        kwargs: dict[str, Any] = dict(
            mol=mol,
            name=name or None,
            source=str(path),
            descriptors=descriptors,
            tags=tags,
            fingerprints=fingerprints,
            metadata=metadata,
        )
        if mol.HasProp("_chemexplorer_id"):
            kwargs["id"] = mol.GetProp("_chemexplorer_id")
        mset.add(Molecule(**kwargs))
    return mset


def _read_single_mol(path: Path, loader) -> MoleculeSet:
    mol = loader(str(path))
    if mol is None:
        raise ChemExplorerIOError(f"{path}: could not be parsed")
    # MOL/MOL2 files commonly carry an empty (not absent) _Name header
    # line, so HasProp alone isn't enough to decide there's a real name.
    raw_name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
    name = raw_name.strip() or path.stem
    mset = MoleculeSet()
    mset.add(Molecule(mol=mol, name=name, source=str(path)))
    return mset


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------


def write_table(
    mset: MoleculeSet,
    path: str | Path,
    fmt: str | None = None,
    *,
    include_smiles: bool = True,
) -> None:
    """Write descriptors + tags + metadata for every molecule to a table.

    Columns: ``id``, ``name``, ``smiles`` (optional), then every key
    seen across all molecules' ``descriptors``, ``tags``, and
    ``metadata`` dicts (missing values left blank).

    ``fmt`` is one of ``"csv"``, ``"tsv"``, ``"parquet"``; inferred
    from the file extension if omitted.
    """
    path = Path(path)
    detected = _detect_format(path, fmt)
    rows, fieldnames = _rows_for_export(mset, include_smiles=include_smiles)

    if detected == "csv":
        _write_delimited(path, rows, fieldnames, delimiter=",")
    elif detected == "tsv":
        _write_delimited(path, rows, fieldnames, delimiter="\t")
    elif detected == "parquet":
        _write_parquet(path, rows, fieldnames)
    else:
        raise ChemExplorerIOError(
            f"Unsupported output table format '{detected}'. Use csv/tsv/parquet."
        )


def _rows_for_export(
    mset: MoleculeSet, *, include_smiles: bool
) -> tuple[list[dict[str, Any]], list[str]]:
    descriptor_keys: list[str] = []
    tag_keys: list[str] = []
    metadata_keys: list[str] = []
    seen_descriptor, seen_tag, seen_meta = set(), set(), set()

    for m in mset:
        for k in m.descriptors:
            if k not in seen_descriptor:
                seen_descriptor.add(k)
                descriptor_keys.append(k)
        for k in m.tags:
            if k not in seen_tag:
                seen_tag.add(k)
                tag_keys.append(k)
        for k in m.metadata:
            if k not in seen_meta:
                seen_meta.add(k)
                metadata_keys.append(k)

    fieldnames = ["id", "name"] + (["smiles"] if include_smiles else [])
    fieldnames += descriptor_keys + tag_keys + metadata_keys

    rows = []
    for m in mset:
        row: dict[str, Any] = {"id": m.id, "name": m.name or ""}
        if include_smiles:
            row["smiles"] = m.smiles
        row.update(m.descriptors)
        row.update(m.tags)
        row.update(m.metadata)
        rows.append(row)
    return rows, fieldnames


def _write_delimited(
    path: Path, rows: list[dict[str, Any]], fieldnames: list[str], *, delimiter: str
) -> None:
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


def _write_parquet(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise ChemExplorerIOError(
            "Writing parquet requires the optional 'pyarrow' dependency "
            "(pip install pyarrow)."
        ) from exc
    columns = {name: [row.get(name) for row in rows] for name in fieldnames}
    table = pa.table(columns)
    pq.write_table(table, str(path))


def write_smiles(mset: MoleculeSet, path: str | Path) -> None:
    """Write a .smi file: one 'SMILES name' line per molecule."""
    path = Path(path)
    with path.open("w") as fh:
        for m in mset:
            label = m.name or m.id
            fh.write(f"{m.smiles} {label}\n")


def write_sdf(mset: MoleculeSet, path: str | Path) -> None:
    """Write an SDF file, embedding descriptors/tags/metadata as SD properties."""
    path = Path(path)
    writer = Chem.SDWriter(str(path))
    try:
        for m in mset:
            mol = Chem.Mol(m.mol)
            mol.SetProp("_Name", m.name or m.id)
            mol.SetProp("_chemexplorer_id", m.id)
            for key, value in m.descriptors.items():
                mol.SetProp(f"{_DESCRIPTOR_PREFIX}{key}", str(value))
            for key, value in m.tags.items():
                mol.SetProp(f"{_TAG_PREFIX}{key}", str(value))
            for key, value in m.fingerprints.items():
                mol.SetProp(f"{_FINGERPRINT_PREFIX}{key}", value.ToBitString())
            for key, value in m.metadata.items():
                mol.SetProp(str(key), str(value))
            writer.write(mol)
    finally:
        writer.close()
