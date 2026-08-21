"""ChemExplorer CLI (`chem`).

Implements every command from the spec: import/export/status,
descriptor, fingerprint, filter, tag, cluster, embed, plot, draw
(single/grid/representatives), view, and replay. Each subcommand is a
thin wrapper around its backing module
(chemexplorer.{core,descriptors,fingerprints,search,recognition,
clustering,space,viz,workflow}) — this file wires CLI options to
those modules' functions and persists project state via
chemexplorer.core.project.Project.
"""

from __future__ import annotations

import shutil
import sys
from collections import Counter
from pathlib import Path

import click
from rdkit import Chem

from chemexplorer.core.io import ChemExplorerIOError, read_molecules, read_molecules_from_paths, write_table, write_smiles
from chemexplorer.core.molecule import MoleculeSet
from chemexplorer.core.project import NoActiveProject, Project
from chemexplorer.descriptors import (
    CORE_DESCRIPTORS,
    DESCRIPTOR_ALIASES,
    UnknownDescriptorError,
    annotate as annotate_descriptors,
    available_descriptors,
)
from chemexplorer.fingerprints import (
    FINGERPRINT_TYPES,
    UnknownFingerprintTypeError,
    annotate as annotate_fingerprints,
)
from chemexplorer.search import FilterExpressionError, build_predicate
from chemexplorer.recognition import annotate as annotate_recognition
from chemexplorer.clustering import CLUSTER_METHODS, ClusteringError, cluster_butina, cluster_hdbscan, cluster_hierarchical
from chemexplorer.space import EMBED_METHODS, EmbeddingError, embed_pca, embed_tsne, embed_umap, save_embedding_csv
from chemexplorer.space import (
    LABEL_CHOICES,
    REPRESENTATIVE_STYLE_CHOICES,
    PlottingError,
    plot_annotated_space,
    save_plot_data_csv,
)
from chemexplorer.viz import (
    LEGEND_CHOICES,
    VIEWERS,
    DrawingError,
    ViewerError,
    build_legends,
    draw_grid,
    draw_representatives,
    draw_single,
    find_molecule,
    launch_viewer,
    launch_viewer_on_file,
)
from chemexplorer.workflow import ReplayError, build_steps, replay as replay_pipeline
from chemexplorer.standardize import STANDARDIZE_STEPS, StandardizationError, standardize_mset
from chemexplorer.diversity import (
    DIVERSITY_METHODS,
    DiversitySelectionError,
    annotate_picks,
    pick_maxmin,
    pick_sphere_exclusion,
)
from chemexplorer.scaffold import (
    ScaffoldError,
    annotate as annotate_scaffolds,
    unique_scaffolds,
)
from chemexplorer.report import ReportError, crosstab, write_crosstab_csv


def _echo_error(message: str) -> None:
    click.secho(f"Error: {message}", fg="red", err=True)


def _add_selection_options(f):
    """Shared click options for non-destructively narrowing which
    molecules a rendering/export command acts on — the same predicate
    vocabulary as 'chem filter' (--name/--smiles/--smarts/--descriptor/
    --tag/--metadata/--similar-to), applied in-memory without saving
    anything back to the project. Lets you try several selections
    (e.g. render one file per --tag value) without 'chem filter'
    permanently replacing the project and needing a re-import to try
    the next one.
    """
    options = [
        click.option("--name", "select_name", default=None,
                     help="Only include molecules whose name contains this (case-insensitive)."),
        click.option("--smiles", "select_smiles", default=None,
                     help="Only include the molecule with this exact SMILES."),
        click.option("--smarts", "select_smarts", multiple=True,
                     help="Only include molecules matching this SMARTS (repeatable; AND'ed)."),
        click.option("--exclude-smarts", "select_exclude_smarts", multiple=True,
                     help="Exclude molecules matching this SMARTS (repeatable; e.g. a structural alert)."),
        click.option("--exclude-id", "select_exclude_ids", multiple=True,
                     help="Exclude this exact molecule ID (repeatable)."),
        click.option("--descriptor", "select_descriptor", multiple=True,
                     help="Only include molecules matching this descriptor condition, "
                          "e.g. 'MW<500' (repeatable; AND'ed)."),
        click.option("--tag", "select_tag", multiple=True,
                     help="Only include molecules matching this tag condition, e.g. 'chirality=L' "
                          "or 'side_chain_topology!=bridged' (repeatable; AND'ed)."),
        click.option("--metadata", "select_metadata", multiple=True,
                     help="Only include molecules matching this metadata condition (repeatable; AND'ed)."),
        click.option("--similar-to", "select_similar_to", default=None,
                     help="Only include molecules similar to this query SMILES (needs --fp-key)."),
        click.option("--fp-key", "select_fp_key", default=None,
                     help="Fingerprint key to compare against for --similar-to."),
        click.option("--threshold", "select_threshold", default=0.7, show_default=True,
                     help="Similarity cutoff for --similar-to."),
        click.option("--metric", "select_metric", default="tanimoto", show_default=True,
                     type=click.Choice(["tanimoto", "dice"]), help="Similarity metric for --similar-to."),
    ]
    for option in reversed(options):
        f = option(f)
    return f


def _apply_selection(mset: MoleculeSet, *, extra_ids: list[str] | None = None, **kwargs) -> MoleculeSet:
    """Narrow ``mset`` by whichever ``select_*`` options
    (:func:`_add_selection_options`) were actually given, without
    saving anything back to the project. ``extra_ids`` folds in a
    command's own ID-list option (e.g. draw grid's ``--ids``) as an
    OR'd whitelist alongside the other AND'ed conditions. Returns
    ``mset`` unchanged if nothing was specified.
    """
    name = kwargs.get("select_name")
    smiles = kwargs.get("select_smiles")
    smarts_patterns = kwargs.get("select_smarts") or ()
    exclude_smarts_patterns = kwargs.get("select_exclude_smarts") or ()
    exclude_ids = kwargs.get("select_exclude_ids") or ()
    descriptor_exprs = kwargs.get("select_descriptor") or ()
    tag_exprs = kwargs.get("select_tag") or ()
    metadata_exprs = kwargs.get("select_metadata") or ()
    similar_to = kwargs.get("select_similar_to")
    fp_key = kwargs.get("select_fp_key")
    threshold = kwargs.get("select_threshold", 0.7)
    metric = kwargs.get("select_metric", "tanimoto")

    has_any = any([
        name, smiles, smarts_patterns, exclude_smarts_patterns, exclude_ids,
        descriptor_exprs, tag_exprs, metadata_exprs, similar_to, fp_key, extra_ids,
    ])
    if not has_any:
        return mset

    predicate = build_predicate(
        ids=list(extra_ids) if extra_ids else None,
        exclude_ids=list(exclude_ids) or None,
        name=name, smiles=smiles,
        smarts_patterns=list(smarts_patterns) or None,
        exclude_smarts_patterns=list(exclude_smarts_patterns) or None,
        descriptor_exprs=list(descriptor_exprs) or None,
        tag_exprs=list(tag_exprs) or None,
        metadata_exprs=list(metadata_exprs) or None,
        similar_to=similar_to, fp_key=fp_key, threshold=threshold, metric=metric,
    )
    return mset.filter(predicate)


@click.group()
@click.version_option(package_name="chemexplorer")
def chem() -> None:
    """ChemExplorer — CLI chemoinformatics workbench for non-natural
    amino acids and peptide building blocks."""


# ---------------------------------------------------------------------------
# Working commands: import / export / status
# ---------------------------------------------------------------------------


@chem.command("import")
@click.argument("input_paths", nargs=-1, required=True,
                 type=click.Path(exists=True, path_type=Path))
@click.option("--format", "fmt", default=None,
              help="Input format override (smiles/csv/tsv/mol/mol2/sdf). For a directory "
                   "input path, also restricts the scan to that extension, e.g. "
                   "--format mol2 to read only .mol2 files from a directory.")
@click.option("--smiles-column", default="smiles", show_default=True, help="SMILES column name (CSV/TSV).")
@click.option("--name-column", default="name", show_default=True, help="Name column (CSV/TSV).")
@click.option("--id-column", default=None, help="Column to use as molecule ID (CSV/TSV).")
@click.option("--recursive", is_flag=True,
              help="When an input path is a directory, scan subdirectories too.")
@click.option("--append/--replace", default=False, show_default=True,
              help="Append to the existing project, or replace it.")
def import_cmd(input_paths: tuple[Path, ...], fmt: str | None, smiles_column: str,
               name_column: str, id_column: str | None, recursive: bool, append: bool) -> None:
    """Import molecules from one or more INPUT_PATHS into the current project.

    Each path can be a file or a directory. A directory is expanded to
    every file inside matching a recognized structure extension
    (SMILES/CSV/TSV/MOL/MOL2/SDF; narrow it with --format) — this is
    how to import a "one molecule per file" dataset, e.g. a folder of
    separate .mol2 files, since MOL/MOL2 hold exactly one molecule
    each and have no multi-record format the way SDF does.
    """
    project = Project()
    try:
        new_set = read_molecules_from_paths(
            list(input_paths),
            fmt=fmt,
            smiles_column=smiles_column,
            name_column=name_column,
            id_column=id_column,
            recursive=recursive,
        )
    except ChemExplorerIOError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    if append and project.exists():
        mset = project.load()
        for m in new_set:
            if m.id in mset:
                continue
            mset.add(m)
    else:
        mset = new_set

    project.save(mset)
    project.log_command("import", {
        "input_files": [str(p) for p in input_paths], "format": fmt, "append": append,
        "smiles_column": smiles_column, "name_column": name_column, "id_column": id_column,
        "recursive": recursive,
    })
    sources = ", ".join(str(p) for p in input_paths)
    click.echo(f"Imported {len(new_set)} molecule(s) from {sources}. "
               f"Project now has {len(mset)} molecule(s).")


@chem.command("export")
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--format", "fmt", default=None,
              help="Output format override (csv/tsv/parquet/smi/sdf); inferred from extension if omitted.")
@_add_selection_options
def export_cmd(output_file: Path, fmt: str | None, **selection) -> None:
    """Export the current project's molecules + data to OUTPUT_FILE.

    Without any selection options, exports the whole project (as
    always). With them (e.g. --tag "chirality=L"), exports only the
    matching subset — without touching the project itself, so you can
    export a different selection next time without re-importing.
    """
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        mset = _apply_selection(mset, **selection)
    except FilterExpressionError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    detected = (fmt or output_file.suffix.lstrip(".")).lower()
    try:
        if detected == "smi" or detected == "smiles":
            write_smiles(mset, output_file)
        elif detected in ("csv", "tsv", "parquet"):
            write_table(mset, output_file, fmt=detected)
        elif detected == "sdf":
            from chemexplorer.core.io import write_sdf
            write_sdf(mset, output_file)
        else:
            _echo_error(f"Unsupported export format '{detected}'.")
            raise SystemExit(1)
    except ChemExplorerIOError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.log_command("export", {"output_file": str(output_file), "format": detected, **selection})
    click.echo(f"Exported {len(mset)} molecule(s) to {output_file}.")


@chem.command("status")
def status_cmd() -> None:
    """Show a summary of the current project."""
    project = Project()
    if not project.exists():
        click.echo("No active project. Run 'chem import <file>' to start one.")
        return
    mset = project.load()
    click.echo(f"Project: {project.dir}")
    click.echo(f"Molecules: {len(mset)}")
    log = project.log()
    click.echo(f"Commands run: {len(log)}")
    for entry in log[-5:]:
        click.echo(f"  - [{entry['timestamp']}] {entry['command']} {entry['params']}")


@chem.command("standardize")
@click.option("--no-desalt", is_flag=True, help="Skip keeping only the largest fragment.")
@click.option("--no-normalize", is_flag=True, help="Skip functional-group/charge normalization.")
@click.option("--no-reionize", is_flag=True, help="Skip reionization (strongest acid keeps the charge).")
@click.option("--no-uncharge", is_flag=True, help="Skip neutralizing removable charges.")
@click.option("--tautomer", is_flag=True,
              help="Also canonicalize to a single tautomer (off by default: slower, and "
                   "'the' canonical tautomer is a judgment call).")
def standardize_cmd(no_desalt: bool, no_normalize: bool, no_reionize: bool,
                     no_uncharge: bool, tautomer: bool) -> None:
    """Standardize every molecule in the current project (desalt,
    normalize, reionize, uncharge; tautomer canonicalization is
    opt-in via --tautomer). Run this before 'chem descriptor'/'chem
    fingerprint' so similarity comparisons aren't thrown off by
    salts, counter-ions, or inconsistent charge states.
    """
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        n_changed = standardize_mset(
            mset,
            desalt=not no_desalt, normalize=not no_normalize,
            reionize=not no_reionize, uncharge=not no_uncharge,
            canonical_tautomer=tautomer,
        )
    except StandardizationError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("standardize", {
        "no_desalt": no_desalt, "no_normalize": no_normalize, "no_reionize": no_reionize,
        "no_uncharge": no_uncharge, "tautomer": tautomer,
    })
    click.echo(f"Standardized {len(mset)} molecule(s); {n_changed} structure(s) changed.")


@chem.command("descriptor")
@click.option("--only", default=None,
              help="Comma-separated descriptor names to compute (default: all ~200 RDKit descriptors).")
@click.option("--core", "use_core", is_flag=True,
              help=f"Compute only the curated core set ({len(CORE_DESCRIPTORS)} descriptors from spec section 4).")
@click.option("--list", "list_only", is_flag=True, help="List available descriptor names and exit.")
@click.option("--no-overwrite", is_flag=True,
              help="Skip descriptors a molecule already has instead of recomputing them.")
def descriptor_cmd(only: str | None, use_core: bool, list_only: bool, no_overwrite: bool) -> None:
    """Compute RDKit descriptors for every molecule in the current project."""
    if list_only:
        for name in available_descriptors():
            click.echo(name)
        click.echo("")
        click.echo("Aliases (usable anywhere a descriptor name is accepted):")
        for alias, real in DESCRIPTOR_ALIASES.items():
            click.echo(f"  {alias} -> {real}")
        return

    if only and use_core:
        _echo_error("Use either --only or --core, not both.")
        raise SystemExit(2)

    names: list[str] | None
    if use_core:
        names = CORE_DESCRIPTORS
    elif only:
        names = [n.strip() for n in only.split(",") if n.strip()]
    else:
        names = None

    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        annotate_descriptors(mset, names=names, overwrite=not no_overwrite)
    except UnknownDescriptorError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("descriptor", {"only": only, "core": use_core, "no_overwrite": no_overwrite})
    computed_count = len(names) if names else len(available_descriptors())
    click.echo(f"Computed {computed_count} descriptor(s) for {len(mset)} molecule(s).")


@chem.command("fingerprint")
@click.option("--type", "fp_type", default="morgan", show_default=True,
              type=click.Choice(FINGERPRINT_TYPES, case_sensitive=False),
              help="Fingerprint type.")
@click.option("--radius", default=2, show_default=True, help="Radius (Morgan only).")
@click.option("--bits", "n_bits", default=2048, show_default=True,
              help="Bit vector size (ignored for MACCS, which is always 167 bits).")
@click.option("--key", default=None,
              help="Storage key override (default: auto, e.g. 'Morgan_r2_2048').")
def fingerprint_cmd(fp_type: str, radius: int, n_bits: int, key: str | None) -> None:
    """Compute a fingerprint for every molecule in the current project."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        storage_key = annotate_fingerprints(
            mset, fp_type, radius=radius, n_bits=n_bits, key=key
        )
    except UnknownFingerprintTypeError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("fingerprint", {
        "type": fp_type, "radius": radius, "n_bits": n_bits, "key": storage_key,
    })
    click.echo(f"Computed '{storage_key}' fingerprint for {len(mset)} molecule(s).")


@chem.command("filter")
@click.option("--id", "ids", multiple=True, help="Match by exact molecule ID (repeatable; OR'd together).")
@click.option("--exclude-id", "exclude_ids", multiple=True,
              help="Exclude this exact molecule ID (repeatable; blacklist counterpart of --id).")
@click.option("--name", default=None, help="Substring match against molecule name (case-insensitive).")
@click.option("--smiles", default=None, help="Exact structure match (canonical SMILES equality).")
@click.option("--smarts", "smarts_patterns", multiple=True, help="Substructure match (repeatable; AND'ed).")
@click.option("--exclude-smarts", "exclude_smarts_patterns", multiple=True,
              help="Exclude molecules matching this SMARTS (repeatable; e.g. a structural alert). "
                   "Blacklist counterpart of --smarts.")
@click.option("--descriptor", "descriptor_exprs", multiple=True,
              help="Descriptor condition, e.g. --descriptor 'MW<500' (repeatable; AND'ed). "
                   "Run 'chem descriptor' first.")
@click.option("--tag", "tag_exprs", multiple=True,
              help="Tag condition, e.g. --tag 'chirality=L' or --tag 'side_chain_topology!=bridged' "
                   "(repeatable; AND'ed).")
@click.option("--metadata", "metadata_exprs", multiple=True,
              help="Metadata condition, e.g. --metadata 'source=lib.csv' or --metadata 'source!=lib.csv' "
                   "(repeatable; AND'ed).")
@click.option("--similar-to", default=None, help="Query SMILES for similarity search.")
@click.option("--fp-key", default=None, help="Fingerprint key to compare against (see 'chem status'). "
                                              "Required with --similar-to.")
@click.option("--threshold", default=0.7, show_default=True, help="Similarity cutoff (>=).")
@click.option("--metric", default="tanimoto", show_default=True,
              type=click.Choice(["tanimoto", "dice"]), help="Similarity metric.")
@click.option("--dry-run", is_flag=True, help="Show the match count without modifying the project.")
def filter_cmd(ids, exclude_ids, name, smiles, smarts_patterns, exclude_smarts_patterns,
                descriptor_exprs, tag_exprs, metadata_exprs, similar_to, fp_key, threshold,
                metric, dry_run) -> None:
    """Filter the current project down to molecules matching all given criteria."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        predicate = build_predicate(
            ids=list(ids) or None,
            exclude_ids=list(exclude_ids) or None,
            name=name,
            smiles=smiles,
            smarts_patterns=list(smarts_patterns) or None,
            exclude_smarts_patterns=list(exclude_smarts_patterns) or None,
            descriptor_exprs=list(descriptor_exprs) or None,
            tag_exprs=list(tag_exprs) or None,
            metadata_exprs=list(metadata_exprs) or None,
            similar_to=similar_to,
            fp_key=fp_key,
            threshold=threshold,
            metric=metric,
        )
        matched = mset.filter(predicate)
    except FilterExpressionError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    if dry_run:
        click.echo(f"{len(matched)}/{len(mset)} molecule(s) match (project not modified).")
        return

    project.save(matched)
    project.log_command("filter", {
        "ids": list(ids), "exclude_ids": list(exclude_ids), "name": name, "smiles": smiles,
        "smarts": list(smarts_patterns), "exclude_smarts": list(exclude_smarts_patterns),
        "descriptor": list(descriptor_exprs),
        "tag": list(tag_exprs), "metadata": list(metadata_exprs),
        "similar_to": similar_to, "fp_key": fp_key, "threshold": threshold, "metric": metric,
    })
    if len(matched) == 0:
        click.secho(
            f"Warning: filter matched 0 of {len(mset)} molecule(s); project is now empty.",
            fg="yellow", err=True,
        )
    click.echo(f"Filtered project from {len(mset)} to {len(matched)} molecule(s).")


@chem.command("tag")
@click.option("--no-overwrite", is_flag=True,
              help="Skip tags a molecule already has instead of recomputing them.")
def tag_cmd(no_overwrite: bool) -> None:
    """Run non-natural amino-acid recognition and tagging on the current project."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    annotate_recognition(mset, overwrite=not no_overwrite)
    project.save(mset)
    project.log_command("tag", {"no_overwrite": no_overwrite})

    backbone_counts = Counter(m.tags.get("backbone", "none") for m in mset)
    chirality_counts = Counter(m.tags.get("chirality", "undefined") for m in mset)
    click.echo(f"Tagged {len(mset)} molecule(s).")
    click.echo(f"  backbone:   {dict(backbone_counts)}")
    click.echo(f"  chirality:  {dict(chirality_counts)}")


@chem.command("scaffold")
@click.option("--generic", is_flag=True,
              help="Group by generic (skeleton-only, all-carbon/all-single-bond) scaffold "
                   "instead of the standard Bemis-Murcko scaffold.")
def scaffold_cmd(generic: bool) -> None:
    """Extract Bemis-Murcko scaffolds for every molecule in the current project."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        n_scaffolds = annotate_scaffolds(mset, use_generic=generic)
    except ScaffoldError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("scaffold", {"generic": generic})

    click.echo(f"Found {n_scaffolds} distinct scaffold(s) among {len(mset)} molecule(s).")
    click.echo("Top scaffolds:")
    for smiles, count, _ in unique_scaffolds(mset, use_generic=generic)[:5]:
        click.echo(f"  {count:>4}  {smiles or '(no ring system)'}")


@chem.command("report")
@click.option("--by", "dimensions", multiple=True, required=True,
              help="Tag/descriptor/metadata name to group by (repeatable for a cross-tab, "
                   "e.g. --by chirality --by backbone).")
@click.option("--output", "output_path", type=click.Path(path_type=Path), default=None,
              help="Also write the full table as CSV (one row per combination, plus a count column).")
@click.option("--top", "top_n", default=20, show_default=True,
              help="How many rows to print to the console (--output, if given, always has everything).")
def report_cmd(dimensions: tuple[str, ...], output_path: Path | None, top_n: int) -> None:
    """Cross-tabulate the current project by one or more tag/descriptor/
    metadata dimensions, e.g.
    'chem report --by chirality --by backbone --by alpha_substitution'.
    """
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        rows = crosstab(mset, list(dimensions))
    except ReportError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    header = " / ".join(dimensions)
    click.echo(f"{header}  (total {len(mset)} molecule(s), {len(rows)} distinct combination(s))")
    for values, count in rows[:top_n]:
        label = " / ".join(str(v) if v != "" else "(none)" for v in values)
        click.echo(f"  {count:>5}  {label}")
    if len(rows) > top_n:
        click.echo(f"  ... and {len(rows) - top_n} more combination(s); use --output for the full table.")

    if output_path is not None:
        write_crosstab_csv(output_path, list(dimensions), rows)

    project.log_command("report", {
        "dimensions": list(dimensions), "output": str(output_path) if output_path else None,
        "top_n": top_n,
    })
    if output_path is not None:
        click.echo(f"Wrote full table to {output_path}.")


@chem.command("cluster")
@click.option("--method", default="butina", show_default=True,
              type=click.Choice(CLUSTER_METHODS, case_sensitive=False), help="Clustering algorithm.")
@click.option("--fp-key", required=True, help="Fingerprint key to cluster on (see 'chem status' / SDF properties).")
@click.option("--cutoff", default=0.4, show_default=True,
              help="Distance threshold (Butina; also Hierarchical's cut, unless --n-clusters is given).")
@click.option("--n-clusters", default=None, type=int,
              help="Target cluster count (Hierarchical only; overrides --cutoff as the cut criterion).")
@click.option("--linkage", "linkage_method", default="average", show_default=True,
              type=click.Choice(["single", "complete", "average", "ward"]), help="Hierarchical linkage method.")
@click.option("--min-cluster-size", default=5, show_default=True, help="HDBSCAN minimum cluster size.")
@click.option("--metric", default="tanimoto", show_default=True,
              type=click.Choice(["tanimoto", "dice"]), help="Similarity metric.")
def cluster_cmd(method: str, fp_key: str, cutoff: float, n_clusters: int | None,
                 linkage_method: str, min_cluster_size: int, metric: str) -> None:
    """Cluster the current project on a previously computed fingerprint."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        if method == "butina":
            n_found = cluster_butina(mset, fp_key, cutoff=cutoff, metric=metric)
        elif method == "hierarchical":
            n_found = cluster_hierarchical(
                mset, fp_key,
                n_clusters=n_clusters,
                distance_threshold=None if n_clusters else cutoff,
                linkage_method=linkage_method,
                metric=metric,
            )
        elif method == "hdbscan":
            n_found = cluster_hdbscan(mset, fp_key, min_cluster_size=min_cluster_size, metric=metric)
        else:  # pragma: no cover - guarded by click.Choice
            raise SystemExit(2)
    except ClusteringError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("cluster", {
        "method": method, "fp_key": fp_key, "cutoff": cutoff, "n_clusters": n_clusters,
        "linkage": linkage_method, "min_cluster_size": min_cluster_size, "metric": metric,
    })
    n_noise = sum(1 for m in mset if m.tags.get("cluster_id") == "-1")
    noise_note = f" ({n_noise} noise point(s))" if n_noise else ""
    click.echo(f"Found {n_found} cluster(s) among {len(mset)} molecule(s) via {method}{noise_note}.")


@chem.command("diversity")
@click.option("--method", default="maxmin", show_default=True,
              type=click.Choice(DIVERSITY_METHODS, case_sensitive=False), help="Selection algorithm.")
@click.option("--fp-key", required=True, help="Fingerprint key to select on.")
@click.option("--n", "n_picks", default=None, type=int,
              help="Number of molecules to pick (required for --method maxmin).")
@click.option("--radius", default=None, type=float,
              help="Exclusion radius (required for --method sphere-exclusion).")
@click.option("--metric", default="tanimoto", show_default=True,
              type=click.Choice(["tanimoto", "dice"]), help="Similarity metric (sphere-exclusion only).")
@click.option("--seed", default=42, show_default=True, help="Random seed (maxmin only).")
def diversity_cmd(method: str, fp_key: str, n_picks: int | None, radius: float | None,
                   metric: str, seed: int) -> None:
    """Pick a diverse subset of the current project on a previously
    computed fingerprint (MaxMin or sphere exclusion), tagging each
    molecule with diversity_selected=true/false.
    """
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        if method == "maxmin":
            if n_picks is None:
                _echo_error("--n is required for --method maxmin.")
                raise SystemExit(2)
            picks = pick_maxmin(mset, fp_key, n_picks, seed=seed)
        else:
            if radius is None:
                _echo_error("--radius is required for --method sphere-exclusion.")
                raise SystemExit(2)
            picks = pick_sphere_exclusion(mset, fp_key, radius, metric=metric)
        annotate_picks(mset, picks, method=method)
    except DiversitySelectionError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("diversity", {
        "method": method, "fp_key": fp_key, "n_picks": n_picks, "radius": radius,
        "metric": metric, "seed": seed,
    })
    click.echo(f"Selected {len(picks)} diverse molecule(s) out of {len(mset)} via {method}.")


@chem.command("embed")
@click.option("--method", default="pca", show_default=True,
              type=click.Choice(EMBED_METHODS, case_sensitive=False), help="Embedding algorithm.")
@click.option("--fp-key", default=None, help="Fingerprint key as the feature source (exclusive with --descriptors).")
@click.option("--descriptors", "descriptor_names", default=None,
              help="Comma-separated descriptor names as the feature source (exclusive with --fp-key).")
@click.option("--perplexity", default=30.0, show_default=True, help="t-SNE perplexity (capped automatically for small sets).")
@click.option("--n-neighbors", default=15, show_default=True, help="UMAP n_neighbors (capped automatically for small sets).")
@click.option("--min-dist", default=0.1, show_default=True, help="UMAP min_dist.")
@click.option("--random-state", default=42, show_default=True, help="Random seed for reproducibility.")
@click.option("--output", "output_path", type=click.Path(path_type=Path), default=None,
              help="Also write the standalone 'ID,X,Y' CSV (spec section 13) to this path.")
def embed_cmd(method: str, fp_key: str | None, descriptor_names: str | None, perplexity: float,
              n_neighbors: int, min_dist: float, random_state: int, output_path: Path | None) -> None:
    """Project the current project into 2D chemical space (PCA/t-SNE/UMAP)."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    names = [n.strip() for n in descriptor_names.split(",")] if descriptor_names else None

    try:
        if method == "pca":
            embed_pca(mset, fp_key=fp_key, descriptor_names=names, random_state=random_state)
        elif method == "tsne":
            embed_tsne(mset, fp_key=fp_key, descriptor_names=names,
                       perplexity=perplexity, random_state=random_state)
        elif method == "umap":
            embed_umap(mset, fp_key=fp_key, descriptor_names=names,
                       n_neighbors=n_neighbors, min_dist=min_dist, random_state=random_state)
        else:  # pragma: no cover - guarded by click.Choice
            raise SystemExit(2)

        if output_path is not None:
            save_embedding_csv(mset, output_path)
    except EmbeddingError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.save(mset)
    project.log_command("embed", {
        "method": method, "fp_key": fp_key, "descriptors": descriptor_names,
        "perplexity": perplexity, "n_neighbors": n_neighbors, "min_dist": min_dist,
        "random_state": random_state, "output": str(output_path) if output_path else None,
    })
    suffix = f" (also wrote {output_path})" if output_path else ""
    click.echo(f"Embedded {len(mset)} molecule(s) via {method}{suffix}.")


@chem.command("plot")
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--label", default="none", show_default=True,
              type=click.Choice(LABEL_CHOICES, case_sensitive=False),
              help="Text label to draw next to each point.")
@click.option("--no-representatives", is_flag=True,
              help="Skip overlaying representative-structure images (see 'chem cluster').")
@click.option("--representative-style", default="overlay", show_default=True,
              type=click.Choice(REPRESENTATIVE_STYLE_CHOICES, case_sensitive=False),
              help="'overlay' centers each structure on its point; 'leader' pushes structures "
                   "out around the plot's edge with a line back to the point, to reduce clutter.")
@click.option("--image-size", default=120, show_default=True, help="Representative structure image size (px, square).")
@click.option("--width", default=10.0, show_default=True, help="Figure width (inches).")
@click.option("--height", default=8.0, show_default=True, help="Figure height (inches).")
@click.option("--dpi", default=150, show_default=True, help="Figure resolution.")
@click.option("--title", default=None, help="Plot title.")
@click.option("--data-output", "data_output", type=click.Path(path_type=Path), default=None,
              help="Also write the plot's raw data (id, name, x, y, cluster_id, "
                   "cluster_representative) as CSV, to restyle/replot elsewhere.")
@_add_selection_options
def plot_cmd(output_file: Path, label: str, no_representatives: bool, representative_style: str,
             image_size: int, width: float, height: float, dpi: int, title: str | None,
             data_output: Path | None, **selection) -> None:
    """Render the annotated chemical space plot (spec section 14) to
    OUTPUT_FILE (.svg/.png/.pdf). Requires 'chem embed' to have been
    run first; uses 'chem cluster' results (coloring + representative
    structure overlay) if present.

    Without any selection option, plots every molecule in the
    project. With one (e.g. --tag "chirality=L"), plots only the
    matching subset — using their existing embed coordinates, without
    touching the project — so you can compare different selections
    without re-running 'chem embed'.
    """
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        mset = _apply_selection(mset, **selection)
    except FilterExpressionError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        plot_annotated_space(
            mset, output_file,
            label=label,
            show_representatives=not no_representatives,
            representative_style=representative_style,
            representative_image_px=image_size,
            figsize=(width, height),
            dpi=dpi,
            title=title,
        )
        if data_output is not None:
            save_plot_data_csv(mset, data_output)
    except PlottingError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.log_command("plot", {
        "output_file": str(output_file), "label": label,
        "show_representatives": not no_representatives, "representative_style": representative_style,
        "image_size": image_size, "width": width, "height": height, "dpi": dpi, "title": title,
        "data_output": str(data_output) if data_output else None, **selection,
    })
    suffix = f" (data: {data_output})" if data_output else ""
    click.echo(f"Wrote annotated chemical space plot to {output_file}{suffix}.")


@chem.group("draw")
def draw_group() -> None:
    """Render 2D structures: single molecule, grid, or cluster representatives."""


@draw_group.command("single")
@click.argument("molecule_ref")
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--size", default=400, show_default=True, help="Image size in pixels (square).")
def draw_single_cmd(molecule_ref: str, output_file: Path, size: int) -> None:
    """Render one molecule (by ID, exact name, or unique name substring)
    from the current project to OUTPUT_FILE (.svg/.png/.pdf)."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        molecule = find_molecule(mset, molecule_ref)
        draw_single(molecule.mol, output_file, size=(size, size))
    except DrawingError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.log_command("draw single", {"ref": molecule_ref, "output_file": str(output_file), "size": size})
    click.echo(f"Wrote {molecule.name or molecule.id} to {output_file}.")


@draw_group.command("grid")
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--ids", default=None, help="Comma-separated molecule IDs to include (default: whole project).")
@click.option("--legend", default="name", show_default=True,
              type=click.Choice(LEGEND_CHOICES, case_sensitive=False), help="Per-cell label.")
@click.option("--cols", default=4, show_default=True, help="Molecules per row.")
@click.option("--cell-size", default=200, show_default=True, help="Per-molecule cell size in pixels (square).")
@click.option("--max", "max_mols", default=100, show_default=True,
              help="Safety cap on how many molecules to draw at once.")
@_add_selection_options
def draw_grid_cmd(output_file: Path, ids: str | None, legend: str, cols: int,
                   cell_size: int, max_mols: int, **selection) -> None:
    """Render a grid of molecules from the current project to OUTPUT_FILE
    (.svg/.png/.pdf).

    Without --ids or any selection option, draws the whole project.
    --ids takes an explicit comma-separated ID list; the selection
    options (--tag/--descriptor/--smarts/...) use the same predicate
    vocabulary as 'chem filter', applied in-memory without touching
    the project — so you can draw a different selection next time
    without re-importing. Both can be combined (AND'ed).
    """
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    id_list = None
    if ids:
        id_list = [i.strip() for i in ids.split(",")]
        missing = set(id_list) - {m.id for m in mset}
        if missing:
            _echo_error(f"ID(s) not found in project: {sorted(missing)}")
            raise SystemExit(1)

    try:
        molecules = list(_apply_selection(mset, extra_ids=id_list, **selection))
    except FilterExpressionError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    if not molecules:
        _echo_error("No molecules matched the given selection.")
        raise SystemExit(1)

    if len(molecules) > max_mols:
        _echo_error(
            f"{len(molecules)} molecules would be drawn, above --max {max_mols}. "
            f"Narrow the selection, or raise --max."
        )
        raise SystemExit(1)

    try:
        legends = build_legends(molecules, legend)
        draw_grid(
            [m.mol for m in molecules], output_file,
            legends=legends, mols_per_row=cols, cell_size=(cell_size, cell_size),
        )
    except DrawingError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.log_command("draw grid", {
        "ids": ids, "legend": legend, "cols": cols, "cell_size": cell_size,
        "max_mols": max_mols, "output_file": str(output_file), **selection,
    })
    click.echo(f"Wrote a {len(molecules)}-molecule grid to {output_file}.")


@draw_group.command("representatives")
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--legend", default="cluster_id", show_default=True,
              type=click.Choice(LEGEND_CHOICES, case_sensitive=False), help="Per-cell label.")
@click.option("--cols", default=4, show_default=True, help="Molecules per row.")
@click.option("--cell-size", default=200, show_default=True, help="Per-molecule cell size in pixels (square).")
def draw_representatives_cmd(output_file: Path, legend: str, cols: int, cell_size: int) -> None:
    """Render a grid of each cluster's representative structure (see
    'chem cluster') to OUTPUT_FILE (.svg/.png/.pdf)."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        draw_representatives(
            mset, output_file, legend=legend, mols_per_row=cols, cell_size=(cell_size, cell_size)
        )
    except DrawingError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    n_reps = sum(1 for m in mset if m.tags.get("cluster_representative") == "true")
    project.log_command("draw representatives", {
        "legend": legend, "cols": cols, "cell_size": cell_size, "output_file": str(output_file),
    })
    click.echo(f"Wrote {n_reps} representative structure(s) to {output_file}.")


@draw_group.command("scaffolds")
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--generic", is_flag=True,
              help="Draw generic (skeleton-only) scaffolds instead of standard Bemis-Murcko scaffolds "
                   "(must match whatever 'chem scaffold' was run with).")
@click.option("--top", "top_n", default=20, show_default=True,
              help="How many of the most common scaffolds to draw.")
@click.option("--cols", default=4, show_default=True, help="Scaffolds per row.")
@click.option("--cell-size", default=200, show_default=True, help="Per-scaffold cell size in pixels (square).")
def draw_scaffolds_cmd(output_file: Path, generic: bool, top_n: int, cols: int, cell_size: int) -> None:
    """Render a grid of the most common Murcko scaffolds (see 'chem
    scaffold') to OUTPUT_FILE (.svg/.png/.pdf), each labeled with its
    member count."""
    project = Project()
    try:
        mset = project.load()
    except NoActiveProject as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    try:
        groups = unique_scaffolds(mset, use_generic=generic)
    except ScaffoldError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    top = groups[:top_n]
    if not top:
        _echo_error("No scaffolds to draw.")
        raise SystemExit(1)

    mols = [Chem.MolFromSmiles(smiles) for smiles, _, _ in top]
    legends = [f"n={count}" for _, count, _ in top]

    try:
        draw_grid(mols, output_file, legends=legends, mols_per_row=cols, cell_size=(cell_size, cell_size))
    except DrawingError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    project.log_command("draw scaffolds", {
        "generic": generic, "top_n": top_n, "cols": cols, "cell_size": cell_size,
        "output_file": str(output_file),
    })
    click.echo(f"Wrote {len(top)} scaffold(s) to {output_file}.")


@chem.command("view")
@click.argument("ref")
@click.option("--viewer", default="vmd", show_default=True,
              type=click.Choice(VIEWERS, case_sensitive=False), help="External 3D viewer to launch.")
@click.option("--no-optimize", is_flag=True,
              help="Skip MMFF94 optimization after 3D embedding (project molecules only).")
def view_cmd(ref: str, viewer: str, no_optimize: bool) -> None:
    """Launch an external 3D viewer (VMD/PyMOL/ChimeraX/Avogadro) on a structure.

    REF is either an existing file path — used as-is, matching the
    spec's own example ('chem view molecule.sdf --viewer vmd') — or a
    molecule ID/name from the current project, in which case 3D
    coordinates are generated automatically if the molecule doesn't
    already have them.

    None of these viewers ship with ChemExplorer; they must already
    be installed and on PATH.
    """
    ref_path = Path(ref)
    try:
        if ref_path.exists():
            launch_viewer_on_file(ref_path, viewer=viewer)
            click.echo(f"Launched {viewer} on {ref_path}.")
            return

        project = Project()
        try:
            mset = project.load()
        except NoActiveProject as exc:
            _echo_error(f"'{ref}' is not an existing file, and {exc}")
            raise SystemExit(1)

        molecule = find_molecule(mset, ref)
        tmp_path = launch_viewer(
            molecule.mol, viewer=viewer, name=molecule.name or molecule.id,
            optimize=not no_optimize,
        )
    except (ViewerError, DrawingError) as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    click.echo(f"Launched {viewer} on {molecule.name or molecule.id} ({tmp_path}).")


@chem.command("replay")
@click.option("--into", "into_dir", type=click.Path(path_type=Path), default=None,
              help="Directory to replay into as a fresh project (default: this project, in place).")
@click.option("--dry-run", is_flag=True, help="Print the commands that would run without executing them.")
@click.option("--continue-on-error", is_flag=True, help="Keep going after a step fails instead of stopping.")
def replay_cmd(into_dir: Path | None, dry_run: bool, continue_on_error: bool) -> None:
    """Re-run every command recorded in .chemexplorer/log.json, in
    order, reproducing the analysis pipeline from scratch (spec
    section 15). 'chem view' is never logged (interactive, not
    reproducible) so it's never replayed.
    """
    project = Project()
    log_entries = project.log()
    if not log_entries:
        _echo_error("No commands recorded for this project yet.")
        raise SystemExit(1)

    try:
        steps = build_steps(log_entries)
    except ReplayError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    if dry_run:
        click.echo(f"Would replay {len(steps)} step(s):")
        for i, step in enumerate(steps, 1):
            click.echo(f"  {i}. chem {' '.join(step.argv)}")
        return

    target_dir = into_dir if into_dir is not None else project.root
    if into_dir is not None:
        into_dir.mkdir(parents=True, exist_ok=True)
        fresh_project_dir = into_dir / ".chemexplorer"
        if fresh_project_dir.exists():
            shutil.rmtree(fresh_project_dir)

    click.echo(f"Replaying {len(steps)} step(s) into {target_dir}...")
    try:
        results = replay_pipeline(log_entries, cwd=target_dir, stop_on_error=not continue_on_error)
    except ReplayError as exc:
        _echo_error(str(exc))
        raise SystemExit(1)

    for r in results:
        status = "ok" if r["returncode"] == 0 else f"FAILED (exit {r['returncode']})"
        click.echo(f"  [{status}] chem {' '.join(r['argv'])}")
        if r["returncode"] != 0 and r["stderr"]:
            click.echo(f"      {r['stderr'].strip().splitlines()[-1]}")

    n_ok = sum(1 for r in results if r["returncode"] == 0)
    n_fail = len(results) - n_ok
    click.echo(f"Replay finished: {n_ok} succeeded, {n_fail} failed.")
    if n_fail:
        raise SystemExit(1)


def main() -> None:
    chem()


if __name__ == "__main__":
    main()
