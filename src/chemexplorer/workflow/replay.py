"""Workflow reproducibility (spec section 15).

``chemexplorer.core.project.Project`` already records every mutating
CLI command — with its full parameters and a timestamp — to
``.chemexplorer/log.json`` as it runs (input file, descriptor
settings, fingerprint settings, cluster conditions, UMAP conditions,
plot settings — everything the spec section 15 asks to be saved).
This module is the other half: turning that log back into a runnable
pipeline.

:func:`build_steps` reconstructs the exact ``chem <subcommand> ...``
argv for each logged entry. :func:`replay` re-runs them in order as
separate ``chem`` subprocess invocations — deliberately mirroring how
the pipeline was actually run originally (spec section 16's model of
independent CLI commands chained through the project directory),
rather than calling internal Python functions directly.

``chem view`` is never logged (it launches an interactive external
GUI and doesn't mutate the project — there's nothing meaningful to
reproduce), so it never appears in a replay.

Caveat: file paths recorded in the log (input files, output files)
are exactly what was typed at the time, which may be relative. This
degrades gracefully when relative (replaying in the *original*
project directory, the default) but relative input paths won't
resolve if replayed into a different directory via ``--into``; use
absolute paths originally if that's a use case you care about.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any


class ReplayError(Exception):
    """Raised when a log entry can't be replayed, or a replayed command fails."""


@dataclass
class ReplayStep:
    command: str
    argv: list[str]


# ---------------------------------------------------------------------------
# argv reconstruction, one builder per loggable command
# ---------------------------------------------------------------------------


def _opt(flag: str, value: Any) -> list[str]:
    return [] if value in (None, "") else [f"--{flag}", str(value)]


def _multi_opt(flag: str, values: list | None) -> list[str]:
    args: list[str] = []
    for v in values or []:
        args += [f"--{flag}", str(v)]
    return args


def _argv_import(p: dict) -> list[str]:
    input_files = p.get("input_files")
    if input_files is None:  # backward compat with logs from before multi-path import
        input_files = [p["input_file"]] if p.get("input_file") else []
    argv = ["import"] + list(input_files)
    argv += _opt("format", p.get("format"))
    argv += _opt("smiles-column", p.get("smiles_column"))
    argv += _opt("name-column", p.get("name_column"))
    argv += _opt("id-column", p.get("id_column"))
    if p.get("recursive"):
        argv += ["--recursive"]
    argv += ["--append"] if p.get("append") else ["--replace"]
    return argv


def _argv_selection(p: dict) -> list[str]:
    """Reconstruct the shared non-destructive selection flags
    (chemexplorer.cli.main._add_selection_options) from a logged
    command's params — used by export/draw-grid/plot, which all
    accept an optional in-memory selection on top of their own work.
    """
    argv: list[str] = []
    argv += _opt("name", p.get("select_name"))
    argv += _opt("smiles", p.get("select_smiles"))
    argv += _multi_opt("smarts", p.get("select_smarts"))
    argv += _multi_opt("exclude-smarts", p.get("select_exclude_smarts"))
    argv += _multi_opt("exclude-id", p.get("select_exclude_ids"))
    argv += _multi_opt("descriptor", p.get("select_descriptor"))
    argv += _multi_opt("tag", p.get("select_tag"))
    argv += _multi_opt("metadata", p.get("select_metadata"))
    if p.get("select_similar_to"):
        argv += ["--similar-to", p["select_similar_to"]]
        argv += _opt("fp-key", p.get("select_fp_key"))
        argv += ["--threshold", str(p.get("select_threshold", 0.7))]
        argv += ["--metric", str(p.get("select_metric", "tanimoto"))]
    return argv


def _argv_export(p: dict) -> list[str]:
    return ["export", p["output_file"]] + _opt("format", p.get("format")) + _argv_selection(p)


def _argv_descriptor(p: dict) -> list[str]:
    argv = ["descriptor"]
    argv += _opt("only", p.get("only"))
    if p.get("core"):
        argv += ["--core"]
    if p.get("no_overwrite"):
        argv += ["--no-overwrite"]
    return argv


def _argv_fingerprint(p: dict) -> list[str]:
    argv = ["fingerprint", "--type", p["type"], "--radius", str(p["radius"]), "--bits", str(p["n_bits"])]
    # the logged 'key' is the resolved storage key (auto or custom);
    # passing it back explicitly keeps the replayed key identical
    # even if a future version changes the auto-naming scheme.
    argv += _opt("key", p.get("key"))
    return argv


def _argv_filter(p: dict) -> list[str]:
    argv = ["filter"]
    argv += _multi_opt("id", p.get("ids"))
    argv += _multi_opt("exclude-id", p.get("exclude_ids"))
    argv += _opt("name", p.get("name"))
    argv += _opt("smiles", p.get("smiles"))
    argv += _multi_opt("smarts", p.get("smarts"))
    argv += _multi_opt("exclude-smarts", p.get("exclude_smarts"))
    argv += _multi_opt("descriptor", p.get("descriptor"))
    argv += _multi_opt("tag", p.get("tag"))
    argv += _multi_opt("metadata", p.get("metadata"))
    if p.get("similar_to"):
        argv += ["--similar-to", p["similar_to"]]
        argv += _opt("fp-key", p.get("fp_key"))
        argv += ["--threshold", str(p["threshold"]), "--metric", p["metric"]]
    return argv


def _argv_tag(p: dict) -> list[str]:
    argv = ["tag"]
    if p.get("no_overwrite"):
        argv += ["--no-overwrite"]
    return argv


def _argv_standardize(p: dict) -> list[str]:
    argv = ["standardize"]
    if p.get("no_desalt"):
        argv += ["--no-desalt"]
    if p.get("no_normalize"):
        argv += ["--no-normalize"]
    if p.get("no_reionize"):
        argv += ["--no-reionize"]
    if p.get("no_uncharge"):
        argv += ["--no-uncharge"]
    if p.get("tautomer"):
        argv += ["--tautomer"]
    return argv


def _argv_diversity(p: dict) -> list[str]:
    argv = ["diversity", "--method", p["method"], "--fp-key", p["fp_key"], "--metric", p["metric"],
            "--seed", str(p["seed"])]
    if p.get("n_picks") is not None:
        argv += ["--n", str(p["n_picks"])]
    if p.get("radius") is not None:
        argv += ["--radius", str(p["radius"])]
    return argv


def _argv_scaffold(p: dict) -> list[str]:
    argv = ["scaffold"]
    if p.get("generic"):
        argv += ["--generic"]
    return argv


def _argv_report(p: dict) -> list[str]:
    argv = ["report"]
    for d in p.get("dimensions", []):
        argv += ["--by", d]
    argv += _opt("output", p.get("output"))
    argv += ["--top", str(p.get("top_n", 20))]
    return argv


def _argv_draw_scaffolds(p: dict) -> list[str]:
    argv = ["draw", "scaffolds", p["output_file"], "--top", str(p["top_n"]),
            "--cols", str(p["cols"]), "--cell-size", str(p["cell_size"])]
    if p.get("generic"):
        argv += ["--generic"]
    return argv


def _argv_cluster(p: dict) -> list[str]:
    argv = ["cluster", "--method", p["method"], "--fp-key", p["fp_key"], "--metric", p["metric"]]
    if p.get("n_clusters"):
        argv += ["--n-clusters", str(p["n_clusters"])]
    else:
        argv += ["--cutoff", str(p["cutoff"])]
    argv += ["--linkage", p["linkage"], "--min-cluster-size", str(p["min_cluster_size"])]
    return argv


def _argv_embed(p: dict) -> list[str]:
    argv = ["embed", "--method", p["method"]]
    argv += _opt("fp-key", p.get("fp_key"))
    argv += _opt("descriptors", p.get("descriptors"))
    argv += ["--perplexity", str(p["perplexity"]), "--n-neighbors", str(p["n_neighbors"]),
             "--min-dist", str(p["min_dist"]), "--random-state", str(p["random_state"])]
    argv += _opt("output", p.get("output"))
    return argv


def _argv_plot(p: dict) -> list[str]:
    argv = ["plot", p["output_file"], "--label", p["label"],
            "--representative-style", p.get("representative_style", "overlay"),
            "--image-size", str(p["image_size"]), "--width", str(p["width"]),
            "--height", str(p["height"]), "--dpi", str(p["dpi"])]
    if not p.get("show_representatives", True):
        argv += ["--no-representatives"]
    argv += _opt("title", p.get("title"))
    argv += _opt("data-output", p.get("data_output"))
    argv += _argv_selection(p)
    return argv


def _argv_draw_single(p: dict) -> list[str]:
    return ["draw", "single", p["ref"], p["output_file"], "--size", str(p["size"])]


def _argv_draw_grid(p: dict) -> list[str]:
    argv = ["draw", "grid", p["output_file"], "--legend", p["legend"],
            "--cols", str(p["cols"]), "--cell-size", str(p["cell_size"]),
            "--max", str(p["max_mols"])]
    argv += _opt("ids", p.get("ids"))
    argv += _argv_selection(p)
    return argv


def _argv_draw_representatives(p: dict) -> list[str]:
    return ["draw", "representatives", p["output_file"], "--legend", p["legend"],
            "--cols", str(p["cols"]), "--cell-size", str(p["cell_size"])]


_ARGV_BUILDERS = {
    "import": _argv_import,
    "export": _argv_export,
    "standardize": _argv_standardize,
    "descriptor": _argv_descriptor,
    "fingerprint": _argv_fingerprint,
    "filter": _argv_filter,
    "tag": _argv_tag,
    "scaffold": _argv_scaffold,
    "report": _argv_report,
    "cluster": _argv_cluster,
    "diversity": _argv_diversity,
    "embed": _argv_embed,
    "plot": _argv_plot,
    "draw single": _argv_draw_single,
    "draw grid": _argv_draw_grid,
    "draw representatives": _argv_draw_representatives,
    "draw scaffolds": _argv_draw_scaffolds,
}


def build_steps(log_entries: list[dict]) -> list[ReplayStep]:
    """Turn logged entries (as returned by ``Project.log()``) into the
    ordered list of ``chem`` argv invocations that reproduce them.
    """
    steps = []
    for entry in log_entries:
        command = entry["command"]
        builder = _ARGV_BUILDERS.get(command)
        if builder is None:
            raise ReplayError(f"Don't know how to replay logged command '{command}'.")
        steps.append(ReplayStep(command=command, argv=builder(entry["params"])))
    return steps


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------


def _resolve_chem_invocation() -> list[str]:
    chem_path = shutil.which("chem")
    if chem_path:
        return [chem_path]
    return [sys.executable, "-m", "chemexplorer.cli.main"]


def replay(
    log_entries: list[dict],
    *,
    cwd: str | Path | None = None,
    stop_on_error: bool = True,
) -> list[dict]:
    """Re-run every logged command, in order, as separate ``chem``
    subprocess invocations. Returns one result dict per step:
    ``{"command", "argv", "returncode", "stdout", "stderr"}``.

    Raises :class:`ReplayError` on the first failing step unless
    ``stop_on_error`` is False, in which case it keeps going and the
    caller should inspect each result's ``returncode``.
    """
    steps = build_steps(log_entries)
    invocation = _resolve_chem_invocation()
    results = []
    for step in steps:
        proc = subprocess.run(invocation + step.argv, cwd=cwd, capture_output=True, text=True)
        results.append({
            "command": step.command, "argv": step.argv,
            "returncode": proc.returncode, "stdout": proc.stdout, "stderr": proc.stderr,
        })
        if proc.returncode != 0 and stop_on_error:
            raise ReplayError(
                f"Step '{step.command}' failed (exit {proc.returncode}): {proc.stderr.strip()}"
            )
    return results
