"""Tag/descriptor/metadata cross-tabulation ("chem report").

Not part of the original spec sections. `chem tag`, `chem cluster`,
and `chem scaffold` each print their own single-dimension summary
(a value -> count breakdown for just the thing they computed). This
module generalizes that into an arbitrary N-dimensional cross-tab
over any combination of tags, descriptors, or metadata fields — e.g.
"how many molecules fall into each (chirality, backbone,
alpha_substitution, side_chain_topology, n_substituted) combination".

Each molecule's value for a requested dimension is looked up in
``tags`` first, then ``descriptors``, then ``metadata`` (the first
one found wins); a molecule missing the dimension entirely gets the
placeholder value ``""`` so it's still visible in the output rather
than silently dropped.
"""

from __future__ import annotations

import csv
from pathlib import Path
from collections import Counter
from typing import Any

from chemexplorer.core.molecule import MoleculeSet


class ReportError(Exception):
    """Raised for an empty dimension list or an all-missing dimension."""


def _value_for(m, dimension: str) -> Any:
    if dimension in m.tags:
        return m.tags[dimension]
    if dimension in m.descriptors:
        return m.descriptors[dimension]
    if dimension in m.metadata:
        return m.metadata[dimension]
    return ""


def crosstab(mset: MoleculeSet, dimensions: list[str]) -> list[tuple[tuple, int]]:
    """Count molecules grouped by ``dimensions`` (tag/descriptor/
    metadata names, looked up per molecule — see module docstring),
    returning ``(value_tuple, count)`` sorted by descending count.
    """
    if not dimensions:
        raise ReportError("Specify at least one dimension to group by.")

    present = {d: any(_value_for(m, d) != "" for m in mset) for d in dimensions}
    missing_everywhere = [d for d, found in present.items() if not found]
    if missing_everywhere:
        raise ReportError(
            f"Dimension(s) {missing_everywhere} aren't set on any molecule "
            f"(not a tag, descriptor, or metadata field). Check the name, or "
            f"run whichever 'chem' command computes it first."
        )

    counts: Counter[tuple] = Counter()
    for m in mset:
        key = tuple(_value_for(m, d) for d in dimensions)
        counts[key] += 1
    return sorted(counts.items(), key=lambda kv: -kv[1])


def write_crosstab_csv(
    path: str | Path, dimensions: list[str], rows: list[tuple[tuple, int]]
) -> None:
    """Write a crosstab's full result as a CSV: one row per
    combination, columns are the dimension names plus 'count'.
    """
    path = Path(path)
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(list(dimensions) + ["count"])
        for values, count in rows:
            writer.writerow(list(values) + [count])
