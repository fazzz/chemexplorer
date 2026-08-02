"""Structural search & filtering (spec section 6).

Covers all seven search types from the spec: ID, Name, SMILES,
Similarity, SMARTS, Descriptor, and Metadata/tag search. Each search
type is exposed as a small predicate-builder (``Molecule -> bool``);
:func:`build_predicate` combines whichever ones the caller asked for
into one predicate, which is what ``MoleculeSet.filter()`` expects.

Combination rule: conditions from *different* categories are AND'ed
together (a molecule must satisfy every category the caller
specified). Within a category that accepts a list (``ids``,
``smarts_patterns``, ``descriptor_exprs``, ``tag_exprs``,
``metadata_exprs``), the individual items are AND'ed too, *except*
``ids``, where multiple IDs act as a whitelist (OR) since that's the
natural reading of "give me these three molecules".
"""

from __future__ import annotations

import re
from collections.abc import Callable
from typing import Any

from rdkit import Chem

from chemexplorer.core.molecule import Molecule
from chemexplorer.descriptors import resolve_descriptor_name
from chemexplorer.fingerprints import compute_fingerprint, similarity as fp_similarity
from chemexplorer.fingerprints.fp import _DISPLAY_NAME  # reverse lookup for key parsing

Predicate = Callable[[Molecule], bool]

_COMPARISON_OPS: dict[str, Callable[[Any, Any], bool]] = {
    "==": lambda a, b: a == b,
    "!=": lambda a, b: a != b,
    "<=": lambda a, b: a <= b,
    ">=": lambda a, b: a >= b,
    "<": lambda a, b: a < b,
    ">": lambda a, b: a > b,
}
# Longest-first so '<=' isn't mis-tokenized as '<' followed by '='.
_OP_PATTERN = re.compile(r"(==|!=|<=|>=|<|>)")


class FilterExpressionError(Exception):
    """Raised for a malformed descriptor/tag/metadata filter expression."""


# ---------------------------------------------------------------------------
# Individual search types
# ---------------------------------------------------------------------------


def by_id(ids: list[str]) -> Predicate:
    """ID search: match if the molecule's ID is any of ``ids``."""
    id_set = set(ids)
    return lambda m: m.id in id_set


def by_name(substring: str, *, case_sensitive: bool = False) -> Predicate:
    """Name search: substring match against the molecule's name."""
    needle = substring if case_sensitive else substring.lower()

    def _match(m: Molecule) -> bool:
        if not m.name:
            return False
        haystack = m.name if case_sensitive else m.name.lower()
        return needle in haystack

    return _match


def by_smiles(query_smiles: str) -> Predicate:
    """SMILES search: exact structure match via canonical SMILES equality."""
    query_mol = Chem.MolFromSmiles(query_smiles)
    if query_mol is None:
        raise FilterExpressionError(f"Could not parse query SMILES '{query_smiles}'")
    canonical_query = Chem.MolToSmiles(query_mol)
    return lambda m: m.smiles == canonical_query


def by_smarts(pattern: str) -> Predicate:
    """SMARTS search: substructure match."""
    query = Chem.MolFromSmarts(pattern)
    if query is None:
        raise FilterExpressionError(f"Could not parse SMARTS pattern '{pattern}'")
    return lambda m: m.mol.HasSubstructMatch(query)


def by_descriptor(expr: str) -> Predicate:
    """Descriptor search from an expression like 'MW<500' or 'TPSA<=140'.

    Raises FilterExpressionError up front if the expression is
    malformed. Raises KeyError at match time (with a clear message)
    if a molecule doesn't have that descriptor computed yet — run
    'chem descriptor' first.
    """
    name, op, raw_value = _parse_expr(expr)
    name = resolve_descriptor_name(name)
    value = _coerce_number(raw_value)
    compare = _COMPARISON_OPS[op]

    def _match(m: Molecule) -> bool:
        if name not in m.descriptors:
            raise FilterExpressionError(
                f"Molecule {m.id!r} has no descriptor '{name}'. "
                f"Run 'chem descriptor' first."
            )
        return compare(m.descriptors[name], value)

    return _match


def by_tag(expr: str) -> Predicate:
    """Tag search from an expression like 'chirality=L' (exact string match)."""
    name, value = _parse_equality(expr)
    return lambda m: m.tags.get(name) == value


def by_metadata(expr: str) -> Predicate:
    """Metadata search from an expression like 'source=library.csv' (exact match)."""
    name, value = _parse_equality(expr)
    return lambda m: m.metadata.get(name) == value


def by_similarity(
    query_smiles: str,
    fp_key: str,
    *,
    threshold: float = 0.7,
    metric: str = "tanimoto",
    fp_type: str | None = None,
    radius: int = 2,
    n_bits: int = 2048,
) -> Predicate:
    """Similarity search: molecules whose ``fp_key`` fingerprint is similar
    enough to the query SMILES's fingerprint (computed with the same spec).

    If ``fp_type`` is omitted, it (and radius/n_bits) are inferred from
    ``fp_key``'s name (e.g. 'Morgan_r2_2048' -> morgan, radius 2, 2048
    bits) via the same convention :func:`fingerprints.fp.fingerprint_key`
    uses. Custom (renamed) keys need ``fp_type`` supplied explicitly.
    """
    if fp_type is None:
        parsed = _parse_fingerprint_key(fp_key)
        fp_type = parsed["fp_type"]
        radius = parsed.get("radius", radius)
        n_bits = parsed.get("n_bits", n_bits)

    query_mol = Chem.MolFromSmiles(query_smiles)
    if query_mol is None:
        raise FilterExpressionError(f"Could not parse query SMILES '{query_smiles}'")
    query_fp = compute_fingerprint(query_mol, fp_type, radius=radius, n_bits=n_bits)

    def _match(m: Molecule) -> bool:
        if fp_key not in m.fingerprints:
            raise FilterExpressionError(
                f"Molecule {m.id!r} has no fingerprint '{fp_key}'. "
                f"Run 'chem fingerprint --key {fp_key} ...' first."
            )
        return fp_similarity(query_fp, m.fingerprints[fp_key], metric=metric) >= threshold

    return _match


# ---------------------------------------------------------------------------
# Combining predicates
# ---------------------------------------------------------------------------


def build_predicate(
    *,
    ids: list[str] | None = None,
    name: str | None = None,
    smiles: str | None = None,
    smarts_patterns: list[str] | None = None,
    descriptor_exprs: list[str] | None = None,
    tag_exprs: list[str] | None = None,
    metadata_exprs: list[str] | None = None,
    similar_to: str | None = None,
    fp_key: str | None = None,
    threshold: float = 0.7,
    metric: str = "tanimoto",
) -> Predicate:
    """Build a single AND-combined predicate from whichever search types
    the caller populates. Raises FilterExpressionError if ``similar_to``
    is given without ``fp_key`` (or vice versa), or if nothing at all
    is specified.
    """
    predicates: list[Predicate] = []

    if ids:
        predicates.append(by_id(ids))
    if name:
        predicates.append(by_name(name))
    if smiles:
        predicates.append(by_smiles(smiles))
    for pattern in smarts_patterns or []:
        predicates.append(by_smarts(pattern))
    for expr in descriptor_exprs or []:
        predicates.append(by_descriptor(expr))
    for expr in tag_exprs or []:
        predicates.append(by_tag(expr))
    for expr in metadata_exprs or []:
        predicates.append(by_metadata(expr))

    if bool(similar_to) != bool(fp_key):
        raise FilterExpressionError(
            "Similarity search needs both a query (--similar-to) and --fp-key."
        )
    if similar_to and fp_key:
        predicates.append(
            by_similarity(similar_to, fp_key, threshold=threshold, metric=metric)
        )

    if not predicates:
        raise FilterExpressionError("No filter criteria given.")

    def _combined(m: Molecule) -> bool:
        return all(p(m) for p in predicates)

    return _combined


# ---------------------------------------------------------------------------
# Expression parsing helpers
# ---------------------------------------------------------------------------


def _parse_expr(expr: str) -> tuple[str, str, str]:
    """Split 'MW<500' into ('MW', '<', '500')."""
    match = _OP_PATTERN.search(expr)
    if not match:
        raise FilterExpressionError(
            f"Malformed filter expression '{expr}'. Expected e.g. 'MW<500'."
        )
    op = match.group(1)
    name, value = expr.split(op, 1)
    name, value = name.strip(), value.strip()
    if not name or not value:
        raise FilterExpressionError(f"Malformed filter expression '{expr}'.")
    return name, op, value


def _parse_equality(expr: str) -> tuple[str, str]:
    """Split 'chirality=L' into ('chirality', 'L')."""
    if "=" not in expr:
        raise FilterExpressionError(
            f"Malformed expression '{expr}'. Expected 'key=value'."
        )
    name, value = expr.split("=", 1)
    name, value = name.strip(), value.strip()
    if not name:
        raise FilterExpressionError(f"Malformed expression '{expr}'.")
    return name, value


def _coerce_number(raw: str) -> float | int:
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        raise FilterExpressionError(f"Expected a numeric value, got '{raw}'")


_REVERSE_DISPLAY_NAME = {v: k for k, v in _DISPLAY_NAME.items()}
_MORGAN_KEY_RE = re.compile(r"^Morgan_r(\d+)_(\d+)$")
_SIZED_KEY_RE = re.compile(r"^([A-Za-z]+)_(\d+)$")


def _parse_fingerprint_key(key: str) -> dict[str, Any]:
    """Reverse fingerprint_key(): 'Morgan_r2_2048' -> {'fp_type': 'morgan',
    'radius': 2, 'n_bits': 2048}. Raises FilterExpressionError for keys
    that don't follow the auto-generated naming convention (i.e. custom
    keys), telling the caller to pass --fp-type explicitly.
    """
    if key == "MACCS":
        return {"fp_type": "maccs"}
    match = _MORGAN_KEY_RE.match(key)
    if match:
        return {"fp_type": "morgan", "radius": int(match.group(1)), "n_bits": int(match.group(2))}
    match = _SIZED_KEY_RE.match(key)
    if match and match.group(1) in _REVERSE_DISPLAY_NAME:
        return {"fp_type": _REVERSE_DISPLAY_NAME[match.group(1)], "n_bits": int(match.group(2))}
    raise FilterExpressionError(
        f"Can't infer fingerprint type from key '{key}' (looks like a custom "
        f"--key). Pass --fp-type (and --radius/--bits if relevant) explicitly."
    )
