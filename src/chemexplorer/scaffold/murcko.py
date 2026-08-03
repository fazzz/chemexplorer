"""Murcko scaffold extraction.

Not part of the original spec sections, continuing the "similarity
evaluation" gap analysis: fingerprint/Tanimoto similarity tells you
two molecules are alike, but not *why*. Bemis-Murcko scaffold
extraction answers that at the ring-system level, which is usually
what "the same series" / "a different chemotype" means in practice —
a scaffold is a molecule's rings plus the linkers connecting them,
with terminal (non-ring, non-linker) side-chain atoms stripped off.

Two levels, both computed and stored per molecule:

- **Bemis-Murcko scaffold** (``murcko_scaffold`` tag) — rings +
  linkers, original atom types and bond orders kept. Two molecules
  sharing this are "the same scaffold" in the usual medicinal-
  chemistry sense.
- **Generic scaffold** (``murcko_scaffold_generic`` tag) — the same
  rings/linkers with every atom turned into carbon and every bond
  turned into a single bond (RDKit's ``MakeScaffoldGeneric``). This
  groups by ring *topology* alone, ignoring heteroatoms/unsaturation —
  a coarser "same skeleton shape" grouping.

:func:`annotate` also assigns ``scaffold_id`` (a rank-ordered integer
label, most common scaffold = ``"0"``, ties broken by first
appearance — the same pattern ``chem cluster`` uses for
``cluster_id``) and ``scaffold_representative`` (``'true'`` for one
arbitrarily-but-deterministically chosen member per scaffold group —
the first encountered), against whichever of the two levels
``use_generic`` selects, so ``chem filter --tag "scaffold_id=0"`` and
``chem filter --tag "scaffold_representative=true"`` work right away.

A molecule with no rings has no Murcko scaffold (its scaffold is the
empty molecule) and gets ``murcko_scaffold`` = ``''``; such molecules
are grouped together under a shared ``scaffold_id`` like any other tie.
"""

from __future__ import annotations

from collections import Counter

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.rdchem import Mol

from chemexplorer.core.molecule import MoleculeSet


class ScaffoldError(Exception):
    """Raised when scaffold extraction fails, or scaffolds haven't been computed yet."""


def get_murcko_scaffold(mol: Mol, *, generic: bool = False) -> Mol:
    """Return the Bemis-Murcko scaffold of ``mol`` (or its generic/
    skeleton form if ``generic`` is True).
    """
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        if generic:
            scaffold = MurckoScaffold.MakeScaffoldGeneric(scaffold)
        return scaffold
    except Exception as exc:  # RDKit scaffold extraction can raise a variety of C++-backed errors
        raise ScaffoldError(f"Scaffold extraction failed: {exc}") from exc


def scaffold_smiles(mol: Mol, *, generic: bool = False) -> str:
    """Canonical SMILES of ``mol``'s Murcko (or generic) scaffold.
    Empty string for a molecule with no rings (its scaffold is empty).
    """
    scaffold = get_murcko_scaffold(mol, generic=generic)
    return Chem.MolToSmiles(scaffold) if scaffold.GetNumAtoms() > 0 else ""


def annotate(mset: MoleculeSet, *, use_generic: bool = False) -> int:
    """Compute and tag Murcko scaffolds for every molecule in ``mset``.

    Always stores both ``murcko_scaffold`` and
    ``murcko_scaffold_generic``. ``scaffold_id``/
    ``scaffold_representative`` are assigned against whichever level
    ``use_generic`` selects. Returns the number of distinct scaffolds
    found at the selected level.
    """
    murcko_by_id: dict[str, str] = {}
    generic_by_id: dict[str, str] = {}
    for m in mset:
        murcko_by_id[m.id] = scaffold_smiles(m.mol, generic=False)
        generic_by_id[m.id] = scaffold_smiles(m.mol, generic=True)
        m.tags["murcko_scaffold"] = murcko_by_id[m.id]
        m.tags["murcko_scaffold_generic"] = generic_by_id[m.id]

    grouping_by_id = generic_by_id if use_generic else murcko_by_id

    counts = Counter(grouping_by_id.values())
    first_seen_index: dict[str, int] = {}
    for m in mset:
        key = grouping_by_id[m.id]
        first_seen_index.setdefault(key, len(first_seen_index))
    ranked = sorted(first_seen_index, key=lambda k: (-counts[k], first_seen_index[k]))
    id_by_scaffold = {scaffold: str(i) for i, scaffold in enumerate(ranked)}

    representative_chosen: set[str] = set()
    for m in mset:
        key = grouping_by_id[m.id]
        m.tags["scaffold_id"] = id_by_scaffold[key]
        if key not in representative_chosen:
            representative_chosen.add(key)
            m.tags["scaffold_representative"] = "true"
        else:
            m.tags["scaffold_representative"] = "false"

    return len(ranked)


def unique_scaffolds(
    mset: MoleculeSet, *, use_generic: bool = False
) -> list[tuple[str, int, list[str]]]:
    """List each distinct scaffold found in ``mset`` (must already be
    tagged via :func:`annotate`), as
    ``(scaffold_smiles, count, member_ids)``, sorted by descending count
    (ties in the order first encountered while scanning ``mset``).
    """
    key_tag = "murcko_scaffold_generic" if use_generic else "murcko_scaffold"
    groups: dict[str, list[str]] = {}
    for m in mset:
        if key_tag not in m.tags:
            raise ScaffoldError(
                f"Molecule {m.id!r} has no scaffold tags. Run 'chem scaffold' first."
            )
        groups.setdefault(m.tags[key_tag], []).append(m.id)
    return sorted(
        ((smiles, len(ids), ids) for smiles, ids in groups.items()),
        key=lambda item: -item[1],
    )
