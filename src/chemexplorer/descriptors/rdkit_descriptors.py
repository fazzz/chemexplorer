"""RDKit descriptor calculation (spec section 4).

Two ways to compute descriptors for a molecule:

- ``compute_descriptors(mol)`` — every descriptor RDKit's bulk
  ``Descriptors.CalcMolDescriptors`` exposes (~200, e.g. MolWt,
  MolLogP, TPSA, qed, ...), plus a couple of basic RDKit-Mol-level
  values that aren't in that bulk API (``FormalCharge``, ``NumBonds``).
- ``compute_descriptors(mol, names=[...])`` — just the named subset.

``CORE_DESCRIPTORS`` is a curated preset matching the example list in
spec section 4 (MW, ExactMass, LogP, TPSA, HBA, HBD, RotatableBonds,
ring descriptors, atom/bond counts, FractionCSP3, formal charge, heavy
atom count, QED) for people who don't want all ~200 columns.

``annotate()`` computes descriptors for every molecule in a
MoleculeSet and stores them on each ``Molecule.descriptors``, so they
become available to later ``chem filter`` / ``chem export`` /
clustering steps.
"""

from __future__ import annotations

from typing import Any

from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.rdchem import Mol

from chemexplorer.core.molecule import MoleculeSet

# Curated subset matching the spec section 4 example list.
CORE_DESCRIPTORS: list[str] = [
    "MolWt",
    "ExactMolWt",
    "MolLogP",
    "TPSA",
    "NumHAcceptors",
    "NumHDonors",
    "NumRotatableBonds",
    "RingCount",
    "NumAromaticRings",
    "NumAliphaticRings",
    "NumSaturatedRings",
    "HeavyAtomCount",
    "NumHeteroatoms",
    "NumBonds",
    "FractionCSP3",
    "FormalCharge",
    "qed",
]

# Descriptors this module adds on top of RDKit's bulk
# Descriptors.CalcMolDescriptors, because they come from plain Mol
# methods rather than the descriptor registry.
_EXTRA_DESCRIPTORS = {
    "FormalCharge": lambda mol: Chem.GetFormalCharge(mol),
    "NumBonds": lambda mol: mol.GetNumBonds(),
}

# Friendly short names used in the spec's own examples (spec section 4:
# "chem filter --MW '<500' --LogP '<5'") mapped to the actual RDKit
# descriptor name. resolve_descriptor_name() applies this so both the
# short form and the real RDKit name work anywhere a descriptor name is
# accepted (compute_descriptors, chem filter --descriptor, ...).
DESCRIPTOR_ALIASES: dict[str, str] = {
    "MW": "MolWt",
    "ExactMass": "ExactMolWt",
    "LogP": "MolLogP",
    "HBA": "NumHAcceptors",
    "HBD": "NumHDonors",
    "RotatableBonds": "NumRotatableBonds",
    "QED": "qed",
}


def resolve_descriptor_name(name: str) -> str:
    """Map a friendly alias (e.g. 'MW') to its real RDKit descriptor
    name (e.g. 'MolWt'). Names that aren't aliases pass through unchanged.
    """
    return DESCRIPTOR_ALIASES.get(name, name)


class UnknownDescriptorError(Exception):
    """Raised when a requested descriptor name isn't available."""


def available_descriptors() -> list[str]:
    """All descriptor names this module can compute, sorted."""
    bulk_names = {name for name, _ in Descriptors._descList}
    return sorted(bulk_names | set(_EXTRA_DESCRIPTORS))


def compute_descriptors(mol: Mol, names: list[str] | None = None) -> dict[str, Any]:
    """Compute descriptors for a single RDKit Mol.

    Parameters
    ----------
    mol:
        The molecule to compute descriptors for.
    names:
        Which descriptors to compute. ``None`` (default) computes
        every available descriptor. Unknown names raise
        :class:`UnknownDescriptorError` listing what's close.
    """
    if names is None:
        values: dict[str, Any] = dict(Descriptors.CalcMolDescriptors(mol))
        for key, fn in _EXTRA_DESCRIPTORS.items():
            values[key] = fn(mol)
        return _cleanup(values)

    resolved_names = [resolve_descriptor_name(n) for n in names]
    known = set(available_descriptors())
    unknown = [n for n, r in zip(names, resolved_names) if r not in known]
    if unknown:
        raise UnknownDescriptorError(
            f"Unknown descriptor(s): {unknown}. "
            f"Run 'chem descriptor --list' to see all {len(known)} available names "
            f"(aliases like MW/LogP/HBA/HBD are also accepted)."
        )

    bulk_needed = [n for n in resolved_names if n not in _EXTRA_DESCRIPTORS]
    values = {}
    if bulk_needed:
        full = Descriptors.CalcMolDescriptors(mol)
        values.update({n: full[n] for n in bulk_needed})
    for n in resolved_names:
        if n in _EXTRA_DESCRIPTORS:
            values[n] = _EXTRA_DESCRIPTORS[n](mol)
    # preserve caller-requested order, using the resolved (real) names as keys
    return _cleanup({n: values[n] for n in resolved_names})


def _cleanup(values: dict[str, Any]) -> dict[str, Any]:
    """Convert numpy scalars to plain Python int/float for JSON/CSV/SDF safety."""
    cleaned = {}
    for k, v in values.items():
        if hasattr(v, "item"):  # numpy scalar
            v = v.item()
        cleaned[k] = v
    return cleaned


def annotate(
    mset: MoleculeSet,
    names: list[str] | None = None,
    *,
    overwrite: bool = True,
) -> None:
    """Compute descriptors for every molecule in ``mset`` in place.

    Results are stored in each ``Molecule.descriptors``. If
    ``overwrite`` is False, existing keys on a molecule are left
    untouched and only missing ones are (re)computed.
    """
    for m in mset:
        computed = compute_descriptors(m.mol, names=names)
        if overwrite:
            m.descriptors.update(computed)
        else:
            for k, v in computed.items():
                m.descriptors.setdefault(k, v)
