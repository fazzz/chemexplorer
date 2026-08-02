"""Core data model for ChemExplorer.

This module defines :class:`Molecule`, a thin wrapper around an RDKit
``Mol`` object that carries the extra bookkeeping ChemExplorer needs
(stable ID, descriptors, fingerprints, tags, arbitrary metadata), and
:class:`MoleculeSet`, an ordered, ID-indexed collection of molecules
that the rest of the toolkit (I/O, descriptors, filtering, clustering,
chemical-space analysis, ...) operates on.

Design notes
------------
- A ``Molecule`` never silently loses the underlying RDKit ``Mol``;
  all chemistry operations delegate to RDKit and this class only adds
  structured storage around it.
- ``descriptors``, ``fingerprints`` and ``tags`` are plain dicts so
  that other modules (descriptors/, fingerprints/, recognition/, ...)
  can populate them without this module needing to know about them.
- ``MoleculeSet`` preserves insertion order (important for
  reproducible exports) while also supporting O(1) lookup by ID.
"""

from __future__ import annotations

import uuid
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from typing import Any

from rdkit import Chem
from rdkit.Chem import Mol


def _new_id() -> str:
    """Generate a short, reasonably unique molecule ID."""
    return uuid.uuid4().hex[:12]


@dataclass
class Molecule:
    """A single compound tracked by ChemExplorer.

    Parameters
    ----------
    mol:
        The RDKit ``Mol`` object. Required — a ``Molecule`` with no
        valid structure is not representable.
    id:
        Stable identifier used for lookups, joins with descriptor
        tables, and cross-referencing in exports. Auto-generated if
        not supplied.
    name:
        Human-readable name (e.g. from an SDF ``_Name`` field or a
        user-supplied CSV column). Optional.
    source:
        Where this molecule came from (file path, "generated", ...).
        Useful for provenance/reproducibility (see spec section 15).
    descriptors:
        Computed RDKit descriptors, keyed by descriptor name.
    fingerprints:
        Computed fingerprints, keyed by fingerprint spec (e.g.
        ``"Morgan_r2_2048"``). Values are left as whatever the
        fingerprints module produces (ExplicitBitVect, numpy array,
        ...); this class does not constrain the type.
    tags:
        Structural/classification tags, e.g. from the non-natural
        amino-acid recognition module (backbone type, chirality,
        N-modification, side-chain class, functional groups, ...).
    metadata:
        Free-form extra data (e.g. extra CSV columns that aren't
        descriptors, or SDF properties that aren't recognized).
    """

    mol: Mol
    id: str = field(default_factory=_new_id)
    name: str | None = None
    source: str | None = None
    descriptors: dict[str, Any] = field(default_factory=dict)
    fingerprints: dict[str, Any] = field(default_factory=dict)
    tags: dict[str, Any] = field(default_factory=dict)
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def smiles(self) -> str:
        """Canonical isomeric SMILES for this molecule."""
        return Chem.MolToSmiles(self.mol)

    @property
    def num_atoms(self) -> int:
        return self.mol.GetNumAtoms()

    @property
    def num_heavy_atoms(self) -> int:
        return self.mol.GetNumHeavyAtoms()

    def has_3d(self) -> bool:
        """Whether this molecule carries at least one 3D conformer."""
        return self.mol.GetNumConformers() > 0 and self.mol.GetConformer().Is3D()

    def copy(self) -> "Molecule":
        """Return a deep copy (new RDKit Mol, fresh dict copies, same ID)."""
        return Molecule(
            mol=Chem.Mol(self.mol),
            id=self.id,
            name=self.name,
            source=self.source,
            descriptors=dict(self.descriptors),
            fingerprints=dict(self.fingerprints),
            tags=dict(self.tags),
            metadata=dict(self.metadata),
        )

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        label = self.name or self.id
        return f"Molecule(id={self.id!r}, name={label!r}, smiles={self.smiles!r})"


class MoleculeSet:
    """An ordered, ID-indexed collection of :class:`Molecule` objects.

    Behaves like a list (iteration, ``len``, integer indexing) while
    also supporting O(1) lookup by molecule ID via :meth:`get`.
    """

    def __init__(self, molecules: Iterable[Molecule] | None = None) -> None:
        self._molecules: list[Molecule] = []
        self._by_id: dict[str, Molecule] = {}
        if molecules is not None:
            for m in molecules:
                self.add(m)

    def add(self, molecule: Molecule) -> None:
        """Append a molecule, enforcing ID uniqueness within the set."""
        if molecule.id in self._by_id:
            raise ValueError(f"Duplicate molecule id: {molecule.id!r}")
        self._molecules.append(molecule)
        self._by_id[molecule.id] = molecule

    def get(self, molecule_id: str) -> Molecule | None:
        return self._by_id.get(molecule_id)

    def remove(self, molecule_id: str) -> Molecule | None:
        """Remove and return a molecule by ID, or None if not present."""
        molecule = self._by_id.pop(molecule_id, None)
        if molecule is not None:
            self._molecules.remove(molecule)
        return molecule

    def filter(self, predicate) -> "MoleculeSet":
        """Return a new MoleculeSet containing molecules matching ``predicate``.

        ``predicate`` is any callable ``Molecule -> bool``. Downstream
        filtering modules (descriptor thresholds, SMARTS, tags, ...)
        are expected to build such predicates and pass them here.
        """
        return MoleculeSet(m for m in self._molecules if predicate(m))

    def ids(self) -> list[str]:
        return [m.id for m in self._molecules]

    def __len__(self) -> int:
        return len(self._molecules)

    def __iter__(self) -> Iterator[Molecule]:
        return iter(self._molecules)

    def __getitem__(self, index: int) -> Molecule:
        return self._molecules[index]

    def __contains__(self, molecule_id: str) -> bool:
        return molecule_id in self._by_id

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return f"MoleculeSet({len(self._molecules)} molecules)"
