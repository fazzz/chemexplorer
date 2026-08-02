"""Fingerprint calculation (spec section 5).

Supports the five fingerprint types listed in the spec:

- ``morgan`` — circular (ECFP-like), parametrized by ``radius`` and ``n_bits``
- ``rdkit`` — RDKit's own topological fingerprint, parametrized by ``n_bits``
- ``maccs`` — the fixed 166/167-bit MACCS keys (no parameters)
- ``atompair`` — atom-pair fingerprint, parametrized by ``n_bits``
- ``torsion`` — topological-torsion fingerprint, parametrized by ``n_bits``

All non-MACCS types use RDKit's modern ``rdFingerprintGenerator`` API
and return an ``ExplicitBitVect``, so they compose with RDKit's
similarity functions (Tanimoto, Dice, ...) and with each other
uniformly, including MACCS.

Results are stored in ``Molecule.fingerprints`` keyed by a spec
string like ``"Morgan_r2_2048"`` (see :func:`fingerprint_key`) so a
project can hold several fingerprint variants side by side — useful
since clustering/similarity search may want to compare types.
"""

from __future__ import annotations

from typing import Any

from rdkit import DataStructs
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
from rdkit.Chem.rdchem import Mol
from rdkit.DataStructs.cDataStructs import ExplicitBitVect

from chemexplorer.core.molecule import MoleculeSet

FINGERPRINT_TYPES = ["morgan", "rdkit", "maccs", "atompair", "torsion"]

# Types that take a `radius` parameter (only Morgan, per RDKit's design).
_RADIUS_TYPES = {"morgan"}
# Types with a fixed size that don't accept `n_bits` (MACCS is always 167 bits).
_FIXED_SIZE_TYPES = {"maccs"}

_DEFAULT_RADIUS = 2
_DEFAULT_N_BITS = 2048

_DISPLAY_NAME = {
    "morgan": "Morgan",
    "rdkit": "RDKitFP",
    "maccs": "MACCS",
    "atompair": "AtomPair",
    "torsion": "TopologicalTorsion",
}


class UnknownFingerprintTypeError(Exception):
    """Raised when an unsupported fingerprint type name is requested."""


def fingerprint_key(fp_type: str, *, radius: int | None = None, n_bits: int | None = None) -> str:
    """Build the storage key for a fingerprint spec, e.g. 'Morgan_r2_2048'.

    MACCS has no parameters, so its key is always just 'MACCS'.
    """
    fp_type = _normalize_type(fp_type)
    label = _DISPLAY_NAME[fp_type]
    if fp_type in _FIXED_SIZE_TYPES:
        return label
    if fp_type in _RADIUS_TYPES:
        return f"{label}_r{radius}_{n_bits}"
    return f"{label}_{n_bits}"


def _normalize_type(fp_type: str) -> str:
    normalized = fp_type.strip().lower()
    if normalized not in FINGERPRINT_TYPES:
        raise UnknownFingerprintTypeError(
            f"Unknown fingerprint type '{fp_type}'. "
            f"Supported: {[_DISPLAY_NAME[t] for t in FINGERPRINT_TYPES]}"
        )
    return normalized


def compute_fingerprint(
    mol: Mol,
    fp_type: str,
    *,
    radius: int = _DEFAULT_RADIUS,
    n_bits: int = _DEFAULT_N_BITS,
) -> ExplicitBitVect:
    """Compute a single fingerprint for ``mol``.

    ``radius`` is only meaningful for ``"morgan"``; ``n_bits`` is
    ignored for ``"maccs"`` (always 167 bits).
    """
    fp_type = _normalize_type(fp_type)

    if fp_type == "maccs":
        return MACCSkeys.GenMACCSKeys(mol)
    if fp_type == "morgan":
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    elif fp_type == "rdkit":
        gen = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=n_bits)
    elif fp_type == "atompair":
        gen = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=n_bits)
    elif fp_type == "torsion":
        gen = rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=n_bits)
    else:  # pragma: no cover - guarded by _normalize_type
        raise UnknownFingerprintTypeError(fp_type)

    return gen.GetFingerprint(mol)


def annotate(
    mset: MoleculeSet,
    fp_type: str,
    *,
    radius: int = _DEFAULT_RADIUS,
    n_bits: int = _DEFAULT_N_BITS,
    key: str | None = None,
) -> str:
    """Compute a fingerprint for every molecule in ``mset`` in place.

    Stored under ``Molecule.fingerprints[key]``. Returns the key used
    (either the caller-supplied ``key`` or the auto-generated one from
    :func:`fingerprint_key`), so the CLI can report what it wrote.
    """
    fp_type = _normalize_type(fp_type)
    storage_key = key or fingerprint_key(fp_type, radius=radius, n_bits=n_bits)
    for m in mset:
        m.fingerprints[storage_key] = compute_fingerprint(
            m.mol, fp_type, radius=radius, n_bits=n_bits
        )
    return storage_key


def similarity(
    fp_a: ExplicitBitVect, fp_b: ExplicitBitVect, metric: str = "tanimoto"
) -> float:
    """Compute similarity between two fingerprints of the same type/size.

    ``metric`` is one of ``"tanimoto"`` or ``"dice"``. This is a thin
    wrapper around RDKit's DataStructs similarity functions, exposed
    here so clustering/search modules share one implementation.
    """
    metric = metric.strip().lower()
    if metric == "tanimoto":
        return DataStructs.TanimotoSimilarity(fp_a, fp_b)
    if metric == "dice":
        return DataStructs.DiceSimilarity(fp_a, fp_b)
    raise ValueError(f"Unknown similarity metric '{metric}'. Use 'tanimoto' or 'dice'.")
