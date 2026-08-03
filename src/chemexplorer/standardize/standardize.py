"""Structure standardization.

Not part of the original spec sections, but the missing piece for
similarity comparison to actually mean what it claims: Tanimoto/Dice
similarity is computed straight from each molecule's graph as parsed,
so tautomers, protonation states, and counter-ions that don't change
what compound something "really is" can still make it look dissimilar
to an otherwise-identical molecule. This module normalizes structures
before comparison so fingerprints/descriptors are computed on a
consistent representation.

Five independently toggleable steps, applied in this order (matching
common practice — e.g. ChEMBL's / MolVS's standardizer pipelines):

1. **cleanup** — sanitize/kekulize baseline; always applied, the
   other steps assume it.
2. **desalt** — keep only the largest fragment (removes counter-ions,
   solvates, etc.).
3. **normalize** — fix known non-standard functional-group/charge
   representations via RDKit's built-in transform table (e.g. a nitro
   group drawn inconsistently).
4. **reionize** — for polyprotic acids, make sure the strongest acid
   group carries the charge (only matters if still charged after
   normalize).
5. **uncharge** — neutralize removable charges (carboxylate -> acid,
   ammonium -> amine) while leaving genuinely permanent charges (a
   nitro group, a quaternary ammonium) alone.

Canonical tautomer selection is a separate, optional 6th step (off by
default): "the" canonical tautomer is inherently a judgment call
(RDKit scores candidates heuristically) and can be slow on molecules
with many tautomerizable sites. Turn it on with
``canonical_tautomer=True`` (CLI: ``--tautomer``) when you specifically
need tautomer-invariant comparison.

Known limitation: standardization operates on the molecular graph as
RDKit already understands it. A carboxylic acid written without its
C=O double bond (some datasets draw it as a plain sp3 carbon with two
single-bonded oxygens) is a different graph, not a charge or salt
issue — none of these steps fix that; it needs correcting at the
source.
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.rdchem import Mol

from chemexplorer.core.molecule import MoleculeSet

STANDARDIZE_STEPS = ["desalt", "normalize", "reionize", "uncharge", "tautomer"]


class StandardizationError(Exception):
    """Raised when a molecule fails to standardize."""


def standardize_mol(
    mol: Mol,
    *,
    desalt: bool = True,
    normalize: bool = True,
    reionize: bool = True,
    uncharge: bool = True,
    canonical_tautomer: bool = False,
) -> Mol:
    """Run the standardization pipeline on a single molecule.

    Returns a new ``Mol``; the input is not modified in place.
    """
    try:
        result = rdMolStandardize.Cleanup(mol)
        if desalt:
            result = rdMolStandardize.FragmentParent(result, skipStandardize=True)
        if normalize:
            result = rdMolStandardize.Normalize(result)
        if reionize:
            result = rdMolStandardize.Reionize(result)
        if uncharge:
            result = rdMolStandardize.Uncharger().uncharge(result)
        if canonical_tautomer:
            result = rdMolStandardize.TautomerEnumerator().Canonicalize(result)
    except Exception as exc:  # RDKit standardization can raise a variety of C++-backed errors
        raise StandardizationError(f"Standardization failed: {exc}") from exc
    return result


def standardize_mset(
    mset: MoleculeSet,
    *,
    desalt: bool = True,
    normalize: bool = True,
    reionize: bool = True,
    uncharge: bool = True,
    canonical_tautomer: bool = False,
) -> int:
    """Standardize every molecule in ``mset`` in place.

    Each ``Molecule.mol`` is replaced with its standardized form;
    id/name/metadata are otherwise untouched except for the
    bookkeeping described below. Descriptors and fingerprints computed
    *before* standardizing are now stale (the graph may have changed)
    and are **not** automatically recomputed — re-run ``chem
    descriptor``/``chem fingerprint`` afterward if you standardize an
    already-annotated project.

    Records each changed molecule's original canonical SMILES in
    ``metadata['original_smiles']`` (only on the first change — a
    later re-standardize won't overwrite it), and sets
    ``tags['standardized'] = 'true'`` /
    ``tags['structure_changed']`` (``'true'``/``'false'``) on every
    molecule. Returns how many molecules actually changed.
    """
    n_changed = 0
    for m in mset:
        before_smiles = m.smiles
        new_mol = standardize_mol(
            m.mol, desalt=desalt, normalize=normalize, reionize=reionize,
            uncharge=uncharge, canonical_tautomer=canonical_tautomer,
        )
        after_smiles = Chem.MolToSmiles(new_mol)
        changed = after_smiles != before_smiles
        if changed:
            n_changed += 1
            m.metadata.setdefault("original_smiles", before_smiles)
        m.mol = new_mol
        m.tags["standardized"] = "true"
        m.tags["structure_changed"] = str(changed).lower()
    return n_changed
