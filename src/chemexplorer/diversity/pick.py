"""Diversity selection.

Not part of the original spec sections, but a natural complement to
``chem cluster``'s medoid-based representative selection: rather than
"one representative per cluster", these pick a subset that's broadly
spread out across chemical space directly, without clustering first.

Two algorithms:

- **MaxMin** (``rdkit.SimDivFilters.MaxMinPicker``) — greedily picks a
  fixed number of molecules; each pick is whichever unpicked molecule
  is farthest (by fingerprint distance) from every molecule already
  picked. Use this when you want exactly N diverse molecules (library
  design, a representative subset for expensive follow-up work, ...).
- **Sphere exclusion** — greedily picks a molecule, excludes every
  other molecule within ``radius`` distance of it, and repeats until
  every molecule is either picked or within radius of a pick. Use
  this when you want to "cover" the space rather than hit an exact
  count — how many picks you get depends on how similar molecules are
  to each other, not a number you choose up front.

Both operate on a previously computed fingerprint (see
``chemexplorer.fingerprints``) and record their picks as tags —
``diversity_selected`` (``'true'``/``'false'``) and
``diversity_method`` — the same pattern ``chem cluster`` uses for
``cluster_representative``, so
``chem filter --tag "diversity_selected=true"`` works right away.
"""

from __future__ import annotations

from chemexplorer.core.molecule import MoleculeSet
from chemexplorer.fingerprints import similarity as fp_similarity

DIVERSITY_METHODS = ["maxmin", "sphere-exclusion"]


class DiversitySelectionError(Exception):
    """Raised for missing fingerprints or bad parameters."""


def _get_fingerprints(mset: MoleculeSet, fp_key: str) -> list:
    fps = []
    for m in mset:
        if fp_key not in m.fingerprints:
            raise DiversitySelectionError(
                f"Molecule {m.id!r} has no fingerprint '{fp_key}'. "
                f"Run 'chem fingerprint --key {fp_key} ...' first."
            )
        fps.append(m.fingerprints[fp_key])
    return fps


def pick_maxmin(mset: MoleculeSet, fp_key: str, n_picks: int, *, seed: int = 42) -> list[str]:
    """Pick ``n_picks`` maximally diverse molecule IDs via the MaxMin algorithm."""
    from rdkit.SimDivFilters import MaxMinPicker

    if n_picks <= 0:
        raise DiversitySelectionError("n_picks must be positive.")
    ids = [m.id for m in mset]
    fps = _get_fingerprints(mset, fp_key)
    if n_picks > len(fps):
        raise DiversitySelectionError(
            f"Requested {n_picks} picks but the project only has {len(fps)} molecule(s)."
        )
    picker = MaxMinPicker()
    indices = picker.LazyBitVectorPick(fps, len(fps), n_picks, seed=seed)
    return [ids[i] for i in indices]


def pick_sphere_exclusion(
    mset: MoleculeSet, fp_key: str, radius: float, *, metric: str = "tanimoto"
) -> list[str]:
    """Pick diverse molecule IDs via sphere exclusion: iterate through
    the set in order, picking any not-yet-excluded molecule and
    excluding every remaining molecule within ``radius`` distance of
    it, until everything is picked or excluded.
    """
    if radius <= 0:
        raise DiversitySelectionError("radius must be positive.")
    ids = [m.id for m in mset]
    fps = _get_fingerprints(mset, fp_key)
    n = len(fps)
    excluded = [False] * n
    picks: list[str] = []
    for i in range(n):
        if excluded[i]:
            continue
        picks.append(ids[i])
        excluded[i] = True
        for j in range(i + 1, n):
            if excluded[j]:
                continue
            distance = 1.0 - fp_similarity(fps[i], fps[j], metric=metric)
            if distance <= radius:
                excluded[j] = True
    return picks


def annotate_picks(mset: MoleculeSet, picked_ids: list[str], *, method: str) -> None:
    """Tag every molecule in ``mset`` with whether it was picked
    (``tags['diversity_selected']``, ``'true'``/``'false'``) and which
    method chose it (``tags['diversity_method']``).
    """
    picked_set = set(picked_ids)
    for m in mset:
        m.tags["diversity_selected"] = str(m.id in picked_set).lower()
        m.tags["diversity_method"] = method
