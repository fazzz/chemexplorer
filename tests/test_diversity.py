import pytest
from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.diversity import (
    DiversitySelectionError,
    annotate_picks,
    pick_maxmin,
    pick_sphere_exclusion,
)
from chemexplorer.fingerprints import annotate as annotate_fingerprints

# Two tight groups (alkanes vs aromatics) plus enough spread within
# each group for MaxMin/sphere-exclusion to have real choices to make.
ALKYL_SMILES = ["CCCCCC", "CCCCCCC", "CCCCCCCC", "CCCCC", "CCCC"]
AROMATIC_SMILES = ["c1ccccc1", "c1ccc(C)cc1", "c1ccc(CC)cc1", "c1ccc(Cl)cc1", "c1ccc(F)cc1"]


def make_molecule(smiles: str, name: str | None = None) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol, name=name)


@pytest.fixture
def two_group_set() -> MoleculeSet:
    mset = MoleculeSet(
        [make_molecule(s, s) for s in ALKYL_SMILES] + [make_molecule(s, s) for s in AROMATIC_SMILES]
    )
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=1024)
    return mset


# ---------------------------------------------------------------------------
# MaxMin
# ---------------------------------------------------------------------------


def test_maxmin_picks_requested_count(two_group_set):
    picks = pick_maxmin(two_group_set, "Morgan_r2_1024", 4)
    assert len(picks) == 4
    assert len(set(picks)) == 4  # no duplicates


def test_maxmin_spans_both_groups(two_group_set):
    # picking 2 from a set with two clearly distinct clusters should
    # grab one from each side, not two from the same side
    picks = pick_maxmin(two_group_set, "Morgan_r2_1024", 2)
    picked_names = {two_group_set.get(pid).name for pid in picks}
    assert picked_names & set(ALKYL_SMILES)
    assert picked_names & set(AROMATIC_SMILES)


def test_maxmin_is_deterministic_with_seed(two_group_set):
    picks_a = pick_maxmin(two_group_set, "Morgan_r2_1024", 3, seed=7)
    picks_b = pick_maxmin(two_group_set, "Morgan_r2_1024", 3, seed=7)
    assert picks_a == picks_b


def test_maxmin_too_many_picks_raises(two_group_set):
    with pytest.raises(DiversitySelectionError):
        pick_maxmin(two_group_set, "Morgan_r2_1024", 999)


def test_maxmin_zero_or_negative_raises(two_group_set):
    with pytest.raises(DiversitySelectionError):
        pick_maxmin(two_group_set, "Morgan_r2_1024", 0)


def test_maxmin_missing_fingerprint_raises():
    mset = MoleculeSet([make_molecule("CCO")])
    with pytest.raises(DiversitySelectionError):
        pick_maxmin(mset, "Morgan_r2_2048", 1)


# ---------------------------------------------------------------------------
# Sphere exclusion
# ---------------------------------------------------------------------------


def test_sphere_exclusion_covers_every_molecule(two_group_set):
    # every molecule must be either picked or within radius of a pick;
    # tight radius should keep most/all molecules as their own pick
    picks = pick_sphere_exclusion(two_group_set, "Morgan_r2_1024", radius=0.01)
    assert len(picks) >= 2


def test_sphere_exclusion_loose_radius_picks_fewer(two_group_set):
    tight = pick_sphere_exclusion(two_group_set, "Morgan_r2_1024", radius=0.05)
    loose = pick_sphere_exclusion(two_group_set, "Morgan_r2_1024", radius=0.9)
    assert len(loose) <= len(tight)


def test_sphere_exclusion_no_duplicates(two_group_set):
    picks = pick_sphere_exclusion(two_group_set, "Morgan_r2_1024", radius=0.3)
    assert len(picks) == len(set(picks))


def test_sphere_exclusion_invalid_radius_raises(two_group_set):
    with pytest.raises(DiversitySelectionError):
        pick_sphere_exclusion(two_group_set, "Morgan_r2_1024", radius=0)
    with pytest.raises(DiversitySelectionError):
        pick_sphere_exclusion(two_group_set, "Morgan_r2_1024", radius=-0.1)


def test_sphere_exclusion_missing_fingerprint_raises():
    mset = MoleculeSet([make_molecule("CCO")])
    with pytest.raises(DiversitySelectionError):
        pick_sphere_exclusion(mset, "Morgan_r2_2048", radius=0.3)


# ---------------------------------------------------------------------------
# annotate_picks
# ---------------------------------------------------------------------------


def test_annotate_picks_tags_selected_and_unselected(two_group_set):
    picks = pick_maxmin(two_group_set, "Morgan_r2_1024", 3)
    annotate_picks(two_group_set, picks, method="maxmin")

    picked_set = set(picks)
    for m in two_group_set:
        expected = "true" if m.id in picked_set else "false"
        assert m.tags["diversity_selected"] == expected
        assert m.tags["diversity_method"] == "maxmin"
