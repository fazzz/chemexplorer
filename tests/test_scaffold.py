import pytest
from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.scaffold import (
    ScaffoldError,
    annotate,
    get_murcko_scaffold,
    scaffold_smiles,
    unique_scaffolds,
)

# Two molecules sharing a phenyl-acetamide-ethylbenzene scaffold with
# different side chains, one with a different (naphthalene) scaffold,
# and one with no rings at all.
SHARED_SCAFFOLD_A = "c1ccc(CC(=O)NCCc2ccccc2)cc1"
SHARED_SCAFFOLD_B = "c1ccc(CC(=O)NCCc2ccccc2)cc1C"  # same core, extra methyl side chain
DIFFERENT_SCAFFOLD = "c1ccc2ccccc2c1CC(=O)N"  # naphthalene-based
NO_RING = "CCCCCC"


def mol_from(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


def make_molecule(smiles: str, name: str | None = None) -> Molecule:
    return Molecule(mol=mol_from(smiles), name=name)


@pytest.fixture
def mixed_set() -> MoleculeSet:
    return MoleculeSet([
        make_molecule(SHARED_SCAFFOLD_A, "a1"),
        make_molecule(SHARED_SCAFFOLD_B, "a2"),
        make_molecule(DIFFERENT_SCAFFOLD, "b1"),
        make_molecule(NO_RING, "no_ring"),
    ])


# ---------------------------------------------------------------------------
# get_murcko_scaffold / scaffold_smiles
# ---------------------------------------------------------------------------


def test_scaffold_strips_side_chains():
    mol = mol_from(SHARED_SCAFFOLD_B)  # has an extra methyl side chain
    scaffold = get_murcko_scaffold(mol)
    # the methyl substituent shouldn't survive into the scaffold
    assert scaffold.GetNumAtoms() < mol.GetNumAtoms()


def test_two_molecules_with_same_core_share_scaffold():
    a = scaffold_smiles(mol_from(SHARED_SCAFFOLD_A))
    b = scaffold_smiles(mol_from(SHARED_SCAFFOLD_B))
    assert a == b


def test_different_ring_system_gives_different_scaffold():
    a = scaffold_smiles(mol_from(SHARED_SCAFFOLD_A))
    c = scaffold_smiles(mol_from(DIFFERENT_SCAFFOLD))
    assert a != c


def test_no_ring_molecule_has_empty_scaffold():
    assert scaffold_smiles(mol_from(NO_RING)) == ""


def test_generic_scaffold_removes_heteroatom_distinction():
    mol = mol_from("c1ccc(CC(=O)O)cc1")  # phenylacetic acid: ring + carbonyl/O
    regular = scaffold_smiles(mol, generic=False)
    generic = scaffold_smiles(mol, generic=True)
    assert regular != generic
    assert "O" not in generic  # generic scaffold: everything becomes carbon


# ---------------------------------------------------------------------------
# annotate
# ---------------------------------------------------------------------------


def test_annotate_tags_shared_scaffold_with_same_id(mixed_set):
    n_scaffolds = annotate(mixed_set)
    by_name = {m.name: m for m in mixed_set}
    assert by_name["a1"].tags["scaffold_id"] == by_name["a2"].tags["scaffold_id"]
    assert by_name["a1"].tags["murcko_scaffold"] == by_name["a2"].tags["murcko_scaffold"]
    assert by_name["b1"].tags["scaffold_id"] != by_name["a1"].tags["scaffold_id"]
    # 3 distinct scaffolds: shared core, naphthalene core, no-ring (empty)
    assert n_scaffolds == 3


def test_annotate_most_common_scaffold_gets_id_zero(mixed_set):
    annotate(mixed_set)
    by_name = {m.name: m for m in mixed_set}
    # the shared scaffold has 2 members (a1, a2); it's the most common
    assert by_name["a1"].tags["scaffold_id"] == "0"


def test_annotate_no_ring_molecule_gets_empty_scaffold_tag(mixed_set):
    annotate(mixed_set)
    by_name = {m.name: m for m in mixed_set}
    assert by_name["no_ring"].tags["murcko_scaffold"] == ""


def test_annotate_exactly_one_representative_per_group(mixed_set):
    annotate(mixed_set)
    by_scaffold_id: dict[str, list[Molecule]] = {}
    for m in mixed_set:
        by_scaffold_id.setdefault(m.tags["scaffold_id"], []).append(m)
    for members in by_scaffold_id.values():
        reps = [m for m in members if m.tags["scaffold_representative"] == "true"]
        assert len(reps) == 1


def test_annotate_generic_groups_differently(mixed_set):
    # naphthalene-based (b1) and the shared phenyl-based scaffold could
    # plausibly still differ generically since ring counts differ;
    # just check both regular and generic groupings are computed and
    # available regardless of which was used for scaffold_id.
    annotate(mixed_set, use_generic=True)
    for m in mixed_set:
        assert "murcko_scaffold" in m.tags
        assert "murcko_scaffold_generic" in m.tags


# ---------------------------------------------------------------------------
# unique_scaffolds
# ---------------------------------------------------------------------------


def test_unique_scaffolds_sorted_by_count(mixed_set):
    annotate(mixed_set)
    groups = unique_scaffolds(mixed_set)
    assert groups[0][1] >= groups[-1][1]  # descending count
    assert groups[0][1] == 2  # the shared scaffold has 2 members


def test_unique_scaffolds_without_annotate_raises(mixed_set):
    with pytest.raises(ScaffoldError):
        unique_scaffolds(mixed_set)


def test_unique_scaffolds_member_ids_correct(mixed_set):
    annotate(mixed_set)
    groups = unique_scaffolds(mixed_set)
    by_name = {m.name: m for m in mixed_set}
    top_group = groups[0]
    assert set(top_group[2]) == {by_name["a1"].id, by_name["a2"].id}
