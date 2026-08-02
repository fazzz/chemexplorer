import pytest
from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.descriptors import (
    CORE_DESCRIPTORS,
    UnknownDescriptorError,
    annotate,
    available_descriptors,
    compute_descriptors,
    resolve_descriptor_name,
)


def make_molecule(smiles: str) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol)


def test_available_descriptors_includes_spec_examples():
    names = set(available_descriptors())
    for expected in ["MolWt", "ExactMolWt", "MolLogP", "TPSA", "FormalCharge", "qed"]:
        assert expected in names


def test_compute_descriptors_all_returns_plain_python_types():
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    values = compute_descriptors(mol)
    assert len(values) == len(available_descriptors())
    for v in values.values():
        assert isinstance(v, (int, float, str))  # no numpy scalars leak through


def test_compute_descriptors_subset_preserves_order_and_values():
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    values = compute_descriptors(mol, names=["MolWt", "FormalCharge"])
    assert list(values.keys()) == ["MolWt", "FormalCharge"]
    assert values["FormalCharge"] == 0
    assert values["MolWt"] > 0


def test_compute_descriptors_unknown_name_raises():
    mol = Chem.MolFromSmiles("CCO")
    with pytest.raises(UnknownDescriptorError):
        compute_descriptors(mol, names=["NotARealDescriptor"])


def test_core_descriptor_preset_is_computable():
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    values = compute_descriptors(mol, names=CORE_DESCRIPTORS)
    assert set(values.keys()) == set(CORE_DESCRIPTORS)


def test_alias_resolves_to_real_descriptor_name():
    assert resolve_descriptor_name("MW") == "MolWt"
    assert resolve_descriptor_name("LogP") == "MolLogP"
    assert resolve_descriptor_name("NotAnAlias") == "NotAnAlias"  # passes through


def test_compute_descriptors_accepts_alias_names():
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    by_alias = compute_descriptors(mol, names=["MW", "LogP"])
    by_real = compute_descriptors(mol, names=["MolWt", "MolLogP"])
    assert by_alias == {"MolWt": by_real["MolWt"], "MolLogP": by_real["MolLogP"]}


def test_annotate_populates_moleculeset_in_place():
    mset = MoleculeSet([make_molecule("CCO"), make_molecule("CCC")])
    annotate(mset, names=["MolWt"])
    for m in mset:
        assert "MolWt" in m.descriptors
        assert m.descriptors["MolWt"] > 0


def test_annotate_no_overwrite_keeps_existing_value():
    m = make_molecule("CCO")
    m.descriptors["MolWt"] = 999.0  # deliberately wrong, to check it's preserved
    mset = MoleculeSet([m])
    annotate(mset, names=["MolWt"], overwrite=False)
    assert mset[0].descriptors["MolWt"] == 999.0
