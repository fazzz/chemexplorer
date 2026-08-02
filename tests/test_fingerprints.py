import pytest
from rdkit import Chem

from chemexplorer.core.io import read_molecules, write_sdf
from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.fingerprints import (
    FINGERPRINT_TYPES,
    UnknownFingerprintTypeError,
    annotate,
    compute_fingerprint,
    fingerprint_key,
    similarity,
)


def make_molecule(smiles: str) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol)


@pytest.mark.parametrize("fp_type", FINGERPRINT_TYPES)
def test_compute_fingerprint_all_types(fp_type):
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    fp = compute_fingerprint(mol, fp_type)
    assert fp.GetNumBits() > 0


def test_morgan_respects_radius_and_bits():
    mol = Chem.MolFromSmiles("c1ccccc1CC(N)C(=O)O")
    fp = compute_fingerprint(mol, "morgan", radius=3, n_bits=1024)
    assert fp.GetNumBits() == 1024


def test_maccs_ignores_n_bits():
    mol = Chem.MolFromSmiles("CCO")
    fp = compute_fingerprint(mol, "maccs", n_bits=1024)
    assert fp.GetNumBits() == 167


def test_unknown_type_raises():
    mol = Chem.MolFromSmiles("CCO")
    with pytest.raises(UnknownFingerprintTypeError):
        compute_fingerprint(mol, "not_a_real_type")


def test_fingerprint_key_naming():
    assert fingerprint_key("morgan", radius=2, n_bits=2048) == "Morgan_r2_2048"
    assert fingerprint_key("maccs") == "MACCS"
    assert fingerprint_key("atompair", n_bits=1024) == "AtomPair_1024"
    assert fingerprint_key("rdkit", n_bits=2048) == "RDKitFP_2048"
    assert fingerprint_key("torsion", n_bits=2048) == "TopologicalTorsion_2048"


def test_annotate_stores_under_auto_key():
    mset = MoleculeSet([make_molecule("CCO"), make_molecule("CCC")])
    key = annotate(mset, "morgan", radius=2, n_bits=1024)
    assert key == "Morgan_r2_1024"
    for m in mset:
        assert key in m.fingerprints
        assert m.fingerprints[key].GetNumBits() == 1024


def test_annotate_stores_under_custom_key():
    mset = MoleculeSet([make_molecule("CCO")])
    key = annotate(mset, "maccs", key="my_maccs")
    assert key == "my_maccs"
    assert "my_maccs" in mset[0].fingerprints


def test_identical_molecules_have_similarity_one():
    fp_a = compute_fingerprint(Chem.MolFromSmiles("CCO"), "morgan")
    fp_b = compute_fingerprint(Chem.MolFromSmiles("CCO"), "morgan")
    assert similarity(fp_a, fp_b) == pytest.approx(1.0)


def test_similarity_unknown_metric_raises():
    fp_a = compute_fingerprint(Chem.MolFromSmiles("CCO"), "morgan")
    fp_b = compute_fingerprint(Chem.MolFromSmiles("CCC"), "morgan")
    with pytest.raises(ValueError):
        similarity(fp_a, fp_b, metric="not_a_metric")


def test_fingerprint_sdf_roundtrip(tmp_path):
    m = make_molecule("CCO")
    annotate(MoleculeSet([m]), "morgan", radius=2, n_bits=256)
    mset = MoleculeSet([m])

    sdf_path = tmp_path / "fp.sdf"
    write_sdf(mset, sdf_path)

    reloaded = read_molecules(sdf_path)
    r = reloaded[0]
    key = fingerprint_key("morgan", radius=2, n_bits=256)
    assert key in r.fingerprints
    assert r.fingerprints[key].GetNumBits() == 256
    assert similarity(r.fingerprints[key], m.fingerprints[key]) == pytest.approx(1.0)
