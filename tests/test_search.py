import pytest
from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.descriptors import annotate as annotate_descriptors
from chemexplorer.fingerprints import annotate as annotate_fingerprints
from chemexplorer.search import (
    FilterExpressionError,
    build_predicate,
    by_descriptor,
    by_id,
    by_id_exclude,
    by_metadata,
    by_name,
    by_similarity,
    by_smarts,
    by_smarts_exclude,
    by_smiles,
    by_tag,
)


def make_molecule(smiles: str, name: str | None = None) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol, name=name)


@pytest.fixture
def sample_set() -> MoleculeSet:
    mset = MoleculeSet([
        make_molecule("CC(N)C(=O)O", "alanine"),
        make_molecule("C1=CC=C(C=C1)CC(N)C(=O)O", "phenylalanine"),
        make_molecule("CN[C@@H](C)C(=O)O", "N-methyl-alanine"),
    ])
    annotate_descriptors(mset, names=["MolWt", "NumAromaticRings"])
    for m in mset:
        m.tags["chirality"] = "L" if "N-methyl" not in (m.name or "") else "D"
        m.metadata["source"] = "test.smi"
    return mset


# ---------------------------------------------------------------------------
# Individual search types
# ---------------------------------------------------------------------------


def test_by_id(sample_set):
    target = sample_set[0].id
    matched = sample_set.filter(by_id([target]))
    assert len(matched) == 1
    assert matched[0].id == target


def test_by_id_exclude(sample_set):
    target = sample_set[0].id
    matched = sample_set.filter(by_id_exclude([target]))
    assert len(matched) == 2
    assert target not in {m.id for m in matched}


def test_by_name_substring_case_insensitive(sample_set):
    matched = sample_set.filter(by_name("ALANINE"))
    assert len(matched) == 3  # alanine + phenylalanine + N-methyl-alanine all contain "alanine"

    matched_narrow = sample_set.filter(by_name("N-methyl"))
    assert len(matched_narrow) == 1
    assert matched_narrow[0].name == "N-methyl-alanine"


def test_by_smiles_exact_match(sample_set):
    matched = sample_set.filter(by_smiles("CC(N)C(=O)O"))
    assert len(matched) == 1
    assert matched[0].name == "alanine"


def test_by_smiles_bad_query_raises():
    with pytest.raises(FilterExpressionError):
        by_smiles("not a smiles!!")


def test_by_smarts_aromatic_ring(sample_set):
    matched = sample_set.filter(by_smarts("c1ccccc1"))
    assert len(matched) == 1
    assert matched[0].name == "phenylalanine"


def test_by_smarts_exclude(sample_set):
    matched = sample_set.filter(by_smarts_exclude("c1ccccc1"))
    assert len(matched) == 2
    assert "phenylalanine" not in {m.name for m in matched}


def test_by_smarts_exclude_bad_pattern_raises():
    with pytest.raises(FilterExpressionError):
        by_smarts_exclude("not a valid smarts (((")


def test_by_descriptor_range(sample_set):
    matched = sample_set.filter(by_descriptor("MolWt<100"))
    assert len(matched) == 1
    assert matched[0].name == "alanine"


def test_by_descriptor_accepts_spec_style_alias(sample_set):
    # spec section 4 examples use short names like --MW; make sure the
    # generic --descriptor expression form accepts them too.
    matched = sample_set.filter(by_descriptor("MW<100"))
    assert len(matched) == 1
    assert matched[0].name == "alanine"


def test_by_descriptor_missing_raises(sample_set):
    predicate = by_descriptor("TPSA<100")  # never computed in fixture
    with pytest.raises(FilterExpressionError):
        sample_set.filter(predicate)


def test_by_descriptor_malformed_expr_raises():
    with pytest.raises(FilterExpressionError):
        by_descriptor("garbage-expression")


def test_by_tag_exact_match(sample_set):
    matched = sample_set.filter(by_tag("chirality=D"))
    assert len(matched) == 1
    assert matched[0].name == "N-methyl-alanine"


def test_by_tag_not_equal(sample_set):
    matched = sample_set.filter(by_tag("chirality!=D"))
    assert len(matched) == 2
    assert {m.name for m in matched} == {"alanine", "phenylalanine"}


def test_by_metadata_exact_match(sample_set):
    matched = sample_set.filter(by_metadata("source=test.smi"))
    assert len(matched) == 3


def test_by_metadata_not_equal(sample_set):
    # all three share source=test.smi, so != should exclude everyone
    matched = sample_set.filter(by_metadata("source!=test.smi"))
    assert len(matched) == 0


def test_by_tag_malformed_expr_raises():
    with pytest.raises(FilterExpressionError):
        by_tag("no-operator-here")


def test_by_similarity(sample_set):
    annotate_fingerprints(sample_set, "morgan", radius=2, n_bits=1024)
    predicate = by_similarity(
        "CC(N)C(=O)O", "Morgan_r2_1024", threshold=0.99, fp_type="morgan", radius=2, n_bits=1024
    )
    matched = sample_set.filter(predicate)
    assert len(matched) == 1
    assert matched[0].name == "alanine"


def test_by_similarity_infers_fp_type_from_key(sample_set):
    annotate_fingerprints(sample_set, "morgan", radius=2, n_bits=1024)
    # no fp_type given -> should parse it from the auto-generated key name
    predicate = by_similarity("CC(N)C(=O)O", "Morgan_r2_1024", threshold=0.99)
    matched = sample_set.filter(predicate)
    assert len(matched) == 1


def test_by_similarity_missing_fingerprint_raises(sample_set):
    predicate = by_similarity("CCO", "Morgan_r2_2048", threshold=0.5)
    with pytest.raises(FilterExpressionError):
        sample_set.filter(predicate)


def test_by_similarity_custom_key_without_fp_type_raises():
    with pytest.raises(FilterExpressionError):
        by_similarity("CCO", "my_custom_fp", threshold=0.5)


# ---------------------------------------------------------------------------
# build_predicate combination logic
# ---------------------------------------------------------------------------


def test_build_predicate_ands_categories(sample_set):
    predicate = build_predicate(name="alanine", descriptor_exprs=["MolWt<100"])
    matched = sample_set.filter(predicate)
    assert len(matched) == 1
    assert matched[0].name == "alanine"


def test_build_predicate_no_criteria_raises():
    with pytest.raises(FilterExpressionError):
        build_predicate()


def test_build_predicate_similarity_requires_both_fields():
    with pytest.raises(FilterExpressionError):
        build_predicate(similar_to="CCO")  # fp_key missing


def test_build_predicate_exclude_ids(sample_set):
    target = sample_set[0].id
    predicate = build_predicate(exclude_ids=[target])
    matched = sample_set.filter(predicate)
    assert len(matched) == 2
    assert target not in {m.id for m in matched}


def test_build_predicate_exclude_smarts(sample_set):
    predicate = build_predicate(exclude_smarts_patterns=["c1ccccc1"])
    matched = sample_set.filter(predicate)
    assert "phenylalanine" not in {m.name for m in matched}


def test_build_predicate_include_and_exclude_combine(sample_set):
    # include everything with MolWt<1000 (all 3) but exclude the aromatic one
    predicate = build_predicate(
        descriptor_exprs=["MolWt<1000"], exclude_smarts_patterns=["c1ccccc1"]
    )
    matched = sample_set.filter(predicate)
    assert len(matched) == 2
    assert "phenylalanine" not in {m.name for m in matched}
