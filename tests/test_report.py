import csv

import pytest
from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.descriptors import annotate as annotate_descriptors
from chemexplorer.recognition import annotate as annotate_recognition
from chemexplorer.report import ReportError, crosstab, write_crosstab_csv


def mol_from(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


@pytest.fixture
def tagged_set() -> MoleculeSet:
    mset = MoleculeSet([
        Molecule(mol=mol_from("C[C@@H](C(=O)O)N"), name="L-alanine"),
        Molecule(mol=mol_from("C[C@H](C(=O)O)N"), name="D-alanine"),
        Molecule(mol=mol_from("C1=CC=C(C=C1)C[C@@H](C(=O)O)N"), name="L-phenylalanine"),
        Molecule(mol=mol_from("CC(C)(N)C(=O)O"), name="Aib"),
    ])
    annotate_recognition(mset)
    annotate_descriptors(mset, names=["MolWt"])
    return mset


# ---------------------------------------------------------------------------
# crosstab
# ---------------------------------------------------------------------------


def test_crosstab_single_dimension(tagged_set):
    rows = crosstab(tagged_set, ["chirality"])
    values = {v[0]: count for v, count in rows}
    assert values["L"] == 2  # L-alanine, L-phenylalanine
    assert values["D"] == 1
    assert values["undefined"] == 1  # Aib is achiral


def test_crosstab_multi_dimension(tagged_set):
    rows = crosstab(tagged_set, ["chirality", "alpha_substitution"])
    combos = dict(rows)
    assert combos[("L", "1")] == 2
    assert combos[("undefined", "2")] == 1  # Aib


def test_crosstab_sorted_by_descending_count(tagged_set):
    rows = crosstab(tagged_set, ["chirality"])
    counts = [count for _, count in rows]
    assert counts == sorted(counts, reverse=True)


def test_crosstab_uses_descriptor_dimension(tagged_set):
    rows = crosstab(tagged_set, ["MolWt"])
    # L-alanine and D-alanine are stereoisomers sharing one MolWt value,
    # so 4 molecules collapse into 3 distinct weights
    assert len(rows) == 3
    assert sum(count for _, count in rows) == 4


def test_crosstab_missing_dimension_everywhere_raises(tagged_set):
    with pytest.raises(ReportError):
        crosstab(tagged_set, ["not_a_real_dimension"])


def test_crosstab_empty_dimensions_raises(tagged_set):
    with pytest.raises(ReportError):
        crosstab(tagged_set, [])


def test_crosstab_partial_missing_uses_placeholder():
    a = Molecule(mol=mol_from("CCO"))
    a.tags["custom"] = "x"
    b = Molecule(mol=mol_from("CCC"))  # no 'custom' tag at all
    mset = MoleculeSet([a, b])
    rows = crosstab(mset, ["custom"])
    values = {v[0] for v, _ in rows}
    assert values == {"x", ""}


# ---------------------------------------------------------------------------
# write_crosstab_csv
# ---------------------------------------------------------------------------


def test_write_crosstab_csv_has_header_and_count_column(tagged_set, tmp_path):
    rows = crosstab(tagged_set, ["chirality", "backbone"])
    out = tmp_path / "report.csv"
    write_crosstab_csv(out, ["chirality", "backbone"], rows)

    with out.open() as fh:
        csv_rows = list(csv.reader(fh))
    assert csv_rows[0] == ["chirality", "backbone", "count"]
    assert len(csv_rows) == 1 + len(rows)
    total = sum(int(r[-1]) for r in csv_rows[1:])
    assert total == len(tagged_set)
