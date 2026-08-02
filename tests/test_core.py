from pathlib import Path

import pytest
from rdkit import Chem

from chemexplorer.core.io import (
    ChemExplorerIOError,
    read_molecules,
    write_sdf,
    write_smiles,
    write_table,
)
from chemexplorer.core.molecule import Molecule, MoleculeSet


def make_molecule(smiles: str, name: str | None = None) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol, name=name)


# ---------------------------------------------------------------------------
# Molecule / MoleculeSet
# ---------------------------------------------------------------------------


def test_molecule_smiles_roundtrip():
    m = make_molecule("CC(N)C(=O)O", name="alanine")
    assert m.smiles == "CC(N)C(=O)O"
    assert m.num_heavy_atoms == 6


def test_molecule_copy_is_independent():
    m = make_molecule("CCO")
    c = m.copy()
    assert c.id == m.id
    c.descriptors["MW"] = 46.07
    assert "MW" not in m.descriptors


def test_moleculeset_add_and_lookup():
    mset = MoleculeSet([make_molecule("CCO", "ethanol")])
    mol_id = mset[0].id
    assert mset.get(mol_id) is mset[0]
    assert mol_id in mset
    assert len(mset) == 1


def test_moleculeset_rejects_duplicate_id():
    m = make_molecule("CCO")
    mset = MoleculeSet([m])
    dup = m.copy()
    with pytest.raises(ValueError):
        mset.add(dup)


def test_moleculeset_filter():
    mset = MoleculeSet([make_molecule("C"), make_molecule("CCO"), make_molecule("CCCO")])
    big = mset.filter(lambda m: m.num_heavy_atoms >= 3)
    assert len(big) == 2


# ---------------------------------------------------------------------------
# I/O: SMILES
# ---------------------------------------------------------------------------


def test_read_smiles_file(tmp_path: Path):
    p = tmp_path / "mols.smi"
    p.write_text("CCO ethanol\nCC(=O)O acetic_acid\n# comment line\n\nCCC propane\n")
    mset = read_molecules(p)
    assert len(mset) == 3
    names = {m.name for m in mset}
    assert names == {"ethanol", "acetic_acid", "propane"}


def test_read_smiles_file_bad_smiles_raises(tmp_path: Path):
    p = tmp_path / "bad.smi"
    p.write_text("NOTASMILES foo\n")
    with pytest.raises(ChemExplorerIOError):
        read_molecules(p)


# ---------------------------------------------------------------------------
# I/O: CSV / TSV
# ---------------------------------------------------------------------------


def test_read_csv_with_metadata(tmp_path: Path):
    p = tmp_path / "mols.csv"
    p.write_text("smiles,name,note\nCCO,ethanol,solvent\nCCC,propane,gas\n")
    mset = read_molecules(p)
    assert len(mset) == 2
    m = next(m for m in mset if m.name == "ethanol")
    assert m.metadata["note"] == "solvent"


def test_read_csv_missing_smiles_column_raises(tmp_path: Path):
    p = tmp_path / "mols.csv"
    p.write_text("name\nethanol\n")
    with pytest.raises(ChemExplorerIOError):
        read_molecules(p)


def test_read_csv_explicit_id_column(tmp_path: Path):
    p = tmp_path / "mols.csv"
    p.write_text("id,smiles,name\nMOL001,CCO,ethanol\n")
    mset = read_molecules(p, id_column="id")
    assert mset[0].id == "MOL001"


# ---------------------------------------------------------------------------
# I/O: SDF round-trip (id/descriptor/tag/metadata preservation)
# ---------------------------------------------------------------------------


def test_sdf_roundtrip_preserves_id_and_properties(tmp_path: Path):
    m = make_molecule("CCO", name="ethanol")
    m.descriptors["MW"] = 46.07
    m.tags["backbone"] = "none"
    mset = MoleculeSet([m])

    sdf_path = tmp_path / "out.sdf"
    write_sdf(mset, sdf_path)

    reloaded = read_molecules(sdf_path)
    assert len(reloaded) == 1
    r = reloaded[0]
    assert r.id == m.id
    assert r.name == "ethanol"
    # descriptors/tags round-trip into their own dicts (not metadata),
    # and numeric descriptor values come back as numbers, not strings.
    assert r.descriptors["MW"] == 46.07
    assert r.tags["backbone"] == "none"
    assert "MW" not in r.metadata
    assert "backbone" not in r.metadata


# ---------------------------------------------------------------------------
# I/O: table export
# ---------------------------------------------------------------------------


def test_write_table_csv_includes_descriptors_and_tags(tmp_path: Path):
    m = make_molecule("CCO", name="ethanol")
    m.descriptors["MW"] = 46.07
    m.tags["chirality"] = "none"
    mset = MoleculeSet([m])

    out = tmp_path / "table.csv"
    write_table(mset, out)
    content = out.read_text()
    assert "MW" in content
    assert "chirality" in content
    assert "46.07" in content


def test_write_smiles(tmp_path: Path):
    mset = MoleculeSet([make_molecule("CCO", "ethanol"), make_molecule("CCC", "propane")])
    out = tmp_path / "out.smi"
    write_smiles(mset, out)
    lines = out.read_text().strip().splitlines()
    assert len(lines) == 2
    assert any("ethanol" in line for line in lines)


def test_empty_moleculeset_sdf_roundtrip(tmp_path: Path):
    # A filter that matches nothing produces a 0-molecule set; writing
    # that to SDF yields a 0-byte file, which RDKit's SDMolSupplier
    # can't open directly (regression test for that case).
    empty = MoleculeSet()
    sdf_path = tmp_path / "empty.sdf"
    write_sdf(empty, sdf_path)
    assert sdf_path.stat().st_size == 0

    reloaded = read_molecules(sdf_path)
    assert len(reloaded) == 0
