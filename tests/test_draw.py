import pytest
from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.viz import (
    DrawingError,
    build_legends,
    draw_grid,
    draw_representatives,
    draw_single,
    find_molecule,
)

SMILES_LIST = ["CCO", "CCC", "c1ccccc1", "CCN"]
NAMES = ["ethanol", "propane", "benzene", "ethylamine"]


def make_molecule(smiles: str, name: str | None = None) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol, name=name)


@pytest.fixture
def sample_set() -> MoleculeSet:
    return MoleculeSet([make_molecule(s, n) for s, n in zip(SMILES_LIST, NAMES)])


# ---------------------------------------------------------------------------
# draw_single
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("ext", ["svg", "png", "pdf"])
def test_draw_single_all_formats(tmp_path, ext):
    if ext == "pdf":
        pytest.importorskip("cairosvg", reason="PDF output needs the 'viz' extra")
    mol = Chem.MolFromSmiles("c1ccccc1")
    out = tmp_path / f"mol.{ext}"
    draw_single(mol, out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_draw_single_unsupported_format_raises(tmp_path):
    mol = Chem.MolFromSmiles("CCO")
    with pytest.raises(DrawingError):
        draw_single(mol, tmp_path / "mol.jpg")


# ---------------------------------------------------------------------------
# draw_grid
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("ext", ["svg", "png", "pdf"])
def test_draw_grid_all_formats(tmp_path, ext):
    if ext == "pdf":
        pytest.importorskip("cairosvg", reason="PDF output needs the 'viz' extra")
    mols = [Chem.MolFromSmiles(s) for s in SMILES_LIST]
    out = tmp_path / f"grid.{ext}"
    draw_grid(mols, out, legends=NAMES, mols_per_row=2)
    assert out.exists()
    assert out.stat().st_size > 0


def test_draw_grid_empty_raises(tmp_path):
    with pytest.raises(DrawingError):
        draw_grid([], tmp_path / "grid.png")


# ---------------------------------------------------------------------------
# build_legends
# ---------------------------------------------------------------------------


def test_build_legends_name(sample_set):
    legends = build_legends(list(sample_set), "name")
    assert legends == NAMES


def test_build_legends_id(sample_set):
    legends = build_legends(list(sample_set), "id")
    assert legends == [m.id for m in sample_set]


def test_build_legends_none(sample_set):
    assert build_legends(list(sample_set), "none") is None


def test_build_legends_unknown_raises(sample_set):
    with pytest.raises(DrawingError):
        build_legends(list(sample_set), "not_a_legend")


# ---------------------------------------------------------------------------
# draw_representatives
# ---------------------------------------------------------------------------


def test_draw_representatives_without_clustering_raises(sample_set, tmp_path):
    with pytest.raises(DrawingError):
        draw_representatives(sample_set, tmp_path / "reps.png")


def test_draw_representatives_draws_only_tagged(sample_set, tmp_path):
    list(sample_set)[0].tags["cluster_representative"] = "true"
    list(sample_set)[0].tags["cluster_id"] = "0"
    list(sample_set)[2].tags["cluster_representative"] = "true"
    list(sample_set)[2].tags["cluster_id"] = "1"

    out = tmp_path / "reps.png"
    draw_representatives(sample_set, out, legend="cluster_id")
    assert out.exists()
    assert out.stat().st_size > 0


# ---------------------------------------------------------------------------
# find_molecule
# ---------------------------------------------------------------------------


def test_find_molecule_by_id(sample_set):
    target = list(sample_set)[1]
    found = find_molecule(sample_set, target.id)
    assert found.id == target.id


def test_find_molecule_by_exact_name(sample_set):
    found = find_molecule(sample_set, "benzene")
    assert found.name == "benzene"


def test_find_molecule_by_name_case_insensitive(sample_set):
    found = find_molecule(sample_set, "BENZENE")
    assert found.name == "benzene"


def test_find_molecule_by_unique_substring(sample_set):
    found = find_molecule(sample_set, "ethan")  # matches only "ethanol"
    assert found.name == "ethanol"


def test_find_molecule_ambiguous_substring_raises(sample_set):
    # "eth" matches both "ethanol" and "ethylamine"
    with pytest.raises(DrawingError):
        find_molecule(sample_set, "eth")


def test_find_molecule_not_found_raises(sample_set):
    with pytest.raises(DrawingError):
        find_molecule(sample_set, "nonexistent_molecule_xyz")
