import pytest
from rdkit import Chem

from chemexplorer.clustering import cluster_butina
from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.fingerprints import annotate as annotate_fingerprints
from chemexplorer.space import PlottingError, embed_pca, plot_annotated_space

SMILES_LIST = [
    "CCCCCC", "CCCCCCC", "CCCCCCCC", "CCCCC",
    "c1ccccc1", "c1ccc(C)cc1", "c1ccc(CC)cc1", "c1ccc(Cl)cc1",
]


def make_molecule(smiles: str, name: str | None = None) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol, name=name)


@pytest.fixture
def embedded_clustered_set() -> MoleculeSet:
    mset = MoleculeSet([make_molecule(s, name=s) for s in SMILES_LIST])
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=256)
    cluster_butina(mset, "Morgan_r2_256", cutoff=0.4)
    embed_pca(mset, fp_key="Morgan_r2_256")
    return mset


def test_plot_png_creates_nonempty_file(embedded_clustered_set, tmp_path):
    out = tmp_path / "space.png"
    plot_annotated_space(embedded_clustered_set, out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_plot_svg_creates_nonempty_file(embedded_clustered_set, tmp_path):
    out = tmp_path / "space.svg"
    plot_annotated_space(embedded_clustered_set, out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_plot_pdf_creates_nonempty_file(embedded_clustered_set, tmp_path):
    out = tmp_path / "space.pdf"
    plot_annotated_space(embedded_clustered_set, out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_plot_unsupported_format_raises(embedded_clustered_set, tmp_path):
    with pytest.raises(PlottingError):
        plot_annotated_space(embedded_clustered_set, tmp_path / "space.jpg")


def test_plot_without_embedding_raises(tmp_path):
    mset = MoleculeSet([make_molecule(s) for s in SMILES_LIST[:3]])
    with pytest.raises(PlottingError):
        plot_annotated_space(mset, tmp_path / "space.png")


def test_plot_without_clustering_still_works(tmp_path):
    # embedding without clustering: should fall back to a single
    # "unclustered" grey group instead of erroring.
    mset = MoleculeSet([make_molecule(s) for s in SMILES_LIST])
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=256)
    embed_pca(mset, fp_key="Morgan_r2_256")
    out = tmp_path / "space.png"
    plot_annotated_space(mset, out)
    assert out.exists()


def test_plot_no_representatives_option(embedded_clustered_set, tmp_path):
    out = tmp_path / "space.png"
    plot_annotated_space(embedded_clustered_set, out, show_representatives=False)
    assert out.exists()


def test_plot_with_labels(embedded_clustered_set, tmp_path):
    out = tmp_path / "space.png"
    plot_annotated_space(embedded_clustered_set, out, label="name")
    assert out.exists()


def test_plot_invalid_label_raises(embedded_clustered_set, tmp_path):
    with pytest.raises(PlottingError):
        plot_annotated_space(embedded_clustered_set, tmp_path / "space.png", label="not_a_label")


def test_plot_empty_moleculeset_raises(tmp_path):
    with pytest.raises(PlottingError):
        plot_annotated_space(MoleculeSet(), tmp_path / "space.png")
