import csv

import pytest
from rdkit import Chem

pytest.importorskip("matplotlib", reason="chem plot needs the 'viz' extra")
pytest.importorskip("sklearn", reason="embed_pca (used to set up these tests) needs the 'cluster' or 'embed' extra")

from chemexplorer.clustering import cluster_butina
from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.fingerprints import annotate as annotate_fingerprints
from chemexplorer.space import PlottingError, embed_pca, plot_annotated_space, save_plot_data_csv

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


# ---------------------------------------------------------------------------
# representative_style
# ---------------------------------------------------------------------------


def test_plot_leader_style_creates_file(embedded_clustered_set, tmp_path):
    out = tmp_path / "space_leader.png"
    plot_annotated_space(embedded_clustered_set, out, representative_style="leader")
    assert out.exists()
    assert out.stat().st_size > 0


def test_plot_invalid_representative_style_raises(embedded_clustered_set, tmp_path):
    with pytest.raises(PlottingError):
        plot_annotated_space(
            embedded_clustered_set, tmp_path / "space.png", representative_style="not_a_style"
        )


def test_plot_leader_style_without_representatives_still_works(tmp_path):
    # embedding without clustering => no cluster_representative tags at all;
    # leader-style should just skip drawing overlays, not error.
    mset = MoleculeSet([make_molecule(s) for s in SMILES_LIST])
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=256)
    embed_pca(mset, fp_key="Morgan_r2_256")
    out = tmp_path / "space.png"
    plot_annotated_space(mset, out, representative_style="leader")
    assert out.exists()


# ---------------------------------------------------------------------------
# save_plot_data_csv
# ---------------------------------------------------------------------------


def test_save_plot_data_csv_has_expected_columns(embedded_clustered_set, tmp_path):
    out = tmp_path / "plot_data.csv"
    save_plot_data_csv(embedded_clustered_set, out)

    with out.open() as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["id", "name", "x", "y", "cluster_id", "cluster_representative"]
    assert len(rows) == 1 + len(embedded_clustered_set)
    ids_in_csv = {row[0] for row in rows[1:]}
    assert ids_in_csv == {m.id for m in embedded_clustered_set}


def test_save_plot_data_csv_without_embedding_raises(tmp_path):
    mset = MoleculeSet([make_molecule(s) for s in SMILES_LIST[:3]])
    with pytest.raises(PlottingError):
        save_plot_data_csv(mset, tmp_path / "plot_data.csv")


def test_save_plot_data_csv_values_match_tags(embedded_clustered_set, tmp_path):
    out = tmp_path / "plot_data.csv"
    save_plot_data_csv(embedded_clustered_set, out)
    rows = {row["id"]: row for row in csv.DictReader(out.open())}
    for m in embedded_clustered_set:
        row = rows[m.id]
        assert row["x"] == m.tags["space_x"]
        assert row["y"] == m.tags["space_y"]
        assert row["cluster_id"] == m.tags.get("cluster_id", "")
