import csv

import pytest
from rdkit import Chem

pytest.importorskip("sklearn", reason="PCA/t-SNE need the 'cluster' or 'embed' extra")

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.descriptors import annotate as annotate_descriptors
from chemexplorer.fingerprints import annotate as annotate_fingerprints
from chemexplorer.space import (
    EmbeddingError,
    embed_pca,
    embed_tsne,
    embed_umap,
    save_embedding_csv,
)

SMILES_LIST = [
    "CCCCCC", "CCCCCCC", "CCCCCCCC", "CCCCC",
    "c1ccccc1", "c1ccc(C)cc1", "c1ccc(CC)cc1", "c1ccc(Cl)cc1",
]


def make_molecule(smiles: str) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol)


@pytest.fixture
def fp_set() -> MoleculeSet:
    mset = MoleculeSet([make_molecule(s) for s in SMILES_LIST])
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=256)
    return mset


@pytest.fixture
def descriptor_set() -> MoleculeSet:
    mset = MoleculeSet([make_molecule(s) for s in SMILES_LIST])
    annotate_descriptors(mset, names=["MolWt", "MolLogP", "TPSA", "NumAromaticRings"])
    return mset


# ---------------------------------------------------------------------------
# PCA
# ---------------------------------------------------------------------------


def test_pca_from_fingerprint_stores_coords(fp_set):
    embed_pca(fp_set, fp_key="Morgan_r2_256")
    for m in fp_set:
        assert m.tags["space_method"] == "pca"
        float(m.tags["space_x"])  # parses as a number
        float(m.tags["space_y"])


def test_pca_from_descriptors_stores_coords(descriptor_set):
    embed_pca(descriptor_set, descriptor_names=["MolWt", "MolLogP", "TPSA", "NumAromaticRings"])
    for m in descriptor_set:
        assert m.tags["space_method"] == "pca"
        float(m.tags["space_x"])
        float(m.tags["space_y"])


def test_requires_exactly_one_feature_source(fp_set):
    with pytest.raises(EmbeddingError):
        embed_pca(fp_set)  # neither given
    with pytest.raises(EmbeddingError):
        embed_pca(fp_set, fp_key="Morgan_r2_256", descriptor_names=["MolWt"])  # both given


def test_missing_fingerprint_raises():
    mset = MoleculeSet([make_molecule("CCO"), make_molecule("CCC"), make_molecule("CCCC")])
    with pytest.raises(EmbeddingError):
        embed_pca(mset, fp_key="Morgan_r2_2048")


def test_missing_descriptor_raises():
    mset = MoleculeSet([make_molecule("CCO"), make_molecule("CCC"), make_molecule("CCCC")])
    with pytest.raises(EmbeddingError):
        embed_pca(mset, descriptor_names=["MolWt"])


def test_too_few_molecules_raises():
    mset = MoleculeSet([make_molecule("CCO"), make_molecule("CCC")])
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=64)
    with pytest.raises(EmbeddingError):
        embed_pca(mset, fp_key="Morgan_r2_64")


# ---------------------------------------------------------------------------
# t-SNE / UMAP
# ---------------------------------------------------------------------------


def test_tsne_runs_with_small_dataset(fp_set):
    # perplexity should be auto-capped rather than raising for 8 points
    embed_tsne(fp_set, fp_key="Morgan_r2_256", perplexity=30.0)
    for m in fp_set:
        assert m.tags["space_method"] == "tsne"


def test_umap_runs_with_small_dataset(fp_set):
    pytest.importorskip("umap", reason="needs the 'embed' extra (umap-learn)")
    embed_umap(fp_set, fp_key="Morgan_r2_256", n_neighbors=15)
    for m in fp_set:
        assert m.tags["space_method"] == "umap"


# ---------------------------------------------------------------------------
# CSV export
# ---------------------------------------------------------------------------


def test_save_embedding_csv_has_id_x_y_header(fp_set, tmp_path):
    embed_pca(fp_set, fp_key="Morgan_r2_256")
    out = tmp_path / "space.csv"
    save_embedding_csv(fp_set, out)

    with out.open() as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["ID", "X", "Y"]
    assert len(rows) == 1 + len(fp_set)
    ids_in_csv = {row[0] for row in rows[1:]}
    assert ids_in_csv == set(fp_set.ids())


def test_save_embedding_csv_without_embedding_raises(fp_set, tmp_path):
    with pytest.raises(EmbeddingError):
        save_embedding_csv(fp_set, tmp_path / "space.csv")
