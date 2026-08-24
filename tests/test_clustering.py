import pytest
from rdkit import Chem

from chemexplorer.clustering import ClusteringError, cluster_butina, cluster_hdbscan, cluster_hierarchical
from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.fingerprints import annotate as annotate_fingerprints

# Two tight groups of similar molecules (short alkyl chains vs. simple
# aromatics) so clustering algorithms have an obvious structure to find.
ALKYL_SMILES = ["CCCCCC", "CCCCCCC", "CCCCCCCC", "CCCCC"]
AROMATIC_SMILES = ["c1ccccc1", "c1ccc(C)cc1", "c1ccc(CC)cc1", "c1ccc(Cl)cc1"]


def make_molecule(smiles: str) -> Molecule:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Molecule(mol=mol)


@pytest.fixture
def two_group_set() -> MoleculeSet:
    mset = MoleculeSet(
        [make_molecule(s) for s in ALKYL_SMILES] + [make_molecule(s) for s in AROMATIC_SMILES]
    )
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=1024)
    return mset


def _cluster_ids(mset: MoleculeSet) -> list[str]:
    return [m.tags["cluster_id"] for m in mset]


# ---------------------------------------------------------------------------
# Butina
# ---------------------------------------------------------------------------


def test_butina_separates_two_groups(two_group_set):
    n_clusters = cluster_butina(two_group_set, "Morgan_r2_1024", cutoff=0.4)
    assert n_clusters >= 2
    alkyl_ids = {m.tags["cluster_id"] for m in two_group_set[:4]}
    aromatic_ids = {m.tags["cluster_id"] for m in two_group_set[4:]}
    assert alkyl_ids.isdisjoint(aromatic_ids)


def test_butina_stores_method_and_representative(two_group_set):
    cluster_butina(two_group_set, "Morgan_r2_1024", cutoff=0.4)
    for m in two_group_set:
        assert m.tags["cluster_method"] == "butina"
        assert m.tags["cluster_representative"] in ("true", "false")
    # every cluster should have exactly one representative
    by_cluster: dict[str, list] = {}
    for m in two_group_set:
        by_cluster.setdefault(m.tags["cluster_id"], []).append(m)
    for members in by_cluster.values():
        reps = [m for m in members if m.tags["cluster_representative"] == "true"]
        assert len(reps) == 1


def test_butina_missing_fingerprint_raises():
    mset = MoleculeSet([make_molecule("CCO")])
    with pytest.raises(ClusteringError):
        cluster_butina(mset, "Morgan_r2_2048")


# ---------------------------------------------------------------------------
# Hierarchical
# ---------------------------------------------------------------------------


def test_hierarchical_n_clusters(two_group_set):
    pytest.importorskip("scipy", reason="hierarchical clustering needs the 'cluster' extra")
    n_found = cluster_hierarchical(two_group_set, "Morgan_r2_1024", n_clusters=2)
    assert n_found == 2
    ids = set(_cluster_ids(two_group_set))
    assert len(ids) == 2


def test_hierarchical_distance_threshold(two_group_set):
    pytest.importorskip("scipy", reason="hierarchical clustering needs the 'cluster' extra")
    n_found = cluster_hierarchical(two_group_set, "Morgan_r2_1024", distance_threshold=0.5)
    assert n_found >= 1
    for m in two_group_set:
        assert m.tags["cluster_method"] == "hierarchical"


def test_hierarchical_requires_exactly_one_criterion(two_group_set):
    pytest.importorskip("scipy", reason="hierarchical clustering needs the 'cluster' extra")
    with pytest.raises(ClusteringError):
        cluster_hierarchical(two_group_set, "Morgan_r2_1024")
    with pytest.raises(ClusteringError):
        cluster_hierarchical(
            two_group_set, "Morgan_r2_1024", n_clusters=2, distance_threshold=0.5
        )


# ---------------------------------------------------------------------------
# HDBSCAN
# ---------------------------------------------------------------------------


def test_hdbscan_runs_and_tags(two_group_set):
    pytest.importorskip("sklearn", reason="HDBSCAN needs the 'cluster' extra")
    cluster_hdbscan(two_group_set, "Morgan_r2_1024", min_cluster_size=2)
    for m in two_group_set:
        assert m.tags["cluster_method"] == "hdbscan"
        assert m.tags["cluster_id"] is not None


def test_hdbscan_noise_points_never_representative():
    pytest.importorskip("sklearn", reason="HDBSCAN needs the 'cluster' extra")
    # A single outlier molecule far from everything else, small
    # min_cluster_size so the rest still forms a cluster.
    mset = MoleculeSet(
        [make_molecule(s) for s in ALKYL_SMILES]
        + [make_molecule("c1ccc2ccccc2c1")]  # naphthalene, the outlier
    )
    annotate_fingerprints(mset, "morgan", radius=2, n_bits=1024)
    cluster_hdbscan(mset, "Morgan_r2_1024", min_cluster_size=3)
    for m in mset:
        if m.tags["cluster_id"] == "-1":
            assert m.tags["cluster_representative"] == "false"
