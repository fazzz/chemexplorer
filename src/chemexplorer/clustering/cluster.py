"""Clustering (spec section 11).

Clusters a MoleculeSet using fingerprints already computed via
'chem fingerprint' (see chemexplorer.fingerprints), storing results
back into each Molecule's tags:

- ``cluster_id`` — string integer cluster label (e.g. "0", "1", ...).
  HDBSCAN's noise points get "-1".
- ``cluster_method`` — which algorithm produced this labeling
  ("butina" / "hierarchical" / "hdbscan").
- ``cluster_representative`` — "true" for the molecule chosen as each
  cluster's representative (the medoid: the member with the smallest
  total distance to every other member of its cluster), "false"
  otherwise. HDBSCAN noise points are never representatives. This is
  a lightweight stand-in for full representative selection (spec
  section 12: medoid / cluster-center / max-similarity / user
  selection) — medoid only, for now.

Three algorithms, matching the spec:

- **Butina** (``rdkit.ML.Cluster.Butina``) — classic similarity-
  threshold clustering; every cluster satisfies "distance to centroid
  <= cutoff". Only needs RDKit (already required).
- **Hierarchical** (``scipy.cluster.hierarchy``) — agglomerative
  clustering with a chosen linkage method, cut either by a distance
  threshold or a target number of clusters.
- **HDBSCAN** (``sklearn.cluster.HDBSCAN``) — density-based, no
  distance threshold needed; marks sparse points as noise.

Hierarchical/HDBSCAN need the optional ``cluster`` extra
(``pip install -e ".[cluster]"``); Butina does not.

Distances are computed as ``1 - similarity`` over the full pairwise
matrix, so this is O(n^2) in the number of molecules — fine for the
library sizes this scaffold has been exercised with, but a future
nearest-neighbor approximation would be needed for very large sets.
"""

from __future__ import annotations

from chemexplorer.core.molecule import MoleculeSet
from chemexplorer.fingerprints import similarity as fp_similarity

CLUSTER_METHODS = ["butina", "hierarchical", "hdbscan"]


class ClusteringError(Exception):
    """Raised for missing fingerprints, bad parameters, or a missing optional dependency."""


def _get_fingerprints(mset: MoleculeSet, fp_key: str) -> list:
    fps = []
    for m in mset:
        if fp_key not in m.fingerprints:
            raise ClusteringError(
                f"Molecule {m.id!r} has no fingerprint '{fp_key}'. "
                f"Run 'chem fingerprint --key {fp_key} ...' first."
            )
        fps.append(m.fingerprints[fp_key])
    return fps


def _condensed_distance_list(fps: list, metric: str) -> list[float]:
    """Symmetric lower-triangle distances (1 - similarity), as Butina wants."""
    n = len(fps)
    dists = []
    for i in range(n):
        for j in range(i):
            dists.append(1.0 - fp_similarity(fps[i], fps[j], metric=metric))
    return dists


def _square_distance_matrix(fps: list, metric: str):
    import numpy as np

    n = len(fps)
    mat = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = 1.0 - fp_similarity(fps[i], fps[j], metric=metric)
            mat[i, j] = d
            mat[j, i] = d
    return mat


def _assign_medoid_representatives(labels: list[int], dist_matrix) -> set[int]:
    """Indices of each non-noise cluster's medoid (smallest summed
    distance to the rest of its cluster).
    """
    import numpy as np

    labels_arr = np.array(labels)
    representative_idx: set[int] = set()
    for label in sorted(set(labels)):
        if label == -1:
            continue  # noise (HDBSCAN): no representative
        members = np.where(labels_arr == label)[0]
        if len(members) == 1:
            representative_idx.add(int(members[0]))
            continue
        sub = dist_matrix[np.ix_(members, members)]
        totals = sub.sum(axis=1)
        medoid = members[int(totals.argmin())]
        representative_idx.add(int(medoid))
    return representative_idx


def _store_cluster_tags(
    mset: MoleculeSet, labels: list[int], representative_idx: set[int], *, method: str
) -> None:
    for i, m in enumerate(mset):
        m.tags["cluster_id"] = str(labels[i])
        m.tags["cluster_method"] = method
        m.tags["cluster_representative"] = str(i in representative_idx).lower()


# ---------------------------------------------------------------------------
# Algorithms
# ---------------------------------------------------------------------------


def cluster_butina(
    mset: MoleculeSet, fp_key: str, *, cutoff: float = 0.4, metric: str = "tanimoto"
) -> int:
    """Butina clustering: every cluster member is within ``cutoff``
    distance of the cluster's centroid. Smaller cutoff -> tighter,
    more numerous clusters. Returns the number of clusters found.
    """
    from rdkit.ML.Cluster import Butina

    fps = _get_fingerprints(mset, fp_key)
    n = len(fps)
    dists = _condensed_distance_list(fps, metric)
    clusters = Butina.ClusterData(dists, n, cutoff, isDistData=True)

    labels = [-1] * n
    representative_idx: set[int] = set()
    for cluster_id, members in enumerate(clusters):
        for idx in members:
            labels[idx] = cluster_id
        representative_idx.add(members[0])  # Butina's own centroid choice

    _store_cluster_tags(mset, labels, representative_idx, method="butina")
    return len(clusters)


def cluster_hierarchical(
    mset: MoleculeSet,
    fp_key: str,
    *,
    n_clusters: int | None = None,
    distance_threshold: float | None = None,
    linkage_method: str = "average",
    metric: str = "tanimoto",
) -> int:
    """Agglomerative hierarchical clustering. Provide exactly one of
    ``n_clusters`` or ``distance_threshold`` to decide where to cut
    the tree. Returns the number of clusters found.
    """
    try:
        from scipy.cluster.hierarchy import fcluster, linkage
        from scipy.spatial.distance import squareform
    except ImportError as exc:
        raise ClusteringError(
            "Hierarchical clustering requires the optional 'cluster' extra "
            "(pip install -e '.[cluster]')."
        ) from exc

    if bool(n_clusters) == bool(distance_threshold):
        raise ClusteringError("Specify exactly one of n_clusters or distance_threshold.")

    fps = _get_fingerprints(mset, fp_key)
    dist_matrix = _square_distance_matrix(fps, metric)
    condensed = squareform(dist_matrix, checks=False)
    z = linkage(condensed, method=linkage_method)

    if n_clusters:
        raw_labels = fcluster(z, t=n_clusters, criterion="maxclust")
    else:
        raw_labels = fcluster(z, t=distance_threshold, criterion="distance")
    labels = [int(label) - 1 for label in raw_labels]  # scipy is 1-indexed

    representative_idx = _assign_medoid_representatives(labels, dist_matrix)
    _store_cluster_tags(mset, labels, representative_idx, method="hierarchical")
    return len(set(labels))


def cluster_hdbscan(
    mset: MoleculeSet,
    fp_key: str,
    *,
    min_cluster_size: int = 5,
    metric: str = "tanimoto",
) -> int:
    """Density-based clustering (no cutoff needed); sparse points
    become noise (``cluster_id`` "-1", never a representative).
    Returns the number of non-noise clusters found.
    """
    try:
        from sklearn.cluster import HDBSCAN
    except ImportError as exc:
        raise ClusteringError(
            "HDBSCAN clustering requires the optional 'cluster' extra "
            "(pip install -e '.[cluster]')."
        ) from exc

    fps = _get_fingerprints(mset, fp_key)
    dist_matrix = _square_distance_matrix(fps, metric)
    model = HDBSCAN(min_cluster_size=min_cluster_size, metric="precomputed", copy=False)
    labels = model.fit_predict(dist_matrix).tolist()

    representative_idx = _assign_medoid_representatives(labels, dist_matrix)
    _store_cluster_tags(mset, labels, representative_idx, method="hdbscan")
    return len({label for label in labels if label != -1})
