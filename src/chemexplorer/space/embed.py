"""Chemical space analysis (spec section 13).

Projects a MoleculeSet into 2D via PCA, t-SNE, or UMAP, from either a
previously computed fingerprint (bit vector) or a set of descriptors
(numeric, standardized to zero mean / unit variance before
projection — descriptors live on wildly different scales, e.g. MolWt
vs. FractionCSP3, so this keeps any one from dominating the
projection). Exactly one feature source is required per call.

Results are stored per molecule as ``space_x`` / ``space_y`` /
``space_method`` tags — the same pattern ``clustering`` uses for
``cluster_id`` — so downstream plotting (spec section 14, ``chem plot
annotated-space``) can read them directly, and the whole project
(including these columns) is already exportable via ``chem export``.
:func:`save_embedding_csv` additionally writes the minimal
``ID,X,Y`` CSV spec section 13 describes as the dedicated output
format, for when only the coordinates are wanted.

UMAP needs the optional ``embed`` extra (``pip install -e ".[embed]"``);
PCA/t-SNE only need scikit-learn (installed via the ``cluster`` extra,
since clustering already depends on it — see pyproject.toml).
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from rdkit import DataStructs

from chemexplorer.core.molecule import MoleculeSet
from chemexplorer.descriptors import resolve_descriptor_name

EMBED_METHODS = ["pca", "tsne", "umap"]


class EmbeddingError(Exception):
    """Raised for missing features, bad parameters, or a missing optional dependency."""


# ---------------------------------------------------------------------------
# Feature extraction
# ---------------------------------------------------------------------------


def _fingerprint_matrix(mset: MoleculeSet, fp_key: str) -> np.ndarray:
    rows = []
    for m in mset:
        if fp_key not in m.fingerprints:
            raise EmbeddingError(
                f"Molecule {m.id!r} has no fingerprint '{fp_key}'. "
                f"Run 'chem fingerprint --key {fp_key} ...' first."
            )
        fp = m.fingerprints[fp_key]
        arr = np.zeros((fp.GetNumBits(),), dtype=np.int8)
        DataStructs.ConvertToNumpyArray(fp, arr)
        rows.append(arr)
    return np.array(rows, dtype=float)


def _descriptor_matrix(mset: MoleculeSet, names: list[str]) -> np.ndarray:
    resolved = [resolve_descriptor_name(n) for n in names]
    rows = []
    for m in mset:
        missing = [n for n in resolved if n not in m.descriptors]
        if missing:
            raise EmbeddingError(
                f"Molecule {m.id!r} is missing descriptor(s) {missing}. "
                f"Run 'chem descriptor' first."
            )
        rows.append([float(m.descriptors[n]) for n in resolved])
    matrix = np.array(rows, dtype=float)
    std = matrix.std(axis=0)
    std[std == 0] = 1.0  # avoid divide-by-zero for a constant column
    return (matrix - matrix.mean(axis=0)) / std


def _feature_matrix(
    mset: MoleculeSet, *, fp_key: str | None, descriptor_names: list[str] | None
) -> np.ndarray:
    if bool(fp_key) == bool(descriptor_names):
        raise EmbeddingError(
            "Specify exactly one feature source: a fingerprint key or descriptor names."
        )
    if fp_key:
        return _fingerprint_matrix(mset, fp_key)
    return _descriptor_matrix(mset, descriptor_names)


def _check_enough_points(x: np.ndarray) -> None:
    if x.shape[0] < 3:
        raise EmbeddingError(f"Need at least 3 molecules to embed, got {x.shape[0]}.")


def _store_embedding_tags(mset: MoleculeSet, coords: np.ndarray, *, method: str) -> None:
    for m, (x, y) in zip(mset, coords):
        m.tags["space_x"] = str(float(x))
        m.tags["space_y"] = str(float(y))
        m.tags["space_method"] = method


# ---------------------------------------------------------------------------
# Algorithms
# ---------------------------------------------------------------------------


def embed_pca(
    mset: MoleculeSet,
    *,
    fp_key: str | None = None,
    descriptor_names: list[str] | None = None,
    random_state: int = 42,
) -> None:
    """Linear projection to 2D via PCA."""
    from sklearn.decomposition import PCA

    x = _feature_matrix(mset, fp_key=fp_key, descriptor_names=descriptor_names)
    _check_enough_points(x)
    coords = PCA(n_components=2, random_state=random_state).fit_transform(x)
    _store_embedding_tags(mset, coords, method="pca")


def embed_tsne(
    mset: MoleculeSet,
    *,
    fp_key: str | None = None,
    descriptor_names: list[str] | None = None,
    perplexity: float = 30.0,
    random_state: int = 42,
) -> None:
    """Nonlinear projection to 2D via t-SNE.

    ``perplexity`` is automatically capped below the dataset size
    (t-SNE requires perplexity < n_samples), rather than raising for
    small projects.
    """
    from sklearn.manifold import TSNE

    x = _feature_matrix(mset, fp_key=fp_key, descriptor_names=descriptor_names)
    _check_enough_points(x)
    n = x.shape[0]
    effective_perplexity = min(perplexity, max(1.0, (n - 1) / 3))
    coords = TSNE(
        n_components=2,
        perplexity=effective_perplexity,
        random_state=random_state,
        init="pca",
    ).fit_transform(x)
    _store_embedding_tags(mset, coords, method="tsne")


def embed_umap(
    mset: MoleculeSet,
    *,
    fp_key: str | None = None,
    descriptor_names: list[str] | None = None,
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    random_state: int = 42,
) -> None:
    """Nonlinear projection to 2D via UMAP.

    ``n_neighbors`` is automatically capped below the dataset size,
    same reasoning as t-SNE's perplexity cap.
    """
    try:
        import umap
    except ImportError as exc:
        raise EmbeddingError(
            "UMAP requires the optional 'umap-learn' package "
            "(pip install -e '.[embed]')."
        ) from exc

    x = _feature_matrix(mset, fp_key=fp_key, descriptor_names=descriptor_names)
    _check_enough_points(x)
    n = x.shape[0]
    effective_neighbors = max(2, min(n_neighbors, n - 1))
    reducer = umap.UMAP(
        n_components=2,
        n_neighbors=effective_neighbors,
        min_dist=min_dist,
        random_state=random_state,
    )
    coords = reducer.fit_transform(x)
    _store_embedding_tags(mset, coords, method="umap")


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def save_embedding_csv(mset: MoleculeSet, path: str | Path) -> None:
    """Write the minimal 'ID,X,Y' CSV spec section 13 describes."""
    path = Path(path)
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["ID", "X", "Y"])
        for m in mset:
            if "space_x" not in m.tags or "space_y" not in m.tags:
                raise EmbeddingError(
                    f"Molecule {m.id!r} has no embedding. Run 'chem embed' first."
                )
            writer.writerow([m.id, m.tags["space_x"], m.tags["space_y"]])
