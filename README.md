# ChemExplorer

CLI-based chemoinformatics workbench for non-natural amino acids and
peptide building blocks, built on RDKit. Part of a series alongside
[BioExplorer](../bioexplorer) (sequences) and [ProteinExplorer](../proteinexplorer)
(static 3D structures).

See [`docs/spec.md`](docs/spec.md) for the original design spec and
[`TUTORIAL.md`](TUTORIAL.md) for a full walkthrough on real data.

## Install

```bash
uv venv
uv pip install -e .
```

Optional extras, installed as needed:

| Extra | Adds | Needed for |
|---|---|---|
| `cluster` | scipy, scikit-learn | Hierarchical/HDBSCAN clustering, MaxMin/sphere-exclusion diversity selection |
| `embed` | scikit-learn, umap-learn | UMAP embedding (PCA/t-SNE only need `cluster`) |
| `viz` | matplotlib, cairosvg | `chem plot`; PDF output for `chem plot`/`chem draw` |
| `parquet` | pyarrow | Parquet export |
| `dev` | pytest | Running the test suite |

```bash
uv pip install -e ".[cluster,embed,viz,parquet,dev]"   # everything
```

## Quick start

```bash
chem import library.smi
chem standardize
chem descriptor --core
chem tag
chem fingerprint --type morgan --radius 2 --bits 2048
chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.4
chem embed --method pca --fp-key Morgan_r2_2048
chem plot chemical_space.png
```

Every command's options: `chem <command> --help`. Full walkthrough with
real output on a 685-molecule library: [`TUTORIAL.md`](TUTORIAL.md).

## Status

Every spec command (import/export/status, descriptor, fingerprint,
filter, tag, cluster, embed, plot, draw, view, replay) is implemented,
plus post-spec additions: `standardize`, `scaffold`, `diversity`,
`report`, and non-destructive `--tag`/`--descriptor`/`--smarts`/...
selection on `export`/`draw grid`/`plot` (so you can render several
different selections without `chem filter` permanently replacing the
project between them).

## Layout

```
src/chemexplorer/
├── core/            # Molecule/MoleculeSet, I/O, .chemexplorer/ project state
├── standardize/      # desalt/normalize/reionize/uncharge/tautomer
├── descriptors/       # RDKit descriptors
├── fingerprints/       # Morgan/RDKitFP/MACCS/AtomPair/TopologicalTorsion
├── search/            # chem filter's predicate language (=, !=, --exclude-*)
├── recognition/        # non-natural amino acid tagging (backbone/chirality/...)
├── scaffold/           # Murcko scaffold extraction
├── report/             # N-dimensional tag/descriptor cross-tabulation
├── clustering/          # Butina/Hierarchical/HDBSCAN
├── diversity/           # MaxMin/sphere exclusion
├── space/               # PCA/t-SNE/UMAP embedding + annotated space plot
├── viz/                 # 2D drawing (single/grid/representatives/scaffolds), 3D viewer launch
├── workflow/             # chem replay
└── cli/                 # `chem` command group
```

## Tests

```bash
uv pip install -e ".[dev]"
pytest
```

254 tests. Tests for optional-extra-only features skip cleanly via
`pytest.importorskip` when their extra isn't installed (verified: 221
passed / 9 skipped with no extras, 254 passed with all of them).
`.github/workflows/test.yml` runs a `core` (no extras) and `full` (all
extras) job on every push/PR to `main`.
