# ChemExplorer

CLI-based chemoinformatics workbench for non-natural amino acids and
peptide building blocks, built on RDKit. See `docs/spec.md`（元仕様書）
for the full design.

## Status

Every command and every spec section (1–16) is implemented, plus four
additions beyond the original spec: structure standardization,
Murcko scaffold extraction, tag/descriptor cross-tabulation reporting,
and diversity selection (see below).

- **Core data model** (`chemexplorer.core.molecule`): `Molecule` (RDKit
  `Mol` + id/name/descriptors/fingerprints/tags/metadata) and
  `MoleculeSet` (ordered, ID-indexed collection).
- **I/O** (`chemexplorer.core.io`): read SMILES/CSV/TSV/MOL/MOL2/SDF
  into a `MoleculeSet`; write CSV/TSV/Parquet tables, `.smi`, and SDF.
  `.smi` files auto-detect per line whether it's `SMILES name` or
  `name SMILES` (both conventions are in the wild). `chem import`
  takes one or more paths, and a directory is expanded to every
  matching file inside (sorted by name) — the way to import a
  "one molecule per file" dataset, e.g. a folder of separate `.mol2`
  files, since MOL/MOL2 have no multi-record format the way SDF does;
  `--format` restricts a directory scan to one extension, `--recursive`
  scans subdirectories too.
- **Project persistence** (`chemexplorer.core.project`): a hidden
  `.chemexplorer/` directory in the CWD holds the current molecule set
  (as SDF, IDs preserved) and a JSON command log, so CLI subcommands
  can be run as separate processes and chain together
  (`chem import` → `chem export`, etc.) per spec section 16.
- **Standardization** (`chemexplorer.standardize`; not part of the
  original spec, added afterward): desalt (largest fragment),
  functional-group/charge normalization, reionization, and uncharging
  via RDKit's `MolStandardize`, plus optional canonical-tautomer
  selection. This is the fix for similarity comparisons being thrown
  off by salts, counter-ions, or inconsistent charge/tautomer states —
  run `chem standardize` before `chem descriptor`/`chem fingerprint`.
  Changed molecules keep their original SMILES in
  `metadata['original_smiles']`.
  `chem standardize [--no-desalt] [--no-normalize] [--no-reionize] [--no-uncharge] [--tautomer]`
- **Descriptors** (`chemexplorer.descriptors`): all ~200 RDKit
  descriptors via `Descriptors.CalcMolDescriptors`, plus a curated
  `CORE_DESCRIPTORS` preset matching spec section 4's example list.
  `chem descriptor [--core | --only ...] [--list]`.
- **Fingerprints** (`chemexplorer.fingerprints`): Morgan, RDKit,
  MACCS, AtomPair, TopologicalTorsion via `rdFingerprintGenerator`,
  parametrized by radius/bit size, plus a `similarity()` helper
  (Tanimoto/Dice) for later clustering/search modules.
  `chem fingerprint --type morgan --radius 2 --bits 2048 [--key ...]`.
  A project can hold several fingerprint variants side by side, keyed
  by spec (e.g. `Morgan_r2_2048`) or a custom `--key`.
- **Search / filtering** (`chemexplorer.search`): all seven search
  types from spec section 6 — ID, name (substring), SMILES (exact),
  SMARTS (substructure), descriptor (`"MW<500"`-style expressions),
  tag/metadata (`"chirality=L"` or `"side_chain_topology!=bridged"` —
  both `=` and `!=` accepted), and similarity (against a
  previously computed fingerprint, with type/radius/bits auto-inferred
  from the fingerprint key name). ID and SMARTS also have blacklist
  counterparts, `--exclude-id`/`--exclude-smarts` — handy for
  structural-alert-style filters (`--exclude-smarts` for a pattern
  you want to drop, alongside `--tag`/`--descriptor` for what you want
  to keep). Conditions across categories are AND'ed; `--id` is OR'd
  internally as a whitelist, `--exclude-id` similarly OR'd internally
  as a blacklist.
  `chem filter --descriptor "MW<500" --tag "chirality=L" [--dry-run]`
  replaces the current project with the matching subset (or, with
  `--dry-run`, just reports the match count).
  **`chem export`, `chem draw grid`, and `chem plot` accept this same
  selection vocabulary directly** (`--tag`/`--descriptor`/`--smarts`/
  `--name`/`--smiles`/`--metadata`/`--similar-to`, plus
  `--exclude-smarts`/`--exclude-id`), applied in-memory without
  touching the project — so you can render/export several different
  selections back-to-back without `chem filter` permanently replacing
  the project (and needing a re-import) between them.
  ```
  chem draw grid l_only.png --tag "chirality=L"
  chem draw grid d_only.png --tag "chirality=D"   # same project, no re-import
  chem export bridged.csv --tag "side_chain_topology=bridged"
  chem plot l_only_space.png --tag "chirality=L"  # uses existing chem embed coordinates
  ```
- **Recognition** (`chemexplorer.recognition`): non-natural amino-acid
  tagging (spec section 7) via SMARTS-based rules — backbone length
  (alpha/beta/gamma, first matching N-...-C(=O)OH chain), CIP (R/S)
  plus a D/L heuristic at the alpha carbon (with the classic cysteine
  sulfur-priority exception handled), nitrogen substitution
  (primary/secondary/n_methyl/n,n_substitution, plus a boolean
  `n_substituted` convenience tag), alpha-carbon substitution count
  (`alpha_substitution`: 0 glycine-type / 1 normal / 2 Aib-type,
  derived from Ca's hydrogen count — robust even for a ring fused
  directly at Ca), side-chain topology (`side_chain_topology`:
  `open_chain` / `self_contained_ring` — a ring touching the backbone
  only at Ca, e.g. phenylalanine or a Ca-fused ring / `bridged` — the
  side chain reconnects to a *different* backbone atom, e.g. proline's
  ring also bonding to the backbone nitrogen), side-chain character
  (aromatic/acidic/basic/sulfur/halogenated/ring), and functional
  groups (amide/ester/carbamate/urea/sulfonamide). Verified against
  PubChem reference SMILES for known natural amino acids. Documented
  heuristic limitations are in the module docstring — this isn't a
  full stereochemistry engine. `chem tag` writes these into each
  molecule's tags, ready for `chem filter --tag "chirality=L"`.
- **Reporting** (`chemexplorer.report`; not part of the original spec,
  added afterward): `chem tag`/`chem cluster`/`chem scaffold` each
  print their own single-dimension summary; `chem report` generalizes
  that into an arbitrary N-dimensional cross-tab over any combination
  of tags, descriptors, or metadata fields, sorted by descending
  count and optionally written out as a full CSV.
  ```
  chem report --by chirality --by backbone --by alpha_substitution \
              --by side_chain_topology --by n_substituted --output report.csv
  ```
- **Scaffold extraction** (`chemexplorer.scaffold`; not part of the
  original spec, added afterward): Bemis-Murcko scaffolds (rings +
  linkers, side chains stripped) and generic (skeleton-only,
  all-carbon/all-single-bond) scaffolds via RDKit's
  `Chem.Scaffolds.MurckoScaffold`, answering the "why are these
  similar" question fingerprint/Tanimoto similarity alone doesn't —
  two molecules sharing a scaffold are "the same series" in the usual
  medicinal-chemistry sense. Writes `murcko_scaffold` and
  `murcko_scaffold_generic` (always both), plus `scaffold_id`
  (rank-ordered by frequency, like `cluster_id`) and
  `scaffold_representative` against whichever level `--generic`
  selects, so `chem filter --tag "scaffold_id=0"` works right away.
  `chem draw scaffolds` renders the most common scaffolds themselves
  (not their parent molecules) as a labeled grid.
  ```
  chem scaffold [--generic]
  chem draw scaffolds scaffolds.png --top 20 [--generic]
  ```
- **Clustering** (`chemexplorer.clustering`, spec section 11): Butina
  (RDKit, similarity-threshold), Hierarchical (scipy, cut by
  `n_clusters` or `distance_threshold`), and HDBSCAN
  (scikit-learn, density-based, produces noise points). All three
  work on a previously computed fingerprint and write `cluster_id`,
  `cluster_method`, and `cluster_representative` (the per-cluster
  medoid — a lightweight stand-in for full spec-section-12
  representative selection) into each molecule's tags, so
  `chem filter --tag "cluster_representative=true"` works right away.
  Hierarchical/HDBSCAN need the optional `cluster` extra
  (`pip install -e ".[cluster]"`); Butina doesn't.
  `chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.4`
- **Diversity selection** (`chemexplorer.diversity`; not part of the
  original spec, added afterward): MaxMin
  (`rdkit.SimDivFilters.MaxMinPicker` — pick exactly N maximally
  spread-out molecules) and sphere exclusion (greedily pick a
  molecule, exclude every other molecule within a radius of it,
  repeat — the pick count isn't fixed up front). Both work on a
  previously computed fingerprint and write `diversity_selected`
  (`true`/`false`) and `diversity_method` tags, so
  `chem filter --tag "diversity_selected=true"` works right away.
  This is the complement to `chem cluster`'s medoid selection: picking
  a diverse subset directly, without clustering first.
  ```
  chem diversity --method maxmin --fp-key Morgan_r2_2048 --n 50
  chem diversity --method sphere-exclusion --fp-key Morgan_r2_2048 --radius 0.4
  ```
- **Chemical space** (`chemexplorer.space`, spec section 13): PCA
  (scikit-learn), t-SNE (scikit-learn, perplexity auto-capped for
  small sets), and UMAP (umap-learn, n_neighbors auto-capped).
  Feature source is either a previously computed fingerprint or a
  list of descriptors (standardized before projection) — exactly one
  is required. Results land in each molecule's `space_x` / `space_y`
  / `space_method` tags (same pattern as `cluster_id`), so they're
  already columns in `chem export`; `--output` additionally writes
  the standalone `ID,X,Y` CSV spec section 13 describes.
  UMAP needs the optional `embed` extra
  (`pip install -e ".[embed]"`); PCA/t-SNE only need the `cluster`
  extra (already needs scikit-learn).
  `chem embed --method pca --fp-key Morgan_r2_2048 --output space.csv`
- **Annotated chemical space plot** (`chemexplorer.space.plot`, spec
  section 14): ties together descriptors, fingerprints, filtering,
  clustering, representative selection, and embedding into one
  matplotlib figure — every molecule as a point (colored by
  `cluster_id`, from `chem cluster`) at its `chem embed` coordinates,
  each cluster's medoid rendered as a small 2D structure image
  (`chemexplorer.viz.draw2d`), plus optional ID/name/cluster-ID point
  labels. Exports to SVG/PNG/PDF. Works without clustering too
  (falls back to a single grey "unclustered" group).
  `--representative-style overlay` (default) centers each structure
  image on its point; `--representative-style leader` pushes images
  out around the plot's perimeter instead, each connected back to its
  point by a thin line — use this when `overlay` gets too crowded.
  `--data-output raw.csv` also writes the plot's underlying data (id,
  name, x, y, cluster_id, cluster_representative) as plain CSV, for
  restyling or replotting the same chemical space elsewhere.
  Needs the optional `viz` extra (`pip install -e ".[viz]"`,
  matplotlib).
  ```
  chem plot space.png --label name --title "My library"
  chem plot space.png --representative-style leader
  chem plot space.png --data-output space_data.csv
  ```
- **2D drawing** (`chemexplorer.viz`, spec sections 9-10): single
  molecule, molecule grid, and representative-structure grid (drawing
  only molecules tagged `cluster_representative=true` by
  `chem cluster`). All three export to SVG (RDKit's native vector
  drawer), PNG (RDKit's Cairo raster drawer), or PDF (RDKit SVG
  converted to vector PDF via `cairosvg`, since RDKit has no native
  PDF backend). `chem draw single` resolves a molecule by ID, exact
  name, or unique name substring. This also backs
  `chemexplorer.space.plot`'s representative-structure overlay.
  Needs the optional `viz` extra for PDF output
  (`pip install -e ".[viz]"`; SVG/PNG work without it).
  ```
  chem draw single benzene mol.svg
  chem draw grid library.png --legend name --cols 6
  chem draw representatives reps.pdf --legend cluster_id
  ```
- **External 3D viewer** (`chemexplorer.viz.viewer3d`, spec section
  9): launches VMD (default), PyMOL, ChimeraX, or Avogadro on a
  structure as a detached background process. For a project molecule,
  3D coordinates are generated automatically if it doesn't already
  have them (RDKit ETKDG embedding + MMFF94 optimization) before
  writing a scratch SDF and launching the viewer; for an existing
  file path, it's launched as-is (the spec's own example:
  `chem view molecule.sdf --viewer vmd`). None of these viewers ship
  with ChemExplorer — they must already be installed and on PATH;
  `chem view` gives a clear error naming what it looked for if not.
  ```
  chem view benzene --viewer vmd
  chem view molecule.sdf --viewer pymol
  ```
- **Workflow reproducibility** (`chemexplorer.workflow.replay`, spec
  section 15): `.chemexplorer/log.json` already recorded every
  command's full parameters and a timestamp; `chem replay`
  reconstructs the exact `chem <subcommand> ...` invocation for each
  logged entry and re-runs them in order as separate `chem`
  subprocesses — the same execution model the pipeline actually uses
  (spec section 16). Verified to reproduce identical analytical
  results (descriptors, cluster assignments, representative flags) —
  only the randomly generated molecule IDs differ between runs, as
  expected. `--into DIR` replays into a fresh project directory
  instead of overwriting the current one (relative file paths in the
  log resolve against the *original* directory by default; use
  absolute paths at the time of the original run if you plan to
  `--into` elsewhere). `chem view` is never logged (interactive,
  nothing to reproduce) and is skipped.
  ```
  chem replay --dry-run
  chem replay --into /path/to/fresh/project
  ```
- **CLI** (`chem`, via `click`): every command from the spec, plus
  `standardize`, `scaffold`, `report`, and `diversity` — `import`,
  `export`, `status`, `standardize`, `descriptor`, `fingerprint`,
  `filter`, `tag`, `scaffold`, `report`, `cluster`, `diversity`,
  `embed`, `plot`, `draw`
  (`single`/`grid`/`representatives`/`scaffolds`), `view`, `replay`.

## Install

```bash
pip install -e .
# Parquet export needs the optional extra:
pip install -e ".[parquet]"
# Hierarchical/HDBSCAN clustering needs the optional extra:
pip install -e ".[cluster]"
# UMAP embedding needs the optional extra:
pip install -e ".[embed]"
# chem plot needs the optional extra:
pip install -e ".[viz]"
# (chem draw also uses this extra, but only for PDF output —
# SVG/PNG work without it)
```

## Quick start

```bash
chem import library.smi
chem status
chem export library.csv
```

## Layout

```
src/chemexplorer/
├── core/
│   ├── molecule.py   # Molecule, MoleculeSet
│   ├── io.py          # readers/writers for all spec formats
│   └── project.py     # .chemexplorer/ session persistence for the CLI
├── standardize/
│   └── standardize.py # desalt/normalize/reionize/uncharge/tautomer
├── descriptors/
│   └── rdkit_descriptors.py
├── fingerprints/
│   └── fp.py
├── search/
│   └── filter.py
├── recognition/
│   └── amino_acid.py
├── scaffold/
│   └── murcko.py       # Bemis-Murcko + generic scaffold extraction
├── report/
│   └── summarize.py    # chem report: N-dimensional tag/descriptor cross-tab
├── clustering/
│   └── cluster.py
├── diversity/
│   └── pick.py         # MaxMin / sphere exclusion
├── space/
│   ├── embed.py
│   └── plot.py
├── viz/
│   ├── draw2d.py       # single/grid/representatives, SVG/PNG/PDF
│   └── viewer3d.py     # external 3D viewer launch (VMD/PyMOL/ChimeraX/Avogadro)
├── workflow/
│   └── replay.py       # spec section 15: reconstructs & re-runs logged commands
└── cli/
    └── main.py        # `chem` command group
```

## Tests

```bash
pip install -e ".[dev]"
pytest
```
