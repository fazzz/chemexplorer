# ChemExplorer Specification

Version: 0.4 (Draft)

---

# 1. Overview

ChemExplorer は Linux/macOS 向けの
CLIベース Chemoinformatics Workbench である。

大量の化合物ライブラリーを対象として、

- 分子管理
- 検索
- 構造フィルタリング
- 立体化学解析
- 類似性解析
- クラスタリング
- Chemical Space解析
- 分子可視化
- 論文品質の図作成

を一貫して実行する。

---

# 2. Target Compounds

主対象:

- 非天然アミノ酸
- ペプチドビルディングブロック
- Backbone修飾アミノ酸
- Side-chain修飾アミノ酸

対応例:

- α-amino acid
- β-amino acid
- γ-amino acid
- D/L amino acid
- N-methyl amino acid
- cyclic amino acid
- unusual side-chain amino acid

将来的に:

- Drug-like molecules
- Fragment library
- General small molecules

へ拡張する。

---

# 3. Input / Output

## Input

対応形式:

- SMILES
- CSV
- TSV
- MOL
- MOL2
- SDF

---

## Output

### Data

- CSV
- TSV
- Parquet

### Structure

- SVG
- PNG
- PDF

### Chemical Space

- SVG
- PNG
- PDF

---

# 4. Descriptor Calculation

RDKitで計算可能なdescriptorを基本的に全て対応する。

例:

- Molecular Weight
- Exact Mass
- LogP
- TPSA
- HBA
- HBD
- Rotatable Bonds
- Ring descriptors
- Atom counts
- Bond counts
- FractionCSP3
- Formal charge
- Heavy atom count
- QED
- その他RDKit CalcDescriptors対応項目

Descriptorは分子データベースへ保存し、
後から検索・filter条件として利用可能とする。

例:

```
chem filter \
    --MW "<500" \
    --LogP "<5"
```

---

# 5. Fingerprints

対応:

- Morgan
- RDKit Fingerprint
- MACCS
- AtomPair
- Topological Torsion

パラメータ指定可能。

例:

```
chem fingerprint \
    --type Morgan \
    --radius 2 \
    --bits 2048
```

---

# 6. Structural Search & Filtering

対応:

- ID検索
- Name検索
- SMILES検索
- Similarity検索
- SMARTS検索
- Descriptor検索
- Metadata検索

---

# 7. Non-natural Amino Acid Recognition

非天然アミノ酸向けの構造認識モジュールを提供する。

自動タグ付け:

## Backbone

- α-amino acid
- β-amino acid
- γ-amino acid

## Chirality

- D/L
- R/S
- Undefined

## Nitrogen Modification

- Primary amine
- Secondary amine
- N-methyl
- N,N-substitution

## Side Chain

- Aromatic
- Acidic
- Basic
- Sulfur-containing
- Halogenated
- Ring-containing

## Functional Group

- Amide
- Ester
- Carbamate
- Urea
- Sulfonamide
- その他

これらを検索条件として利用可能にする。

例:

```
chem filter \
    --chirality L \
    --n-methyl true \
    --backbone beta
```

---

# 8. Chirality Visualization

立体化学確認を容易にする。

対応:

- 2D wedge表示
- R/S表示
- CIP情報
- 3D構造生成
- 立体中心一覧

---

# 9. Molecular Visualization

## 2D Visualization

RDKitによる描画。

対応:

- Single molecule
- Molecule grid
- Representative structures

出力:

- SVG
- PNG
- PDF


## 3D Visualization

外部ツール連携。

第一候補:

- VMD

用途:

- D/L確認
- 立体配置確認
- ペプチド・アミノ酸構造確認
- コンフォメーション確認


その他候補:

- PyMOL
- ChimeraX
- Avogadro


例:

```
chem view molecule.sdf \
    --viewer vmd
```

---

# 10. CLI Visualization

簡易確認用機能を提供する。

例:

```
chem draw molecule.smi

chem draw grid library.sdf

chem draw representatives.csv
```

用途:

- 構造確認
- ライブラリー確認
- 代表構造確認

---

# 11. Clustering

対応:

- Butina
- Hierarchical clustering
- HDBSCAN

指定:

- Fingerprint
- Similarity metric
- Cutoff

---

# 12. Representative Selection

クラスタ代表構造を選択する。

方法:

- Medoid
- Cluster center
- Maximum similarity
- User selection

出力:

- representative.csv
- representative.smi

---

# 13. Chemical Space Analysis

対応:

- PCA
- t-SNE
- UMAP

保存:

CSV

```
ID,X,Y
```

---

# 14. Annotated Chemical Space

代表ワークフロー。

```
Import

↓

RDKit descriptors

↓

Fingerprint

↓

Filtering

↓

Clustering

↓

Representative selection

↓

UMAP

↓

Chemical Space plot

↓

Representative structure overlay

↓

SVG/PDF export
```

Chemical Space上に:

- 代表構造
- Cluster ID
- Compound ID
- Label

を表示可能。

---

# 15. Workflow Reproducibility

解析条件を保存する。

保存内容:

- Input file
- Descriptor設定
- Fingerprint設定
- Cluster条件
- UMAP条件
- Plot設定

---

# 16. CLI Example

```
chem import library.mol2

chem descriptor

chem fingerprint

chem filter --chirality L

chem cluster

chem embed --method umap

chem plot annotated-space

chem draw representatives

chem export --format csv
```

---

# 17. Development Policy

- CLI First
- Python API
- RDKit backend
- Linux/macOS support
- Scriptable workflow
- Large library support
- Reproducible analysis
- Publication-quality visualization
