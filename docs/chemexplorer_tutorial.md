# ChemExplorer チュートリアル

`library.smi`(非天然アミノ酸様分子 685件のSMILESリスト、名前列なし)を例に、
ChemExplorerの主要機能を一通り体験します。実際にこのファイルに対して
コマンドを実行した結果をそのまま載せているので、手元でも同じ数字が出るはずです。

```
$ wc -l library.smi
685 library.smi

$ head -3 library.smi
[H]O[C]([O-])[C@@]([H])(N([H])[H])C([H])([H])[H]
[H]O[C]([O-])[C@@]([H])(N([H])[H])C([H])([H])C([H])([H])C([H])([H])N([H])[C](N([H])[H])N([H])[H]
[H]O[C]([O-])C([H])([H])[C@@]([H])([C]([O-])O[H])N([H])[H]
```

明示的な水素・カルボキシラートの電荷まで書かれた形式で、名前は付いていません。
ChemExplorerはこのままインポートでき、IDは自動採番されます。

---

## 0. インストール

```bash
pip install -e .
# クラスタリング(Hierarchical/HDBSCAN)を使うなら:
pip install -e ".[cluster]"
# UMAP embeddingを使うなら:
pip install -e ".[embed]"
# chem plot / chem draw のPDF出力を使うなら:
pip install -e ".[viz]"
```

以降のコマンドはすべて `library.smi` のあるディレクトリで実行します。
`chem` はプロジェクトの状態を、そのディレクトリの `.chemexplorer/` に
保存しながらパイプラインとして動作します。つまり `chem import` → `chem descriptor`
→ … と、別々のコマンド呼び出しをつなげていく設計です。

---

## 1. インポート — `chem import`

```bash
$ chem import library.smi
Imported 685 molecule(s) from library.smi. Project now has 685 molecule(s).

$ chem status
Project: /path/to/.chemexplorer
Molecules: 685
Commands run: 1
  - [...] import {'input_file': 'library.smi', 'format': None, 'append': False, ...}
```

`chem status` はいつでも「今プロジェクトに何があるか」と「これまで何を実行したか」を
教えてくれます。後半で説明する `chem replay`(ワークフロー再現)は、この履歴を使います。

---

## 2. 記述子計算 — `chem descriptor`

RDKitの記述子(全~200種類、または厳選セット)を計算して各分子に付与します。

```bash
$ chem descriptor --core
Computed 17 descriptor(s) for 685 molecule(s).
```

`--core` は MW・LogP・TPSA・HBA/HBD・RotatableBonds・Ring系・FractionCSP3・
FormalCharge・QEDなど17種の厳選セット。`--list` で全記述子名の一覧、
`--only "MW,LogP"` で好きな記述子だけを指定できます(`MW`/`LogP`/`HBA`/`HBD`
などRDKitの正式名と異なる略称もエイリアスとして使えます)。

```bash
$ chem export core_descriptors.csv
$ head -2 core_descriptors.csv
id,name,smiles,MolWt,ExactMolWt,MolLogP,TPSA,NumHAcceptors,NumHDonors,...
c7f9f9dd26f0,c7f9f9dd26f0,C[C@H](N)[C]([O-])O,89.094,89.048,-1.444,69.31,3,2,...
```

`chem export` はプロジェクトの現在の状態(分子+これまで計算した記述子・
タグ・fingerprintすべて)をCSV/TSV/Parquet/SMILES/SDFに書き出します。

---

## 3. 非天然アミノ酸タグ付け — `chem tag`

SMARTSベースのルールエンジンで、backbone長・立体化学(CIP + D/L)・
窒素置換パターン・side chainの性質・官能基を自動でタグ付けします。

```bash
$ chem tag
Tagged 685 molecule(s).
  backbone:   {'none': 23, 'alpha': 649, 'beta': 13}
  chirality:  {'undefined': 81, 'L': 469, 'D': 135}
```

このライブラリは649件がalpha-amino acid、13件がbeta-amino acid、
23件はアミノ酸骨格が見つかりませんでした(側鎖のみのフラグメント等の可能性)。
立体中心を持つ分子のうち、Lが469件、Dが135件です。

窒素の置換パターンも見てみると:

```bash
$ chem export tagged.csv
Exported 685 molecule(s) to tagged.csv.

$ python3 -c "
import csv
from collections import Counter
rows = list(csv.DictReader(open('tagged.csv')))
print(Counter(r['nitrogen'] for r in rows))
"
Counter({'primary': 421, 'secondary': 152, 'n_methyl': 89, 'none': 23})
```

89件がN-メチル化されていることが分かります。

---

## 4. フィルタリング — `chem filter`

ID・名前・SMILES完全一致・SMARTS部分構造・記述子・タグ・metadata・類似度検索に対応しています。
条件は自由に組み合わせられます(AND結合)。

```bash
$ chem filter --tag "chirality=L" --descriptor "MW<200" --dry-run
304/685 molecule(s) match (project not modified).
```

`--dry-run` を付けるとプロジェクトを変更せずに件数だけ確認できます。
実際に絞り込みたいときは `--dry-run` を外します:

```bash
$ chem filter --tag "chirality=L" --descriptor "MW<200"
Filtered project from 685 to 304 molecule(s).
```

これでプロジェクトの中身が304件に**置き換わります**(元の685件には戻りません)。
このチュートリアルではこの後も685件全体を使うので、試しただけなら
`chem import library.smi` を再実行して元に戻してから先に進んでください。

他にも:

```bash
chem filter --smarts "c1ccccc1"              # 芳香環を含む分子
chem filter --smiles "CC(N)C(=O)O"           # 構造完全一致
chem filter --name "something"               # 名前の部分一致
```

---

## 5. Fingerprint計算 — `chem fingerprint`

Morgan/RDKitFP/MACCS/AtomPair/TopologicalTorsionに対応。以降のクラスタリングと
Chemical Space解析はfingerprintを使うので、先に計算しておきます
(685件全体で計算するので、前セクションで絞り込んだままの場合は
`chem import library.smi` で戻しておいてください)。

```bash
$ chem fingerprint --type morgan --radius 2 --bits 2048
Computed 'Morgan_r2_2048' fingerprint for 685 molecule(s).
```

1つのプロジェクトに複数種類のfingerprintを名前(キー)を変えて共存させられます
(例: `--key maccs_variant`)。

---

## 6. クラスタリング — `chem cluster`

Butina(RDKit標準)・Hierarchical(scipy)・HDBSCAN(scikit-learn)の3手法に対応。
ここではButinaで、距離閾値(cutoff)を変えながら試してみます。

```bash
$ chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.4
Found 253 cluster(s) among 685 molecule(s) via butina.

$ chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.78
Found 9 cluster(s) among 685 molecule(s) via butina.
```

cutoffが小さいほど「似ている」の基準が厳しくなり、クラスタ数が増えます。
このチュートリアルでは可視化しやすいよう `--cutoff 0.78`(9クラスタ)を採用します。
各クラスタの代表構造(medoid)も自動で選ばれ、`cluster_representative=true`
というタグが付きます。

---

## 7. Chemical Space解析 — `chem embed` + `chem plot`

fingerprintを2次元に投影(PCA/t-SNE/UMAP)し、クラスタリング結果と合わせて
1枚の図にまとめます。

```bash
$ chem embed --method pca --fp-key Morgan_r2_2048
Embedded 685 molecule(s) via pca.

$ chem plot chemical_space.png --title "685 non-natural amino acids: chemical space (PCA)"
Wrote annotated chemical space plot to chemical_space.png.
```

![chemical space plot](chemical_space.png)

点の色がクラスタ(セクション6)に対応し、各クラスタの代表構造(medoid)が
小さな2D構造として重ねて表示されています。`--label name` を付ければ
各点の近くに名前も表示できます。

---

## 8. 構造描画 — `chem draw`

`single`(1分子)・`grid`(グリッド)・`representatives`(代表構造のみ)の
3モードがあり、SVG/PNG/PDFで出力できます。

代表構造だけを見たいときは:

```bash
$ chem draw representatives representatives.png --legend cluster_id --cols 5
Wrote 9 representative structure(s) to representatives.png.
```

![representative structures](representatives.png)

1分子だけ見たいときはID(または名前)で指定します:

```bash
$ chem draw single c7f9f9dd26f0 single_example.png --size 300
Wrote c7f9f9dd26f0 to single_example.png.
```

![single molecule](single_example.png)

プロジェクト全体、または `--ids` でサブセットを指定してグリッド表示も可能です
(デフォルトで100分子までの安全上限があり、`--max` で変更できます)。

```bash
chem draw grid all_molecules.png --legend none --cols 10 --max 700
```

---

## 9. 外部3Dビューアとの連携 — `chem view`

VMD(デフォルト)・PyMOL・ChimeraX・Avogadroのいずれかを、バックグラウンドで
起動します。プロジェクト内の分子はSMILES由来で2D座標しか持っていないことが
多いので、3D座標が無ければ自動で埋め込んでから(RDKitのETKDG + MMFF94最適化)
渡します。

```bash
chem view c7f9f9dd26f0 --viewer vmd
chem view molecule.sdf --viewer pymol   # 既存ファイルを直接開くことも可能
```

※ビューア本体はChemExplorerに同梱されていないので、事前にインストールして
PATHに通しておく必要があります。見つからない場合は分かりやすいエラーになります。

---

## 10. ワークフローの再現性 — `chem replay`

ここまで実行したコマンドはすべて `.chemexplorer/log.json` に記録されています。
`chem replay --dry-run` で、そのログから再構築される実際のコマンド列を確認できます。

```bash
$ chem replay --dry-run
Would replay 9 step(s):
  1. chem import library.smi --smiles-column smiles --name-column name --replace
  2. chem descriptor --core
  3. chem tag
  4. chem fingerprint --type morgan --radius 2 --bits 2048 --key Morgan_r2_2048
  5. chem cluster --method butina --fp-key Morgan_r2_2048 --metric tanimoto --cutoff 0.78 --linkage average --min-cluster-size 5
  6. chem embed --method pca --fp-key Morgan_r2_2048 --perplexity 30.0 --n-neighbors 15 --min-dist 0.1 --random-state 42
  7. chem plot chemical_space.png --label none --image-size 120 --width 10.0 --height 8.0 --dpi 150 --title 685 non-natural amino acids: chemical space (PCA)
  8. chem draw representatives representatives.png --legend cluster_id --cols 5 --cell-size 200
  9. chem export full_library.csv --format csv
```

`--dry-run` を外せば実際に再実行されます。`--into /path/to/fresh/dir` を付ければ、
今のプロジェクトを変更せず、別のディレクトリに同じ解析を再現できます
(ログに記録されたファイルパスが相対パスの場合、元のディレクトリ基準で解決される
点には注意してください)。

```bash
chem replay                              # その場で再実行
chem replay --into /path/to/fresh/project
```

乱数を使う手法(t-SNE・UMAP・HDBSCAN)もrandom_stateごと記録されるので、
再実行しても同じ結果になります(分子IDだけはimportのたびに新しく採番されるので
そこだけは毎回変わります)。

---

## まとめ

| やりたいこと | コマンド |
|---|---|
| ファイルを読み込む | `chem import <file>` |
| 記述子を計算する | `chem descriptor [--core \| --only ...]` |
| 非天然アミノ酸としてタグ付けする | `chem tag` |
| 条件で絞り込む | `chem filter --descriptor/--tag/--smarts ...` |
| 類似性の指紋を計算する | `chem fingerprint --type morgan ...` |
| 似た分子をグループ分けする | `chem cluster --method butina/hierarchical/hdbscan` |
| 全体を俯瞰する図を作る | `chem embed` → `chem plot` |
| 構造を描く | `chem draw single/grid/representatives` |
| 3Dで見る | `chem view` |
| 解析をやり直す/共有する | `chem replay` |
| 今の状態を確認する | `chem status` |
| 結果を書き出す | `chem export <file>` |

`chem <command> --help` で各コマンドの全オプションを確認できます。
