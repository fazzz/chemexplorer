# ChemExplorer チュートリアル

`library.smi`(非天然アミノ酸様分子 685件のSMILESリスト、名前列なし)を例に、
ChemExplorerの主要機能を一通り体験します。実際にこのファイルに対して
コマンドを実行した結果をそのまま載せているので、手元でも同じ数字が出るはずです。

```
$ wc -l library.smi
685 library.smi

$ head -3 library.smi
[H]O[C]([O-])[C@@]([H])(N([H])[H])C([H])([H])[H]
[H]O[C]([O-])[C@@]([H])(N([H])[H])C([H])([H])C([H])([H])N([H])[C](N([H])[H])N([H])[H]
[H]O[C]([O-])C([H])([H])[C@@]([H])([C]([O-])O[H])N([H])[H]
```

明示的な水素・カルボキシラートの電荷まで書かれた形式で、名前は付いていません。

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
```

`chem status` はいつでも「今プロジェクトに何があるか」と「これまで何を実行したか」を
教えてくれます。後半で説明する `chem replay`(ワークフロー再現)は、この履歴を使います。

**ファイル形式まわりの補足:**

- `.smi`ファイルは行ごとに`SMILES name`・`name SMILES`のどちらの順序でも
  自動判定して読み込めます(先頭の項目がSMILESとして解釈できなければ
  2番目を試します)。
- 複数ファイル・ディレクトリもまとめて読み込めます。特にMOL/MOL2は
  1ファイル1分子形式(SDFのような複数レコード形式がない)なので、
  「1分子1ファイル」で保存されたデータセットはディレクトリ指定が便利です。

  ```bash
  chem import a.smi b.smi                    # 複数ファイルを結合
  chem import mol2_dir --format mol2          # ディレクトリ内の.mol2を全部
  chem import mol2_dir --format mol2 --recursive  # サブディレクトリも走査
  ```

  ファイル名に分子名が無いMOL/MOL2は、ファイル名がそのまま`name`になります。

---

## 2. 構造の標準化 — `chem standardize`

塩・電荷・官能基の書き方が不揃いだと、後で計算する類似度(fingerprint)が
「本来同じはずの分子」を別物として扱ってしまうことがあります。
`chem standardize`は比較の前に構造を正規化するステップです。

```bash
$ chem standardize
Standardized 685 molecule(s); 33 structure(s) changed.
```

デフォルトでは次の4ステップを実行します: 脱塩(最大フラグメントのみ残す)・
官能基/電荷の正規化・reionize(多価酸の電荷を最も強い酸基に寄せる)・
uncharge(除去可能な電荷の中和)。ニトロ基のような「外してはいけない電荷」は
そのまま残ります。互変異性体の正準化は計算コストと「どれが正解か」の曖昧さが
あるため、デフォルトではオフです(`--tautomer`で有効化)。

このライブラリでは685件中33件の構造が変わりました。例えば:

```bash
$ chem export standardized.csv
$ python3 -c "
import csv
rows = list(csv.DictReader(open('standardized.csv')))
changed = [r for r in rows if r['structure_changed'] == 'true']
print(changed[0]['original_smiles'], '->', changed[0]['smiles'])
"
C[C@H](N)[C]([O-])O -> C[C@H](N)[C](O)O
```

中性のアミノ基とアニオン性のカルボキシ基という不揃いな電荷状態が中和されています。
変化した分子は元のSMILESが`original_smiles`列(metadata)に残るので、
何が変わったか後から追えます。

---

## 3. 記述子計算 — `chem descriptor`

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
```

`chem export` はプロジェクトの現在の状態(分子+これまで計算した記述子・
タグ・fingerprintすべて)をCSV/TSV/Parquet/SMILES/SDFに書き出します。

---

## 4. 非天然アミノ酸タグ付け — `chem tag`

SMARTSベースのルールエンジンで、backbone長・立体化学(CIP + D/L)・
窒素置換パターン・side chainの性質・官能基を自動でタグ付けします。

```bash
$ chem tag
Tagged 685 molecule(s).
  backbone:   {'none': 23, 'alpha': 649, 'beta': 13}
  chirality:  {'undefined': 81, 'L': 469, 'D': 135}
```

649件がalpha-amino acid、13件がbeta-amino acid、23件はアミノ酸骨格が
見つかりませんでした。立体中心を持つ分子のうち、Lが469件、Dが135件です。

---

## 5. Scaffold抽出 — `chem scaffold`

fingerprintの類似度は「似ている」ことは教えてくれますが「なぜ似ているか」
までは教えてくれません。Murcko scaffold(側鎖を取り除いた環+リンカーの骨格)
は、その「なぜ」を構造的に説明する手がかりになります。

```bash
$ chem scaffold
Found 75 distinct scaffold(s) among 685 molecule(s).
Top scaffolds:
   246  (no ring system)
   181  c1ccccc1
    53  C1CCNC1
    17  C1CCCCC1
    15  c1ccc2[nH]ccc2c1
```

246件は環を持たず(脂肪族アミノ酸)、181件がベンゼン環単体の骨格です。
`--generic`を付けると、原子種・結合次数を無視した「環のトポロジーだけ」の
粗いグルーピングになります(ベンゼン環とシクロヘキサンが同じ扱いになる、等)。

各分子には頻度順の`scaffold_id`(最頻出が`"0"`)と、各グループの代表分子を
示す`scaffold_representative`タグが付くので、そのままフィルタに使えます:

```bash
$ chem filter --tag "scaffold_id=1" --dry-run
181/685 molecule(s) match (project not modified).
```

骨格そのものを一覧で見たいときは`chem draw scaffolds`(セクション11で説明)。

---

## 6. フィルタリング — `chem filter`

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
chem filter --tag "scaffold_representative=true"  # 各scaffoldの代表分子だけ
```

---

## 7. Fingerprint計算 — `chem fingerprint`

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

## 8. クラスタリング — `chem cluster`

Butina(RDKit標準)・Hierarchical(scipy)・HDBSCAN(scikit-learn)の3手法に対応。

```bash
$ chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.78
Found 9 cluster(s) among 685 molecule(s) via butina.
```

cutoffが小さいほど「似ている」の基準が厳しくなり、クラスタ数が増えます
(試しに`--cutoff 0.4`にすると253クラスタに分かれます)。各クラスタの代表構造
(medoid)も自動で選ばれ、`cluster_representative=true`というタグが付きます。

---

## 9. 多様性選択 — `chem diversity`

クラスタリングが「似たものをグループ分けする」のに対し、こちらは
「できるだけ多様なサブセットを直接選ぶ」機能です。ライブラリ設計や、
コストの高い後続実験に回す代表セットを選ぶときに使います。

**MaxMin法**(件数を指定): 既に選んだ分子群から最も遠い(=最も違う)分子を
1つずつ貪欲に追加していきます。

```bash
$ chem diversity --method maxmin --fp-key Morgan_r2_2048 --n 20
Selected 20 diverse molecule(s) out of 685 via maxmin.
```

**Sphere Exclusion法**(半径を指定): 分子を1つ選んだら、その周囲(指定半径以内)
の分子を除外し、残りから次を選ぶ、を繰り返します。件数は事前に決めず、
「どれだけ似ていればまとめるか」だけを指定します。

```bash
$ chem diversity --method sphere-exclusion --fp-key Morgan_r2_2048 --radius 0.5
Selected 156 diverse molecule(s) out of 685 via sphere-exclusion.
```

どちらも`diversity_selected`(true/false)と`diversity_method`タグが付くので、
`chem filter --tag "diversity_selected=true"`でそのまま絞り込めます。

---

## 10. Chemical Space解析 — `chem embed` + `chem plot`

fingerprintを2次元に投影(PCA/t-SNE/UMAP)し、クラスタリング結果と合わせて
1枚の図にまとめます。

```bash
$ chem embed --method pca --fp-key Morgan_r2_2048
Embedded 685 molecule(s) via pca.

$ chem plot chemical_space_overlay.png --title "685 non-natural amino acids (standardized)"
Wrote annotated chemical space plot to chemical_space_overlay.png.
```

![chemical space (overlay)](chemical_space_overlay.png)

点の色がクラスタ(セクション8)に対応し、各クラスタの代表構造(medoid)が
小さな2D構造として重ねて表示されています。`--label name` を付ければ
各点の近くに名前も表示できます。

**代表構造が点や互いに重なって見づらいとき**は、`--representative-style leader`
で外周に構造を配置し、実際の座標まで線を引く「callout」形式に変更できます。

```bash
$ chem plot chemical_space_leader.png --representative-style leader --title "Leader-line layout"
Wrote annotated chemical space plot to chemical_space_leader.png.
```

![chemical space (leader line)](chemical_space_leader.png)

**図を別のソフトで作り直したい場合**は、`--data-output`でプロットの元データ
(id/name/x/y/cluster_id/cluster_representative)をCSVで書き出せます。

```bash
chem plot chemical_space_data.png --data-output plot_data.csv
```

---

## 11. 構造描画 — `chem draw`

`single`(1分子)・`grid`(グリッド)・`representatives`(クラスタ代表構造)・
`scaffolds`(頻出scaffold構造)の4モードがあり、SVG/PNG/PDFで出力できます。

代表構造だけを見たいときは:

```bash
$ chem draw representatives representatives.png --legend cluster_id --cols 5
Wrote 9 representative structure(s) to representatives.png.
```

![representative structures](representatives.png)

頻出scaffoldそのもの(親分子ではなく骨格構造)を見たいときは:

```bash
$ chem draw scaffolds scaffolds.png --top 10
Wrote 10 scaffold(s) to scaffolds.png.
```

![top scaffolds](scaffolds.png)

1分子だけ見たいときはID(または名前)で指定します:

```bash
$ chem draw single 52238cbe345e single_example.png --size 300
Wrote 52238cbe345e to single_example.png.
```

![single molecule](single_example.png)

プロジェクト全体、または `--ids` でサブセットを指定してグリッド表示も可能です
(デフォルトで100分子までの安全上限があり、`--max` で変更できます)。

```bash
chem draw grid all_molecules.png --legend none --cols 10 --max 700
```

---

## 12. 外部3Dビューアとの連携 — `chem view`

VMD(デフォルト)・PyMOL・ChimeraX・Avogadroのいずれかを、バックグラウンドで
起動します。プロジェクト内の分子はSMILES由来で2D座標しか持っていないことが
多いので、3D座標が無ければ自動で埋め込んでから(RDKitのETKDG + MMFF94最適化)
渡します。

```bash
chem view 52238cbe345e --viewer vmd
chem view molecule.sdf --viewer pymol   # 既存ファイルを直接開くことも可能
```

※ビューア本体はChemExplorerに同梱されていないので、事前にインストールして
PATHに通しておく必要があります。見つからない場合は分かりやすいエラーになります。

---

## 13. ワークフローの再現性 — `chem replay`

ここまで実行したコマンドはすべて `.chemexplorer/log.json` に記録されています。
`chem replay --dry-run` で、そのログから再構築される実際のコマンド列を確認できます。

```bash
$ chem replay --dry-run
Would replay 18 step(s):
  1. chem import library.smi --smiles-column smiles --name-column name --replace
  2. chem standardize
  3. chem descriptor --core
  4. chem tag
  5. chem scaffold
  6. chem export tagged_scaffold.csv --format csv
  7. chem fingerprint --type morgan --radius 2 --bits 2048 --key Morgan_r2_2048
  8. chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.78 ...
  9. chem diversity --method maxmin --fp-key Morgan_r2_2048 --n 20 ...
  10. chem diversity --method sphere-exclusion --fp-key Morgan_r2_2048 --radius 0.5 ...
  11. chem diversity --method maxmin --fp-key Morgan_r2_2048 --n 20 ...
  12. chem embed --method pca --fp-key Morgan_r2_2048 ...
  13. chem plot chemical_space_overlay.png --representative-style overlay ...
  14. chem plot chemical_space_leader.png --representative-style leader ...
  15. chem plot chemical_space_data.png --data-output plot_data.csv ...
  16. chem draw representatives representatives.png --legend cluster_id --cols 5 ...
  17. chem draw scaffolds scaffolds.png --top 10 ...
  18. chem draw single 52238cbe345e single_example.png --size 300
```

`--dry-run`を外せば実際に再実行されます。ログには**実際にやったこと全部**
(このチュートリアルのように多様性選択を2手法試した、という試行錯誤も含めて)
がそのまま残る、という点は覚えておくと便利です。

`--into /path/to/fresh/dir` を付ければ、今のプロジェクトを変更せず、別のディレクトリに
同じ解析を再現できます(ログに記録されたファイルパスが相対パスの場合、
元のディレクトリ基準で解決される点には注意してください)。

```bash
chem replay                              # その場で再実行
chem replay --into /path/to/fresh/project
```

乱数を使う手法(t-SNE・UMAP・HDBSCAN・MaxMin)もseed/random_stateごと記録される
ので、再実行しても同じ結果になります(分子IDだけはimportのたびに新しく採番
されるのでそこだけは毎回変わります)。

---

## まとめ

| やりたいこと | コマンド |
|---|---|
| ファイルを読み込む(複数/ディレクトリ可) | `chem import <path>...` |
| 塩・電荷・互変異性体を揃える | `chem standardize` |
| 記述子を計算する | `chem descriptor [--core \| --only ...]` |
| 非天然アミノ酸としてタグ付けする | `chem tag` |
| 骨格(scaffold)でグルーピングする | `chem scaffold [--generic]` |
| 条件で絞り込む | `chem filter --descriptor/--tag/--smarts ...` |
| 類似性の指紋を計算する | `chem fingerprint --type morgan ...` |
| 似た分子をグループ分けする | `chem cluster --method butina/hierarchical/hdbscan` |
| 多様なサブセットを直接選ぶ | `chem diversity --method maxmin/sphere-exclusion` |
| 全体を俯瞰する図を作る | `chem embed` → `chem plot` |
| 構造を描く | `chem draw single/grid/representatives/scaffolds` |
| 3Dで見る | `chem view` |
| 解析をやり直す/共有する | `chem replay` |
| 今の状態を確認する | `chem status` |
| 結果を書き出す | `chem export <file>` |

`chem <command> --help` で各コマンドの全オプションを確認できます。
