# ChemExplorer チュートリアル

`library.smi`(非天然アミノ酸様分子 685件のSMILESリスト、名前列なし)を例に、
ChemExplorerの機能を一通り体験します。実際にこのファイルに対してコマンドを
実行した結果をそのまま載せているので、手元でも同じ数字が出るはずです。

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
uv venv
uv pip install -e .
# 追加機能(後述)を全部使うなら:
uv pip install -e ".[cluster,embed,viz,parquet,dev]"
```

このファイルはリポジトリの `examples/library/library.smi` にあります。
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
教えてくれます。

**ファイル形式まわりの補足:**

- `.smi`ファイルは行ごとに`SMILES name`・`name SMILES`のどちらの順序でも
  自動判定して読み込めます。
- 複数ファイル・ディレクトリもまとめて読み込めます。MOL/MOL2は1ファイル1分子
  形式なので、「1分子1ファイル」のデータセットはディレクトリ指定が便利です。

  ```bash
  chem import a.smi b.smi                          # 複数ファイルを結合
  chem import mol2_dir --format mol2 --recursive     # ディレクトリ内を再帰的に
  ```

---

## 2. 構造の標準化 — `chem standardize`

塩・電荷・官能基の書き方が不揃いだと、後で計算する類似度(fingerprint)が
「本来同じはずの分子」を別物として扱ってしまうことがあります。

```bash
$ chem standardize
Standardized 685 molecule(s); 33 structure(s) changed.
```

デフォルトは脱塩(最大フラグメントのみ)・官能基/電荷の正規化・reionize・
uncharge(除去可能な電荷の中和)の4ステップ。互変異性体の正準化は
`--tautomer`でオプトイン。変化した分子は元のSMILESが`metadata`の
`original_smiles`に残ります。例:

```
C[C@H](N)[C]([O-])O -> C[C@H](N)[C](O)O
```

中性のアミノ基とアニオン性のカルボキシ基という不揃いな電荷状態が中和されています。

---

## 3. 記述子計算 — `chem descriptor`

```bash
$ chem descriptor --core
Computed 17 descriptor(s) for 685 molecule(s).
```

`--core`はMW・LogP・TPSA・HBA/HBD・RotatableBonds・Ring系・FractionCSP3・
FormalCharge・QEDなど17種の厳選セット。`--list`で全記述子名(~200種)の一覧、
`--only "MW,LogP"`で好きな記述子だけを指定できます(`MW`/`LogP`/`HBA`/`HBD`
などRDKitの正式名と異なる略称もエイリアスとして使えます)。

---

## 4. 非天然アミノ酸タグ付け — `chem tag`

```bash
$ chem tag
Tagged 685 molecule(s).
  backbone:   {'none': 23, 'alpha': 649, 'beta': 13}
  chirality:  {'undefined': 81, 'L': 469, 'D': 135}
```

SMARTSベースのルールエンジンで、以下をすべて自動タグ付けします:

| タグ | 内容 |
|---|---|
| `backbone` | alpha / beta / gamma / none(主鎖の型) |
| `chirality` / `cip` | L / D / undefined(D/L判定 + 生のCIP R/S) |
| `nitrogen` / `n_substituted` | primary/secondary/n_methyl/n,n_substitution + 置換有無の真偽値 |
| `alpha_substitution` | 0(グリシン型)/ 1(通常)/ 2(Aib型、Cα無置換水素) |
| `side_chain_topology` | open_chain / self_contained_ring / bridged(プロリンのように主鎖の別原子にも環が繋がるケース) |
| `side_chain_*` | aromatic/acidic/basic/sulfur/halogenated/ring の真偽値 |
| `has_*` | amide/ester/carbamate/urea/sulfonamideの真偽値 |

---

## 5. Scaffold抽出 — `chem scaffold`

Murcko scaffold(側鎖を取り除いた環+リンカーの骨格)で、「なぜ似ているか」を
構造的にグルーピングします。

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

`--generic`で環のトポロジーだけの粗いグルーピングになります(ベンゼン環と
シクロヘキサンが同じ扱いになる、等)。各分子には頻度順の`scaffold_id`と、
代表分子を示す`scaffold_representative`タグが付きます。

---

## 6. 集計 — `chem report`

タグ・記述子・metadataを任意の組み合わせでクロス集計できます。

```bash
$ chem report --by chirality --by backbone --by alpha_substitution \
              --by side_chain_topology --by n_substituted --top 5
chirality / backbone / alpha_substitution / side_chain_topology / n_substituted  (total 685 molecule(s), 27 distinct combination(s))
    194  L / alpha / 1 / self_contained_ring / false
    101  L / alpha / 1 / open_chain / false
     80  L / alpha / 1 / bridged / true
     38  D / alpha / 1 / open_chain / false
     33  D / alpha / 1 / self_contained_ring / false
  ... and 22 more combination(s); use --output for the full table.
```

`--output report.csv`で全組み合わせをCSVに書き出せます。

---

## 7. フィルタリング — `chem filter`

ID・名前・SMILES完全一致・SMARTS部分構造・記述子・タグ・metadata・類似度検索に対応。
条件はAND結合、`--exclude-smarts`/`--exclude-id`はブラックリスト、
タグ/metadataは`=`(一致)と`!=`(除外)の両方が使えます。

```bash
$ chem filter --tag "chirality=L" --descriptor "MW<200" --dry-run
304/685 molecule(s) match (project not modified).

$ chem filter --tag "side_chain_topology!=bridged" --dry-run
564/685 molecule(s) match (project not modified).

$ chem filter --exclude-smarts "c1ccccc1" --dry-run
447/685 molecule(s) match (project not modified).
```

`--dry-run`なしで実行すると、プロジェクトの中身がマッチしたものに
**置き換わります**(元に戻すには再import)。

**この置き換えを避けたいとき**は、`chem export`・`chem draw grid`・`chem plot`
が同じ選択語彙を非破壊(プロジェクトを変更しない)で受け付けます:

```bash
chem draw grid l_only.png --tag "chirality=L"   # プロジェクトは685件のまま
chem draw grid d_only.png --tag "chirality=D"   # 再importなしで続けて別条件
```

---

## 8. Fingerprint計算 — `chem fingerprint`

```bash
$ chem fingerprint --type morgan --radius 2 --bits 2048
Computed 'Morgan_r2_2048' fingerprint for 685 molecule(s).
```

Morgan/RDKitFP/MACCS/AtomPair/TopologicalTorsionに対応。以降のクラスタリング・
多様性選択・Chemical Space解析はこのfingerprintを使います。

---

## 9. クラスタリング — `chem cluster`

```bash
$ chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.78
Found 9 cluster(s) among 685 molecule(s) via butina.
```

Butina(RDKit標準)・Hierarchical(scipy)・HDBSCAN(scikit-learn)の3手法。
各クラスタの代表構造(medoid)が`cluster_representative=true`というタグ付きで
自動選出されます。

---

## 10. 多様性選択 — `chem diversity`

クラスタリングが「グループ分け」なのに対し、こちらは「多様なサブセットを
直接選ぶ」機能です。

```bash
$ chem diversity --method maxmin --fp-key Morgan_r2_2048 --n 20
Selected 20 diverse molecule(s) out of 685 via maxmin.

$ chem diversity --method sphere-exclusion --fp-key Morgan_r2_2048 --radius 0.5
Selected 156 diverse molecule(s) out of 685 via sphere-exclusion.
```

MaxMinは件数指定、Sphere Exclusionは半径指定(件数は結果として決まる)。
`diversity_selected`/`diversity_method`タグが付き、`chem filter`で使えます。

---

## 11. Chemical Space解析 — `chem embed` + `chem plot`

```bash
$ chem embed --method pca --fp-key Morgan_r2_2048
Embedded 685 molecule(s) via pca.

$ chem plot chemical_space.png --title "685 non-natural amino acids (standardized)"
Wrote annotated chemical space plot to chemical_space.png.
```

![chemical space](examples/library/outputs/chemical_space.png)

点の色はクラスタ、小さな2D構造は各クラスタの代表構造(medoid)です。
代表構造が重なって見づらいときは`--representative-style leader`で外周に
配置し線で結ぶレイアウトに変更できます:

```bash
chem plot chemical_space_leader.png --representative-style leader
```

![chemical space (leader line)](examples/library/outputs/chemical_space_leader.png)

図を別ソフトで作り直したい場合は`--data-output`でプロットの元データ
(id/name/x/y/cluster_id/cluster_representative)をCSVに書き出せます。

---

## 12. 構造描画 — `chem draw`

`single`・`grid`・`representatives`・`scaffolds`の4モード、SVG/PNG/PDF出力。

```bash
chem draw representatives representatives.png --legend cluster_id --cols 5
chem draw scaffolds scaffolds.png --top 10
chem draw single <id> single_example.png --size 300
```

| ![representatives](examples/library/outputs/representatives.png) | ![scaffolds](examples/library/outputs/scaffolds.png) | ![single](examples/library/outputs/single_example.png) |
|---|---|---|

---

## 13. 外部3Dビューア — `chem view`

VMD(デフォルト)・PyMOL・ChimeraX・Avogadroをバックグラウンドで起動します。
3D座標が無ければ自動で埋め込みます(RDKit ETKDG + MMFF94最適化)。

```bash
chem view <id> --viewer vmd
chem view molecule.sdf --viewer pymol   # 既存ファイルを直接開くことも可能
```

ビューア本体は同梱されていないので事前にインストールが必要です。

---

## 14. ワークフローの再現性 — `chem replay`

実行したコマンドはすべて`.chemexplorer/log.json`に記録されています。

```bash
$ chem replay --dry-run
Would replay 20 step(s):
  1. chem import library.smi --smiles-column smiles --name-column name --replace
  2. chem standardize
  3. chem descriptor --core
  4. chem tag
  5. chem scaffold
  6. chem report --by chirality --by backbone --by alpha_substitution ...
  7. chem fingerprint --type morgan --radius 2 --bits 2048 --key Morgan_r2_2048
  8. chem cluster --method butina --fp-key Morgan_r2_2048 --cutoff 0.78 ...
  9. chem diversity --method maxmin --fp-key Morgan_r2_2048 --n 20 ...
  ...
```

`--dry-run`を外せば実行、`--into /path/to/fresh/dir`で別ディレクトリに
同じ解析を再現できます。乱数を使う手法もseedごと記録されるので結果は
再現可能です(分子IDだけはimportのたびに新規採番されるので毎回変わります)。

---

## まとめ

| やりたいこと | コマンド |
|---|---|
| ファイルを読み込む(複数/ディレクトリ可) | `chem import <path>...` |
| 塩・電荷・互変異性体を揃える | `chem standardize` |
| 記述子を計算する | `chem descriptor [--core \| --only ...]` |
| 非天然アミノ酸としてタグ付けする | `chem tag` |
| 骨格(scaffold)でグルーピングする | `chem scaffold [--generic]` |
| 任意次元で集計する | `chem report --by ... [--output csv]` |
| 条件で絞り込む(=/!=/exclude対応) | `chem filter --descriptor/--tag/--smarts/--exclude-*` |
| 類似性の指紋を計算する | `chem fingerprint --type morgan ...` |
| 似た分子をグループ分けする | `chem cluster --method butina/hierarchical/hdbscan` |
| 多様なサブセットを直接選ぶ | `chem diversity --method maxmin/sphere-exclusion` |
| 全体を俯瞰する図を作る | `chem embed` → `chem plot` |
| 構造を描く | `chem draw single/grid/representatives/scaffolds` |
| 3Dで見る | `chem view` |
| 解析をやり直す/共有する | `chem replay` |
| 今の状態を確認する | `chem status` |
| 結果を書き出す | `chem export <file>` |

`chem export`・`chem draw grid`・`chem plot`は`chem filter`と同じ選択オプション
(`--tag`/`--descriptor`/`--smarts`/`--exclude-*`等)を非破壊で受け付けるので、
プロジェクトを変更せずに条件を変えて何度でも出力できます。

`chem <command> --help`で各コマンドの全オプションを確認できます。
