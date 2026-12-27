# RP00: ESOL 水溶解度予測

[English README](./README.md)

この repro は、Delaney (2004) の ESOL 線形モデルを EasyMolKit、MATLAB、RDKit 記述子で公開データ上に再配置したものです。
ESOL 系 RP の基準線として、4 記述子線形モデルでどこまで再現できるかと、公開 MoleculeNet ESOL 表で期待される精度帯を記録します。

---

## Key Takeaway

- この RP は、Delaney (2004) の元環境をそのまま復元したものではなく、公開 MoleculeNet ESOL 表と RDKit 記述子定義で ESOL の考え方を再現したものです。
- 代表的な 5-fold CV 結果は `RMSE ~= 1.02`、pooled out-of-fold `R^2 ~= 0.76` です。
- Delaney (2004) との厳密な係数一致や実測値一致は期待していません。主因は、記述子定義と公開データセットのスコープが原論文と異なるためです。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp00_esol/rp00_esol_pilot.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 基本セットアップ以外は不要 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 23 s |
| 論文との主な違い | 公開 MoleculeNet 表と RDKit 記述子を使い、in-sample fit ではなく 5-fold CV で評価 |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Delaney, J.S. (2004). ESOL: Estimating Aqueous Solubility Directly from Molecular Structure. *J. Chem. Inf. Comput. Sci.* 44(3):1000-1005. |
| DOI | [10.1021/ci034243x](https://doi.org/10.1021/ci034243x) |
| タスク | 水溶解度予測 (`logS`, mol/L) |
| モデル | 4 分子記述子による線形回帰 |
| データ | MoleculeNet ESOL（総数 `1,128` 分子。filter 後の回帰件数は run により減少し得る） |
| まとめ | 5-fold CV の誤差は Delaney の報告値と同じ程度の大きさ。評価方法が異なるため同条件比較ではない |

---

## What This Reproduction Covers

このスクリプトは、次の 4 記述子を使う標準的な ESOL ワークフローを再現します。

- `LogP`
- `MolWt`
- `NumRotatableBonds`
- `AromaticProportion`

また、原論文との差として次の 2 点を明示します。

- Delaney の `clogP` と RDKit の `MolLogP` は同一ではありません。
- 公開 MoleculeNet / DeepChem ESOL 表は `1,128` 件であり、原論文の学習系 `2,874` 件とは別物です。よく引用される `1,144` 件は Supporting Information の "small" subset を指します。

そのため、この RP は「ESOL の考え方を公開データ上で再現したもの」であり、原論文の実験環境をそのまま再構成したものではありません。

---

## Environment

実行後、ローカル環境スナップショットを `result/runs/<timestamp>/lock_snapshot.json` に保存します。
`result/runs/...` はスクリプトを実行すると手元に作られる出力で、リポジトリには含まれません。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| Toolbox | Statistics and Machine Learning Toolbox |

### Descriptor Definitions

| 記述子 | ツール | 定義 |
|---|---|---|
| LogP | RDKit `Descriptors.MolLogP` | Crippen-Wildman `MolLogP`。Delaney の元論文で使われた `clogP` とは同一ではない |
| MolWt | RDKit `Descriptors.MolWt` | 暗黙水素を含む平均分子量（IUPAC atomic weights） |
| NumRotatableBonds | RDKit `rdMolDescriptors.CalcNumRotatableBonds` | strict SMARTS に基づく rotatable bond 数 |
| AromaticProportion | `pyrun` batch | 芳香族原子数 / heavy atom 数 |

---

## Data

- **Source**: DeepChem / MoleculeNet `delaney-processed.csv`
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv`
- **License**: 論文の補足データの ACS Figshare レコードでは CC-BY-NC 4.0（非営利）。DeepChem は CSV に MIT と表示。[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照
- **Cache path**: `data/benchmark/esol.csv`
- **全データ件数**: `1,128` 分子
- **原論文件数メモ**: Delaney (2004) は複数 subset 合計で `2,874` 件を学習に用いており、`1,144` 件はそのうち Supporting Information に出る "small" subset です
- **実際の回帰件数**: SMILES パース失敗や descriptor NaN 除外後の件数。run 後に `metrics.json` の `n_molecules` と `excluded.csv` を参照

---

## How to Run

MATLAB でプロジェクトルートから次を実行します。

```matlab
run("repro/rp00_esol/rp00_esol_pilot.m")
```

中間結果を確認したい場合は、スクリプトを開いて section ごとに実行しても構いません。

前提条件:

- EasyMolKit の依存関係が導入済みである
- `emk.setup.initPython()` がローカル環境で正常に動く
- 設定済み Python 環境に RDKit が入っている

メインスクリプト:

```text
repro/rp00_esol/rp00_esol_pilot.m
```

処理の流れ:

| Section | 内容 |
|---|---|
| Section 0 | セットアップと環境情報取得 |
| Section 1 | ESOL データセット読込とデータハッシュ計算 |
| Section 2 | SMILES パースと記述子計算 |
| Section 3 | 全分子で線形回帰モデルを学習 |
| Section 4 | 5-fold cross-validation 実行 |
| Section 5 | 受入指標の要約 |
| Section 6 | 実行結果保存 |

---

## Result

代表的な結果（[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) の R2026b 再実行の値と、そこに示す桁で一致します）:

| 指標 | 値 | 注記 |
|---|---|---|
| RMSE（全データ fit） | `1.0116` | 記述用 |
| R^2（全データ fit） | `0.7680` | 記述用 |
| RMSE（5-fold CV, pooled OOF） | 約 `1.02` | 後続 ESOL RP でも使う主要な精度要約 |
| RMSE（5-fold CV, fold average） | `1.0166 +/- 0.0243` | fold 間ばらつきの参照値 |
| R^2（5-fold CV, pooled OOF） | 約 `0.76` | 主要な CV 指標 |

解釈:

- 誤差は原論文と同じ程度の大きさです（同条件比較ではありません）。
- 原論文の `R^2 = 0.72`（Table 1, `n = 2,874`）と `R^2 = 0.69`（Table 3, 融点既知 `1,305` 件の GSE 比較用 subset）は、いずれも学習データに対する in-sample fit であり、held-out 指標ではありません。
- 原論文は別途、`528` 件の blind test に対して `R^2 = 0.55`、`SE = 0.96`、`AAE = 0.83` も報告しています。RP00 の pooled OOF `R^2` (`~0.76`) は数値上これを上回りますが、データスコープ、記述子定義、評価プロトコルが異なるため、同条件比較ではありません。
- 係数の向きはおおむね一致していますが、大きさまでは一致しません。

代表 run の係数例:

```text
(Intercept)  +0.255
LogP         -0.745
MolWt        -0.0065
RotBonds     +0.0026
AroProp      -0.422
```

---

## Verification

この RP は ESOL ワークフローに対する baseline calibration run であり、RP00 自体の pass/fail 判定ではありません。
ここで置いている目安は、公開 MoleculeNet/RDKit 条件に対して EasyMolKit が定めたものです。

| 指標 | 実用上の目安 |
|---|---|
| 5-fold CV RMSE | `<= 1.20` |
| 5-fold CV R^2 | `>= 0.75` |

これらの目安は、代表 run (`RMSE ~= 1.02`, `R^2 ~= 0.76`) より少し緩く置いた下限です。
原論文の実測値をそのまま閾値化したものではありません。

---

## Discussion

### 原論文との主な差分

| 差分 | 詳細 |
|---|---|
| LogP 実装差 | Delaney は別系統の `clogP`、本 RP は RDKit Crippen-Wildman `MolLogP` を使用 |
| データスコープ | 原論文の学習系は複数 subset 合計 `2,874` 件、本 RP は MoleculeNet 版 `1,128` 件 |
| 評価方法 | 論文は in-sample fit（Table 1 の `R^2 = 0.72`、Table 3 の融点既知 `1,305` 件 subset の `R^2 = 0.69`）に加え、`528` 件 blind test の `R^2 = 0.55` も報告しているのに対し、本 RP は 5-fold CV を主に記述 |
| Rotatable bond 定義 | RDKit strict 定義は論文中の暗黙的定義と一致しない可能性がある |

### 係数一致が不完全な理由

- `LogP` は有力な差分要因の一つですが、それだけで全ての係数差は説明しきれません。
- `NumRotatableBonds` と `AromaticProportion` の乖離も大きく、記述子定義差とデータスコープ差の寄与を考える必要があります。
- 公開データセット版と論文データとの差も、fit と係数の両方を動かします。

### 実務上の見方

EasyMolKit 上で簡潔な公開 ESOL ベースラインが欲しいなら、この RP は有用です。
より高い ESOL 精度を狙うなら、この 4 記述子モデルに厳密一致を求めるより、後続 RP を参照してください。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp00_esol_pilot.m` | 再現スクリプト |
| `lock_template.json` | 実行メタデータのテンプレート |

スクリプト実行後は `result/runs/<ts>/` 以下に metrics、predictions、environment snapshot などのローカル成果物が生成されます。
