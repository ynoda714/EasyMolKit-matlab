# RP07: Lipophilicity LogD 回帰

[English README](./README.md)

この repro は、MoleculeNet Lipophilicity 回帰ベンチマークを EasyMolKit/MATLAB 上で Morgan ECFP4 フィンガープリントと Random Forest 回帰により再構成するものです。あわせて、MATLAB 主系統を canonical な受け入れ経路として定義し、cross-language check、split-protocol check、DeepChem primary-source audit は主判定ではなく補助診断として扱います。

---

## Key Takeaway

- RP07 の canonical 結果は `rp07_lipophilicity.m` にある MATLAB `TreeBagger` 経路であり、pooled OOF RMSE で評価します。
- 代表的な検証済み run では `RMSE CV = 0.8464` で、現在の受け入れ閾値 `<= 0.90` を満たします。
- cross-language comparison や primary-source audit は解釈には有用ですが、Wu et al. の Lipophilicity benchmark 値の歴史的コード経路を RP07 が完全に証明したとは扱いません。

### Minimal Code Example

```matlab
mdl = TreeBagger(100, XTrain, yTrain, ...
    "Method", "regression", ...
    "NumPredictorsToSample", round(size(XTrain, 2) / 3), ...
    "MinLeafSize", 5);
```

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| タスク | pH 7.4 における lipophilicity `LogD` の回帰 |
| モデル | Morgan ECFP4 (`radius=2`, `nBits=2048`) を用いた MATLAB `TreeBagger`、`nTrees=100`、`NumPredictorsToSample=round(nBits/3)`、`MinLeafSize=5` |
| データ | MoleculeNet Lipophilicity / ChEMBL (`4,200` 分子) |
| 原典の文脈 | MoleculeNet Table 1 は Lipophilicity を `4,200` compounds・random split・RMSE として掲載する。Table 3 の Lipophilicity best conventional は `XGBoost: 0.799`、best graph-based は `GC: 0.655` であり、本 RP は `0.655` を Random Forest benchmark としては扱わない |
| 要点 | canonical な MATLAB Random Forest 経路は再現可能でこの RP の受け入れ基準を満たし、補助診断は split provenance や実装差の解釈を助けるが、受け入れ基準そのものを再定義しない |

---

## What This Reproduction Covers

canonical スクリプトは、MoleculeNet 系の lipophilicity 基準線を次の条件で再構成します。

- RDKit による binary Morgan ECFP4 フィンガープリント
- `TreeBagger` による MATLAB Random Forest 回帰
- pooled OOF 評価を伴う 5-fold cross-validation
- dataset hashing と runtime lock snapshot の保存

さらに、この RP には canonical acceptance には含めない補助診断があります。

- 行と fold を揃えた MATLAB vs sklearn Random Forest 比較
- canonical MATLAB 条件に対する multiseed robustness check
- repeated random 5-fold CV と repeated random 80/10/10 の split protocol 比較
- DeepChem primary source を使った staged benchmark-like rerun

そのため RP07 は、検証済みの MATLAB 再現と、その解釈を支える補助診断群として読むべきであり、歴史的な MoleculeNet ベンチマーク実装を完全に provenance-close したものではありません。

---

## Environment

実行後、スクリプトは `result/runs/<timestamp>/lock_snapshot.json` にローカル環境スナップショットを書き出します。この README に出てくる `result/runs/...` は、この workspace 上のローカル実行成果物パスであり、公開リポジトリ上の固定リンクを前提にしたものではありません。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降。最新検証 run は R2026a |
| Python | 3.10 (EasyMolKit Embedded Python) |
| RDKit | 2022.03 以降。最新検証 run は 2024.03.6 |
| Toolbox | Statistics and Machine Learning Toolbox |

### Feature Definition

| 特徴量 | ツール | 定義 |
|---|---|---|
| Morgan ECFP4 | RDKit | `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` による binary 2048-bit fingerprint |

---

## Data

- **Source**: ChEMBL の実験 `LogD` at pH 7.4 を MoleculeNet / DeepChem 経由で配布したもの
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv`
- **License**: CC BY-SA 3.0 (ChEMBL)
- **Cache path**: `data/benchmark/lipophilicity.csv`
- **Total source count**: `4,200` molecules
- **Data hash**: `lock_snapshot.json` の `dataset_sha256` に保存

---

## How to Run

project root から MATLAB で canonical 再現を実行します。

```matlab
run("repro/rp07_lipophilicity/rp07_lipophilicity.m")
```

中間テーブルや診断を確認したい場合は、スクリプトを開いて section ごとに実行してもかまいません。

前提条件:

- EasyMolKit の依存関係が導入済みであること
- `emk.setup.initPython()` が正常に通ること
- 設定済み Python 環境に RDKit があること

主スクリプト:

```text
repro/rp07_lipophilicity/rp07_lipophilicity.m
```

高レベルの流れ:

| Section | 内容 |
|---|---|
| Section 0 | セットアップと環境記録 |
| Section 1 | Lipophilicity データセットの読み込みとデータハッシュ計算 |
| Section 2 | SMILES 解析と Morgan ECFP4 フィンガープリント計算 |
| Section 3 | 全データ Random Forest モデルの学習 |
| Section 4 | 5-fold cross-validation と pooled OOF prediction の収集 |
| Section 5 | 受け入れ指標の評価 |
| Section 6 | 指標、予測、図、実行時出力の保存 |

補助スクリプト:

| Script | 役割 |
|---|---|
| `r3_sklearn_rf.m` / `r3_sklearn_rf.py` | 行と fold を揃えた cross-language diagnostic |
| `rp07_multiseed_check.m` | canonical MATLAB 条件の multiseed robustness check |
| `rp07_split_protocol_check.m` | repeated random 5-fold CV と repeated random 80/10/10 の protocol 比較 |
| `rp07_primary_source_check.m` / `rp07_primary_source_check.py` | DeepChem primary-source audit と staged benchmark-like rerun |

### `rp07_primary_source_check.*` の範囲

- 固定 DeepChem source URL を取得し、取得ファイルの SHA-256 を記録します
- ローカル dataset hash を canonical RP07 の lock snapshot と比較します
- DeepChem 側の source bit width と MATLAB 側の `sourceNBits` が一致するか確認します
- `A_main_exact`、`B_max_features_only`、`C_bits_only_1024`、`D_bits_and_trees`、`E_full_benchmark_like` の 5 段階設定を使います
- `A -> B -> C -> D -> E` を multiple-comparison family とし、`A vs E` は endpoint summary のみとして扱います
- seed panel には、以前の `42:51` とは別の `142:151` を使います

2026-07-04 の staging refactor 後は、保存済み A-E summary を current とみなす前に `rp07_primary_source_check` の fresh rerun が必要です。

---

## Result

代表的な検証済み canonical run (`2026-07-03`):

- `result/runs/20260703_142150_rp07_lipophilicity/metrics.json`
- `result/runs/20260703_142150_rp07_lipophilicity/lock_snapshot.json`

| 指標 | 値 | 注記 |
|---|---|---|
| RMSE (full-data train) | `0.5375` | 記述用のみ |
| MAE (full-data train) | `0.4074` | 記述用のみ |
| R^2 (full-data train) | `0.8003` | 記述用のみ |
| RMSE CV (fold mean) | `0.8459 +/- 0.0296` | 二次診断 |
| RMSE CV (pooled OOF) | `0.8464` | 主受け入れ指標 |
| MAE CV (fold mean) | `0.6496 +/- 0.0293` | 参考サマリ |
| R^2 CV (fold average) | `0.5033 +/- 0.0302` | 二次診断 |
| R^2 CV (pooled OOF) | `0.5049` | 二次診断 |

解釈:

- canonical MATLAB 経路は、現在の RMSE ベース受け入れゲートを余裕を持って満たします。
- この validated run は historical `R^2` gate 廃止前のものですが、現在の受け入れに使う pooled OOF RMSE 自体は変わっていません。
- `R^2` はモデル挙動の文脈としては有用ですが、PASS/FAIL 判定には使いません。

その run の検証済み実行時情報:

| 項目 | 値 |
|---|---|
| Run date | `2026-07-03` |
| MATLAB | `R2026a` |
| Python | `3.10` |
| RDKit | `2024.03.6` |
| Commit | `5ad5573` |

---

## Verification

この RP では、canonical な MATLAB 経路に対して単一の RMSE ベース受け入れゲートを使います。現在の canonical acceptance は pooled OOF RMSE のみで判定します。

| 指標 | 実務上の目標 |
|---|---|
| RMSE CV (pooled OOF) | `<= 0.90` |

この RMSE 閾値は、論文から直接導いた Random Forest 基準ではなく、実務上のエンジニアリング閾値です。MoleculeNet Table 3 は Lipophilicity について best conventional `0.799` (XGBoost) と best graph-based `0.655` (GC) を示していますが、RP07 はそれらを受け入れ基準の固定定数としては使いません。

最新の検証状況:

- RMSE CV (pooled OOF): `0.8464` -> PASS
- Overall acceptance: PASS

Notes:

- `R^2` は二次診断として残し、PASS/FAIL には使いません。
- 以前の post-hoc `R^2 >= 0.45` gate は canonical acceptance から削除済みです。
- canonical script の dataset hashing は fail-closed です。

---

## Discussion

### Canonical と Exploratory の切り分け

| Path | 役割 | Canonical? |
|---|---|---|
| `rp07_lipophilicity.m` | 主 MATLAB 再現と acceptance path | Yes |
| `r3_sklearn_rf.*` | cross-language 実装差の診断 | No |
| `rp07_multiseed_check.m` | seed 感度の robustness 診断 | No |
| `rp07_split_protocol_check.m` | split protocol 感度の診断 | No |
| `rp07_primary_source_check.*` | primary-source audit と staged benchmark-like rerun | No |

### Current Interpretation Boundaries

- canonical RP07 の主張は MATLAB 経路と、その RMSE ベース acceptance gate に限定されます。
- primary-source audit は exploratory であり、benchmark-like な差分要因を分解するためのもので、受け入れ基準自体を再定義するものではありません。
- staged audit は `max_features`、`nBits`、`n_estimators`、`min_samples_leaf` を個別要因として切り分け、`A vs E` は multiple-comparison correction family から除外しています。
- 論文 benchmark 値 `0.799` (XGBoost) と `0.655` (GC) は文脈情報であって、今回の RP 改訂でも exact generating code path を独立に閉じた値ではありません。

### Split Provenance Status

- MoleculeNet Table 1 は Lipophilicity に対して random split を支持します。
- 取得した `lipo_datasets.py` loader は現在 scaffold split を既定としています。
- そのため RP07 では split provenance を unresolved とし、Wu et al. の Lipophilicity benchmark 値が source code だけで fully provenance-verified されたとは主張しません。

### Cross-Language Interpretation Boundary

- `r3_sklearn_rf.*` が支持するのは、feature-sampling と leaf-size の違いが MATLAB/sklearn 比較に有意な影響を持つ、というより限定的な主張です。
- これだけで protocol choice が論文 benchmark との差の大部分を説明するとまでは言えません。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語 canonical README |
| `README.jp.md` | 日本語 companion README |
| `rp07_lipophilicity.m` | 主再現スクリプト |
| `r3_sklearn_rf.m` / `r3_sklearn_rf.py` | cross-language comparison diagnostic |
| `rp07_multiseed_check.m` | multiseed robustness check |
| `rp07_split_protocol_check.m` | split-protocol sensitivity check |
| `rp07_primary_source_check.m` / `rp07_primary_source_check.py` | primary-source audit と staged benchmark-like rerun |
| `lock_template.json` | 実行時 metadata template |

スクリプト実行により、`result/runs/<ts>/` 配下に metrics、predictions、figures、lock snapshots、primary-source audit summary などのローカル出力が生成されます。
