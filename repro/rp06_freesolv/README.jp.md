# RP06: FreeSolv 水和自由エネルギー回帰

[English README](./README.md)

この repro は、MoleculeNet の FreeSolv 設定に対して、EasyMolKit/MATLAB 上で Morgan ECFP4 フィンガープリントと Ridge 回帰によるローカル基準線を構築するものです。あわせて、以前のより良いスコアが意図した最小二乗 Ridge ではなく、MATLAB の暗黙 `svm/dual` 経路から出ていたことを補助診断で明確にします。

---

## Key Takeaway

- 現在の主系統 RP は、`fitrlinear(..., "Learner", "leastsquares", "Regularization", "ridge")` を明示した最小二乗 Ridge を使います。
- 以前に報告していたより良いスコア (`RMSE CV = 1.8389`, `R2 CV = 0.7679`) は、意図した Ridge ではなく MATLAB の暗黙 `svm/dual` 経路によるものでした。
- 実装修正後の検証済み結果は `RMSE CV = 2.1021 +/- 0.3866`、`R2 CV = 0.6985 +/- 0.0292` で、この RP の受け入れ基準は引き続き満たしています。

### Minimal Code Example

```matlab
mdl = fitrlinear(X, y, ...
    "Learner", "leastsquares", ...
    "Regularization", "ridge", ...
    "Lambda", lambda, ...
    "FitBias", true);
```

---

## Overview

| 項目 | 内容 |
|---|---|
| データセット原典 | Mobley, D.L. & Guthrie, J.P. (2014). *J. Comput.-Aided Mol. Des.* 28(7):711-720. |
| DOI | [10.1007/s10822-014-9747-x](https://doi.org/10.1007/s10822-014-9747-x) |
| ベースライン参照 | Wu, Z. et al. (2018). *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| タスク | 実験水和自由エネルギー `DeltaG_exp` (kcal/mol) の回帰 |
| モデル | Morgan ECFP4 (`radius=2`, `nBits=2048`) を用いた Ridge 回帰 |
| データ | FreeSolv / MoleculeNet (この RP のキャッシュ CSV で `642` 分子) |
| 原典の文脈 | Mobley & Guthrie は FreeSolv データベースを `643` 分子として報告し、MoleculeNet Table 1 も同じく FreeSolv を `643` compounds・random split・RMSE として掲載しており（`642` ではない）、原論文と完全に一致する。MoleculeNet Table 3 の FreeSolv conventional best は `XGBoost: 1.74`、graph best は `MPNN: 1.15` であり、本 RP はその設定上でのローカル Ridge 基準線であって、論文記載の MoleculeNet Ridge 結果そのものではない |
| 要点 | EasyMolKit/MATLAB における修正済み Ridge 基準線は再現可能でこの RP の受け入れ基準を満たし、補助診断により MATLAB/sklearn の対応条件も確認できます |

---

## What This Reproduction Covers

主スクリプトは、公開されている MoleculeNet / DeepChem FreeSolv 設定に対するフィンガープリントベースの Ridge 基準線を構築します。

- RDKit による binary Morgan ECFP4 フィンガープリント
- 切片付きの明示的な最小二乗 Ridge
- fold ごとに `lambda = 1 / nTrainFold` を使う 5-fold cross-validation
- 予測値、指標、図、実行時スナップショットの保存

さらに、この RP には 3 つのケースを分離する補助診断が含まれます。

- 暗黙 MATLAB `fitrlinear(..., "Regularization", "ridge")`
- 明示的最小二乗 `fitrlinear(..., "Learner", "leastsquares")`
- sklearn と centered Ridge の参照解

そのため、この RP は単なる基準線構築に加え、MATLAB における Ridge 挙動の整理も兼ねています。

---

## Environment

実行後、スクリプトはローカル環境スナップショットを `result/runs/<timestamp>/lock_snapshot.json` に書き出します。この README にある `result/runs/...` は、この workspace 上のローカル実行成果物のパスであり、公開リポジトリ上の固定リンクを前提としていません。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降 |
| Python | 3.10 |
| RDKit | 2024.03.6 以降 |
| Toolbox | Statistics and Machine Learning Toolbox |
| RNG seed | fold 分割に `42`、CV 各 fold の `fitrlinear` 実行前に `42 + fold` |

### Descriptor Definition

| 記述子 | ツール | 定義 |
|---|---|---|
| Morgan ECFP4 | RDKit | `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` による binary fingerprint |

---

## Data

- **Source**: DeepChem / MoleculeNet 経由の FreeSolv
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/SAMPL.csv`
- **License**: CC0
- **Cache path**: `data/benchmark/freesolv.csv`
- **Count**: `642` molecules（本 RP がキャッシュしている `SAMPL.csv` の行数そのもの。追加のフィルタリングなし）
- **Paper discrepancy**: Mobley & Guthrie (2014) と MoleculeNet Table 1 はいずれも FreeSolv を `643` 分子として報告している。本 RP が使用する公開 DeepChem 版 `SAMPL.csv` は `642` 件のデータ行しか含まない（`643` より1件少ない）ため、`642` はこの CSV 配布物自体に由来する値であり、MoleculeNet Table 1 の値ではない
- **Target**: `DeltaG_exp`
- **Data hash**: `lock_snapshot.json` の `dataset_sha256` に保存

### `predictions.csv` の列

| 列 | 意味 |
|---|---|
| `SMILES` | 分子構造 |
| `Name` | 化合物名 |
| `DeltaG_exp` | 実験水和自由エネルギー |
| `DeltaG_calc_qm` | FreeSolv に含まれる QM/MM 値 |
| `DeltaG_pred` | この RP の Ridge 予測値 |
| `residual` | `DeltaG_exp - DeltaG_pred` |

---

## How to Run

project root から MATLAB で主スクリプトを実行します。

```matlab
run("repro/rp06_freesolv/rp06_freesolv.m")
```

MATLAB/sklearn の対応関係を確認したい場合は、補助診断も実行します。

```matlab
run("repro/rp06_freesolv/d_sklearn_ridge.m")
```

前提条件:

- EasyMolKit の依存関係が導入済みであること
- `emk.setup.initPython()` が正常に通ること
- 設定済み Python 環境に RDKit があること

主スクリプト:

```text
repro/rp06_freesolv/rp06_freesolv.m
```

高レベルの流れ:

| Section | 内容 |
|---|---|
| Section 0 | セットアップと環境記録 |
| Section 1 | FreeSolv データセットの読み込み |
| Section 2 | SMILES 解析と ECFP4 計算 |
| Section 3 | `lambda = 1 / nValid` で全データ Ridge を学習 |
| Section 4 | fold ごとに `lambda = 1 / nTrainFold` を使った 5-fold CV |
| Section 5 | 受入基準を評価 |
| Section 6 | 指標、予測値、図、実行時出力を保存 |

補助診断:

```text
repro/rp06_freesolv/d_sklearn_ridge.m
```

この診断では、ソルバ種別、終了状態、係数空間の差分、および MATLAB と sklearn Ridge の対応関係を記録します。

---

## Result

代表的な検証済み主 run:

- `result/runs/20260703_113618_rp06_freesolv/metrics.json`
- `result/runs/20260703_113618_rp06_freesolv/lock_snapshot.json`

| 指標 | 値 | 注記 |
|---|---|---|
| RMSE train | `1.5168` kcal/mol | 参考値 |
| MAE train | `1.0271` kcal/mol | 参考値 |
| R2 train | `0.8444` | 参考値 |
| RMSE CV | `2.1021 +/- 0.3866` kcal/mol | 主受け入れ指標 |
| MAE CV | `1.4454 +/- 0.2110` kcal/mol | 参考サマリ |
| R2 CV | `0.6985 +/- 0.0292` | 主受け入れ指標 |

その run の代表的な実行時情報:

| 項目 | 値 |
|---|---|
| Run date | `2026-07-03` |
| MATLAB | `R2026a` |
| Python | `3.10` |
| RDKit | `2024.03.6` |
| Commit | `adb041d` |
| Full-data lambda | `0.0015576324` |
| CV train counts | `[514, 513, 513, 514, 514]` |
| CV lambdas | `[0.0019455, 0.0019493, 0.0019493, 0.0019455, 0.0019455]` |

代表的な検証済み補助診断:

- `result/runs/20260703_113547_d_sklearn_ridge/d_results.json`
- `result/runs/20260703_113547_d_sklearn_ridge/lock_snapshot.json`

この診断 run は、代表 main run と同じ commit (`adb041d`) を使っています。

| 診断項目 | 値 |
|---|---|
| 暗黙 `fitrlinear(lambda=1.0)` | learner `svm`、solver `dual`、RMSE `3.6574 +/- 0.5155` |
| exact centered Ridge (`3c`) | `3.3008 +/- 0.5014` |
| sklearn E2 (`alpha = n_train * lambda`) | `3.3008 +/- 0.5014` |
| 明示 `LS_lbfgs` | `3.3008 +/- 0.5014` |
| 明示 `LS_defaultSolver` | solver `sgd`、RMSE `3.3179 +/- 0.5025` |
| `E2 - 3c` | 表示精度上 `+0.0000` |
| 暗黙 `MATLAB - 3c` | `+0.3565` |
| 暗黙相対 `L2` gap | mean `0.7407`, max `0.7434` |
| 明示 `LS_lbfgs` 相対 `L2` gap | mean `1.00e-05` |
| `LS_lbfgs` の最良 `Lambda` sweep 点 | multiplier `1.0` |

---

## Verification

この RP では、主スクリプトに対して単一の PASS/FAIL 受入ゲートを使います。補助 Ridge 診断は解釈支援用であり、PASS/FAIL 判定そのものではありません。

| 指標 | 実務上の目標 |
|---|---|
| RMSE CV | `<= 2.5` kcal/mol |
| R2 CV | `>= 0.50` |

これらの基準は、原典論文に明示された閾値ではなく、実務上のエンジニアリングゲートとして設定しています。

- MoleculeNet Table 3 は FreeSolv の canonical Ridge 値を公表していないため、本 RP の受入基準は論文中の Ridge ベンチマーク値から導出していない
- RMSE 基準は、この小規模 FreeSolv fingerprint 設定で実用範囲の誤差スケールに収めつつ、現在の検証済み run に対して余裕を持たせたもの
- `R2` 基準は、この small-data fingerprint setting に対する保守的な下限

最新の検証状況:

- RMSE CV: `2.1021` -> PASS
- R2 CV: `0.6985` -> PASS
- Overall acceptance: PASS

---

## Discussion

### Main Fixes Applied

| 項目 | 内容 |
|---|---|
| Ridge 定式化 | 主スクリプトを切片付き明示的最小二乗 Ridge に修正 |
| CV 正則化 | CV では fold ごとに `lambda = 1 / nTrainFold` を使用 |
| MATLAB の既定挙動 | 診断で暗黙 `svm/dual` と明示的最小二乗 Ridge を分離 |
| 参照対応 | この RP では `sklearn alpha = n_train * lambda` の対応を支持 |
| 原典整合 | MoleculeNet Table 1 は FreeSolv を `643` 分子として報告しており（Mobley & Guthrie と完全一致、`642` ではない）、本 RP で使う `642` は公開 DeepChem 版 `SAMPL.csv` 自体に由来する値であることを明確化し、Ridge を論文記載の canonical MoleculeNet 基準線としては提示しない |
| 保守性 | `batchMorganFP_` を `batchMorganFPShared_.m` に統合 |

### What Changed Relative to the Earlier Score

- 以前の良いスコアは、同じ Ridge 実装の改良版ではありませんでした。
- `Learner` 未指定時に MATLAB が選んだ暗黙 SVM 回帰経路の結果でした。
- 主 RP を意図した最小二乗 Ridge に修正した結果、スコアは悪化しましたが、方法論的にはこちらが正しい実装です。

### Practical Interpretation

- 現在の結果を、公開されている MoleculeNet / DeepChem FreeSolv 設定における検証済み EasyMolKit/MATLAB Ridge 基準線として扱います。
- 補助診断は、修正後の対応関係のもとで、明示 `fitrlinear(..., "Learner", "leastsquares", "Solver", "lbfgs")` が centered Ridge 参照解および sklearn と一致することを支持します。
- 暗黙 `svm/dual` の方がこの設定では良かったという事実は観測結果であって、モデル優位性の検証済み説明ではありません。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語 canonical README |
| `README.jp.md` | 日本語 companion README |
| `rp06_freesolv.m` | 主再現スクリプト |
| `d_sklearn_ridge.m` | MATLAB 側の補助診断 |
| `d_sklearn_ridge.py` | sklearn 側の補助診断 |
| `batchMorganFPShared_.m` | 共有 Morgan fingerprint helper |
| `lock_template.json` | 実行時 metadata template |

スクリプト実行により、`result/runs/<ts>/` 配下に metrics、predictions、figures、environment snapshots などのローカル出力も生成されます。
