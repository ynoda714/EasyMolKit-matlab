# RP03: Graph Neural Network - GCN による BBBP 分類

[English README](./README.md)

この repro は、Yang et al. (2019) のグラフベース分子表現モデルを参考に、MoleculeNet BBBP データセット上で血液脳関門 (BBB) 透過性を分類する Graph Convolutional Network (GCN) を学習します。GCN の結果を RP02 の ECFP4 + ロジスティック回帰ベースラインと比較し、あわせて MATLAB Deep Learning Toolbox 実装が Python 参照実装と数値的に整合するかを確認します。

---

## Key Takeaway

- GCN は ROC-AUC CV `0.8985 +/- 0.0172` に達しますが、これは RP02 の fingerprint + ロジスティック回帰ベースライン（`0.9143`）に近い水準であり、明確に上回るものではありません。このデータ規模では、単純な fingerprint ベースラインが graph learning と十分競合します。
- 2 つの独立実装をクロス確認しています: Python (PyTorch Geometric) 参照実装と MATLAB Deep Learning Toolbox 実装です。MATLAB 実装は `0.8872 +/- 0.0151` に達し、Python 実装の結果とおおむね 1 標準偏差以内です。
- 実装上の教訓: batch normalization の誤りは、気づかないまま学習結果を無効にします。GCN を別のフレームワークへ移植するときは、正規化統計量を独立に確認してください。妥当性を確認した MATLAB の構成は `UseBN=false` です。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp03_gnn/rp03_gnn.m")
run("repro/rp03_gnn/rp03_gnn_matlab.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 事前に一度 `emk.setup.installExtra("repro")` を実行 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | Python は `98 s`、MATLAB は `653 s`（RTX 3060 の Desktop では `432 s`） |
| 論文との主な違い | directed MPNN ではなく 3 層 GCN。scaffold split ではなく random 5-fold CV |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Yang, K. et al. (2019). Analyzing Learned Molecular Representations for Property Prediction. *J. Chem. Inf. Model.* 59(8):3370-3388. |
| DOI | [10.1021/acs.jcim.9b00237](https://doi.org/10.1021/acs.jcim.9b00237) |
| タスク | BBB 透過性の二値分類 |
| モデル | Python 参照実装: 3-layer GCNConv + BatchNorm1d + ReLU + Dropout(0.3) + GlobalMeanPool + 2FC。MATLAB 実装: 同等の高位トポロジを Deep Learning Toolbox で実装し、妥当性確認済みの設定では `UseBN=false`。 |
| データ | BBBP / MoleculeNet（有効分子 2,039 件、元データ 2,050 行） |
| 論文比較の文脈 | Yang et al. は BBBP を scaffold split で評価し、directed MPNN / Chemprop 系と fingerprint baseline を比較している。本 RP はその厳密な条件を再利用していない |
| ローカル比較対象 | RP02 random 5-fold CV, ECFP4 + sklearn ロジスティック回帰: AUC = 0.9143 |

---

## Scope / Experiment Structure

本 RP には、2 つの妥当性確認済み実装と、記録として残す診断履歴があります。

| 実装 | 役割 | 結果 | 状態 |
|---|---|---|---|
| Python GCN (`rp03_gnn.m`) | 主再現・受入判定 | ROC-AUC CV = **0.8985 +/- 0.0172** | Validated |
| MATLAB DLT GCN (`rp03_gnn_matlab.m`) | Python 参照実装とのクロス実装確認 | ROC-AUC CV = **0.8872 +/- 0.0151** | Validated |

ここには妥当性を確認した要約値だけを載せています。

---

## Environment

実行時の実バージョンは、ローカル成果物 `result/runs/<timestamp>/lock_snapshot.json` に保存されます。

### Python GCN (`rp03_gnn.m`)

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で主スクリプトを再実行（診断スクリプトは未再実行）、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14（EasyMolKit Embedded Python） |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| PyTorch | 2.15.0、CPU 版（`emk.setup.installExtra("repro")` で導入。2.16.0 は torch_geometric が動かない） |
| torch_geometric | 2.8.1（scatter / sparse / cluster の補助パッケージなしで動く） |
| Toolbox | 学習自体には不要。MATLAB から `pyrun` で Python を呼び出す |

### MATLAB DLT GCN (`rp03_gnn_matlab.m`)

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で主スクリプトを再実行（診断スクリプトは未再実行）、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Toolbox | Deep Learning Toolbox |
| Python | 特徴量化のために 3.14 を使用 |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| GPU | 任意。5-fold の実行は、Desktop（RTX 3060）で `432 s`、MATLAB Online（CPU のみ）で `653 s` でした |

### 特徴量定義

| 特徴量 | ツール | 定義 |
|---|---|---|
| 原子特徴ベクトル（25 次元） | RDKit | atom type one-hot x12 + degree one-hot x6 + formal charge one-hot x5 + `is_aromatic` x1 + normalized H count x1 |

> 本 RP の `GCNConv` はグラフトポロジのみを使い、結合特徴は明示的には渡していません。

---

## Data

- **ソース**: DeepChem 配布の MoleculeNet BBBP。RP02 と同一ソース
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **ライセンス**: MoleculeNet としての配布は MIT。原論文データの利用条件は未確認。[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照
- **キャッシュ先**: `data/benchmark/bbbp.csv`
- **件数**: 元データ 2,050 行、解析対象 2,039 valid SMILES
- **データハッシュ**: ローカル成果物 `result/runs/<ts>/lock_snapshot.json` の `dataset_sha256`

---

## Script

```text
repro/rp03_gnn/rp03_gnn.m
repro/rp03_gnn/rp03_gnn_core.py
repro/rp03_gnn/rp03_gnn_matlab.m
repro/rp03_gnn/rp03_gnn_matlab_core.m
```

### Python 系 (`rp03_gnn.m`)

| Section | 内容 |
|---|---|
| Section 0 | `emk.setup.snapshot()` による環境記録 |
| Section 1 | BBBP データパスと RP02 fold index の解決 |
| Section 2 | グラフ構築、リークなし nested CV 学習、fold AUC 算出 |
| Section 3 | RP02 ベースラインとの比較レポート |
| Section 4 | `emk.repro.verify()` による受入判定 |
| Section 5 | 学習曲線と fold AUC 可視化 |
| Section 6 | `metrics.json`、`learning_curves.csv`、`lock_snapshot.json` 保存 |

### MATLAB 系 (`rp03_gnn_matlab.m`)

| Section | 内容 |
|---|---|
| Section 0a | ハイパーパラメータ定義 |
| Section 0b | 環境記録と run directory 作成 |
| Section 1 | RP02 互換の fold index 解決 |
| Section 2 | Python 特徴量化と `featurized.json` 保存 |
| Section 3 | MATLAB DLT GCN による 5-fold CV 学習 |
| Section 4 | Python 参照実装との比較レポート |
| Section 5 | fold AUC 可視化 |
| Section 6 | `metrics_matlab.json`、`fold_predictions.csv`、`lock_snapshot.json` 保存 |

`lock_template.json` は現状、Python 参照実装の lock schema を定義しています。MATLAB 固有の診断項目と結果項目は `metrics_matlab.json` に保存されます。

---

## Current Status (R2026b re-run, 2026-12-25)

### 妥当性確認済みの要約

| 実装 | 指標 | 値 | 役割 |
|---|---|---|---|
| Python GCN | ROC-AUC CV (5-fold) | **0.8985 +/- 0.0172** | RP03 の主参照値 |
| MATLAB DLT GCN | ROC-AUC CV (5-fold) | **0.8872 +/- 0.0151** | クロス実装確認 |

### Provenance

| 項目 | 出所 |
|---|---|
| Python 参照値 | `seed=42`, `batch_size=64`, `dropout=0.3`, `StepLR`, `n_epochs=150` |
| MATLAB 参照値 | `UseBN=false`。`metrics_matlab.json` に出力 |
| MATLAB per-fold test AUC | `0.8994 / 0.8641 / 0.8796 / 0.8962 / 0.8967` |

Python の値は R2026b の再実行（`seed=42`、torch 2.15.0、torch_geometric 2.8.1）のものです。MATLAB Online（CPU）で同じスクリプトを実行すると、Python は `0.8990 +/- 0.0170`、MATLAB は `0.8873 +/- 0.0146` でした。以前の記録（古い版のライブラリ）は `0.9038 +/- 0.0203` で、差の `-0.0053` は 1 標準偏差以内です。原因（ライブラリの版）は未確認です。

---

## Verification (Numerical Acceptance Criteria)

> 本 RP における唯一の PASS/FAIL 判定は、以下の ROC-AUC 閾値です。RP02 との比較や 2 実装間の比較は文脈情報であり、追加の判定ゲートではありません。

### Primary threshold

| 指標 | 閾値 | 根拠 |
|---|---|---|
| ROC-AUC CV | `>= 0.85` | RP02 と同系統のデータ・split 条件を使いつつ、論文の directed MPNN との差異を見込んだ保守的閾値 |

**結果**: Python GCN `0.8985`、MATLAB DLT GCN `0.8872` はともに通過。

### 文脈比較（reference only）

| 比較 | 差分 | 解釈 |
|---|---|---|
| Python GCN vs RP02 LR | `-0.0158` | BBBP random 5-fold CV では実用上ほぼ同等 |
| MATLAB DLT GCN vs Python GCN | `-0.0113` | Python 参照値の 1 標準偏差以内 |

### 許容理由

1. 論文は scaffold split 上の directed MPNN/Chemprop、本 RP は random 5-fold CV 上の GCN です。
2. この規模のデータでは ECFP4 + ロジスティック回帰が GNN と十分競合し得ます。
3. MATLAB と Python は高位トポロジが同じでも、テンソル処理系と batching backend が異なります。

---

## Discussion

### 論文との差分

| 差分 | 内容 |
|---|---|
| アーキテクチャ | 論文は directed MPNN / Chemprop。本 RP は explicit edge feature なしの 3-layer GCNConv。 |
| split | 論文は repeated scaffold split。本 RP は RP02 に揃えた random stratified 5-fold CV。 |
| 指標の役割 | 論文は test-set benchmark。本 RP はローカル CV 受入指標とクロス実装比較。 |

### 解釈

- RP03 は BBBP 上の強い GNN ベースラインを再現していますが、この random-CV 条件では「graph learning が RP02 fingerprint baseline を明確に上回る」とまでは言えません。
- MATLAB 実装は Python 参照実装に十分近く、二つのスタック間での実装再現性は支持されます。

---

## Related Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp03_gnn.m` | Python 系 orchestration |
| `rp03_gnn_core.py` | Python GCN core |
| `rp03_gnn_matlab.m` | MATLAB 系 orchestration |
| `rp03_gnn_matlab_core.m` | MATLAB GCN core |
| `diag1_matlab_forward.m` | 層ごとの順伝播の出力。診断用・R2026b では未再実行 |
| `diag1_python_forward.py` | 順伝播の Python 側との比較。診断用・R2026b では未再実行 |
| `diag3_weight_transfer.py` | MATLAB の重みを Python で推論。診断用・R2026b では未再実行 |
| `rp03_gnn_matlab_smoke.m` | MATLAB 版の小規模な動作確認。診断用・R2026b では未再実行 |
| `KNOWN_ISSUE.md` | MATLAB 版の既知の問題（英語） |
| `lock_template.json` | Python 参照実装の lock schema |
| `result/runs/<ts>/metrics.json` | Python 系 metrics（ローカル実行時出力） |
| `result/runs/<ts>/metrics_matlab.json` | MATLAB 系 metrics（ローカル実行時出力） |
