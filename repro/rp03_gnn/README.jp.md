# RP03: Graph Neural Network - GCN による BBBP 分類

[English README](./README.md)

この repro は、Yang et al. (2019) のグラフベース分子表現モデルを参考に、MoleculeNet BBBP データセット上で血液脳関門 (BBB) 透過性を分類する Graph Convolutional Network (GCN) を学習します。GCN の結果を RP02 の ECFP4 + ロジスティック回帰ベースラインと比較し、あわせて MATLAB Deep Learning Toolbox 実装が Python 参照実装と数値的に整合するかを確認します。

---

## Key Takeaway

- GCN は ROC-AUC CV `0.9038 +/- 0.0203` に達しますが、これは RP02 の fingerprint + ロジスティック回帰ベースライン（`0.9143`）に近い水準であり、明確に上回るものではありません。このデータ規模では、単純な fingerprint ベースラインが graph learning と十分競合します。
- 2 つの独立実装をクロス確認しています: Python (PyTorch Geometric) 参照実装と MATLAB Deep Learning Toolbox 実装です。MATLAB 実装は `0.8872 +/- 0.0151` に達し、Python 実装の結果とおおむね 1 標準偏差以内です。
- 実装上の教訓: MATLAB 実装の初期版には batch normalization のバグがあり、最初の複数回の学習 run が無効になりました。MATLAB 側の参照値として使えるのは、修正後（`2026-06-27` に妥当性確認済み）の実装のみです。GCN に batch normalization を新しいフレームワークへ移植する際は、学習結果を信頼する前に正規化統計量を独立に検証することを推奨します。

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
| Python GCN (`rp03_gnn.m`) | 主再現・受入判定 | ROC-AUC CV = **0.9038 +/- 0.0203** | Validated |
| MATLAB DLT GCN (`rp03_gnn_matlab.m`) | Python 参照実装とのクロス実装確認 | ROC-AUC CV = **0.8872 +/- 0.0151** | Validated |

README には、安定した実行案内と妥当性確認済みの要約値のみを残しています。前述の batch normalization バグの影響を受けた run を含む診断履歴は、社内の開発記録として保持しており、この公開サマリーには含めていません。

---

## Environment

実行時の実バージョンは、ローカル成果物 `result/runs/<timestamp>/lock_snapshot.json` に保存されます。

### Python GCN (`rp03_gnn.m`)

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降 |
| Python | 3.10（EasyMolKit Embedded Python） |
| RDKit | 2022.03 以降 |
| PyTorch | 2.0 以降 |
| torch_geometric | 2.0 以降 |
| Toolbox | 学習自体には不要。MATLAB から `pyrun` で Python を呼び出す |

### MATLAB DLT GCN (`rp03_gnn_matlab.m`)

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降 |
| Toolbox | Deep Learning Toolbox |
| Python | 特徴量化のために 3.10 を使用 |
| RDKit | 2022.03 以降 |
| GPU | 5-fold 全実行では推奨。CPU でも実行可能だが遅い |

### 特徴量定義

| 特徴量 | ツール | 定義 |
|---|---|---|
| 原子特徴ベクトル（25 次元） | RDKit | atom type one-hot x12 + degree one-hot x6 + formal charge one-hot x5 + `is_aromatic` x1 + normalized H count x1 |

> 本 RP の `GCNConv` はグラフトポロジのみを使い、結合特徴は明示的には渡していません。

---

## Data

- **ソース**: DeepChem 配布の MoleculeNet BBBP。RP02 と同一ソース
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **ライセンス**: MoleculeNet ベンチマークデータ（研究・教育用途）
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

MATLAB で project root を CWD にし、section ごとに実行します。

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

## Current Status (validated 2026-06-27)

### 妥当性確認済みの要約

| 実装 | 指標 | 値 | 役割 |
|---|---|---|---|
| Python GCN | ROC-AUC CV (5-fold) | **0.9038 +/- 0.0203** | RP03 の主参照値 |
| MATLAB DLT GCN | ROC-AUC CV (5-fold) | **0.8872 +/- 0.0151** | クロス実装確認 |

### Provenance

| 項目 | 出所 |
|---|---|
| Python 参照値 | `seed=42`, `batch_size=64`, `dropout=0.3`, `StepLR`, `n_epochs=150` |
| MATLAB 参照値 | 前述の batch normalization 修正後に記録した結果。`metrics_matlab.json` に出力 |
| MATLAB per-fold test AUC | `0.8994 / 0.8641 / 0.8796 / 0.8962 / 0.8967` |

Python 側の参照値は意図的に固定しています。後日の ad hoc rerun で近い値が出ても、この README の参照値を無条件に置き換えてはいけません。

---

## Verification (Numerical Acceptance Criteria)

> 本 RP における唯一の PASS/FAIL 判定は、以下の ROC-AUC 閾値です。RP02 との比較や 2 実装間の比較は文脈情報であり、追加の判定ゲートではありません。

### Primary threshold

| 指標 | 閾値 | 根拠 |
|---|---|---|
| ROC-AUC CV | `>= 0.85` | RP02 と同系統のデータ・split 条件を使いつつ、論文の directed MPNN との差異を見込んだ保守的閾値 |

**結果**: Python GCN `0.9038`、MATLAB DLT GCN `0.8872` はともに通過。

### 文脈比較（reference only）

| 比較 | 差分 | 解釈 |
|---|---|---|
| Python GCN vs RP02 LR | `-0.0105` | BBBP random 5-fold CV では実用上ほぼ同等 |
| MATLAB DLT GCN vs Python GCN | `-0.0166` | Python 参照値の 1 標準偏差以内 |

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
- batch normalization 修正前（`2026-06-27` より前）の MATLAB run は受入根拠としては無効です。修正後の結果のみを比較に使用してください。

---

## Related Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 canonical README |
| `README.jp.md` | 日本語 companion README |
| `rp03_gnn.m` | Python 系 orchestration |
| `rp03_gnn_core.py` | Python GCN core |
| `rp03_gnn_matlab.m` | MATLAB 系 orchestration |
| `rp03_gnn_matlab_core.m` | MATLAB GCN core |
| `diag1_matlab_forward.m` | 単分子 MATLAB forward 診断 |
| `diag1_python_forward.py` | diag1 の Python 側 |
| `diag3_weight_transfer.py` | batch normalization 修正の確認に使った診断 |
| `lock_template.json` | Python 参照実装の lock schema |
| `result/runs/<ts>/metrics.json` | Python 系 metrics（ローカル実行時出力） |
| `result/runs/<ts>/metrics_matlab.json` | MATLAB 系 metrics（ローカル実行時出力） |
