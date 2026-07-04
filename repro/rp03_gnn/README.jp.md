# RP03: Graph Neural Network - GCN による BBBP 分類

[English README](./README.md)

> **目的**: Yang et al. (2019) を参照しつつ、BBBP データセット上で GCN による BBB 透過性分類を再現し、RP02 の ECFP4+LR ベースラインと比較する。あわせて、MATLAB Deep Learning Toolbox 実装が Python 参照実装と数値的に整合するかを検証する。

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Yang, K. et al. (2019). Analyzing Learned Molecular Representations for Property Prediction. *J. Chem. Inf. Model.* 59(8):3370-3388. |
| DOI | [10.1021/acs.jcim.9b00237](https://doi.org/10.1021/acs.jcim.9b00237) |
| タスク | BBB 透過性の二値分類 |
| モデル | Python 参照系: 3-layer GCNConv + BatchNorm1d + ReLU + Dropout(0.3) + GlobalMeanPool + 2FC。MATLAB 系: 同等の高位トポロジを DLT で実装し、受理済み Run-12 では `UseBN=false`。 |
| データ | BBBP / MoleculeNet（有効分子 2039 件、元データ 2050 行） |
| 論文報告値 | Yang et al. scaffold split: Chemprop 0.919, ECFP 0.877 |
| ローカル比較対象 | RP02 random 5-fold CV, ECFP4 + sklearn LR: AUC = 0.9118 |

---

## Scope / Experiment Structure

本 RP は、2 本の妥当化済みブランチと 1 つの診断履歴からなる composite repro です。

| ブランチ | 役割 | 正本結果 | 状態 |
|---|---|---|---|
| Python GCN (`rp03_gnn.m`) | 主再現系・受理判定系 | ROC-AUC CV = **0.9038 +/- 0.0203** | **Validated** |
| MATLAB DLT GCN (`rp03_gnn_matlab.m`) | Python 参照系に対するクロス実装再現 | ROC-AUC CV = **0.8872 +/- 0.0151** | **Validated** |
| `R2_SPEC.md` 診断履歴 | 設計経緯、BUG-5 調査、run 履歴 | **2026-06-27** に Run-12 受理 | 参照資料 |

README には、安定した実行案内と受理済み要約値のみを残します。詳細な run 履歴、失敗 run、BUG-5 の全調査経緯は `R2_SPEC.md` に分離しています。

---

## Environment (RF02 Version Lock)

実行時の実バージョンは `result/runs/<timestamp>/lock_snapshot.json` に保存されます。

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

### 特徴量定義 (RF01 Required)

| 特徴量 | ツール | バージョン | 定義 |
|---|---|---|---|
| 原子特徴ベクトル（25 次元） | RDKit | 実行時記録 | atom type onehot x12 + degree onehot x6 + formal charge onehot x5 + `is_aromatic` x1 + H count normalized x1 |

> 本 RP の `GCNConv` はグラフトポロジのみを使い、結合特徴は明示的には渡していません。

---

## Data

- **ソース**: DeepChem 配布の MoleculeNet BBBP。RP02 と同一ソース
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **ライセンス**: MoleculeNet ベンチマークデータ（研究・教育用途）
- **キャッシュ先**: `data/benchmark/bbbp.csv`
- **件数**: 元データ 2050 行、解析対象 2039 valid SMILES
- **データハッシュ**: `result/runs/<ts>/lock_snapshot.json` の `dataset_sha256`

---

## Script

```text
repro/rp03_gnn/rp03_gnn.m
repro/rp03_gnn/rp03_gnn_core.py
repro/rp03_gnn/rp03_gnn_matlab.m
repro/rp03_gnn/rp03_gnn_matlab_core.m
```

MATLAB で project root を CWD にし、Ctrl+Enter で section ごとに実行します。

### Python 系 (`rp03_gnn.m`)

| Section | 内容 |
|---|---|
| Section 0 | `emk.setup.snapshot()` による環境記録 |
| Section 1 | BBBP データパスと RP02 fold index の解決 |
| Section 2 | グラフ構築、リークなし nested CV 学習、fold AUC 算出 |
| Section 3 | RP02 ベースラインとの比較レポート |
| Section 4 | `emk.repro.verify()` による RF03 Cat A 判定 |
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
| Section 4 | Python 参照系との比較レポート |
| Section 5 | fold AUC 可視化 |
| Section 6 | `metrics_matlab.json`、`fold_predictions.csv`、`lock_snapshot.json` 保存 |

`lock_template.json` は現状、Python 参照系の lock schema を定義しています。MATLAB 固有の診断項目と結果項目は `metrics_matlab.json` に保存されます。

---

## Current Status (validated 2026-06-27)

### 受理済み要約

| ブランチ | 指標 | 正本値 | 受理上の役割 |
|---|---|---|---|
| Python GCN | ROC-AUC CV (5-fold) | **0.9038 +/- 0.0203** | RP03 の主参照値 |
| MATLAB DLT GCN | ROC-AUC CV (5-fold) | **0.8872 +/- 0.0151** | クロス実装確認 |

### 正本値の provenance

| 項目 | 出所 |
|---|---|
| Python 参照値 | `R2_SPEC.md` 記載の pinned Run-12 reference。`seed=42`, `batch_size=64`, `dropout=0.3`, `StepLR`, `n_epochs=150` |
| MATLAB 参照値 | BUG-5 修正後の Run-12。`R2_SPEC.md` と `metrics_matlab.json` に記録 |
| MATLAB per-fold test AUC | `0.8994 / 0.8641 / 0.8796 / 0.8962 / 0.8967` |

Python 側の正本値は意図的に固定しています。後日の ad hoc rerun で近い値が出ても、明示ラベルなしでこの README の参照値と置き換えてはいけません。

---

## Verification (RF03 Numerical Acceptance Criteria)

> 本 RP における RF03 の役割は **Cat A のみ** が PASS/FAIL 判定です。  
> RP02 比較や MATLAB 比較は文脈情報であり、追加の PASS ゲートではありません。

### Cat A - Absolute threshold

| 指標 | 閾値 | 根拠 |
|---|---|---|
| ROC-AUC CV | `>= 0.85` | RP02 と同系統のデータ・split 条件を使いつつ、論文の directed MPNN との差異を見込んだ保守的閾値 |

**結果**: Python GCN `0.9038`、MATLAB DLT GCN `0.8872` はともに Cat A を通過。

### 文脈比較（reference only）

| 比較 | 差分 | 解釈 |
|---|---|---|
| Python GCN vs RP02 LR | `-0.0080` | BBBP random 5-fold CV では実用上ほぼ同等 |
| MATLAB DLT GCN vs Python GCN | `-0.0166` | Python 参照値の 1 標準偏差以内 |

### 許容理由

1. 論文は scaffold split 上の directed MPNN/Chemprop、本 RP は random 5-fold CV 上の GCN です。
2. この規模のデータでは ECFP4 + LR が GNN と十分競合し得ます。
3. MATLAB と Python は高位トポロジが同じでも、テンソル処理系と batching backend が異なります。

---

## Discussion

### 論文との差分

| 差分 | 内容 |
|---|---|
| アーキテクチャ | 論文は directed MPNN / Chemprop。本 RP は explicit edge feature なしの 3-layer GCNConv。 |
| split | 論文は repeated scaffold split。本 RP は RP02 に揃えた random stratified 5-fold CV。 |
| 指標の役割 | 論文は test-set benchmark。本 RP はローカル CV 受理指標とクロス実装比較。 |

### 解釈

- RP03 は BBBP 上の強い GNN ベースラインを再現していますが、この random-CV 条件では「graph learning が RP02 fingerprint baseline を明確に上回る」とまでは言えません。
- MATLAB 実装は Python 参照系に十分近く、二つのスタック間での実装再現性は支持されます。
- **2026-06-27** より前の MATLAB run は受理根拠としては無効です。`R2_SPEC.md` のとおり、`gcnConvBatch` の BUG-5 により Run-1 から Run-11 が失効し、Run-12 が修正後の受理結果です。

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
| `diag3_weight_transfer.py` | BUG-5 の露見と修正確認に使った診断 |
| `lock_template.json` | Python 参照系の lock schema |
| `R2_SPEC.md` | 詳細な run 履歴、診断、BUG-5 調査 |
| `result/runs/<ts>/metrics.json` | Python 系 metrics |
| `result/runs/<ts>/metrics_matlab.json` | MATLAB 系 metrics |
