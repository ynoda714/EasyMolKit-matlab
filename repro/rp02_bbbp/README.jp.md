# RP02: MoleculeNet BBBP 分類ベースライン

[English README](./README.md)

この repro は、Wu et al. (2018) の MoleculeNet BBBP タスクに対する EasyMolKit の公開ベースラインです。
主経路は、Morgan ECFP4 とロジスティック回帰を組み合わせ、sklearn で nested cross-validation 評価を行うものです。
あわせて、現行の sklearn ベースラインが以前の MATLAB `fitclinear` ベースラインを置き換えた理由を説明するための補助診断も残しています。

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| タスク | 血液脳関門透過性の二値分類 (`BBB+` vs `BBB-`) |
| モデル | Morgan ECFP4 フィンガープリント + ロジスティック回帰 (L2) |
| データ | MoleculeNet BBBP（有効分子 `2,039` 件） |
| 要点 | 代表的な sklearn nested-CV ベースラインは `outer_seed=42`, `inner_seed=7` で ROC-AUC `0.9143 +/- 0.0089` に達する。以前の MATLAB ベースラインが低かった主因は、データ不備ではなくソルバと正則化の挙動だった |

---

## Scope

RP02 には、1 つの主ベースラインと 3 つの補助診断があります。

- 正式ベースライン: sklearn `LogisticRegression` による outer 5-fold stratified CV と inner 3-fold による `C` 選択
- 旧ベースライン監査: 以前の MATLAB `fitclinear` 経路との比較
- MATLAB 整合性診断: MATLAB `lbfgs` が自前の正則化を選ぶと sklearn に近づくことを確認する実験
- Scaffold split 診断: Wu et al. との差のうち、分割戦略がどの程度効いているかを見る実験

通常の比較用途では、sklearn nested-CV ベースラインを RP02 の主結果として使ってください。
ソルバ感度、正則化感度、scaffold split の影響を見たい場合だけ、補助診断を参照してください。

---

## Environment

実行時の実バージョンは、各 run の後にローカル成果物 `result/runs/<timestamp>/lock_snapshot.json` に保存されます。
以下の代表値は、ローカル run ディレクトリ `result/runs/20260701_210031_rp02_bbbp/` に基づきます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降 |
| Python | 3.10（EasyMolKit 組み込み Python） |
| RDKit | 代表 run では 2024.03.6 以降 |
| Toolbox | Statistics and Machine Learning Toolbox |

### Fingerprint Definition

| 特徴量 | ツール | 定義 |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | radius `2`、`2048` bit。radius 2 は ECFP4 に対応 |

---

## Data

- **Source**: DeepChem / MoleculeNet BBBP (`BBBP.csv`)
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: DeepChem 配布。元データの由来は upstream dataset と Martins et al. (2012) を参照
- **Cache path**: `data/benchmark/bbbp.csv`
- **本 RP での使用件数**: `2,039` 件の有効分子（`metrics.json -> n_valid`）
- **除外行**: SMILES パース失敗 `11` 件。総数は追跡しているが、ラベル別内訳は現行 RP では独立した公開成果物として保存していない

---

## Script

MATLAB をプロジェクトルートで開き、次を実行します。

```matlab
cd repro/rp02_bbbp
edit rp02_bbbp.m
```

その後、スクリプトをセクションごとに実行してください。

前提条件:

- EasyMolKit の依存関係がインストール済みであること
- `emk.setup.initPython()` がローカル環境で動作すること
- 設定済み Python 環境で RDKit が利用可能であること

主なソースファイル:

```text
repro/rp02_bbbp/rp02_bbbp.m
repro/rp02_bbbp/rp02_sklearn_core.py
repro/rp02_bbbp/a1_diagnosis_run.m
repro/rp02_bbbp/a1_diagnosis.py
repro/rp02_bbbp/r1b_solver.m
repro/rp02_bbbp/r1c_matlab_nested_cv.m
```

大まかな流れ:

| Section | 内容 |
|---|---|
| Section 0 | セットアップと環境情報の取得 |
| Section 1 | BBBP データセットのキャッシュと検証 |
| Section 2 | `rp02_sklearn_core.py` による sklearn nested CV |
| Section 2b | 同じ fold で MATLAB `fitclinear` を再評価して診断 |
| Section 2c | Wu et al. との比較用に scaffold-based nested CV を実行 |
| Section 3 | 受け入れ指標の確認 |
| Section 4 | pseudo-ROC 成果物を保存 |
| Section 5 | metrics、fold index、version lock 情報を保存 |

実行すると `result/runs/<timestamp>/` 以下に、metrics、pseudo-ROC、fold index、診断 JSON、環境スナップショットなどのローカル出力が生成されます。

---

## Result

代表的な検証済みローカル run: `result/runs/20260701_210031_rp02_bbbp`（`2026-07-01`）

| 指標 | 値 | 根拠 |
|---|---|---|
| ROC-AUC（nested CV, outer 5-fold mean） | `0.9143 +/- 0.0089` | `rp02_bbbp.m` Section 2、`metrics.json -> auc_cv / auc_cv_std`、`outer_seed=42`, `inner_seed=7` の `rp02_sklearn_core.py` |
| Pseudo-ROC AUC | `0.9130` | `rp02_bbbp.m` Section 4、`metrics.json -> auc_pseudo_roc`。記述用のみ |
| Scaffold 5-fold ROC-AUC | `0.8832 +/- 0.0173` | `rp02_bbbp.m` Section 2c、`metrics.json -> scaffold_cv.auc_cv / auc_cv_std` |
| 旧 MATLAB `fitclinear` ベースライン | `0.8826 +/- 0.0220` | `a1_diagnosis_run.m`、ローカル成果物 `result/runs/20260621_204831_a1_auc_gap/a1_diagnosis.json -> auc_rp02_matlab` |
| MATLAB `lbfgs` 診断の最良ケース | `0.9084 +/- 0.0095` | `r1c_matlab_nested_cv.m` Section 3b、ローカル成果物 `result/runs/20260626_103836_r1c_nested/r1c_results.json -> section3b` |

同じ代表 run の実行環境:

| 項目 | 値 |
|---|---|
| MATLAB | `R2026a` |
| Python | `3.10` |
| RDKit | `2024.03.6` |
| Commit | `54ca766` |

注記:

- 現在の見出し値は、`20260701_210031_rp02_bbbp` に保存された `inner_seed=7` の run に固定しています。
- `rp02_sklearn_core.py` には `inner_seed=42` で `AUC=0.9118` の過去 run も記録されていますが、README の主結果には使っていません。
- Scaffold 5-fold ROC-AUC（`0.8832`）と Wu et al. の scaffold-split Logreg AUC（`0.699`）は、どちらも scaffold ベースの split を使っていますが、直接比較はできません。残る約 `0.18` の差が split 戦略だけでは説明できない理由は、Discussion「scaffold 5-fold と Wu et al. の scaffold-split ギャップがすべては埋まらない理由」を参照してください。
- `rp02_bbbp.m` Section 3 の `GCN_AUC_RP03 = 0.9038` は、RP03 の現行 canonical Python GCN ROC-AUC CV（`repro/rp03_gnn/README.md`, Run-12）から手動転記した比較定数です。以前の `0.9151` は RP03 の A3 test-leak 修正前の値であり、更新済みです。RP03 を再度再実行した場合は、この比較文を再利用する前に値を更新してください。
- `r1c_matlab_nested_cv.m` Section 3a は outer-fold 性能を見ながら Lambda を選ぶため、意図的に補助扱いです。公平な MATLAB 比較としては Section 3b を使ってください。

---

## Verification

この repro では、公開ベースラインに対して次の実用的なしきい値を使います。

| 指標 | 基準 | 根拠 |
|---|---|---|
| Nested-CV ROC-AUC | `>= 0.85` | random stratified nested CV は Wu et al. の固定 scaffold split より有利であり、代表的な sklearn ベースラインは低 `0.91` 台で安定しているため |

解釈上の注意:

- pass/fail は nested-CV 平均 ROC-AUC のみで判断します。
- Pseudo-ROC AUC は記述用であり、受け入れ指標の代用にはしません。
- Scaffold-split AUC は論文比較のための診断値であり、この RP の主しきい値ではありません。

---

## Discussion

### Wu et al. との主な差分

| 差分 | 内容 |
|---|---|
| Split 戦略 | Wu et al. は scaffold-split の test 結果を報告しているが、RP02 は random nested CV を主経路とし、scaffold CV は診断扱い |
| 評価形式 | Wu et al. は固定 test-set 結果、RP02 は cross-validation の安定性を重視 |
| ハイパーパラメータ | RP02 では固定既定値ではなく、inner CV で sklearn の `C` を選択 |
| フィンガープリント実装 | RP02 は RDKit の現行 Morgan fingerprint generator API を使用 |

### scaffold 5-fold と Wu et al. の scaffold-split ギャップがすべては埋まらない理由

RP02 自身の scaffold 5-fold ROC-AUC（`0.8832 +/- 0.0173`）と Wu et al. の scaffold-split Logreg 結果（`0.699 +/- 0.002`, Table 6）は、どちらも scaffold ベースの split を使っていますが、両者の間には約 `0.18` の差が残ります。この残差は、上記の random-vs-scaffold `split_gap`（`aucCV - aucScaffold`）とは別物であり、それでは説明できません。その診断は RP02 自身の split 戦略を切り替えた効果だけを切り分けたものであり、RP02 のプロトコルと Wu et al. のプロトコルの違いを説明するものではないためです。

残るギャップの考えられる要因（本 RP では現状どれも切り分けていません）:

- **評価プロトコル**: Wu et al. の scaffold-split 値は、fold 平均の cross-validation ではなく、単一（または少数回）の held-out extrapolative test です。一方 RP02 の `0.8832` は 5 つの scaffold fold の平均です。同じ「scaffold」というラベルでも、fold 平均 CV と単一の extrapolative held-out split とでは値が大きく異なり得ます。
- **Scaffold splitter の実装**: Wu et al. のベンチマークに使われた DeepChem の scaffold splitter は、Bemis-Murcko scaffold の生成方法、train/test 比率、シードが、RP02 の Section 2c 独自の scaffold-split 実装と異なる可能性があります。
- **フィンガープリント設定**: ECFP4 の radius、bit 数、count か binary かの扱いが、RP02 と原論文のオリジナル実装とで異なる可能性があります。

`0.8832` と `0.699` の比較は、方向性としての参考情報（scaffold split が random split より難しいことの確認）にとどめ、Wu et al. の評価プロトコルの精密な再現とは見なさないでください。

### 旧 MATLAB ベースラインを置き換えた理由

- 過去の A1 監査では、固定 `C=1.0` 条件で旧 `0.8826` の差を切り分けており、ローカル成果物 `result/runs/20260621_204831_a1_auc_gap/a1_diagnosis.json` に `solver_contribution = +0.0191`、`fold_split_contribution = +0.0079` が記録されています。
- `fold_split_contribution` が正ということは、その監査条件では MATLAB `cvpartition` より sklearn の stratified folds の方がやや有利で、平均 AUC を約 `0.0079` 押し上げていたことを意味します。
- 公平な MATLAB 比較は `r1c_matlab_nested_cv.m` Section 3b で、MATLAB `lbfgs` が inner CV で `Lambda` を選ぶと `0.9084 +/- 0.0095` に達し、sklearn との差は `+0.0058` まで縮みます。
- `r1c_matlab_nested_cv.m` Section 3a は outer-fold 性能を見ながら最良 Lambda を選ぶため、より楽観的です。主比較には Section 3b を使ってください。
- 診断用語は同義ではありません。A1 は固定 `C` の過去監査として `solver_contribution` を使い、`rp02_bbbp.m` Section 2b は matched-fold 診断として `solver_gap` と `regularization_gap` を使います。

### 実務上の使い分け

後続比較用の主ベースラインが必要なら、`20260701_210031_rp02_bbbp` の sklearn nested-CV ROC-AUC `0.9143 +/- 0.0089` を使ってください。
ソルバ感度、fold 感度、scaffold split の影響を見たい場合は、このディレクトリの診断ソースを参照し、そこで生成されるローカル成果物は補助根拠として扱ってください。

---

## Related Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語の正本 README |
| `README.jp.md` | 日本語 README |
| `rp02_bbbp.m` | 主 reproduction スクリプト |
| `rp02_sklearn_core.py` | Python nested-CV コア |
| `r1b_solver.m` | ソルバ比較診断 |
| `r1c_matlab_nested_cv.m` | MATLAB nested-CV 診断 |
| `a1_diagnosis_run.m` / `a1_diagnosis.py` | 過去監査スクリプト |
| `lock_template.json` | version lock 用スキーマ |
