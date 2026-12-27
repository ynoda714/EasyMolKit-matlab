# RP02: MoleculeNet BBBP 分類ベースライン

[English README](./README.md)

この repro は、Wu et al. (2018) の MoleculeNet BBBP タスクに対する EasyMolKit の公開ベースラインです。
主経路は、Morgan ECFP4 とロジスティック回帰を組み合わせ、sklearn で nested cross-validation 評価を行うものです。
あわせて、現行の sklearn ベースラインが以前の MATLAB `fitclinear` ベースラインを置き換えた理由を説明するための補助診断も残しています。

---

## Key Takeaway

- sklearn の nested CV ベースラインは ROC-AUC `0.9143 +/- 0.0089` です。
- 固定 scaffold 80/10/10 split の test ROC-AUC は `0.6833` で、Wu et al. の値は `0.699` です。この 2 つは同じ分割方式での比較です。上の nested CV の値は論文値と比較できません。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp02_bbbp/rp02_bbbp.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 事前に一度 `emk.setup.installExtra("repro")` を実行 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 145 s |
| 論文との主な違い | 主指標は scaffold split ではなく random stratified nested CV |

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
以下の代表値は、ローカル run ディレクトリ `result/runs/<timestamp>_rp02_bbbp/` に基づきます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で主スクリプトを再実行（診断スクリプトは未再実行）、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14（EasyMolKit 組み込み Python） |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| Toolbox | Statistics and Machine Learning Toolbox |

### Fingerprint Definition

| 特徴量 | ツール | 定義 |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | radius `2`、`2048` bit。radius 2 は ECFP4 に対応 |

---

## Data

- **Source**: DeepChem / MoleculeNet BBBP (`BBBP.csv`)
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: MoleculeNet としての配布は MIT。原論文データの利用条件は未確認。[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照
- **Cache path**: `data/benchmark/bbbp.csv`
- **本 RP での使用件数**: `2,039` 件の有効分子（`metrics.json -> n_valid`）
- **除外行**: SMILES パース失敗 `11` 件。総数は追跡しているが、ラベル別内訳は現行 RP では独立した公開成果物として保存していない

---

## Script

主なソースファイル:

```text
repro/rp02_bbbp/rp02_bbbp.m
repro/rp02_bbbp/rp02_sklearn_core.py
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
| Section 2d | ベンチマークと同じ固定 scaffold 80/10/10 split で評価 |
| Section 3 | 受け入れ指標の確認 |
| Section 4 | pseudo-ROC 成果物を保存 |
| Section 5 | metrics、fold index、version lock 情報を保存 |

実行すると `result/runs/<timestamp>/` 以下に、metrics、pseudo-ROC、fold index、診断 JSON、環境スナップショットなどのローカル出力が生成されます。

---

## Result

代表的な検証済みローカル run: `result/runs/<timestamp>_rp02_bbbp`（`2026-12-25`）

| 指標 | 値 | 根拠 |
|---|---|---|
| ROC-AUC（nested CV, outer 5-fold mean） | `0.9143 +/- 0.0089` | `rp02_bbbp.m` Section 2、`metrics.json -> auc_cv / auc_cv_std`、`outer_seed=42`, `inner_seed=7` の `rp02_sklearn_core.py` |
| Pseudo-ROC AUC | `0.9130` | `rp02_bbbp.m` Section 4、`metrics.json -> auc_pseudo_roc`。記述用のみ |
| Scaffold 5-fold ROC-AUC | `0.8784 +/- 0.0380` | `rp02_bbbp.m` Section 2c、`metrics.json -> scaffold_cv.auc_cv / auc_cv_std` |
| 固定 scaffold 80/10/10 の test ROC-AUC（train のみ） | `0.6833` | `rp02_bbbp.m` Section 2d、`metrics.json -> fixed_scaffold_split.test_auc_train_only`。`C=0.1` は valid で選択 |
| 固定 scaffold 80/10/10 の test ROC-AUC（train+valid で再学習） | `0.6929` | `rp02_bbbp.m` Section 2d、`metrics.json -> fixed_scaffold_split.test_auc_refit_train_valid` |
| 旧 MATLAB `fitclinear` ベースライン | `0.8826 +/- 0.0220` | ローカル成果物 `result/runs/<timestamp>_a1_auc_gap/a1_diagnosis.json -> auc_rp02_matlab` |
| MATLAB `lbfgs` 診断の最良ケース | `0.9084 +/- 0.0095` | `r1c_matlab_nested_cv.m` Section 3b、ローカル成果物 `result/runs/<timestamp>_r1c_nested/r1c_results.json -> section3b` |

同じ代表 run の実行環境:

| 項目 | 値 |
|---|---|
| MATLAB | `R2026b` |
| Python | `3.14` |
| RDKit | `2026.09.3` |

注記:

- 見出し値は 2026-12-25 の `inner_seed=7` の run のものです。
- 論文との直接比較に使う値は、Wu et al. (2018) Table 6 の BBBP scaffold-split test ROC-AUC `0.699 +/- 0.002`（`Logreg`）です。同じ表の `0.690 +/- 0.009` は `GC` の値で、`Logreg` の値ではありません。
- Scaffold 5-fold ROC-AUC（`0.8784`）と Wu et al. の scaffold-split Logreg AUC（`0.699`）は、どちらも scaffold ベースの split を使っていますが、直接比較はできません。Section 2d では同じモデルを固定 scaffold 80/10/10 split で評価しています（test ROC-AUC `0.6833`。Wu et al. との差は `-0.016`）。Discussion「scaffold 5-fold の値が Wu et al. よりずっと高い理由と、固定 split の結果」を参照してください。
- `rp02_bbbp.m` Section 3 の `GCN_AUC_RP03 = 0.8985` は、RP03 の Python GCN の ROC-AUC CV（`repro/rp03_gnn/README.md`）を転記した比較定数です。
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
| Split 戦略 | Wu et al. は scaffold-split の test 結果を報告しているが、RP02 は random nested CV を主経路とし、scaffold CV と固定 scaffold split は診断扱い |
| 評価形式 | Wu et al. は固定 test-set 結果、RP02 は cross-validation の安定性を重視 |
| ハイパーパラメータ | RP02 では固定既定値ではなく、inner CV で sklearn の `C` を選択 |
| フィンガープリント実装 | RP02 は RDKit の現行 Morgan fingerprint generator API を使用 |

### scaffold 5-fold の値が Wu et al. よりずっと高い理由と、固定 split の結果

RP02 自身の scaffold 5-fold ROC-AUC（`0.8784 +/- 0.0380`）は、どちらも scaffold ベースの split を使っているにもかかわらず、Wu et al. の scaffold-split Logreg 結果（`0.699 +/- 0.002`, Table 6）より約 `0.18` 高い値でした。Section 2dでは、同じ Logreg を、DeepChem の ScaffoldSplitter と同じ割り当て（MoleculeNet のベンチマークが BBBP に使う方式。scaffold グループを大きい順に並べ、train、valid、test の順に詰める）の固定 scaffold 80/10/10 split で評価しています。結果:

- split の大きさは `1631 / 204 / 204`（train / valid / test）です。BBB+ の割合は train で 82%、test で 52% で、test 側は train より外挿的で、クラスの偏りも異なります。
- test ROC-AUC は `0.6833`（train のみ。`C=0.1` は valid で選択）と `0.6929`（train+valid で再学習）です。train のみの値は、Wu et al. の `0.699` から `-0.016` の差です。

したがって、約 0.18 の差の大半は、モデルの違いではなく評価プロトコルの違い（fold 平均の scaffold GroupKFold と、DeepChem 方式の単一 held-out test）から来ています。`0.8784` と `0.699` の比較は同じ条件ではなく、同じ条件で比べられるのは、固定 split の `0.6833` と `0.699` です。

これで分かっていないこと（未確認）:

- DeepChem そのものは実行していません。割り当ては同じ方式で自前に実装し（RP08 の固定 split と同じ方法）、単体テストで確認しただけなので、DeepChem の実際の split と完全に一致するかは未確認です。
- 前処理、ECFP4 の設定、`C` の選び方が論文と異なる可能性があります。
- test が 204 分子の 1 回の split なので信頼区間はなく、`0.699` に近いことは、完全な再現の証拠ではありません。

固定 split の値は「同じ split 方式での比較」として読み、Wu et al. の数値の再現とは見なさないでください。

### 旧 MATLAB ベースラインを置き換えた理由

- 過去の A1 監査では、固定 `C=1.0` 条件で旧 `0.8826` の差を切り分けており、ローカル成果物 `result/runs/<timestamp>_a1_auc_gap/a1_diagnosis.json` に `solver_contribution = +0.0191`、`fold_split_contribution = +0.0079` が記録されています。
- `fold_split_contribution` が正ということは、その監査条件では MATLAB `cvpartition` より sklearn の stratified folds の方がやや有利で、平均 AUC を約 `0.0079` 押し上げていたことを意味します。
- 公平な MATLAB 比較は `r1c_matlab_nested_cv.m` Section 3b で、MATLAB `lbfgs` が inner CV で `Lambda` を選ぶと `0.9084 +/- 0.0095` に達し、sklearn との差は `+0.0058` まで縮みます。
- `r1c_matlab_nested_cv.m` Section 3a は outer-fold 性能を見ながら最良 Lambda を選ぶため、より楽観的です。主比較には Section 3b を使ってください。
- 診断用語は同義ではありません。A1 は固定 `C` の過去監査として `solver_contribution` を使い、`rp02_bbbp.m` Section 2b は matched-fold 診断として `solver_gap` と `regularization_gap` を使います。

### 実務上の使い分け

後続比較用の主ベースラインが必要なら、2026-12-25 の run の sklearn nested-CV ROC-AUC `0.9143 +/- 0.0089` を使ってください。
ソルバ感度、fold 感度、scaffold split の影響を見たい場合は、このディレクトリの診断ソースを参照し、そこで生成されるローカル成果物は補助根拠として扱ってください。

---

## Related Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp02_bbbp.m` | 主 reproduction スクリプト |
| `rp02_sklearn_core.py` | Python nested-CV コア |
| `r1b_solver.m` | ソルバ比較診断 |
| `r1c_matlab_nested_cv.m` | MATLAB nested-CV 診断 |
| `a1_diagnosis_run.m` | 過去の AUC 差の切り分け。診断用・R2026b では未再実行 |
| `a1_diagnosis.py` | 上記の Python 側。診断用・R2026b では未再実行 |
| `lock_template.json` | version lock 用スキーマ |
