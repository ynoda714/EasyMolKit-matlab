# RP01: ESOL Classical QSAR + L05 Extended Descriptors

[English README](README.md)

> **目的**: Delaney (2004) の ESOL 線形 QSAR を EasyMolKit 上で再現し、`L05` 記述子拡張 (`TPSA`, `HBD`, `HBA`, `FractionCSP3`, `QED`) が `logS` 予測を改善するかを評価します。

---

## Key Takeaway

この再現では、元の 4 記述子 ESOL モデルが EasyMolKit 上で再現可能であり、9 記述子の `L05` 拡張が MoleculeNet ESOL に対する 5-fold CV で小さいながら一貫した改善を示しました（`RMSE 1.0166 -> 0.9798`, `R^2 0.7638 -> 0.7804`）。

再実行時に重要なのは、`cvpartition` の直前で RNG を再シードしている点です。これにより、前段の section が将来 RNG を消費するように変わっても、fold 分割は安定して再現されます。

```matlab
rng(42, "twister");
cv = cvpartition(nValid, "KFold", 5);
```

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Delaney, J.S. (2004). *ESOL: Estimating Aqueous Solubility Directly from Molecular Structure.* *J. Chem. Inf. Comput. Sci.* 44(3):1000-1005 |
| DOI | [10.1021/ci034243x](https://doi.org/10.1021/ci034243x) |
| タスク | 水溶解度予測（回帰, `logS`） |
| Model A | 4 記述子線形回帰: `LogP + MolWt + RotBonds + AroProp` |
| Model B | 9 記述子線形回帰: Model A + `TPSA + HBD + HBA + FractionCSP3 + QED` |
| データ | ESOL / MoleculeNet（1,128 分子） |
| 論文報告値 | Delaney Table 2: training RMSE = 0.996 |

---

## Environment

実行時の実際のバージョンは、ローカル実行で生成される `result/runs/<timestamp>/lock_snapshot.json` に記録されます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降（確認済み: R2026a） |
| Python | 3.10（EasyMolKit Embedded Python） |
| RDKit | 2022.03 以降（確認済み: 2024.03.6） |
| Toolbox | Statistics and Machine Learning Toolbox |

### Reproducibility Controls

- Section 0 で MATLAB RNG を `rng(42, "twister")` に初期化します。
- Section 5 の `cvpartition` 直前で `rng(42, "twister")` を再適用し、前段の section が RNG 状態を消費しても 5-fold 分割が再現されるようにしています。

### Descriptor Definitions

| 記述子 | ツール | バージョン | 定義 |
|---|---|---|---|
| LogP | RDKit | 実行時記録 | Wildman-Crippen `MolLogP` |
| MolWt | RDKit | 実行時記録 | `Descriptors.MolWt` |
| NumRotatableBonds | RDKit | 実行時記録 | `CalcNumRotatableBonds` strict SMARTS |
| HeavyAtomCount | RDKit | 実行時記録 | 非水素原子数 |
| AromaticProportion | RDKit | 実行時記録 | `NumAromaticAtoms / HeavyAtomCount` |
| TPSA | RDKit | 実行時記録 | `CalcTPSA` |
| NumHDonors | RDKit | 実行時記録 | `CalcNumHBD` |
| NumHAcceptors | RDKit | 実行時記録 | `CalcNumHBA` |
| FractionCSP3 | RDKit | 実行時記録 | `CalcFractionCSP3` |
| QED | RDKit | 実行時記録 | `rdkit.Chem.QED.qed` |

> **注記**: `AromaticProportion` は RDKit `GetIsAromatic()` から計算しています。Delaney の元論文で使われた `clogP` と、この RP の RDKit `MolLogP` は同一ではありません。

---

## Data

- **Source**: Delaney (2004) ESOL dataset, hosted by DeepChem / MoleculeNet
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv`
- **License**: 明示的なライセンス表記はありませんが、公開ベンチマークとして広く利用されています
- **Cache path**: `data/benchmark/esol.csv`
- **Count**: 1,128 分子（論文の 1,144 より 16 少ない）
- **Data hash**: ローカル実行で生成される `result/runs/<ts>/lock_snapshot.json` の `dataset_sha256`

---

## Script

```text
repro/rp01_esol/rp01_esol.m
```

**実行方法**: プロジェクトルートをカレントディレクトリにして MATLAB を開き、section ごとに実行します。

| Section | 内容 |
|---|---|
| Section 0 | セットアップ、環境情報取得、`lock_template.json` からの CV 閾値読込、`rng(42, "twister")` 初期化 |
| Section 1 | ESOL データ読込と dataset SHA-256 計算 |
| Section 2 | SMILES 解析と記述子計算 |
| Section 3 | Model A / Model B の学習、全データ fit 指標の計算、係数抽出、TPSA 符号診断 |
| Section 4 | VIF による多重共線性確認 |
| Section 5 | `rng(42, "twister")` を再適用して 5-fold CV を実行 |
| Section 6 | Model A vs Model B の paired t-test |
| Section 7 | 受け入れ閾値の評価 |
| Section 8 | ローカル出力（`metrics.json`, `predictions.csv`, `lock_snapshot.json`）の保存 |

### Section 3 diagnostic note

Section 3 には `TPSA` の符号診断 (`B2`) が含まれます。`corr(TPSA, logS)` の周辺相関の符号と、Model B における `TPSA` の偏回帰係数の符号を比較し、符号が反転した場合は `TPSA` と `LogP`, `HBD`, `HBA` の相関を記録して、多重共線性に基づく解釈を支援します。同じ要約はローカル出力 `metrics.json` の `tpsa_b2` に保存されます。

---

## Result

初回実行日は 2026-06-19 です。以下の数値は 2026-06-30 の代表的なローカル実行に基づきます。provenance 用のローカル出力パスは `result/runs/20260630_031306_rp01_esol/` です。

### Representative local run で期待される結果

| 指標 | 値 | 状態 |
|---|---|---|
| Model A RMSE（全データ fit） | 1.0094 | Delaney training RMSE との比較用 |
| Model B RMSE（全データ fit） | 0.9655 | 参照値 |
| Model A RMSE CV | 1.0166 +/- 0.024 | PASS (`<= 1.20`) |
| Model A R^2 CV | 0.7638 +/- 0.022 | PASS (`>= 0.75`) |
| Model B RMSE CV | 0.9798 +/- 0.027 | PASS (`<= 1.20`) |
| Model B R^2 CV | 0.7804 +/- 0.023 | PASS (`>= 0.75`) |
| L05 delta RMSE | -0.0368 | 参照値 |
| L05 delta R^2 | +0.0166 | 参照値 |

### 論文との直接比較

| 指標 | 論文 | この RP | 注記 |
|---|---|---|---|
| Training RMSE | 0.996 | Model A: 1.0094 | 4 記述子構造は同じだが、記述子実装とデータ版が異なる |
| Training RMSE | L05 については報告なし | Model B: 0.9655 | 拡張モデルはこの RP 独自 |

### Representative local run の環境

| 項目 | 値 |
|---|---|
| MATLAB | R2026a |
| Python | 3.10 |
| RDKit | 2024.03.6 |
| Commit | `a4e3305` |

---

## Acceptance Criteria

主要な受け入れ判定は、両モデルが以下の CV 閾値を満たすかどうかです。Model A vs Model B の比較は `L05` 拡張の解釈のための参考情報であり、それ自体はリリース判定ではありません。

### Primary thresholds

| 指標 | 基準 | 根拠 |
|---|---|---|
| RMSE CV | `<= 1.20` | 論文の training RMSE 0.996 に、実装差とデータ差の許容幅を加えた |
| R^2 CV | `>= 0.75` | 以前の RP00 パイロット検証から引き継いだ固定下限 |

### Reference comparison

| 指標 | Model A | Model B | 差分 | t(4) | p(one-sided) |
|---|---|---|---|---|---|
| CV RMSE | 1.0166 | 0.9798 | -0.0368 | 6.591 | 0.001 |
| CV R^2 | 0.7638 | 0.7804 | +0.0166 | -7.031 | 0.001 |

**解釈**: `L05` 拡張は CV RMSE を低下させ、CV R^2 を上昇させました。どちらの差も fold ごとの paired t-test では有意です。

### TPSA sign verification

この診断は主要な PASS/FAIL 判定には入りませんが、Model B の解釈記録として重要です。多変量モデル中の `TPSA` の偏回帰係数の符号が、`TPSA` と `logS` の周辺相関の符号と一致するかを確認します。もし符号が反転した場合は、`TPSA` と `LogP`, `HBD`, `HBA` の相関を記録します。妥当な説明は、単独の化学的効果というより多重共線性である可能性です。詳細はローカル出力 `metrics.json` の `tpsa_b2` と `model_b_coefficients.csv` で確認できます。

### Tolerance rationale

1. Delaney は `clogP` を使っており、この RP は RDKit `MolLogP` を使っています。
2. MoleculeNet の ESOL 表は論文の 1,144 分子ではなく 1,128 分子です。
3. Rotatable bond の定義差が係数や説明分散に影響する可能性があります。

---

## Discussion

### Differences from the paper

| 差分 | 内容 |
|---|---|
| 評価設定 | 論文は training RMSE を報告しているが、この RP では 5-fold CV を主指標とし、直接比較用に全データ fit RMSE も記録している |
| LogP 実装 | 論文は `clogP`、この RP は RDKit `MolLogP` |
| データ件数 | 論文: 1,144 分子、この RP: MoleculeNet 版 1,128 分子 |
| 診断範囲 | この RP では元論文にない VIF と TPSA 符号診断を追加している |

### Main takeaways

- Delaney の 4 記述子モデルは EasyMolKit 上で再現可能です。
- `L05` 拡張は、この実装とデータ条件では予測精度を改善します。
- Model B では `TPSA` 周辺に強い多重共線性があり、係数符号の解釈を切り離さないために `tpsa_b2` 診断を残しています。

---

## Related Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | 日本語版 README |
| `rp01_esol.m` | 再現スクリプト本体 |
| `lock_template.json` | 実行時メタデータと受け入れ閾値のスキーマ |
| `repro/rp00_esol/` | 以前のパイロット RP |

## Local Outputs Generated at Runtime

以下はスクリプト実行時にローカルで生成される出力で、追跡や詳細確認に使えます。

| Local artifact path | 内容 |
|---|---|
| `result/runs/<ts>/metrics.json` | 評価指標。`tpsa_b2` を含む |
| `result/runs/<ts>/predictions.csv` | 実測値、予測値、記述子 |
| `result/runs/<ts>/model_b_coefficients.csv` | Model B の係数表 |
| `result/runs/<ts>/predicted_vs_actual.png` | 実測値と予測値の散布図 |
