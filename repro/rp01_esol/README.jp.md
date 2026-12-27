# RP01: ESOL Classical QSAR + L05 Extended Descriptors

[English README](README.md)

> **目的**: Delaney (2004) の ESOL 線形 QSAR を EasyMolKit 上で再現し、`L05` 記述子拡張 (`TPSA`, `HBD`, `HBA`, `FractionCSP3`, `QED`) が `logS` 予測を改善するか評価する。

---

## Key Takeaway

この再現では、元の 4 記述子 ESOL モデルが EasyMolKit 上で再現可能であり、9 記述子 `L05` 拡張が MoleculeNet ESOL に対する 5-fold CV を小さいながら一貫して改善することを示しました (`RMSE 1.0166 -> 0.9781`, `R^2 0.7638 -> 0.7813`)。この改善の大部分は `FractionCSP3` と `QED` に由来します。Delaney 自身の記述子スクリーニングは `TPSA`, `HBD`, `HBA` を非有意と結論しており、本 RP でも `HBD` の係数は同様に非有意です（詳細は Discussion を参照）。

再実行で重要な実装点は、`cvpartition` の直前で RNG を再 seed していることです。これにより、前段 section が後から RNG を消費しても fold split が安定します。

```matlab
rng(42, "twister");
cv = cvpartition(nValid, "KFold", 5);
```

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp01_esol/rp01_esol.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 基本セットアップ以外は不要 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 18 s |
| 論文との主な違い | RP00 と同じ差に加えて、記述子を 5 個追加 |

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
| 論文報告値 | Delaney は `R^2 = 0.72, SE = 0.97`（大きい training table）と `R^2 = 0.69, SE = 1.01`（ESOL subset table）を報告 |

---

## Environment

実行時の実バージョンは、ローカル成果物 `result/runs/<timestamp>/lock_snapshot.json` に記録されます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| Toolbox | Statistics and Machine Learning Toolbox |

### Reproducibility Controls

- Section 0 で MATLAB RNG を `rng(42, "twister")` に設定します。
- Section 5 の `cvpartition` 直前で `rng(42, "twister")` を再適用し、前段 section が RNG を消費しても 5-fold split が再現されるようにします。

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

> **注記**: `AromaticProportion` は RDKit `GetIsAromatic()` から計算します。Delaney の元論文の `clogP` と、この RP の RDKit `MolLogP` は同一ではありません。

---

## Data

- **Source**: Delaney (2004) ESOL dataset, hosted by DeepChem / MoleculeNet
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv`
- **License**: 論文の補足データの ACS Figshare レコードでは CC-BY-NC 4.0（非営利）。DeepChem は CSV に MIT と表示。[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照
- **Cache path**: `data/benchmark/esol.csv`
- **Count**: 公開 MoleculeNet 表は 1,128 分子。Delaney の学習系全体は 2,874 分子で、よく引用される 1,144 は Supporting Information の "small" subset の件数です
- **Data hash**: ローカル成果物 `result/runs/<ts>/lock_snapshot.json` の `dataset_sha256`

---

## Script

```text
repro/rp01_esol/rp01_esol.m
```

| Section | 内容 |
|---|---|
| Section 0 | セットアップ、環境情報取得、`lock_template.json` から CV 基準読込、`rng(42, "twister")` 初期化 |
| Section 1 | ESOL データ読込と dataset SHA-256 計算 |
| Section 2 | SMILES パースと記述子計算 |
| Section 3 | Model A / Model B 学習、全データ fit 指標計算、係数抽出、TPSA sign verification |
| Section 4 | VIF による多重共線性確認 |
| Section 5 | `rng(42, "twister")` を再適用して 5-fold CV 実行 |
| Section 6 | Model A vs Model B の paired t-test |
| Section 7 | 受入基準評価 |
| Section 8 | ローカル成果物保存（`metrics.json`, `predictions.csv`, `lock_snapshot.json`） |

### Section 3 diagnostic note

Section 3 には `TPSA` sign verification (`B2`) 診断があります。`corr(TPSA, logS)` の周辺相関の符号と、Model B の `TPSA` 偏回帰係数の符号を比較し、符号が反転した場合は `TPSA` と `LogP`, `HBD`, `HBA` の相関を記録します。これは多重共線性による説明を支えるための診断であり、要約はローカル成果物 `metrics.json` の `tpsa_b2` に保存されます。

---

## Result

以下の数値は 2026-12-25 の run のものです。出力は `result/runs/<timestamp>_rp01_esol/` に作られます。

### Representative local run の期待結果

| 指標 | 値 | 状態 |
|---|---|---|
| Model A RMSE（全データ fit） | 1.0094 | Delaney の学習 fit との参照用 |
| Model B RMSE（全データ fit） | 0.9641 | 参照用 |
| Model A RMSE CV | 1.0166 +/- 0.024 | PASS (`<= 1.20`) |
| Model A R^2 CV | 0.7638 +/- 0.022 | PASS (`>= 0.75`) |
| Model B RMSE CV | 0.9781 +/- 0.024 | PASS (`<= 1.20`) |
| Model B R^2 CV | 0.7813 +/- 0.021 | PASS (`>= 0.75`) |
| L05 delta RMSE | -0.0385 | 参照用 |
| L05 delta R^2 | +0.0175 | 参照用 |

### 論文との直接比較

| 指標 | 論文 | この RP | 注記 |
|---|---|---|---|
| 学習 fit 参照値 | `R^2 = 0.72`, `SE = 0.97`（大きい training table） | Model A: `R^2 = 0.7680`, `RMSE = 1.0094` | スケールは近いが、データスコープと記述子定義が異なるため厳密比較ではない |
| 学習 fit 参照値 | L05 については論文報告なし | Model B: `RMSE = 0.9641` | 拡張モデルはこの RP 独自 |

### Representative local run の環境

| 項目 | 値 |
|---|---|
| MATLAB | R2026b |
| Python | 3.14 |
| RDKit | 2026.09.3 |

---

## Acceptance Criteria

主要な受入判定は、両モデルが下記 CV 基準内に収まるかです。Model A vs Model B の比較は `L05` 拡張の解釈用の参考情報であり、それ単独では合否判定に使いません。

### Primary thresholds

| 指標 | 基準 | 根拠 |
|---|---|---|
| RMSE CV | `<= 1.20` | 公開 MoleculeNet/RDKit 条件に対する EasyMolKit が定めた基準。代表的な RP00 run より少し緩く置いている |
| R^2 CV | `>= 0.75` | RP00 の公開データ基準から引き継いだ EasyMolKit が定めた下限であり、論文の直接閾値ではない |

### Reference comparison

| 指標 | Model A | Model B | 差分 | t(4) | p(one-sided) |
|---|---|---|---|---|---|
| CV RMSE | 1.0166 | 0.9781 | -0.0385 | 9.263 | 0.0004 |
| CV R^2 | 0.7638 | 0.7813 | +0.0175 | -9.634 | 0.0003 |

**解釈**: `L05` 拡張は CV RMSE を下げ、CV R^2 を上げます。どちらの差も fold ごとの paired t-test では有意です。

### TPSA sign verification

この診断は主受入 PASS/FAIL 判定には入りませんが、Model B の解釈記録には含めます。多変量 fit における `TPSA` の偏回帰係数の符号が、`TPSA` と `logS` の周辺相関と一致するかを確認します。符号が反転した場合は、`TPSA` と `LogP`, `HBD`, `HBA` の相関を記録します。単独の化学的効果というより、多重共線性の可能性を示すためです。詳しくはローカル成果物 `metrics.json` の `tpsa_b2` と `model_b_coefficients.csv` を参照してください。

### Tolerance rationale

1. Delaney は `clogP` を使っており、この RP は RDKit `MolLogP` を使っています。
2. MoleculeNet の ESOL 表は 1,128 分子で、論文の学習系全体 2,874 分子とは一致しません。1,144 は Supporting Information の "small" subset です。
3. Rotatable bond と AromaticProportion の定義差が係数や説明力に影響する可能性があります。

---

## Discussion

### 原論文との差分

| 差分 | 詳細 |
|---|---|
| 評価設定 | 論文は training-set fit を中心に記述し、この RP は 5-fold CV を主指標にしています。直接比較のため全データ fit 指標も記録します |
| LogP 実装差 | 論文は `clogP`、この RP は RDKit `MolLogP` |
| データスコープ | 論文: 学習系全体 2,874 分子 + SI small subset 1,144 分子、この RP: MoleculeNet 版 1,128 分子 |
| 診断範囲 | この RP では VIF と TPSA sign verification を追加しています |

### `L05` は論文がすでに検討し除外した記述子と重複する

Delaney の METHOD 節は 9 個の候補パラメータをスクリーニングし、次のように 4 個だけを残しています: "It was found that only the first four parameters (clogP, MWT, RB, and AP) made significant contributions to the model (absolute t-statistic > 2), and the other five parameters were discarded."　除外されたパラメータには `H-bond donor count`, `H-bond acceptor count`, `Polar surface area`（Ertl の手法で計算、事実上 `TPSA` と同一）が含まれており、これは本 RP の `L05` 拡張 5 記述子のうち 3 つに相当します。論文の DISCUSSION 節はさらに踏み込み、次のように述べています: "Another interesting point is the complete lack of explicit H-bonding variables in the final model. They did not contribute in a significant way to the regression equation and other attempts to introduce them, such as multiplying donor and acceptor counts, failed to improve matters."

本 RP の Model B でも、`HBD` は実際に統計的に非有意です（`p = 0.153`）。これは Delaney の結論と一致します。`TPSA`（`p = 3.7e-9`）と `HBA`（`p = 1.2e-7`）は本 RP では有意ですが、`TPSA` の偏回帰係数は周辺相関に対して符号反転しており、Section 3 の診断ではこれをすでに多重共線性によるものと説明しています（単独の化学的効果ではない）。H-bond/PSA 系記述子 3 つのうち 2 つが純粋な新規シグナルとして振る舞っていない以上、上記の CV 改善は主に、Delaney の論文が検討していない `FractionCSP3` と `QED` に起因すると解釈すべきであり、Delaney 自身の H-bond/PSA 系記述子に関する否定的な結論に反する証拠として読むべきではありません。

### `QED` は Model B の他 8 記述子のうち 6 つと構造的に重複する

`QED`（Bickerton et al., *Nat. Chem.* 2012, "Quantifying the chemical beauty of drugs"）自体が、`MW, ALOGP, HBA, HBD, PSA, ROTB`、芳香環数、structural alerts から算出される合成デシラビリティスコアです。これら 8 指標のうち 6 つ（`MolWt, LogP, HBA, HBD, TPSA, RotBonds`）は、すでに Model B の独立した列として存在しています。そのため `QED` を追加することは、Model B がまだ生の形でアクセスできていなかった化学情報を新たに導入するというより、既存記述子の固定的な非線形変換をもう一層加えることに相当します。

この構造的な重複にもかかわらず、代表 run における `QED` 自身の VIF は `1.14` であり、この README の他所で用いている中程度多重共線性のしきい値 `5` を大きく下回ります（比較: `TPSA` は `12.12`、`HBA` は `8.72`）。また `QED` の係数は `L05` 拡張 5 記述子の中で最も有意です（`p = 3.0e-11`）。これは `QED` が重複した情報としてではなく、主に Model A の記述子に対する非線形・交互作用項として働いていることを示唆します。ただし Model B の改善のうち `QED` に帰属する部分は、この合成・交互作用効果として解釈すべきであり、`L05` の中で唯一、他 8 記述子と統計的に独立かつ論文のスクリーニング対象にも含まれていなかった `FractionCSP3` とは区別する必要があります。

### Main takeaways

- Delaney の 4 記述子モデルは EasyMolKit 上で再現可能です。
- `L05` 拡張は、この実装とデータ条件では予測精度を改善しますが、その改善は `TPSA`/`HBD`/`HBA` ではなく `FractionCSP3` と `QED` に起因すると考えるのが妥当です。`TPSA`/`HBD`/`HBA` は Delaney 自身の記述子スクリーニングで非有意と結論されています（詳細は上記）。
- Model B では `TPSA` 周辺に強い多重共線性があり、係数符号の解釈を切り離さないために `tpsa_b2` 診断を残しています。

---

## Related Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp01_esol.m` | main reproduction script |
| `lock_template.json` | runtime metadata と acceptance thresholds のスキーマ |
| `repro/rp00_esol/` | 先行する baseline RP |

## Local Outputs Generated at Runtime

以下のファイルはスクリプト実行時にローカルで生成され、provenance や追加確認に使えます。

| Local artifact path | 内容 |
|---|---|
| `result/runs/<ts>/metrics.json` | 評価指標。`tpsa_b2` を含む |
| `result/runs/<ts>/predictions.csv` | 実測値、予測値、記述子 |
| `result/runs/<ts>/model_b_coefficients.csv` | Model B の係数表 |
| `result/runs/<ts>/predicted_vs_actual.png` | predicted vs actual 散布図 |
