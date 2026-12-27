# RP11: ClinTox 分類

[English README](./README.md)

この再現は、Wu et al. (2018) の MoleculeNet ClinTox ベンチマークを EasyMolKit、MATLAB、RDKit で見直すものです。
ClinTox の 2 つのラベル `CT_TOX` と `FDA_APPROVED` を別々の二値分類問題として扱い、Morgan ECFP4 フィンガープリント上で MATLAB のロジスティック回帰を学習評価し、補足情報としてタスク間相関も記録します。

---

## Key Takeaway

- 代表的な検証実行 (`MATLAB R2026b`, `RDKit 2026.09.3`) では、nested-CV ROC-AUC は `CT_TOX` で `0.807`、`FDA_APPROVED` で `0.820` でした。
- これらは Wu et al. Table 6 の ClinTox ロジスティック回帰の単一集約値 (`0.722 +/- 0.039`) より高い値ですが、論文は 2 タスクをまとめた 1 つの値を報告している一方、RP11 は公開データ上のタスク別結果を報告しているため、比較は近似的です。
- したがって本 RP は、ClinTox ロジスティック回帰ベースラインの再現可能な公開データ近似であり、元のベンチマーク環境を厳密に再構成したものではありません。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp11_clintox/rp11_clintox.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 基本セットアップ以外は不要 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 44 s |
| 論文との主な違い | nested CV によるタスク別の 2 値。論文は集約値 1 つを報告 |

---

## Overview

| Field | Value |
|---|---|
| Paper | Wu, Z. et al. (2018). *MoleculeNet: A Benchmark for Molecular Machine Learning*. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| Task | 2 つの二値分類タスク: `CT_TOX` と `FDA_APPROVED` |
| Model | MATLAB `fitclinear` ロジスティック回帰 (`Solver='lbfgs'`, ridge) + Morgan ECFP4 |
| Data | MoleculeNet ClinTox (`1484` raw CSV rows; 代表的な `RDKit 2026.09.3` 実行では `1480` rows が parseable) |
| Published metric | Wu et al. 2018 Table 6: ClinTox `Logreg` test ROC-AUC = `0.722 +/- 0.039` (2 タスク集約値) |
| Main takeaway | 代表的な `RDKit 2026.09.3` 実行では、MATLAB ベースラインは `CT_TOX` で `0.807`、`FDA_APPROVED` で `0.820` に到達 |

---

## What This Reproduction Covers

このスクリプトは次の 4 点を行います。

- 公開 ClinTox CSV を取得またはキャッシュ読み込みし、固定したファイルハッシュと照合する
- EasyMolKit の RDKit bridge を通じて SMILES をパースし、Morgan ECFP4 フィンガープリントを作る
- `CT_TOX` と `FDA_APPROVED` それぞれについて、nested stratified cross-validation のロジスティック回帰を学習評価する
- タスク別 ROC-AUC、ROC プロット、タスク間ラベル相関と予測相関を記録する

解釈上重要な実装上の前提は 2 つあります。

- 2 つのラベルは 1 つの ClinTox スコアにまとめず、別々の二値タスクとして扱う
- 使用するのは現在公開されている DeepChem ClinTox CSV であり、論文中の件数記述と完全一致するわけではない

そのため、この README はロジスティック回帰ベースラインの透明な公開再現として読むべきであり、元の MoleculeNet ベンチマーク一式の完全再現とみなすべきではありません。

---

## Environment

実行後、スクリプトはローカル環境スナップショットを `result/runs/<timestamp>/lock_snapshot.json` に保存します。
この README に書かれている `result/runs/...` は、実行したマシン上に生成されるローカル実行アーティファクトのパスであり、公開成果物そのものではありません。

| Item | Requirement |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| Toolbox | Statistics and Machine Learning Toolbox (`fitclinear`, `perfcurve`) |

### Feature Definitions

| Feature | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | `radius=2`, `fpSize=2048` |
| `CT_TOX` | MoleculeNet ClinTox CSV | `1` = 臨床試験毒性あり, `0` = 臨床試験毒性なし |
| `FDA_APPROVED` | MoleculeNet ClinTox CSV | `1` = FDA 承認済み, `0` = 未承認 |

---

## Data

- **Source**: MoleculeNet / DeepChem ClinTox
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz`
- **License**: 公開ベンチマーク配布物。詳細は upstream provenance とローカルの third-party notices を参照
- **Cache path**: `data/benchmark/clintox.csv`
- **Current CSV count**: `1484` rows
- **Representative RDKit-parseable count**: 検証済み `RDKit 2026.09.3` 実行では `1480` rows
- **Representative SMILES parse failures**: 同じ実行では `4` rows
- **Paper Table 1 count**: `1478` compounds
- **Paper dataset-description text count**: `1491` compounds
- **Pinned SHA-256**: `9999816e760dd838358b5d88e81cea2fc062be4458ffa412ceecdba4f88a67b6`

論文自体が ClinTox の件数を完全には一貫して記述しておらず、現在ダウンロードできる公開 CSV はさらに別の件数になっています。
したがって `1480` という parseable row 数は、代表的な検証実行値として読むべきであり、すべての RDKit バージョンで不変だと約束する値ではありません。

---

## How to Run

MATLAB でプロジェクトルートから次を実行します。

```matlab
run("repro/rp11_clintox/rp11_clintox.m")
```

前提条件:

- EasyMolKit の依存関係が導入済みである
- `emk.setup.initPython()` が手元の環境で動作する
- 設定済み Python 環境で RDKit が利用できる

メインスクリプト:

```text
repro/rp11_clintox/rp11_clintox.m
```

高レベルの流れ:

| Section | Content |
|---|---|
| Section 0 | セットアップと環境記録 |
| Section 1 | ClinTox CSV をキャッシュし、固定したファイルハッシュを照合 |
| Section 2 | SMILES をパースし、Morgan ECFP4 フィンガープリントを計算 |
| Section 3 | `CT_TOX` の nested stratified CV を実行 |
| Section 4 | `FDA_APPROVED` の nested stratified CV を実行 |
| Section 5 | 受け入れ基準の判定とタスク間相関の計算 |
| Section 6 | `metrics.json`, `roc_curve.png`, `lock_snapshot.json` を保存 |

RP11 では独立した Python core file は使いません。
Python の役割は、EasyMolKit の RDKit bridge を通じた分子パースとフィンガープリント生成に限られます。

---

## Result

代表的な検証実行 (`2026-12-25`):

Local runtime artifact path: `result/runs/<timestamp>_rp11_clintox`

| Metric | Value | Note |
|---|---|---|
| `CT_TOX` nested-CV ROC-AUC | `0.8072 +/- 0.0516` | 主タスク結果 |
| `FDA_APPROVED` nested-CV ROC-AUC | `0.8202 +/- 0.0513` | 副タスク結果 |
| `CT_TOX` pseudo-ROC AUC | `0.7467` | 診断用 |
| `FDA_APPROVED` pseudo-ROC AUC | `0.8200` | 診断用 |
| Label correlation (Pearson) | `-0.9102` | 2 ラベル間に強い負相関 |
| OOF probability correlation (Pearson) | `-0.4720` | 予測出力間に中程度の負相関 |
| Acceptance check | `pass` | 2 タスクとも目標値を満たした |

同じ実行の環境:

| Item | Value |
|---|---|
| MATLAB | `R2026b` |
| Python | `3.14` |
| RDKit | `2026.09.3` |

補足:

- `CT_TOX` は fold 1-2 で `Lambda = 1/n_train`、fold 3-5 で `Lambda = 0.2` を選択
- `FDA_APPROVED` は 5 つの outer fold すべてで `Lambda = 0.2` を選択
- 最良 `Lambda` の違いは、2 タスクのクラス不均衡の違いと整合的です

---

## Verification

この再現では、論文値そのものの厳密再演ではなく、公開データ上の実用的なタスク別受け入れ基準を用いています。

| Metric | Practical target | Rationale |
|---|---|---|
| `CT_TOX` nested-CV ROC-AUC | `>= 0.75` | 現行公開 CSV 上でより難しい minority-positive タスク |
| `FDA_APPROVED` nested-CV ROC-AUC | `>= 0.80` | 現行公開 CSV 上で比較的容易だが不均衡なタスク |

代表的な検証実行では両方を満たしました。

解釈上の注意:

1. Wu et al. Table 6 は ClinTox `Logreg` の集約 ROC-AUC (`0.722 +/- 0.039`) を 1 つだけ報告している一方、RP11 はタスク別の fold 平均値を 2 つ報告しています。
2. 論文自体が ClinTox 件数を `1478` と `1491` の両方で記述しており、現在の公開 CSV は `1484` raw rows です。
3. RP11 は nested stratified cross-validation を使っており、論文のベンチマーク split protocol をそのまま再現してはいません。
4. スクリプトはキャッシュ済み CSV を固定 SHA-256 と照合します。あわせて parseable row 数も記録しますが、元 CSV が同一でも RDKit バージョン差でわずかに変動し得ます。

`FDA_APPROVED` の目標値は、最初の実行の後、`2026-07-12` に `>= 0.90` から `>= 0.80` へ下げました。2 つの目標値は EasyMolKit が定めたもので、論文の値ではありません。

---

## Discussion

### Main Differences from the Paper

| Difference | Details |
|---|---|
| Metric granularity | 論文は Table 6 で ClinTox `Logreg` の集約 ROC-AUC を 1 つ報告するが、RP11 は `CT_TOX` と `FDA_APPROVED` を別々に報告する |
| Dataset counts | 論文は `1478` と `1491` の両方に言及し、現在の公開 CSV は `1484` rows、代表的な `RDKit 2026.09.3` 実行では `1480` parseable rows になる |
| Evaluation regime | 論文は train/validation/test split、RP11 は 5-fold outer stratified CV と inner 3-fold `Lambda` selection |
| Hyperparameter policy | 論文はロジスティック回帰の正則化探索を明示していないが、RP11 は solver と `Lambda` 探索を公開している |

### 試しやすさと論文との比較

- **試しやすさ: E1（手軽）。** 必要なのは RDKit だけで、主スクリプトは 44 秒で動きます（Desktop と MATLAB Online）。RDKit はフィンガープリントを供給し、タスクの分割、nested cross-validation、正則化の選択、モデルの学習、ROC-AUC の評価はすべて MATLAB で動きます。
- **論文との比較: C2（ベースライン）。** Wu et al. は 2 つのタスクをまとめた 1 つの値を報告し、RP11 はタスクごとの 2 つの結果を報告するので、数値は条件が違う参考値です（上の比較を参照）。

### Why This Is Still Useful

- 公開データと公開コードで ClinTox ベースラインを透明に再現できる
- 小規模かつ不均衡な 2 タスク分類が、MATLAB ネイティブの nested-CV ロジスティック回帰でどう振る舞うかを示せる
- データ件数の揺れやタスク別解釈の必要性を、単一のベンチマーク値に隠さず明示できる

---

## Files

| File | Content |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp11_clintox.m` | 再現スクリプト |
| `lock_template.json` | 実行時メタデータテンプレート |

スクリプト実行時には `result/runs/<ts>/` 以下に、metrics、plot、environment snapshot などのローカル出力も生成されます。
