# RP05: BBBP ECFP4 に対する SHAP 再現

[English README](./README.md)

この再現では、Morgan ECFP4 指紋を用いた BBBP 分類に対して、MATLAB のワークフローが SHAP 系特徴量帰属をどこまで再現できるかを、Python SHAP パイプラインを実務上の参照として評価します。

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Rodriguez-Perez, R. & Bajorath, J. (2020). Interpretation of Machine Learning Models Using Shapley Values: Application to Compound Potency and Multi-target Activity Predictions. *J. Comput.-Aided Mol. Des.* 34:1013-1026. |
| DOI | [10.1007/s10822-020-00314-0](https://doi.org/10.1007/s10822-020-00314-0) |
| タスク | BBBP 分類に対する SHAP ベース解釈 |
| モデル群 | Morgan ECFP4 指紋上のロジスティック回帰とランダムフォレスト |
| データ | BBBP from MoleculeNet / DeepChem（`2039` 有効分子） |
| 主結果 | MATLAB の解析的 linear-SHAP は、対応する Python linear-SHAP 参照に対して **Spearman rho = 0.9274** に達する |

---

## Key Takeaway

- このディレクトリで最も強い検証済み成果は、ロジスティック回帰に対する MATLAB の解析的 linear-SHAP 再現です。
- 正則化設定を Python 参照に合わせたとき、得られる特徴量重要度順位はかなり近くなります: **rho = 0.9274**。
- tree 系比較経路は、まだ完了した再現結果ではありません。代表 run では、MATLAB `shapley()` の予測実行時間がガードレールを超えたため早期停止しています。

MATLAB 線形経路で使う最小の解析式:

```matlab
shap_te = (X_te - mean(X_tr, 1)) .* beta';
```

この線形モデル条件での実務上の要点は単純で、解析式自体は十分機能し、残る差分は SHAP 式そのものよりもモデル正則化の違いに敏感だということです。

---

## Scope

このディレクトリには、3 つの関連レイヤーがあります。

| レイヤー | 目的 | 状態 |
|---|---|---|
| Python linear-SHAP 参照 | ロジスティック回帰 SHAP の基準ワークフロー | Validated |
| MATLAB 解析的 linear-SHAP | Python 線形参照に対する主たる MATLAB 再現 | Validated |
| MATLAB `shapley()` tree study | Python TreeSHAP に対するランダムフォレスト実現可能性比較 | Exploratory only |

`F3_spec.md` には exploratory tree-SHAP study の詳細設計があります。ただし現行コードは、spec 側のより大きな benchmark grid を既定では実行しません。

---

## Environment

実行時の実バージョンは、実行後にローカル run directory 内の `lock_snapshot.json` に保存されます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降 |
| Python | EasyMolKit Embedded Python |
| Python パッケージ | `shap>=0.49.1`, `scikit-learn>=1.7` |
| ライブラリ | RDKit, NumPy, SciPy, pandas |
| Toolbox | Statistics and Machine Learning Toolbox |

### Descriptor Definition

| 記述子 | ツール | 定義 |
|---|---|---|
| Morgan ECFP4 | RDKit | `radius=2`, `nBits=2048` の Morgan fingerprint |

---

## Data

- **Source**: MoleculeNet / DeepChem BBBP
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: 元データ提供元の条件に従う
- **Cache path**: `data/benchmark/bbbp.csv`
- **使用件数**: SMILES 妥当性確認後の `2039` 有効分子
- **SHAP 比較 split**: `seed=42` の stratified 80/20 train/test split（`train=1631`, `test=408`）

ロジスティック回帰ベースラインについては、全有効データ上の 5-fold CV AUC も併せて報告します。

---

## How to Run

MATLAB で project root から次を実行します。

```matlab
cd repro/rp05_shap
edit rp05_shap.m
```

その後、Ctrl+Enter で section ごとに実行します。

前提条件:

- MATLAB から設定済み Python 環境を初期化できること
- その Python 環境に RDKit と `shap` が入っていること
- EasyMolKit のデータ取得が手元で動作すること

主な流れ:

| Section | 内容 |
|---|---|
| Section 0 | セットアップ、Python 初期化、環境記録 |
| Section 1 | BBBP データセットのパス解決 |
| Section 2 | Python のロジスティック回帰 SHAP 参照を実行 |
| Section 2b | 改訂ロジスティック回帰比較経路を実行 |
| Section 2c | MATLAB 解析的 linear-SHAP 比較を実行 |
| Section 2d | exploratory な MATLAB `shapley()` tree benchmark を実行 |
| Section 3-4 | 結果抽出と図生成 |
| Section 5 | ローカル数値チェック |
| Section 6 | metrics と runtime metadata を保存 |

主なファイル:

| ファイル | 内容 |
|---|---|
| `rp05_shap.m` | 主たる MATLAB 再現スクリプト |
| `rp05_shap_core.py` | Python 参照ワークフローとデータ出力 helper |
| `F3_spec.md` | exploratory tree-SHAP benchmark の詳細仕様 |
| `lock_template.json` | runtime metadata template |

---

## Expected Result

代表的な検証 run 日付: **2026-06-29**。

### ロジスティック回帰参照経路

| 指標 | 値 | 解釈 |
|---|---|---|
| ROC-AUC CV | `0.9096 +/- 0.0083` | ベースラインのロジスティック回帰性能 |
| Linear-SHAP vs LR 重み順位 rho | `0.8538` | ベースライン経路における Python 内部整合チェック |
| 改訂 LR ROC-AUC CV | `0.9143 +/- 0.0079` | 改訂比較経路 |
| baseline vs revised 順位 rho | `0.9149` | 2 つの LR 設定の順位類似度 |
| Top-20 overlap | `14 / 20` | 上位 fingerprint bit の共有数 |

### MATLAB 解析的 linear-SHAP

| 比較 | Spearman rho |
|---|---:|
| MATLAB 解析的 SHAP vs Python linear SHAP (`C=1.0`) | **`0.9274`** |
| MATLAB 解析的 SHAP vs Python linear SHAP (`C=0.10`) | `0.8355` |

観測に基づく解釈:

- 正則化を合わせた比較 (`C=1.0`) が、主たる検証済み MATLAB 結果です。
- `C=0.10` で一致度が下がることから、残る差分の多くは正則化不一致で説明できる可能性があります。

### Exploratory tree-SHAP study

代表 benchmark の結果:

| 項目 | 値 |
|---|---:|
| Configured mode | `exploratory` |
| Configured `n_eval` grid | `[1, 2, 4]` |
| Configured repeats | `1` |
| Benchmark `n_eval` | `1` |
| Benchmark runtime | `469.7 s` |
| Projected total runtime | `54.8 min` |
| Benchmark rho | `0.5823` |
| Outcome | Early stop |

この benchmark 行は runtime guardrail のための測定値にすぎません。より大きな tree-SHAP grid を完了した証拠ではありません。

---

## Verification

このディレクトリでは、検証済み線形経路に対して単純なローカル数値チェックを使っています。

| 指標 | 受け入れ条件 |
|---|---|
| ロジスティック回帰 ROC-AUC CV | `>= 0.85` |
| 改訂ロジスティック回帰 ROC-AUC CV | `>= 0.85` |
| Python linear-SHAP 整合 rho | `>= 0.85` |
| MATLAB 解析的 linear-SHAP 一致度 | matched-case rho が高く保たれること。代表検証値は `0.9274` |

解釈:

- ロジスティック回帰ベースラインは、意図した比較に十分な性能です。
- MATLAB 解析的 linear-SHAP 経路が、この RP における主たる検証済み再現結果です。
- tree 系経路は、まだ exploratory であり、MATLAB と Python の完全一致主張として読むべきではありません。

---

## Differences from the Paper

| 差分 | 内容 |
|---|---|
| 参照基準 | この再現では Python SHAP を実務上の参照とし、MATLAB がどこまで近づけるかを問う |
| 線形経路 | MATLAB は Python explainer を直接呼ばず、解析的 linear-SHAP 式を使う |
| tree 経路 | tree 系 SHAP は完全一致主張ではなく実現可能性 study として扱う |
| データセット / タスク | 原論文の広い適用範囲ではなく、BBBP 分類と ECFP4 指紋に焦点を当てる |

---

## Discussion

- MATLAB 側の linear-SHAP ワークフローを Python 参照に対して検証したい、という目的には、この再現はすでに有用です。
- この RP の最も強い結論は「MATLAB SHAP がどこでも Python と一致する」ではなく、「モデル設定を揃えた線形ケースでは解析式がよく一致する」という点です。
- tree 系経路は現行ワークフローでは runtime 制約が強いままです。`F3_spec.md` にはより広い benchmark 設計がありますが、既定スクリプト経路はその大きな study を完了しません。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語 canonical README |
| `README.jp.md` | 日本語 companion README |
| `rp05_shap.m` | 主たる MATLAB 再現スクリプト |
| `rp05_shap_core.py` | Python 参照ワークフローと export helper |
| `F3_spec.md` | exploratory tree-SHAP の詳細仕様 |
| `lock_template.json` | runtime metadata template |

スクリプト実行により、metrics、図、environment snapshot などのローカル runtime 出力も run directory に生成されます。
