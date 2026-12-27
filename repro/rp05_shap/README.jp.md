# RP05: BBBP ECFP4 に対する SHAP 再現

[English README](./README.md)

この再現では、Morgan ECFP4 指紋を用いた BBBP 分類に対して、MATLAB のワークフローが SHAP 系特徴量帰属をどこまで再現できるかを、Python SHAP パイプラインを実務上の参照として評価します。

---

## Key Takeaway

- このディレクトリで最も強く検証済みの結果は、ロジスティック回帰に対する MATLAB 側の解析的 linear-SHAP 再現です。ただし原論文自体はロジスティック回帰に SHAP を適用しておらず、RF/ExtraTrees/GB には TreeSHAP、DNN には KernelSHAP を適用しています。つまり本 RP の検証済み結果は、原論文が扱っていないモデルクラスに対する SHAP 式の再現です。
- 正則化設定を Python 参照に揃えると、特徴量重要度ランキングは十分近くなり、**rho = 0.9274** を示します。
- 原論文の実際のモデルクラスに対応する tree 系の比較経路は、まだ完了した再現結果ではありません。代表 run では MATLAB `shapley()` の検証を、想定実行時間がガードレールを超えた時点で早期停止しています。

MATLAB 線形経路で用いた最小限の解析式:

```matlab
shap_te = (X_te - mean(X_tr, 1)) .* beta';
```

この線形モデルでは、実務上の要点は単純です。解析式そのものは十分機能しており、残る差は SHAP 式よりもモデル正則化設定の違いに左右されます。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp05_shap/rp05_shap.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 事前に一度 `emk.setup.installExtra("repro")` を実行 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 514 s |
| 論文との主な違い | データは BBBP。論文が SHAP を適用していないロジスティック回帰を使う |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Rodriguez-Perez, R. & Bajorath, J. (2020). Interpretation of Machine Learning Models Using Shapley Values: Application to Compound Potency and Multi-target Activity Predictions. *J. Comput.-Aided Mol. Des.* 34:1013-1026. |
| DOI | [10.1007/s10822-020-00314-0](https://doi.org/10.1007/s10822-020-00314-0) |
| タスク | BBBP 分類に対する SHAP ベース解釈 |
| モデル群 | Morgan ECFP4 指紋上のロジスティック回帰とランダムフォレスト |
| データ | BBBP from MoleculeNet / DeepChem（`2039` 有効分子） |
| 原論文の文脈 | Rodriguez-Perez & Bajorath は ChEMBL / ZINC の活性・ポテンシー課題に対して、folded ECFP4（`1024` bit）、analog-series ベースの train/test 分離、外部テスト評価で SHAP を検証している。本 RP は BBBP、`2048` bit RDKit Morgan ECFP4、ローカルなランダム split を用いる。原論文が SHAP を適用しているのは RF/ExtraTrees/GB（TreeSHAP）と DNN（KernelSHAP）のみで、ロジスティック回帰への適用はない |
| 主結果 | MATLAB の解析的 linear-SHAP は、整合する Python linear-SHAP 参照に対して **Spearman rho = 0.9274** に到達 |

---

## Scope

このディレクトリには次の 3 層があります。

| レイヤー | 目的 | 状態 |
|---|---|---|
| Python linear-SHAP 参照 | ロジスティック回帰 SHAP ワークフローの基準線 | Validated |
| MATLAB 解析的 linear-SHAP | Python 線形参照に対する主要な MATLAB 再現 | Validated |
| MATLAB `shapley()` tree study | Python TreeSHAP に対するランダムフォレスト実行可能性比較 | Exploratory only |

現在のコードは、exploratory tree-SHAP study の大きな benchmark grid を既定では実行しません。

---

## Environment

実行時バージョンは、run directory 配下の `lock_snapshot.json` に記録されます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | EasyMolKit Embedded Python |
| Python パッケージ | `emk.setup.installExtra("repro")` で導入（実測: `shap` 0.54.1、`scikit-learn` 1.10.0） |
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

スクリプトは、ロジスティック回帰ベースラインについて、全有効データ上の 5-fold CV AUC も報告します。

---

## Script

主な流れ:

| Section | 内容 |
|---|---|
| Section 0 | セットアップ、Python 初期化、環境記録 |
| Section 1 | BBBP データセット path の解決 |
| Section 2 | Python ロジスティック回帰 SHAP 参照の実行 |
| Section 2b | 改訂ロジスティック回帰比較経路の実行 |
| Section 2c | MATLAB 解析的 linear-SHAP 比較の実行 |
| Section 2d | exploratory な MATLAB `shapley()` tree benchmark の実行 |
| Section 3-4 | 結果抽出と可視化 |
| Section 5 | ローカル数値チェック |
| Section 6 | metrics と runtime metadata の保存 |

主なファイル:

| ファイル | 内容 |
|---|---|
| `rp05_shap.m` | 主たる MATLAB 再現スクリプト |
| `rp05_shap_core.py` | Python 参照ワークフローとデータ書き出し helper |
| `lock_template.json` | runtime metadata template |

---

## Expected Result

代表的な検証済み run 日付: **2026-12-25**（R2026b、Desktop）。

### ロジスティック回帰参照経路

| 指標 | 値 | 解釈 |
|---|---|---|
| ROC-AUC CV | `0.9096 +/- 0.0083` | ベースラインのロジスティック回帰性能 |
| Linear-SHAP vs LR 重みランキング rho | `0.8538` | ベースライン経路における Python 内部整合性チェック |
| 改訂 LR ROC-AUC CV | `0.9143 +/- 0.0079` | 改訂比較経路 |
| baseline vs revised ランキング rho | `0.9149` | 2 つの LR 設定間のランキング類似度 |
| Top-20 overlap | `14 / 20` | 共通する上位 fingerprint bit 数 |

### MATLAB 解析的 linear-SHAP

| 比較 | Spearman rho |
|---|---:|
| MATLAB 解析的 SHAP vs Python linear SHAP (`C=1.0`) | **`0.9274`** |
| MATLAB 解析的 SHAP vs Python linear SHAP (`C=0.10`) | `0.8355` |

解釈:

- 正則化を揃えた比較（`C=1.0`）が、この RP の主たる検証済み MATLAB 結果です。
- `C=0.10` で一致度が下がることは、残る差の多くが正則化不一致で説明できる可能性を示します。

### Exploratory tree-SHAP study

代表 benchmark 結果:

| 項目 | 値 |
|---|---:|
| Configured mode | `exploratory` |
| Configured `n_eval` grid | `[1, 2, 4]` |
| Configured repeats | `1` |
| Benchmark `n_eval` | `1` |
| Benchmark runtime | `155.2 s` |
| Projected total runtime | `18.1 min` |
| Benchmark rho | `0.5823` |
| Outcome | Early stop |

この benchmark 行は runtime guardrail の計測にすぎません。より大きな tree-SHAP grid が完了した証拠ではありません。

R2026b の再実行（Desktop、2026-12-25）では、探索の grid は `n_eval` = 1 と 2 まで進み、600 s の予算で止まりました（`formal_zone_evaluable` = false）。MATLAB Online（CPU）では、想定時間 782.8 s が予算 600 s を超えるため、`n_eval` = 1 で止まりました。

---

## Verification

このディレクトリでは、検証済みの線形経路に対して単純なローカル数値チェックを用います。

| 指標 | 受入規則 |
|---|---|
| ロジスティック回帰 ROC-AUC CV | `>= 0.85` |
| 改訂ロジスティック回帰 ROC-AUC CV | `>= 0.85` |
| Python linear-SHAP 整合性 rho | `>= 0.85` |
| MATLAB 解析的 linear-SHAP 一致度 | matched-case rho が高く保たれること。代表検証値は `0.9274` |

解釈:

- ロジスティック回帰ベースラインは、意図した比較には十分な性能です。
- MATLAB 解析的 linear-SHAP 経路が、この RP の主たる検証済み再現結果です。
- tree 系経路は依然 exploratory であり、MATLAB と Python の完全同等性主張として読むべきではありません。

---

## Differences from the Paper

| 差分 | 内容 |
|---|---|
| 参照基準 | この再現では Python SHAP を実務上の参照とみなし、MATLAB がどこまで近づけるかを問う |
| 線形経路 | MATLAB は Python explainer を直接呼ばず、解析的 linear-SHAP 式を用いる |
| tree 経路 | tree 系 SHAP は完全な同等性主張ではなく実行可能性 study として扱う |
| データセット / タスク | 本 RP は `2048` bit の RDKit Morgan ECFP4 を用いた BBBP 分類に焦点を当てており、原論文の ChEMBL / ZINC 活性・ポテンシー課題および folded `1024` bit ECFP4 とは一致しない |
| 検証プロトコル | 原論文は analog-series ベースの外部テスト分離を用いるのに対し、本 RP は stratified random CV とローカルな 80/20 SHAP 比較 split を用いる |
| モデルクラスの範囲 | 原論文が SHAP を適用しているのは RF/ExtraTrees/GB（TreeSHAP）と DNN（KernelSHAP）のみで、ロジスティック回帰への適用はない。本 RP で唯一「Validated」とされている本命結果（linear SHAP, rho = 0.9274）は、原論文が扱っていないモデルクラス（線形モデル）に対するものであり、原論文の実際の手法に対応する tree-SHAP 経路は上記 Scope の通り「Exploratory only」のままである |

---

## Discussion

- MATLAB 側の linear-SHAP ワークフローを Python 参照に対して検証したいなら、この再現はすでに有用です。
- この RP の最も強い主張は「MATLAB SHAP がどこでも Python と一致する」ことではなく、「モデル設定を揃えた線形ケースでは解析式がよく一致する」ことです。
- tree 系経路は現在のワークフローでは runtime 制約が強く、より広い benchmark 設計はあるものの、既定スクリプトはその大きな study を完了しません。
- Rodriguez-Perez & Bajorath (2020) はロジスティック回帰に SHAP を適用しておらず、論文が扱うのは RF/ExtraTrees/GB への TreeSHAP と DNN への KernelSHAP です。したがって本 RP で唯一「Validated」とされている結果は、原論文の対象外のモデルクラスに対する SHAP 式の再現であり、原論文の実際の手法に対応する tree-SHAP 経路は依然 exploratory のままです。本 RP を Rodriguez-Perez & Bajorath 自身の SHAP 手法の検証済み再現として読むべきではありません。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp05_shap.m` | 主たる MATLAB 再現スクリプト |
| `rp05_shap_core.py` | Python 参照ワークフローと export helper |
| `lock_template.json` | runtime metadata template |

スクリプト実行により、metrics、plot、environment snapshot などのローカル runtime 出力が run directory 配下に生成されます。
