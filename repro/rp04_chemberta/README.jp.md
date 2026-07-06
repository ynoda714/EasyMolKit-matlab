# RP04: ChemBERTa BBBP 線形プローブ

[English README](./README.md)

この再現では、凍結した ChemBERTa エンコーダと単純な線形分類器の組み合わせが、MoleculeNet / DeepChem の BBBP データセットで強いベースラインになるかを検証します。

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Chithrananda, S. et al. (2020). ChemBERTa: Large-Scale Self-Supervised Pretraining for Molecular Property Prediction. *arXiv*:2010.09885. |
| DOI | [10.48550/arXiv.2010.09885](https://doi.org/10.48550/arXiv.2010.09885) |
| タスク | BBB 透過性の二値分類 |
| モデル | `seyonec/ChemBERTa-zinc-base-v1` の凍結エンコーダ + ロジスティック回帰線形プローブ |
| データ | BBBP from MoleculeNet / DeepChem（`2050` 行中 `2039` 有効分子） |
| 主結果 | 代表的な `max_length=512` run で **ROC-AUC CV = 0.9270 +/- 0.0107** |

> **注記**: 上記の `ChemBERTa 10M ROC-AUC = 0.643` は、同一モデルとの比較としてではなく、論文の一般的な文脈情報として引用しています。Chithrananda et al. の `ChemBERTa 10M` は PubChem 由来の 10M SMILES サブセットで事前学習されていますが、本 RP のチェックポイント（`seyonec/ChemBERTa-zinc-base-v1`）は、それとは異なる、より小規模な ZINC 約 100K サブセットで事前学習されています。コーパスも規模も異なり、同一系列のモデルではありません。詳細は「Differences from the Paper」を参照してください。

---

## Key Takeaway

- 凍結 ChemBERTa の CLS 埋め込みだけでも、この設定の BBBP では強いベースラインになり、代表的な RP02 / RP03 比較基準を上回ります。
- トークン上限を `128` から `512` に増やすと切り捨ては解消されますが、AUC の差は実質無視できます: `0.9271 -> 0.9270`（`delta = -0.0001`）。

最小の再実行入口:

```matlab
result_json = run_rp04(csv_path, max_len=512);
```

実務上の要点は、初期の `max_length=128` 切り捨て問題は確かに存在したものの、この BBBP の frozen-embedding 条件では影響が小さかった、という点です。

---

## Scope

このディレクトリには、1 本の主再現経路と 2 本の follow-up variant があります。

| 経路 | Python の役割 | MATLAB の役割 | 目的 |
|---|---|---|---|
| `rp04_chemberta.m` | tokenization、ChemBERTa 埋め込み、ロジスティック回帰 | orchestration とレポート | 公開向け主結果 |
| `rp04_chemberta_f1.m` | tokenization と埋め込み | `fitclinear` によるロジスティック回帰 | 分類器段を MATLAB に移せるかの確認 |
| `rp04_chemberta_f1a.m` | tokenization のみ | ONNX ChemBERTa 推論 + `fitclinear` | 下流経路の大部分を MATLAB に移せるかの確認 |

これは元論文の完全一致再現ではありません。split 条件、チェックポイントの選択、下流学習法はいずれも論文とは異なり、その差分は後述します。

---

## Environment

実行時の実バージョンは、実行後にローカル run directory 内の `lock_snapshot.json` に保存されます。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025a 以降 |
| Python | 3.10 |
| RDKit | 2022.03 以降 |
| transformers | 5.0 以降 |
| scikit-learn | 1.0 以降 |
| onnx | `rp04_chemberta_f1a.m` の ONNX 経路でのみ必要 |
| Toolbox | 主経路は MATLAB/Python 連携以外の追加不要。`rp04_chemberta_f1.m` では Statistics and Machine Learning Toolbox が必要。`rp04_chemberta_f1a.m` ではさらに Deep Learning Toolbox も必要。 |

### Feature Definition

| 特徴量 | ツール | 定義 |
|---|---|---|
| ChemBERTa CLS 埋め込み | `seyonec/ChemBERTa-zinc-base-v1` | SMILES tokenization 後の凍結 RoBERTa 系エンコーダ最終層 `[CLS]` 表現 |

---

## Data

- **Source**: MoleculeNet / DeepChem BBBP
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: 研究・教育用途の MoleculeNet ベンチマークデータ
- **Cache path**: `data/benchmark/bbbp.csv`
- **使用件数**: `2050` 行のうち `2039` 有効分子
- **Data hash**: ローカル runtime `lock_snapshot.json` に記録

---

## How to Run

MATLAB で project root から次を実行します。

```matlab
cd repro/rp04_chemberta
edit rp04_chemberta.m
```

その後、Ctrl+Enter で section ごとに実行します。

前提条件:

- MATLAB から設定済み Python 環境を初期化できること
- その Python 環境に RDKit、`transformers`、`scikit-learn` が入っていること
- ChemBERTa チェックポイントがローカルにあるか、Hugging Face から取得可能であること
- `onnx` は `rp04_chemberta_f1a.m` でのみ追加で必要

主スクリプトの構成:

| Section | 内容 |
|---|---|
| Section 0 | セットアップと環境記録 |
| Section 1 | BBBP データ読み込みとパス解決 |
| Section 2 | 利用可能ならローカル RP02 / RP03 比較基準を読み込む |
| Section 3 | `max_length=512` で ChemBERTa 埋め込みを抽出し 5-fold CV を実行 |
| Section 4 | トークン長を監査し `128` と `512` を比較 |
| Section 5 | RP02 / RP03 との比較を要約 |
| Section 6 | 図を保存 |
| Section 7 | ローカル AUC 閾値チェック |
| Section 8 | metrics と runtime metadata を保存 |

---

## Expected Result

### 主経路

代表的な検証 run 日付: **2026-06-26**。

| 指標 | 値 | 解釈 |
|---|---|---|
| ROC-AUC CV | **0.9270 +/- 0.0107** | 主たる ChemBERTa 結果 |
| RP02 比較基準 | `0.9143 +/- 0.0079` | その run で読み込まれた代表的 LR+ECFP4 基準 |
| RP03 比較基準 | `0.9038 +/- 0.0203` | その run で読み込まれた代表的 GCN 基準 |
| RP02 との差 | `+0.0128` | この run では ChemBERTa が高い |
| RP03 との差 | `+0.0232` | この run では ChemBERTa が高い |

これらの RP02 / RP03 比較行は run 依存です。スクリプトは、ローカルに存在する最新の upstream metrics を読み込むため、上流参照が変われば比較値も変わり得ます。

### トークン長監査

| 設定 | 切り捨て分子数 | ROC-AUC CV |
|---|---:|---:|
| `max_length=128` | `26 / 2039`（`1.3%`） | `0.9271` |
| `max_length=512` | `0 / 2039`（`0.0%`） | `0.9270` |

観測された差は **`delta_auc = -0.0001`** で、このデータセットと設定では実質無視できます。

### Follow-up variants

| Variant | AUC CV | 状態 | 解釈 |
|---|---:|---|---|
| `rp04_chemberta_f1.m` | `0.9138 +/- 0.0088` | 再現可能な follow-up | 分類器段を MATLAB に移しても、主経路からの低下は小さい |
| `rp04_chemberta_f1a.m` | `0.9138 +/- 0.0087` | 記録済み follow-up | 成功 run は script header に記録されているが、対応する保存済みローカル artifact は現ワークスペースに残っていない |

F1-a の保存済み artifact は現状残っていないため、RP04 の主たる公開根拠としてではなく、記録済み follow-up 結果として扱うのが適切です。

---

## Verification

このディレクトリで使っている実務上の受け入れチェックは、単純なローカル閾値です。

| 指標 | 受け入れ条件 |
|---|---|
| ROC-AUC CV | `>= 0.85` |

この閾値が妥当な理由:

- 元論文は scaffold split を報告しており、この random 5-fold CV より一般に厳しい条件です。
- この再現は full fine-tuning ではなく、凍結埋め込みに対する線形プローブです。
- 使用しているチェックポイントは公開 ChemBERTa 変種であり、論文設定そのものではありません。

代表的な主経路 run はこの閾値を通過しています。保持済み F1 follow-up artifact も同様に通過しています。

---

## Differences from the Paper

| 差分 | 内容 |
|---|---|
| チェックポイント | この再現は `seyonec/ChemBERTa-zinc-base-v1`（ZINC 約 `100K` SMILES サブセットで事前学習）を使う。論文 Table 1 の `ChemBERTa 10M`（`ROC-AUC = 0.643`）は PubChem 由来の `10M` SMILES サブセットで事前学習されており、コーパスも規模も異なる別系列のモデル。このチェックポイントの Hugging Face モデルカードにも、著者の推奨モデルではなく DeepChem 配布モデルの使用が推奨されている旨の注記がある。 |
| 下流学習法 | 全体 fine-tuning ではなく、凍結埋め込み + ロジスティック回帰 |
| split 条件 | RP02 / RP03 とのローカル比較のため random 5-fold CV を採用 |
| 評価目的 | 論文表の厳密再掲ではなく、ローカル比較ベースライン研究 |

---

## Discussion

- Overview の `ChemBERTa 10M ROC-AUC = 0.643` という文脈情報は、PubChem-10M で事前学習されたチェックポイントの値であり、本 RP が使う ZINC 約 `100K` 事前学習チェックポイント（`seyonec/ChemBERTa-zinc-base-v1`）とは異なります。したがって RP04 の結果を、その特定のベンチマークモデルを上回ったものとして読むべきではありません。論文の数値は同一モデルでの比較基準ではなく、あくまで文脈情報です。
- この再現は、分子言語モデルの凍結表現だけでも BBBP で十分競争力があることを示しています。
- 代表 run では ChemBERTa がローカルの fingerprint 基準と GCN 基準を上回りますが、これはあくまでこの local-run 条件での比較結果であり、すべての split 条件での普遍的順位を主張するものではありません。
- F1 follow-up branch は、ワークフローのより大きな部分を MATLAB に移せる可能性を示しています。これは分類器段については検証済みであり、ONNX 経路については記録済み観測です。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語 canonical README |
| `README.jp.md` | 日本語 companion README |
| `rp04_chemberta.m` | 主たる ChemBERTa 再現スクリプト |
| `rp04_chemberta_core.py` | 埋め込み抽出、tokenization、ONNX 準備の Python helper |
| `rp04_chemberta_f1.m` | MATLAB 分類器 follow-up variant |
| `rp04_chemberta_f1a.m` | MATLAB 内 ONNX 推論 follow-up variant |
| `lock_template.json` | runtime metadata template |

スクリプト実行により、metrics、図、environment snapshot などのローカル runtime 出力も run directory に生成されます。
