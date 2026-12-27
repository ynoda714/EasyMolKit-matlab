# RP09: QED Descriptor Validation - Reassessment

[English README](./README.md)

この再現は、Bickerton et al. (2012) の QED ワークフローを
EasyMolKit、MATLAB、RDKit で見直したものです。目的は論文再現を
過大主張することではなく、すでに確立できている範囲と未解決の範囲を
切り分けることにあります。具体的には、実装健全性、凍結データセット上の
観測結果、論文レベルの一致性を別々の層として扱います。

---

## Key Takeaway

- RP09 はリポジトリに同梱した frozen CSV（`data/benchmark/chembl_oral_drugs.csv`、CC BY-SA 3.0、
  `THIRD_PARTY_NOTICES.md` を参照）を読みます。通常の実行は、データのために
  ネットワークを使いません。
- Tier 1 は hard gate です。参照分子に対して batch-path と wrapper-path
  の QED が一致し、異常入力が期待どおりの status を返す必要があります。
- Tier 2 は凍結 ChEMBL 経口薬データセット上の記述統計を報告します。
  現在の代表値は `qed_mean = 0.5300`、`qed_median = 0.5482`、
  `frac(QED > 0.67) = 0.332` です。
- Tier 3 は `UNVERIFIED` のままです。random-ChEMBL 比較と論文図との
  分布形状一致は、まだ独立再現していません。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp09_qed/rp09_qed.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 基本セットアップ以外は不要 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 10 s |
| 論文との主な違い | 凍結した現代の ChEMBL 経口薬データ。論文との一致は `UNVERIFIED` |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Bickerton, G.R. et al. (2012). Quantifying the chemical beauty of drugs. *Nature Chemistry* 4:90-98. |
| DOI | [10.1038/nchem.1243](https://doi.org/10.1038/nchem.1243) |
| タスク | 承認経口薬に対する QED の記述子計算と分布報告 |
| モデル / 手法 | EasyMolKit の MATLAB/Python bridge 経由で RDKit `rdkit.Chem.QED.qed(mol)` を実行 |
| データ | 凍結 modern ChEMBL oral-drug dataset（`1,893` 行） |
| 要点 | Tier 1 のパイプライン健全性は、同梱のデータセットで fresh clone から再現可能。Tier 3 の論文レベル再現は意図的に `UNVERIFIED` のままにしている |

---

## この Reproduction が扱う範囲

RP09 は次の 3 層を明示的に分けて扱います。

- **Tier 1**: batch QED パイプラインの実装健全性
- **Tier 2**: 凍結データセット上の観測統計
- **Tier 3**: 論文レベルの再現状況

したがって、この RP は「再実行可能な QED パイプライン監査」と
「凍結データセット観測レポート」として読むべきです。
Bickerton et al. (2012) のあらゆる主張を完了再現したものとして
読むべきではありません。

---

## Environment

実行時の実際のバージョンは `result/runs/<timestamp>/lock_snapshot.json`
に記録されます。`result/runs/...` はスクリプトを実行すると手元に作られる出力で、リポジトリには含まれません。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14（EasyMolKit Embedded Python） |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| Toolbox | なし |

### Descriptor Definitions

| 記述子 | ツール | 定義 |
|---|---|---|
| QED | RDKit `rdkit.Chem.QED.qed` | Bickerton 論文由来の既定 fitted weights を用いる複合 drug-likeness score |
| MW | RDKit 内部 QED 成分 | QED の desirability 関数内で使われる分子量項 |
| ALOGP | RDKit 内部 QED 成分 | Crippen-Wildman `MolLogP` ベースの QED 成分 |
| HBA / HBD / PSA / ROTB / AROM / ALERTS | RDKit 内部 QED 成分 | `QED.qed(mol)` が使う標準 RDKit QED 成分 |

---

## Data

- **Source**: frozen modern ChEMBL oral small-molecule dataset。リポジトリに同梱しています。2026-06-23 取得で、2026-12-26 の ChEMBL_37 の取得結果と内容が一致しました
- **URL**: live refresh 時の上流は ChEMBL REST API `https://www.ebi.ac.uk/chembl/api/data/molecule/?molecule_type=Small+molecule&oral=true&max_phase=4&format=json`
- **License**: CC BY-SA 3.0（https://creativecommons.org/licenses/by-sa/3.0/）。条件で抽出して 3 列に整形しています。引用: Mendez D. et al. (2019) ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Research 47(D1), D930-D940. https://doi.org/10.1093/nar/gky1075
- **Frozen path**: `data/benchmark/chembl_oral_drugs.csv`
- **Frozen row count**: `1,893`
- **Frozen SHA256**: `7BD5DC21BA3F73F5C5758CBF4123E9E34AAA5B37B4957B15C07AFADDE46FA648`（CRLF を LF にそろえたファイルの値。Windows と Linux / MATLAB Online で同じ値になる。著者のファイルの生のバイト列（CRLF）のハッシュは `D7E942CF7B49B37BE09E4B33BC65E9D58FB5F939B9223219DF9A745A93468B67`）
- **Duplicate counts**: duplicate `SMILES` = `0`、duplicate `ChemblID` = `0`

### 論文件数 771 の根拠

- 現在の一次資料根拠は Nature 記事ページ Figure 1 キャプションの
  `771 orally absorbed small molecule drugs` です。
- Methods と Supplementary Table の突き合わせ監査はまだ残っています。
- `670`、random-ChEMBL `~0.34`、`QED(aspirin) ~ 0.55` のような値は、
  RP09 が独立に再確立した結果としては現在は主張していません。

---

## Script

途中のデータテーブル、batch record、ヒストグラムを確認したい場合は、スクリプトを開いて section 単位で実行しても構いません（current folder はプロジェクトルートのままにします）。

### ChEMBL から取り直す（任意）

通常の実行は同梱ファイルを読みます。現在の一覧を取得する場合は次のとおりです。

```matlab
setenv("RP09_REFRESH_DATASET", "true");
run("repro/rp09_qed/rp09_qed.m")
```

取得した一覧は `data/benchmark/refresh/`（git の管理外）に書き、同梱ファイルは
変えません。ChEMBL は変化するので、後で取得すると行や統計値が変わることがあります。
ここに載せた値（`n_total=1893`、`qed_mean=0.5300`）は同梱のスナップショットのものです。

---

## Result

代表的な frozen-dataset 観測セット:

| 指標 | 値 | 備考 |
|---|---|---|
| `n_total` | `1893` | frozen CSV の行数 |
| `qed_mean` | `0.5300` | Tier 2 観測値 |
| `qed_median` | `0.5482` | Tier 2 観測値 |
| `frac_drug_like` (`QED > 0.67`) | `0.332` | Tier 2 観測値 |
| Tier 1 | `PASS` | 参照分子に対する batch / wrapper parity を確認 |
| Tier 3 | `UNVERIFIED` | 論文レベルの主張は意図的に open のまま |

解釈:

- RP09 は、同梱した凍結データセット上で安定して再実行できる QED パイプラインを示します。
- 現代の経口薬分布の観測値は記録しますが、論文レベルの再現の代わりにはしません。
- 実装健全性と論文との一致は分けて報告します。

### Output Artifacts

`metrics.json` には次のトップレベル構造が入ります。

```json
{
  "repro_id": "rp09_qed",
  "dataset": {
    "source": "frozen_csv",
    "csv_path": "data/benchmark/chembl_oral_drugs.csv",
    "row_count": 1893
  },
  "status_counts": {
    "ok": 1893,
    "empty": 0,
    "parse_fail": 0,
    "qed_nan": 0,
    "exception": 0
  },
  "tier1": { "pass": true },
  "tier2": { "status": "OBSERVED", "qed_mean": 0.53 },
  "tier3": { "status": "UNVERIFIED" }
}
```

`failure_records.csv` は non-`ok` 行だけを記録し、ヘッダは次のとおりです。

```text
ChemblID,PrefName,TableSMILES,PythonSMILES,Status,Message
```

---

## Verification

この RP は、単一の headline PASS/FAIL ではなく、tiered verification
policy を使います。

### Tier 1 - Implementation Sanity

Tier 1 がこの RP の hard gate です。

| チェック | 基準 |
|---|---|
| 有効参照分子 | すべて status `ok` を返す |
| 無効参照分子 | empty input -> `empty`、malformed SMILES -> `parse_fail` |
| Batch vs wrapper parity | 有効参照分子で絶対差 `<= 1e-12` |

現在の reference valid cases には次が含まれます。

- methane、ethanol のような単純分子
- benzene のような芳香族分子
- aspirin、caffeine
- 電荷を持つ multi-fragment 例
- 立体化学を含む amino acid
- macrocyclic case

### Tier 2 - Descriptive Statistics

Tier 2 は report-only です。PASS/FAIL 閾値は置いていません。

`qed_nan` と `parse_fail` に対して bias-monitoring sidecar も記録します。
`qed_nan` には molecular-weight と SMILES-shape summary を、
`parse_fail` には SMILES-shape summary のみを保存します。

### Tier 3 - Paper-Level Reproduction

現在の状態: `UNVERIFIED`

理由:

- random-ChEMBL comparator をこの RP 内で独立再現していない
- 論文図との分布形状比較をこの RP 内で独立再現していない
- `771` 件根拠は現時点では Figure 1 キャプションに依存している

---

## Discussion

### 論文との差異

| 差異 | 詳細 |
|---|---|
| データセット基盤 | 本 RP は 2012 年当時の論文環境ではなく、frozen modern ChEMBL oral-drug CSV を使う |
| 主張スコープ | pipeline sanity、frozen-dataset observation、paper-level reproduction を明示的に分離 |
| 771 件の根拠 | 現時点では Figure 1 キャプションが根拠で、Methods / supplement 監査は未完了 |
| comparator 範囲 | random-ChEMBL 比較はまだこの RP では独立再現していない |

### Open points

- random-ChEMBL comparator の主張は独立検証していない
- 論文レベルの分布比較はしていない
- `771` 件の根拠は Figure 1 キャプションだけである

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp09_qed.m` | RP09 メインスクリプト |
| `rp09_qed_core.py` | per-record status を返す batch QED helper |
| `lock_template.json` | RP09 metadata と tier-policy template |

スクリプト実行後には `result/runs/<ts>/` 以下に
`metrics.json`、`failure_records.csv`、`qed_distribution.png`、
`lock_snapshot.json` などのローカル成果物が生成されます。
