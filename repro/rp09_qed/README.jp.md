# RP09: QED Descriptor Validation - Reassessment

[English README](./README.md)

この再現は、Bickerton et al. (2012) の QED ワークフローを
EasyMolKit、MATLAB、RDKit で見直したものです。目的は論文再現を
過大主張することではなく、すでに確立できている範囲と未解決の範囲を
切り分けることにあります。具体的には、実装健全性、凍結データセット上の
観測結果、論文レベルの一致性を別々の層として扱います。

---

## Key Takeaway

- RP09 は既定でローカルの frozen CSV キャッシュ（`data/benchmark/chembl_oral_drugs.csv`）
  を使いますが、これは他の RP ベンチマークデータセットと同様 gitignore 対象であり、
  fresh clone には**含まれません**。初回に `RP09_REFRESH_DATASET=true` で
  一度実行して ChEMBL REST API から取得すれば、以降 Tier 1 / Tier 2 は
  そのローカルスナップショットに対して再実行できます。
- Tier 1 は hard gate です。参照分子に対して batch-path と wrapper-path
  の QED が一致し、異常入力が期待どおりの status を返す必要があります。
- Tier 2 は凍結 ChEMBL 経口薬データセット上の記述統計を報告します。
  現在の代表値は `qed_mean = 0.5300`、`qed_median = 0.5482`、
  `frac(QED > 0.67) = 0.332` です。
- Tier 3 は `UNVERIFIED` のままです。random-ChEMBL 比較と論文図との
  分布形状一致は、まだ独立再現していません。

### Minimal Code Example

```matlab
mol = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
score = emk.descriptor.qed(mol);
```

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Bickerton, G.R. et al. (2012). Quantifying the chemical beauty of drugs. *Nature Chemistry* 4:90-98. |
| DOI | [10.1038/nchem.1243](https://doi.org/10.1038/nchem.1243) |
| タスク | 承認経口薬に対する QED の記述子計算と分布報告 |
| モデル / 手法 | EasyMolKit の MATLAB/Python bridge 経由で RDKit `rdkit.Chem.QED.qed(mol)` を実行 |
| データ | 凍結 modern ChEMBL oral-drug dataset（`1,893` 行） |
| 要点 | Tier 1 のパイプライン健全性は、`RP09_REFRESH_DATASET=true` を一度実行してローカルキャッシュを作成すれば fresh clone からでも再現可能。Tier 3 の論文レベル再現は意図的に `UNVERIFIED` のままにしている |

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
に記録されます。この README に出てくる `result/runs/...` は、この
ワークスペースで生成されるローカル成果物パスであり、公開リポジトリ上の
リンクを意味しません。

| 項目 | 要件 |
|---|---|
| MATLAB | R2025b 以降 |
| Python | 3.10（EasyMolKit Embedded Python） |
| RDKit | QED 対応 RDKit build |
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

- **Source**: frozen modern ChEMBL oral small-molecule dataset。`data/benchmark/` 配下にローカルキャッシュとして保存され、他の RP ベンチマークデータセットと同様に gitignore 対象（このリポジトリには**コミットされていません**）
- **URL**: live refresh 時の上流は ChEMBL REST API `https://www.ebi.ac.uk/chembl/api/data/molecule/?molecule_type=Small+molecule&oral=true&max_phase=4&format=json`
- **License**: live upstream source については ChEMBL terms of use を参照
- **Frozen path**: `data/benchmark/chembl_oral_drugs.csv`（著者のスナップショット。`RP09_REFRESH_DATASET=true` でローカルに再生成、How to Run 参照）
- **Frozen row count**: `1,893`
- **Frozen SHA256**: `D7E942CF7B49B37BE09E4B33BC65E9D58FB5F939B9223219DF9A745A93468B67`
- **Duplicate counts**: duplicate `SMILES` = `0`、duplicate `ChemblID` = `0`

### 論文件数 771 の根拠

- 現在の一次資料根拠は Nature 記事ページ Figure 1 キャプションの
  `771 orally absorbed small molecule drugs` です。
- Methods と Supplementary Table の突き合わせ監査はまだ残っています。
- `670`、random-ChEMBL `~0.34`、`QED(aspirin) ~ 0.55` のような値は、
  RP09 が独立に再確立した結果としては現在は主張していません。

---

## How to Run

MATLAB をプロジェクトルートで開き、次を実行します。

```matlab
addpath(genpath("src"));
run("repro/rp09_qed/rp09_qed.m")
```

途中のデータテーブル、batch record、ヒストグラムを確認したい場合は、
スクリプトを開いて section 単位で実行しても構いません。

前提条件:

- EasyMolKit の初回セットアップが完了していること。詳細は `docs/quickstart.md`
- `emk.setup.initPython()` が手元の環境で動作すること
- 設定済み Python 環境に RDKit が入っていること

### Fresh clone での初回実行

`data/benchmark/chembl_oral_drugs.csv` は gitignore 対象で fresh clone には
存在しないため、既定（non-refresh）の実行は `emk:rp09:frozenDatasetMissing`
で即座に失敗します。初回実行前に一度だけローカルキャッシュを作成してください。

```matlab
setenv("RP09_REFRESH_DATASET", "true");
run("repro/rp09_qed/rp09_qed.m")
```

これにより ChEMBL REST API から現在の経口薬リストを取得し、
`data/benchmark/chembl_oral_drugs.csv` に保存します。以降は
`RP09_REFRESH_DATASET` を未設定のまま実行すれば、そのローカルファイルを
再利用します。ChEMBL の live データは経時的に変化しうるため、新規取得した
スナップショットが著者の frozen SHA256 と一致する保証はありません。
公開されている `n_total=1893` / `qed_mean=0.5300` の値をビット単位で
再現できるのは、著者の frozen snapshot を使った場合のみです。

主要ファイル:

```text
repro/rp09_qed/rp09_qed.m
repro/rp09_qed/rp09_qed_core.py
```

高水準フロー:

| Section | 内容 |
|---|---|
| Section 0 | セットアップ、lock template 読み込み、Python 初期化、環境 snapshot 取得 |
| Section 1 | frozen CSV の読み込み、または明示的な ChEMBL refresh |
| Section 2 | batch QED 計算と status-count の厳密検証 |
| Section 3 | Tier 1 検証と Tier 2 / Tier 3 status の組み立て |
| Section 4 | ヒストグラム bin の準備 |
| Section 5 | `metrics.json`、`failure_records.csv`、図、lock snapshot の保存 |

既定経路では、上記の fresh-clone 手順で作成したローカルキャッシュの
frozen CSV を使います（リポジトリにはコミットされていません）。live refresh は
任意であり、`RP09_REFRESH_DATASET=true` を明示した場合だけ有効です。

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

- RP09 は、ローカルに凍結した dataset snapshot（`RP09_REFRESH_DATASET=true`
  で一度作成し、以降は再利用。リポジトリにはコミットされていません）上で
  安定して再実行できる QED パイプラインを示します。
- modern oral-drug 分布の観測値は記録しますが、それを論文再現の
  代用品としては扱いません。
- 最も重要な修正点はスコープ管理であり、実装健全性と論文レベル一致性を
  同一視しないことです。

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
- 修正後の `771` 件根拠は現時点では Figure 1 キャプションに依存している

---

## Discussion

### 論文との差異

| 差異 | 詳細 |
|---|---|
| データセット基盤 | 本 RP は 2012 年当時の論文環境ではなく、frozen modern ChEMBL oral-drug CSV を使う |
| 主張スコープ | pipeline sanity、frozen-dataset observation、paper-level reproduction を明示的に分離 |
| 771 件の根拠 | 現時点では Figure 1 キャプションが根拠で、Methods / supplement 監査は未完了 |
| comparator 範囲 | random-ChEMBL 比較はまだこの RP では独立再現していない |

### 以前の RP09 から何が変わったか

- NaN 件数の事後調整をやめ、厳密な fail-fast 検証に切り替えた
- live API 既定挙動をやめ、frozen CSV 既定挙動に切り替えた
- hash enforcement を記録だけでなく実動にした
- threshold 中心の説明をやめた
- single-value 型の sanity check を batch / wrapper parity に置き換えた

### Remaining open work

- random-ChEMBL comparator claim を独立検証するか、正式に捨てるか決める
- full paper-level distribution comparison が必要なら別タスク化する
- `RP09_REFRESH_DATASET=true` 後の frozen-dataset 昇格手順を文書化または自動化する
- Tier 1 valid reference molecules を 1 - 2 件追加して現在のぴったり最小値から余裕を持たせる
- `771` 件根拠を Methods / supplementary material まで再監査する

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語正本 README |
| `README.jp.md` | 日本語 companion README |
| `rp09_qed.m` | RP09 メインスクリプト |
| `rp09_qed_core.py` | per-record status を返す batch QED helper |
| `lock_template.json` | RP09 metadata と tier-policy template |

スクリプト実行後には `result/runs/<ts>/` 以下に
`metrics.json`、`failure_records.csv`、`qed_distribution.png`、
`lock_snapshot.json` などのローカル成果物が生成されます。
