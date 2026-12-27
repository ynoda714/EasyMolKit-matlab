# RP10: Lipinski Rule of 5 フィルター検証

[English README](./README.md)

この再現は、Lipinski et al. (2001) の Rule of Five の要点を、EasyMolKit、MATLAB、RDKit 記述子を使って公開データに近い形で確かめるものです。
主な目的は、現代の経口 small molecule の多くが、緩和版 Ro5 条件である「違反 1 個以下」にどの程度収まるかを確認することです。

---

## Key Takeaway

- 本再現で使った ChEMBL 経口 small molecule データでは、`91.9%` が緩和版 Ro5（違反 `1` 個以下）を通過しました。
- 4 条件すべてを満たす strict pass rate は `77.5%` でした。
- これは元論文の WDI 環境をそのまま復元したものではなく、公開データと RDKit 定義による実用的な再現です。

### Minimal Code Example

```matlab
descTbl = table(557.6, 4.2, 3, 8, ...
    "VariableNames", ["MolWt", "LogP", "NumHDonors", "NumHAcceptors"]);
outTbl = emk.filter.lipinski(descTbl, MaxViolations=1);
```

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp10_lipinski/rp10_lipinski.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 基本セットアップ以外は不要 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 14 s |
| 論文との主な違い | WDI ではなく ChEMBL の代替データ、cLogP ではなく RDKit `MolLogP` |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Lipinski CA et al. (2001). Experimental and computational approaches to estimate solubility and permeability in drug discovery and development settings. *Adv. Drug Delivery Rev.* 46:3-26. |
| DOI | [10.1016/S0169-409X(00)00129-0](https://doi.org/10.1016/S0169-409X(00)00129-0) |
| タスク | Ro5 違反数を数え、経口 small molecule の通過率を測る |
| 手法 | Lipinski Rule of Five: MW<=500, LogP<=5, HBD<=5, HBA<=10 |
| データ | ChEMBL 経口 small molecule（`oral=true`, `max_phase=4`; 検証実行では `n=1893`） |
| 要点 | 緩和版 pass rate は `91.9%`、strict pass rate は `77.5%` |

---

## What This Reproduction Covers

このスクリプトは次の 3 点を行います。

- ChEMBL の経口薬データを取得またはキャッシュから読み込む
- Python 側で Ro5 記述子をまとめて計算する
- MATLAB 側で Ro5 フィルターを適用し、違反数分布を要約する

結果の解釈に影響する実装上のポイントは 2 つあります。

- multi-fragment SMILES は、記述子計算前に最大フラグメントへ還元する
- HBA/HBD は RDKit の traditional Lipinski 定義を使う

そのため、この README は「元論文の実験環境そのものの再構成」というより、「公開データと公開実装で Ro5 の主張を確かめる再現」として読むのが適切です。

---

## Environment

実行後、ローカルの環境スナップショットが `result/runs/<timestamp>/lock_snapshot.json` に保存されます。
README 中の `result/runs/...` は公開ファイルではなく、実行したマシン上で生成されるローカル成果物です。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14 |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| Toolbox | フィルター自体には不要 |

### Descriptor Definitions

| 記述子 | ツール | 定義 |
|---|---|---|
| MolWt | RDKit `Descriptors.MolWt` | 塩・対イオンを落とすため最大フラグメントに還元した後の平均分子量 |
| LogP | RDKit `Descriptors.MolLogP` | Wildman-Crippen LogP。論文中の cLogP と同一ではない |
| NumHDonors | RDKit `Lipinski.NumHDonors` | traditional Lipinski の水素結合ドナー数 |
| NumHAcceptors | RDKit `Lipinski.NumHAcceptors` | traditional Lipinski の水素結合アクセプター数 |

---

## Data

- **Source**: ChEMBL REST API
- **Filters**: `molecule_type=Small molecule`, `oral=true`, `max_phase=4`
- **データファイル**: `data/benchmark/chembl_oral_drugs.csv`。リポジトリに同梱しています（CC BY-SA 3.0、`THIRD_PARTY_NOTICES.md` を参照）。通常の実行は ChEMBL に接続しません
- **検証実行での件数**: `1893`
- **論文との違い**: 元論文が議論した WDI 経口薬そのものではなく、公開 ChEMBL を使った proxy データです

---

## How to Run

MATLAB をプロジェクトルートで開いて、次を実行します。

```matlab
run("repro/rp10_lipinski/rp10_lipinski.m")
```

前提条件:

- EasyMolKit の依存関係が導入済みである
- `emk.setup.initPython()` が手元の環境で動作する
- 設定された Python 環境で RDKit が利用できる

メインスクリプト:

```text
repro/rp10_lipinski/rp10_lipinski.m
```

処理の流れ:

| Section | 内容 |
|---|---|
| Section 0 | 初期化と環境取得 |
| Section 1 | ChEMBL 経口薬データの読み込みとデータハッシュ計算 |
| Section 2 | Python 側で記述子計算 |
| Section 3 | MATLAB 側で Ro5 フィルター適用 |
| Section 4 | 受け入れ基準とアスピリン sanity check |
| Section 5 | 違反数分布プロット保存 |
| Section 6 | ローカル成果物保存 |

---

## Result

代表的な検証実行 (`2026-12-25`) の結果:

| 指標 | 値 | 補足 |
|---|---|---|
| `n_valid` | `1893` | 検証実行では全件で記述子計算に成功 |
| 緩和版 pass rate（違反 `1` 個以下） | `0.9186` (`91.9%`) | 主結果 |
| strict pass rate（違反 `0` 個） | `0.7750` (`77.5%`) | 比較用の記述統計 |
| アスピリン違反数 | `0` | sanity check |

違反数分布:

| 違反数 | 件数 | 割合 |
|---|---|---|
| `0` | `1467` | `77.5%` |
| `1` | `272` | `14.4%` |
| `2` | `136` | `7.2%` |
| `3` | `14` | `0.7%` |
| `4` | `4` | `0.2%` |

解釈:

- 緩和版の結果は、「多くの経口薬が違反 1 個以下に収まる」という Ro5 のよく知られた要約を支持しています。
- strict rate はそれよりかなり低く、そこで本再現では exact な論文値一致ではなく、緩和版の傾向確認を主目的にしています。
- R2026b（RDKit 2026.09.3）では緩和版は `91.9%` でした。以前の RDKit 2024.03.6 の run は `91.4%` で、strict rate はどちらも `77.5%` です。原因は未確認です（わかっている変更は RDKit の版だけです）。

---

## Verification

この再現では、論文そのものの exact benchmark 値ではなく、公開データ向けの実用的な確認基準を使っています。

| 指標 | 実用的な目標 |
|---|---|
| `n_valid` | `>= 500` |
| 緩和版 pass rate | `>= 0.80` |
| アスピリン違反数 | `= 0` |

検証実行はこの 3 条件をすべて満たしました。

---

## Discussion

### 元論文との主な違い

| 差異 | 内容 |
|---|---|
| データセット | 論文は WDI 経口薬を議論。本再現は公開 ChEMBL 経口 small molecule を使用 |
| LogP の定義 | 論文は cLogP/CLOGP。本再現は RDKit `MolLogP` |
| 塩処理 | 記述子計算前に最大フラグメントを選ぶ heuristic を使用 |
| HBA/HBD の定義 | RDKit の traditional Lipinski donor/acceptor count を使用 |

### 試しやすさと論文との比較

- **試しやすさ: E1（手軽）。** 必要なのは RDKit だけで、主スクリプトは 14 秒で動きます（Desktop と MATLAB Online）。RDKit は MW / LogP / HBA / HBD の生値を供給し、Ro5 のしきい値の適用と通過率の集計は、`emk.filter.lipinski()` を通じてすべて MATLAB で動きます。
- **論文との比較: C3（論文に数値なし）。** 論文が定めているのはモデルではなくルールなので、結果の横に並べる数値がありません。データセットや定義の違いは上にまとめています。

### それでも有用な理由

- 公開データと公開コードで Ro5 を透明に再現できる
- MATLAB から記述子計算とルールベース判定をどうつなぐかが分かる
- フラグメント処理や記述子定義が最終 pass rate に効くことを具体的に確認できる

### 1 つ注意点

最大フラグメント選択は実用的な塩処理ですが、RDKit `SaltRemover` のような curated な塩除去手法と完全に同じではありません。

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp10_lipinski.m` | 再現スクリプト |
| `rp10_lipinski_core.py` | バッチ記述子計算ヘルパー |
| `lock_template.json` | 実行時メタデータのテンプレート |

スクリプト実行後には、`result/runs/<ts>/` 以下に metrics、図、環境スナップショットなどのローカル成果物が生成されます。
