# RP<XX>: <タイトル> — 標準再現テンプレート（RF01）

> **目的**: RF01 標準再現テンプレート。各再現研究はこの構造に従うこと。
> `README.md` を英語正本、`README.jp.md` を日本語副本とし、相互リンクを置くこと。
> 両 README は原則として見出し順・表の粒度・記載対象を対称に保つこと。

## 再現フレームワーク（RF00–RF04）概要

| # | 名称 | 定義 | 主な成果物 |
|---|---|---|---|
| RF00 | 論文選定基準 | 再現対象論文のスコアリングポリシー | — |
| RF01 | 再現テンプレート | 本ドキュメント（README 構造・記述子定義表） | `repro/Template.md` / `repro/Template.jp.md` |
| RF02 | バージョンロック | 実行環境を `lock_snapshot.json` に記録 | `emk.setup.snapshot()` / `emk.setup.lockfile()` |
| RF03 | 検証基準 | 評価指標の 3 カテゴリ検証（下記参照） | `emk.repro.verify()` |
| RF04 | 外部再現プロトコル | 外部貢献者が再現を提出する手順（下記参照） | `CONTRIBUTING.md` |

### RF03 検証カテゴリ

| カテゴリ | 名称 | 内容 | RP PASS への影響 |
|---|---|---|---|
| **Cat A** | 絶対閾値 | `emk.repro.verify()` による upper/lower bounds 照合（RMSE ≤ X、R² ≥ Y、AUC ≥ Z など）| **必須**。全指標が基準内 |
| **Cat B** | 相対比較 | paired t-test + p 値による 2 条件間の有意差検定（例: Model A vs B）| **参考情報**（PASS/FAIL に非直結）|
| **Cat C** | 実装健全性 | 数学的正確さのサニティチェック（例: SHAP Spearman ρ）| 該当実装がある場合は**必須** |

> **RP PASS 判定**: Cat A（必須）+ Cat C（該当時）が全て PASS であること。Cat B は比較研究の文脈情報として記録する。

### RF04 外部再現プロトコル

**RF04 準拠の定義**: 以下 3 要件を全て満たすとき、当該 RP は「外部再現可能」と認定される。

| 要件 | 内容 | 確認方法 |
|---|---|---|
| RF01 ✓ | 本テンプレート形式の `README.md` / `README.jp.md` が存在する | Overview / Environment / Data / Script / Result / Verification / Discussion の全セクションが両言語で記入済み |
| RF02 ✓ | `lock_snapshot.json` が `result/runs/<ts>/` に存在する | `emk.setup.lockfile()` 呼び出し済み |
| RF03 ✓ | Cat A（+ 該当時 Cat C）が PASS | `metrics.json` の `rf03_pass: true` |

> 外部貢献者が新たな再現を提出する手順は `CONTRIBUTING.md` の「Submitting a Reproduction (RF04)」を参照。

---

## Key Takeaway

- （結論: 主な結果と、そこから言えること・言えないこと）

---

## Run It

セットアップ（`docs/ja/quickstart.ja.md`）の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp<XX>_<name>/rp<XX>_<name>.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | （不要、または事前に一度実行するセットアップ） |
| 実行時間 | （実測値と測定環境） |
| 論文との主な違い | （1 文） |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | 著者 (年). タイトル. *ジャーナル* 巻(号):ページ. |
| DOI | [10.xxxx/yyyy](https://doi.org/10.xxxx/yyyy) |
| タスク | 回帰 / 分類 / 記述子計算 / その他 |
| モデル | モデル名・手法 |
| データ | データセット名（件数）|
| 公開指標 | 論文記載の評価指標と値 |

---

## Environment（RF02 バージョンロック）

実行後 `result/runs/<timestamp>/lock_snapshot.json` に実際のバージョンが記録される。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b |
| Python | 3.14（EasyMolKit Embedded Python）|
| RDKit | バージョンを明記（例: 2026.09.3）|
| Toolbox | 必要 Toolbox を列挙 |

### 使用記述子の定義（RF01 必須項目）

再現研究で用いた各記述子について、以下の三点セットを明記する。

| 記述子 | 計算ツール | バージョン | 定義・算出定義 |
|---|---|---|---|
| LogP | RDKit | 記録要 | Crippen-Wildman `MolLogP`。clogP / ALogP / XLogP とは異なる |
| MolWt | RDKit | 記録要 | `Descriptors.MolWt`（全重原子 + 暗黙的H の IUPAC 平均原子量）|
| NumRotatableBonds | RDKit | 記録要 | `CalcNumRotatableBonds` strict SMARTS 定義（末端結合を含まない）|
| （追加記述子） | （ツール）| — | （定義）|

> **ノート**: RDKit のバージョンによっては一部 API が存在しない場合がある。
> 代替手段を用いた場合は本セクションに注記すること（例: `CalcNumAromaticAtoms` 不在 → `pyrun` バッチで代替）。

---

## Data

- **ソース**: データセット名・提供元
- **URL**: ダウンロードURL（またはライセンスにより非公開の場合はその旨）
- **ライセンス**: ライセンス名・条件
- **キャッシュ先**: `data/benchmark/<name>.csv`（初回実行時に自動ダウンロード）
- **件数**: 〇〇 件（論文の〇〇 件と一致/不一致の場合は差異を説明）
- **データハッシュ**: `result/runs/<ts>/lock_snapshot.json` の `dataset_sha256` フィールドを参照

---

## Script

```
repro/rp<XX>_<name>/rp<XX>_<name>.m
```

| セクション | 内容 |
|---|---|
| Section 0 | セットアップ・環境情報取得（`emk.setup.snapshot()` 呼び出し）|
| Section 1 | データセット読み込み |
| Section 2 | 前処理・記述子計算 |
| Section 3 | モデル学習 |
| Section 4 | 評価（CV / test set）|
| Section 5 | RF03 検証（`emk.repro.verify()` 呼び出し）|
| Section 6 | 結果保存（`makeRunDir()` → `emk.setup.lockfile()`）|

---

## Result（初回実行 YYYY-MM-DD）

| 指標 | 値 | 合否 |
|---|---|---|
| （指標名） | （値） | ✅ PASS / ❌ FAIL |

**環境 (lock_snapshot.json より):**

| 項目 | 値 |
|---|---|
| MATLAB | （実行時のバージョン）|
| Python | （実行時のバージョン）|
| RDKit | （実行時のバージョン）|
| Commit | （実行時のハッシュ）|

---

## Verification（RF03 数値検証基準）

> RF03 カテゴリ: **Cat A（絶対閾値）** — Cat B / Cat C がある場合は対応サブセクションを追加すること。
> RF04: ✅ 準拠（RF01 / RF02 / RF03 Cat A 充足時に記入）

### Cat A — 絶対閾値（必須）

| 指標 | 基準 | 根拠 |
|---|---|---|
| （指標名） | （上限 or 下限）| （根拠：論文値・許容差の理由）|

**許容差の根拠**:
1. （記述子実装の差異など）
2. （データセット版数の差異など）

> **注意**: 初回実行の結果を踏まえて閾値を再調整した場合は、ここにその経緯を記録すること。

<!-- Cat B（相対比較）: 2 モデル比較が必要な場合に追加 -->
<!-- ### Cat B — 相対比較（参考情報） -->
<!-- | 指標 | Model A | Model B | delta | t(df) | p（片側） | -->
<!-- Cat C（実装健全性）: サニティチェックが必要な場合に追加 -->
<!-- ### Cat C — 実装健全性（該当時必須） -->

---

## Discussion

### 論文との差異

| 差異 | 詳細 |
|---|---|
| （差異の種類）| （詳細・影響の説明）|

### 学習事項（後続 RPへの引き継ぎ）

- [ ] （学習点・課題）

---

## 関連ファイル

| ファイル | 内容 |
|---|---|
| `rp<XX>_<name>.m` | 再現スクリプト本体 |
| `lock_template.json` | RF02 バージョンロックのスキーマテンプレート |
| `result/runs/<ts>/lock_snapshot.json` | 実行時の実際のバージョン情報 |
| `result/runs/<ts>/metrics.json` | 評価指標 |
