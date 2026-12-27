# RP08: BACE 分類

[English README](./README.md)

この repro は、Wu et al. (2018) の MoleculeNet BACE ベンチマークを EasyMolKit、MATLAB、RDKit、および scaffold-aware な Random Forest ワークフローで再構成するものです。主な目的は、Morgan ECFP4 と `sklearn.RandomForestClassifier` の組み合わせでどこまで再現できるかを示し、split に関する注意点を公開向けに明示することです。

---

## Key Takeaway

- canonical な EasyMolKit run は 5-fold nested scaffold cross-validation を使い、`ROC-AUC = 0.8755` でローカル受け入れ下限 `0.78` を超えます。
- DeepChem に近い fixed scaffold `80/10/10` 比較では `test ROC-AUC = 0.8697` となり、論文の Random Forest 値 `0.867` にかなり近い結果です。
- CSV の `Model` 列は benchmark split としては扱っていません。`203/45/1265` という強い不均衡分割で、論文の split 記述とも一致しないためです。

---

## Run It

[セットアップ](../../docs/ja/quickstart.ja.md)の後、プロジェクトルートをカレントフォルダーにして MATLAB を開きます。

```matlab
run("repro/rp08_bace/rp08_bace.m")
```

| 項目 | 内容 |
|---|---|
| 追加ライブラリ | 事前に一度 `emk.setup.installExtra("repro")` を実行 |
| MATLAB Online（CPU のみ、2026-12-26）の実行時間 | 737 s |
| 論文との主な違い | 主指標は固定 split ではなく nested scaffold CV。公開 CSV の件数は論文と異なる |

---

## Overview

| 項目 | 内容 |
|---|---|
| 論文 | Wu, Z. et al. (2018). *MoleculeNet: A Benchmark for Molecular Machine Learning*. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| タスク | BACE1 阻害活性の二値分類 |
| モデル | `sklearn.RandomForestClassifier` + Morgan ECFP4 (`radius=2`, `nBits=2048`) |
| データ | MoleculeNet BACE / UCSF（現在配布されている CSV は `1,513` 分子。論文の Table 1 とデータセット説明文はいずれも一貫して `1,522` と記載している） |
| 論文掲載値 | Wu et al. 2018 Table 3: BACE Random Forest test ROC-AUC = `0.867` |
| 要点 | fixed-scaffold 比較は論文値にかなり近く、canonical な nested scaffold CV はそれより少し高いが、split 感度を保守的に扱う構成になっています |

---

## What This Reproduction Covers

この RP では、次の構成で BACE 分類ワークフローを再構成します。

- RDKit Morgan ECFP4 fingerprints
- `sklearn.RandomForestClassifier`
- Bemis-Murcko scaffold grouping
- 外側 5-fold scaffold GroupKFold と内側 3-fold による model selection

また、次の 3 点を実務上の論点として明示します。

- 論文は fixed scaffold split を前提としている一方、この RP の canonical run は nested scaffold CV を使うこと
- 公開 CSV の `Model` 列は validation subset が弱すぎるため、診断用に限定していること
- 現在の公開 CSV は `1,513` 行で、論文のデータセット説明文で引用される `1,522` と一致しないこと

そのため、この RP は MoleculeNet BACE Random Forest 設定の public-dataset reproduction として読むべきであり、元ベンチマーク環境の byte-for-byte 再構成ではありません。

---

## Environment

実行後、ローカル環境スナップショットは `result/runs/<timestamp>/lock_snapshot.json` に保存されます。`result/runs/...` はスクリプトを実行すると手元に作られる出力で、リポジトリには含まれません。

| 項目 | 要件 |
|---|---|
| MATLAB | R2026b（R2026b の Desktop と MATLAB Online で再実行、2026-12。[docs/ja/repro.ja.md](../../docs/ja/repro.ja.md) 参照） |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3（EasyMolKit がセットアップする版。実測に使用） |
| scikit-learn | 1.0 以降 |
| Toolbox | Statistics and Machine Learning Toolbox (`perfcurve`) |

### Feature Definitions

| Feature | Tool | 定義 |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | `radius=2`, `fpSize=2048` |
| Scaffold | RDKit `MurckoScaffold.MurckoScaffoldSmiles` | `includeChirality=False` の Bemis-Murcko scaffold |

---

## Data

- **Source**: MoleculeNet / DeepChem 経由で配布されている UCSF BACE1 inhibitor dataset
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/bace.csv`
- **License**: MoleculeNet としての配布は MIT。原論文データの利用条件は未確認。[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照
- **Cache path**: `data/benchmark/bace.csv`
- **Current CSV count**: `1,513` compounds
- **Paper Table 1 count**: `1,522` compounds
- **Paper text count**: BACE のデータセット説明文でも `1,522` compounds で、Table 1 と一致
- **Class balance**: active `691` (45.7%), inactive `822` (54.3%)
- **Pinned SHA-256**: `f3fb9ce90bada3e2bd6148b0df13f8f8145a357bf87df0dd5b391ede974fc737`
- **Note**: dataset hash はローカルでの drift detection 用であり、公式 upstream checksum を主張するものではありません
- **Note**: CSV の `Model` split は補助診断としてのみ評価し、canonical benchmark split とはみなしません
- **Note**: 現在の CSV `Model` partition は `Train=203`, `Valid=45`, `Test=1265` で、validation subset には inactive が 1 件しかありません
- **Note**: 論文の Table 1 とデータセット説明文は `1,522` で一致しています。現在配布されている DeepChem/MoleculeNet CSV は `1,513` 件です。この差異は原論文内部の矛盾ではなく、原論文と現行配布 CSV との間の差異であり、件数が変化した理由は未解決です

---

## How to Run

MATLAB を project root で起動し、次を実行します。

```matlab
run("repro/rp08_bace/rp08_bace.m")
```

scaffold diagnostics や comparison runs を対話的に確認したい場合は、スクリプトを開いて section ごとに実行してもかまいません。

前提条件:

- EasyMolKit の依存関係が導入済みであること
- `emk.setup.initPython()` による Python 初期化が動作すること
- 設定済み Python 環境で RDKit が利用可能であること

メインスクリプト:

```text
repro/rp08_bace/rp08_bace.m
```

処理の流れ:

| Section | 内容 |
|---|---|
| Section 0 | Setup と環境情報の取得 |
| Section 1 | BACE CSV のキャッシュ確認と SHA-256 検証 |
| Section 2 | nested scaffold CV、seed sensitivity、scaffold-order sensitivity、CSV split 比較、fixed scaffold `80/10/10` 比較の実行 |
| Section 3 | 受け入れ判定と diagnostics の分類 |
| Section 4 | 診断用 pseudo-ROC 図の保存 |
| Section 5 | `metrics.json` と `lock_snapshot.json` の保存 |

---

## Result

最新の検証済み run (`2026-12-25`):

ローカル成果物パス: `result/runs/<timestamp>_rp08_bace`

| 指標 | 値 | 注記 |
|---|---|---|
| Nested scaffold CV ROC-AUC | `0.8755` | canonical な主結果 |
| Overall pass | `true` | warning 付きで pass |
| Fold std (`ddof=1`) | `0.0221` | fold 要約の診断値 |
| Minimum outer-fold AUC | `0.8394` | ローカル下限より `+0.0594` 上 |
| Paper gap | `+0.0085` vs `0.867` | 小さな正の差 |
| pseudo-ROC AUC | `0.8793` | 診断用のみ |
| Seed panel mean AUC | `0.8766 +/- 0.0015` | RF 乱数への感度は小さい |
| Scaffold-order panel mean AUC | `0.8819 +/- 0.0061` | order 感度を見ても下限は上回る |
| CSV-native fixed split test AUC (train only) | `0.7616` | exploratory のみ |
| Fixed scaffold `80/10/10` test AUC (train only) | `0.8697` | 論文の `0.867` に近い |
| Fixed scaffold `80/10/10` test AUC (refit train+valid) | `0.8925` | 診断用のみ |
| Diagnostic summary | `fatal=0`, `warning=4` | 現在の状態 |

同じ run の環境:

| 項目 | 値 |
|---|---|
| MATLAB | R2026b |
| Python | 3.14 |
| RDKit | 2026.09.3 |

解釈:

- canonical の nested scaffold CV 結果は、ローカル受け入れ基準を満たしています
- fixed-scaffold 比較は論文値にかなり近いです
- predefined CSV validation split は、benchmark としてではなく注意喚起用の診断として読むべきです

---

## Verification

この RP では、1 つの主受け入れ指標と、複数の補助診断を使います。

主受け入れ基準:

| 指標 | 基準 | 理由 |
|---|---|---|
| Nested scaffold CV ROC-AUC | `>= 0.78` | 論文値 `0.867` より低めに置いた保守的な下限 |

現在の diagnostics の読み方:

- `fatal`: 最新検証 run ではなし
- `warning`: canonical 結果が論文値をやや上回ること、CSV predefined validation split が強く不均衡であること、predefined refit が train-only を下回ること、fixed-split の HP winner が near-tied であること
- `info`: dataset hash 一致、scaffold error なし、seed sensitivity summary、scaffold-order summary、fixed-split 比較の文脈

つまり、この再現は数値的には利用可能ですが、解釈には diagnostics 上の注意点が残っています。

---

## Discussion

### Main Differences from the Paper

| 差分 | 内容 |
|---|---|
| Split protocol | Wu et al. は fixed scaffold `80/10/10` split を前提としている一方、この RP の canonical run は 5-fold nested scaffold CV を使います |
| Hyperparameter selection | 論文は厳密な validation protocol を開示しておらず、この RP では inner 3-fold scaffold GroupKFold で `n_estimators` を選択します |
| Reproducibility controls | dataset hash、fold diagnostics、seed sensitivity、scaffold-order sensitivity、2 種類の fixed-split 比較を保存します |

### Practical Interpretation

- canonical nested-CV 結果 `0.8755` は、論文 Table 3 の Random Forest 値 `0.867` を少し上回る程度です
- DeepChem-like fixed scaffold 比較 `0.8697` は、論文値にかなり近い再現とみなせます
- CSV `Model` split は validation subset が小さすぎて不均衡なため、モデル選択の主経路としては不適切です
- fixed-split の runner-up hyperparameter も selected setting に近いため、fixed-split の細かな解釈には適度な注意が必要です

### Remaining Open Points

- CSV `Model` 列の provenance は未確認です
- 論文は `1,522` 分子と報告している一方、現在の公開 CSV は `1,513` 件です
- 論文側の最終学習手順が十分に開示されていないため、refit 結果 `0.8925` を主結果とはみなしません

---

## Files

| ファイル | 内容 |
|---|---|
| `README.md` | 英語版 README |
| `README.jp.md` | この README（日本語） |
| `rp08_bace.m` | メインの再現スクリプト |
| `rp08_bace_core.py` | fingerprint、scaffold CV、comparison experiments を実装する Python 側処理 |
| `lock_template.json` | 実行時 metadata のテンプレートと diagnostics 設定 |

スクリプト実行後には `result/runs/<ts>/` 配下に、metrics、ROC 図、環境スナップショットなどのローカル成果物が生成されます。
