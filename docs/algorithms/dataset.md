# Algorithm Guide — emk.dataset

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 概要

`emk.dataset` モジュールは機械学習ベンチマークデータセット（ESOL, FreeSolv, Lipophilicity, BBBP, BACE, Tox21, ClinTox）を
DeepChem S3 バケットから、経口承認薬の一覧（chemblOralDrugs）を ChEMBL REST API から取得し、`data/benchmark/` にキャッシュして table として返す。
すべての関数は `CacheDir` と `ForceDownload` オプションを持つ。

**共通アルゴリズム**:
1. キャッシュファイルの存在確認 (`exist(cacheFile, "file")`)
2. キャッシュなし or `ForceDownload=true` の場合 → `websave(tmpFile, url)` でダウンロード
3. 成功後 `tmpFile` → `cacheFile` に rename（`movefile`)
4. `readtable(cacheFile, ...)` で CSV を読み込み、列リネーム・型変換

**キャッシュパスの解決**: `which("logInfo")` から `fileparts×3` でプロジェクトルートを特定し `data/benchmark/` を結合する。

---

## `esol`

**データセット**: Delaney ESOL (Estimated SOLubility) — 有機化合物 ~1128 件の水溶性実測値。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | 化合物 SMILES |
| Name | string | 化合物名 |
| logS | double | 測定 log S（mol/L） |
| logS_Delaney | double | Delaney 式による予測値 |
| MolWt | double | 分子量 |

**引用文献**:
- Delaney, J.S. (2004). ESOL: Estimating Aqueous Solubility Directly from Molecular Structure. *J. Chem. Inf. Comput. Sci.* 44(3):1000-1005. DOI: 10.1021/ci034243x

---

## `freesolv`

**データセット**: FreeSolv — 有機化合物 ~643 件の水和自由エネルギー（実験値・計算値）。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | 化合物 SMILES |
| Name | string | 化合物名 |
| DeltaG_exp | double | 実験値（kcal/mol） |
| DeltaG_calc | double | GAFF/AM1-BCC 計算値 |
| DeltaG_exp_sem | double | 実験値の標準誤差 |

**引用文献**:
- Mobley, D.L. & Guthrie, J.P. (2014). FreeSolv: A Database of Experimental and Calculated Hydration Free Energies, with Input Files. *J. Comput. Aided Mol. Des.* 28(7):711-720. DOI: 10.1007/s10822-014-9747-x

---

## `lipophilicity`

**データセット**: Lipophilicity — ChEMBL 由来の LogD（pH 7.4）実測値 ~4200 件（MoleculeNet / DeepChem 配布）。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | 化合物 SMILES |
| ChemblID | string | ChEMBL 化合物 ID |
| LogD | double | 実験値（pH 7.4） |

**ライセンス**: ChEMBL 由来のため CC BY-SA 3.0 として扱う（[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)）。

**引用文献**:
- Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9(2):513-530. DOI: 10.1039/C7SC02664A

---

## `bbbp`

**データセット**: BBBP (Blood-Brain Barrier Permeability) — 化合物 ~2050 件の BBB 透過性ラベル。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | 化合物 SMILES |
| Name | string | 化合物名 |
| BBB | logical | true = BBB 透過 (p), false = 非透過 (n) |

**引用文献**:
- Martins, I.F. et al. (2012). A Bayesian Approach to in Silico Blood-Brain Barrier Penetration Modeling. *J. Chem. Inf. Model.* 52(6):1686-1697. DOI: 10.1021/ci300124c

---

## `bace`

**データセット**: BACE (β-Secretase 1 Inhibitors) — β-セクレターゼ阻害剤 1,513 件の活性分類ラベル。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | 化合物 SMILES（元 CSV の `mol` 列）|
| Class | logical | true = 阻害剤（active）, false = 非阻害剤（inactive）|
| Model | string | MoleculeNet scaffold split タグ（'train' / 'valid' / 'test'）|

**クラス比**: active 691 件 (45.7%) / inactive 822 件 (54.3%)（やや inactive 優勢）  
**Unique scaffolds**: 671（Bemis-Murcko 骨格）

**ダウンロードフロー**: `websave(csvFile, url)` → `readtable(..., VariableNamingRule="preserve")` → 列リネーム・型変換。

**引用文献**:
- Subramanian G. et al. (2016). Computational Modeling of Beta-Secretase 1 (BACE-1) Inhibitors Using Ligand-Based Approaches. *J. Chem. Inf. Model.* 56(10):1936-1949. DOI: 10.1021/acs.jcim.6b00290
- Wu, Z. et al. (2018). MoleculeNet. *Chem. Sci.* 9:513-530. DOI: 10.1039/C7SC02664A

---

## `tox21`

**データセット**: Tox21 — 化合物 ~7831 件の 12 毒性エンドポイント（マルチラベル）。欠損値は NaN。

**ダウンロードフロー**:
1. `websave(gzFile, url)` — `.csv.gz` ファイルをダウンロード
2. `gunzip(gzFile, cacheDir)` — `.csv` に展開
3. `readtable(..., VariableNamingRule="modify")` — ハイフン含む列名を自動修正
4. 列名マッピング: `"NR-AR"` → `"NR_AR"` 等

**エンドポイント**:

| 列名 | ターゲット |
|---|---|
| NR_AR | Androgen Receptor |
| NR_AR_LBD | Androgen Receptor LBD |
| NR_AhR | Aryl Hydrocarbon Receptor |
| NR_Aromatase | Aromatase |
| NR_ER | Estrogen Receptor Alpha |
| NR_ER_LBD | Estrogen Receptor LBD |
| NR_PPAR_gamma | PPAR-gamma |
| SR_ARE | Antioxidant Response Element |
| SR_ATAD5 | Genotoxicity (ATAD5) |
| SR_HSE | Heat Shock Response |
| SR_MMP | Mitochondrial Membrane Potential |
| SR_p53 | p53 Tumor Suppressor |

**引用文献**:
- Tox21 Challenge: https://tripod.nih.gov/tox21/challenge/
- Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9(2):513-530. DOI: 10.1039/C7SC02664A

---

## `clintox`

**データセット**: ClinTox — FDA 承認可否と臨床試験毒性の 2 タスク分類データセット。現在配布 CSV は約 1484 化合物。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | 化合物 SMILES |
| FDA_APPROVED | logical | true = FDA 承認済み |
| CT_TOX | logical | true = 臨床毒性あり |

**ダウンロードフロー**:
1. `websave(gzFile, url)` — `.csv.gz` ファイルをダウンロード
2. `gunzip(gzFile, cacheDir)` — `.csv` に展開
3. `readtable(..., VariableNamingRule="preserve")` — 元列名を保持して CSV 解析
4. `FDA_APPROVED` / `CT_TOX` を logical に変換

**引用文献**:
- Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9(2):513-530. DOI: 10.1039/C7SC02664A

---

## `chemblOralDrugs`

**データセット**: ChEMBL 経口承認薬 — FDA 承認（max_phase=4）の経口小分子薬（modern ChEMBL: ~2000–4000 件）。

| 列名 | 型 | 説明 |
|---|---|---|
| SMILES | string | ChEMBL canonical SMILES |
| ChemblID | string | ChEMBL 化合物 ID（例: "CHEMBL25"）|
| PrefName | string | 薬剤名（未設定の場合は ""）|

**ダウンロードフロー**:
1. `webread(API_URL, opts, ...)` — ChEMBL REST API（JSON ページネーション: limit=1000、offset 増加）
2. 全ページを走査し `molecule_structures.canonical_smiles` が存在する分子のみ収集
3. `writetable(tbl, csvFile)` → キャッシュ保存
4. 2 回目以降は `readtable(csvFile)` で高速ロード

**キャッシュパスの解決**: 他 dataset 関数と同様 `which("logInfo")` → `fileparts×3` + `data/benchmark/`。

**引用文献**:
- Bickerton GR et al. (2012). Quantifying the Chemical Beauty of Drugs. *Nature Chemistry* 4(2):90-98. DOI: 10.1038/nchem.1243
- ChEMBL Database. License: CC BY-SA 3.0. https://www.ebi.ac.uk/chembl/
