# Algorithm Guide — emk.filter

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 10.1 `lipinski`

**設計意図**: Lipinski の「Rule of Five」(Ro5) を MATLAB table に適用し、経口吸収性の初期スクリーニングを行う。医薬品候補化合物の ADMET 評価の第一段階として使用する。

**アルゴリズム概要**:
1. `istable(tbl)` を確認
2. `MaxViolations` が整数 ∈ [0, 4] であることを確認
3. 必須カラムの存在確認: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`
4. 各行に対して Ro5 違反数を計算（NaN の扱いに注意）
5. `Violations <= MaxViolations` で Pass/Fail を決定
6. 元の table に `Violations_Ro5` (double) と `Pass_Ro5` (logical) カラムを追加して返す

**Ro5 閾値と根拠**:

| 記述子 | 閾値 | 違反条件 |
|---|---|---|
| MolWeight (MW) | 500 | MW > 500 |
| LogP | 5 | LogP > 5 |
| HBD (H-bond donors) | 5 | HBD > 5 |
| HBA (H-bond acceptors) | 10 | HBA > 10 |

最大違反数 `MaxViolations = 0` がデフォルト（厳格モード）。`MaxViolations = 1` は「Ro5 の 1 違反許容」のソフトモードに対応（ペプチド模倣化合物の評価等で使用）。

**NaN の扱いに関する重要な注意事項**:
MATLAB では `NaN > 500` は `false` を返す（MATLAB の比較演算子の仕様）。
これは NaN を「違反なし」として扱うことを意味する。NaN を含む行は `Pass_Ro5 = true` になりうるが、
`lipinski` は警告を出さない。必要なら先に `rmmissing(tbl)` で欠損行を除く。

**引用文献**:
- Lipinski, C.A., Lombardo, F., Dominy, B.W. & Feeney, P.J. (1997). Experimental and computational approaches to estimate solubility and permeability in drug discovery and development settings. *Adv. Drug Deliv. Rev.* 23(1-3):3–25. DOI: 10.1016/S0169-409X(96)00423-1
- Veber, D.F. et al. (2002). Molecular properties that influence the oral bioavailability of drug candidates. *J. Med. Chem.* 45(12):2615–2623. DOI: 10.1021/jm020017n

---

## 10.2 `veber`

**設計意図**: Veber 経口バイオアベイラビリティ基準を MATLAB table に適用する。RDKit 不要の純粋 MATLAB 実装。

**アルゴリズム概要**:
1. `istable(tbl)` + 必須列（`NumRotatableBonds`, `TPSA`）の存在確認
2. `NumRotatableBonds > 10` または `TPSA > 140` で各1違反
3. `Violations_Veber` (double, 0-2) と `Pass_Veber` (logical) を追加

**Veber 閾値**:

| 記述子 | 閾値 | 違反条件 |
|---|---|---|
| NumRotatableBonds | 10 | > 10 |
| TPSA | 140 Å² | > 140 |

**引用文献**:
- Veber, D.F. et al. (2002). Molecular Properties That Influence the Oral Bioavailability of Drug Candidates. *J. Med. Chem.* 45(12):2615-2623. DOI: 10.1021/jm020017n

---

## 10.3 `pains`

**設計意図**: Pan-Assay Interference Compounds (PAINS) アラートを RDKit FilterCatalog を使って検出する。ハイスループットスクリーニング(HTS)での false positive 排除に使用。

**アルゴリズム概要**:
1. `istable(tbl)` + `SMILES` 列の存在確認
2. `FilterCatalog(FilterCatalogParams.FilterCatalogs.PAINS)` を構築（セッション内で再利用可能）
3. 各行の SMILES を再パース → `catalog.GetMatches(mol)` でアラートリストを取得
4. `NumPainsAlerts` (double), `PainsAlerts` (string, カンマ区切り名), `HasPains` (logical) を追加

**実装上の注意**:
- SMILES の再パースは `emk.mol.fromSmiles` を直接呼ばず `Chem.MolFromSmiles` で行う（パース失敗時は NaN/false 扱い）
- FilterCatalog は PAINS-A, PAINS-B, PAINS-C の 3 セットを統合したもの（約 480 構造アラート）

**引用文献**:
- Baell, J.B. & Holloway, G.A. (2010). New Substructure Filters for Removal of Pan Assay Interference Compounds (PAINS) from Screening Libraries. *J. Med. Chem.* 53(7):2719-2740. DOI: 10.1021/jm901137j
- RDKit FilterCatalog: `rdkit.Chem.FilterCatalog`

---

## 10.4 `reos`

**設計意図**: REOS (Rapid Elimination Of Swill) フィルタを MATLAB table に適用する。RDKit 不要の純粋 MATLAB 実装。Lipinski Ro5 より厳格な薬物らしさスクリーニング。

**アルゴリズム概要**:
1. `istable(tbl)` + 必須列（`MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`, `NumRotatableBonds`, `HeavyAtomCount`）の存在確認
2. 各列が指定範囲外なら1違反をカウント
3. `Violations_REOS` (double, 0-6) と `Pass_REOS` (logical) を追加

**REOS 閾値（6/7 基準; FormalCharge 除く）**:

| 記述子 | 範囲 | 違反条件 |
|---|---|---|
| MolWt | [200, 500] | < 200 または > 500 |
| LogP | [-5, 5] | < -5 または > 5 |
| NumHDonors | [0, 5] | < 0 または > 5 |
| NumHAcceptors | [0, 10] | < 0 または > 10 |
| NumRotatableBonds | [0, 8] | < 0 または > 8 |
| HeavyAtomCount | [15, 50] | < 15 または > 50 |

**FormalCharge 除外の理由**: `emk.descriptor.calculate` のデフォルト記述子セットに含まれないため。必要な場合はユーザーが列を手動追加すること。

**引用文献**:
- Walters, W.P. & Murcko, M.A. (2002). Prediction of 'drug-likeness'. *Adv. Drug Deliv. Rev.* 54(3):255-271. DOI: 10.1016/S0169-409X(02)00003-0
