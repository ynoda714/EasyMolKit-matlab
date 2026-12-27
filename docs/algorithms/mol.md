# Algorithm Guide — emk.mol

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 3.1 `fromSmiles`

**設計意図**: SMILES 文字列から RDKit Mol オブジェクトを生成し、MATLAB から化学解析パイプラインへの入口となる関数。

**アルゴリズム概要**:
1. `ischar(smiles) || isStringScalar(smiles)` を確認
2. `strlength(strtrim(smiles)) == 0` で空白 SMILES チェック
3. `py.rdkit.Chem.MolFromSmiles(char(smiles))` で RDKit に渡す
4. `isa(mol, "py.NoneType")` で失敗を検出 → `invalidSmiles` エラー
5. 有効な `py.rdkit.Chem.rdchem.Mol` オブジェクトを返す

**`py.NoneType` 検出の根拠**:
`MolFromSmiles` は SMILES が無効な場合に `None` を返す（例外を投げない RDKit の仕様）。
`isa(mol, "py.NoneType")` はこれを検出する。`isempty(mol)` では正常な Mol も None も
どちらも空として判定される場合があるため `isa` を使用する。

**引用文献**:
- Weininger, D. (1988). SMILES, a chemical language and information system. *JCICS* 28(1):31–36.
- RDKit: Mol object (py.rdkit.Chem.rdchem.Mol) — Python reference, retained

---

## 3.2 `isValid`

**設計意図**: SMILES が有効な分子を表すかを論理値で返す。例外を投げない。

**アルゴリズム概要**:
1. `ischar(s) || isStringScalar(s)` チェック。false の場合は `invalidInput`
2. `try ... emk.mol.fromSmiles(s); result = true; catch me ... ` でエラーを catch
3. `me.identifier` が `"emk:mol:fromSmiles:rdkitError"` の場合 → 再スロー（RDKit エラーは透過）
4. `"emk:mol:fromSmiles:invalidSmiles"` の場合 → `false` を返す

**RDKit エラーを再スローする根拠**:
`rdkitError` は「SMILES が不正」ではなく「RDKit が動作していない」を意味する。
`isValid` は SMILES の妥当性を判定する関数であり、RDKit の可用性を隠蔽すべきでない。

---

## 3.3 `hasSubstruct`

**設計意図**: 分子がサブ構造（SMARTS パターン）を含むかを判定する。スクリーニング・フィルタリングに使用。

**アルゴリズム概要**:
1. `mol` が Mol、または Mol の cell 配列であることを確認（違えば `invalidMol`）
2. `query` は SMARTS 文字列か Mol。文字列は `py.rdkit.Chem.MolFromSmarts` でパターンにする
3. `py.NoneType` が返る無効な SMARTS、または解釈できない入力は `invalidQuery`
4. `mol.HasSubstructMatch(pattern)` で一致を判定
5. MATLAB `logical` スカラー（`mol` が cell なら 1×N の論理ベクトル）を返す

**SMARTS パターンの `py.NoneType` 検出**:
`MolFromSmarts` も `MolFromSmiles` と同様に無効入力で `None` を返すため、`py.NoneType` の確認が要る。

---

## 3.4 `toStruct` / `fromStruct`（未実装）

Mol の永続化関数は実装していない（保留）。保存が必要なときは `emk.io.writeSdf` / `readSdf`、または table の SMILES 列を使う。

---

## 3.5 `toTable`

**設計意図**: 分子リストを MATLAB `table` に変換する。

**アルゴリズム概要**:
1. `mols` が cell 配列か単一の Mol であることを確認
2. `Properties` を確認（既定は `SMILES` と 10 記述子。未知の名前は `unknownProperty`、空は `emptyProperties`）
3. 各 mol に `MolToSmiles` を適用して `SMILES` 列を作る（失敗した行は `"<invalid>"`）
4. `batchCalculate` で記述子をまとめて計算（`MolWt`, `ExactMolWt`, `LogP`, `TPSA`, `NumHAcceptors`, `NumHDonors`, `NumRotatableBonds`, `RingCount`, `FractionCSP3`, `HeavyAtomCount`）
5. MATLAB `table()` で組み立てて返す
