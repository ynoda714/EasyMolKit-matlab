# Algorithm Guide — emk.db

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 11.1 `searchPubchem`

**設計意図**: PubChem PUG REST API を使って化合物名・CID・SMILES・InChIKey で化合物情報を検索し、
MATLAB table として返す。ユーザーが API の詳細（URL 構築・JSON パース・null 処理）を
意識せずに PubChem データベースを利用できる薄いラッパー。

**アルゴリズム概要**:
1. `query` が string/char であることを確認
2. `Type` の値確認 (`"name"`, `"cid"`, `"smiles"`, `"inchikey"` のいずれか。それ以外は `invalidType`）
3. `urlencode(char(query))` で URL エンコード
4. `webread(url)` で JSON を取得（1 回の HTTP GET のみ。`webwrite` は使用しない）
5. HTTP 404 の検出: `MException.message` に `"404"` が含まれる場合 → `notFound` エラー
6. JSON パースと null → `NaN`/`""` 変換
7. 5 カラムの table を返す

**出力スキーマ（5 カラム）**:

| カラム名 | 型 | ソースフィールド |
|---|---|---|
| `CID` | `double` | `cid` |
| `IUPACName` | `string` | `iupacname` |
| `MolecularFormula` | `string` | `molecularformula` |
| `MolecularWeight` | `double` | `molecularweight` |
| `IsomericSMILES` | `string` | `isomericsmiles` |

**PUG REST API エンドポイント設計**:
```
https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{Type}/{encodedQuery}/JSON?
  properties=IUPACName,MolecularFormula,MolecularWeight,IsomericSMILES
```

**`webread` のみ使用の根拠**:
HTTP GET 操作に `webread` で十分。`webwrite` は POST/PUT 用であり、
データ取得に使うと予期しないペイロードが生成される可能性がある。

**`urlencode` の必要性**:
SMILES クエリに `+`, `#`, `%` などの特殊文字が含まれる場合（例: `CC(=O)Oc1ccccc1C(=O)O`）、
URL に直接埋め込むと API が不正なリクエストと解釈する。`urlencode` でパーセントエンコードする。

**404 検出ロジックの根拠**:
MATLAB の `webread` は HTTP 404 を `MException` としてスローするが、
identifier は `"MATLAB:webservices:HTTP404StatusCodeError"` など実装依存の場合がある。
`MException.message` に `"404"` が含まれるかを文字列検索で判定する方が、MATLAB バージョン間の互換性が高い。

**引用文献**:
- PubChem PUG REST API Documentation: https://pubchemdocs.ncbi.nlm.nih.gov/pug-rest
- Kim, S. et al. (2021). PubChem in 2021: new data content and improved web interfaces. *Nucleic Acids Research* 49(D1):D1388–D1395.

---

## 11.2 `searchChembl`

**設計意図**: ChEMBL REST API を使って化合物名・ChEMBL ID・SMILES・InChIKey で化合物情報を検索し、
MATLAB table として返す。PubChem より詳細な薬理活性データが付属する化合物データベース。

**アルゴリズム概要**:
1. `query` が空でない string/char、`Type` が `"name"` / `"chemblid"` / `"smiles"` / `"inchikey"` のいずれかであることを確認
2. `Type` で URL パターンを切り替え:
   - `"name"`: `/molecule.json?pref_name__iexact={encoded}&limit=25`（大文字小文字を区別しない完全一致）
   - `"smiles"`: `/molecule.json?molecule_structures__canonical_smiles={encoded}&limit=25`
   - `"inchikey"`: `/molecule.json?molecule_structures__standard_inchi_key={encoded}&limit=25`
   - `"chemblid"`: `/molecule/{CHEMBL_ID}.json`（完全一致検索）
3. `webread(url)` で JSON を取得
4. `molecules` 配列から各フィールドを抽出。null フィールドは `extractNumericField` ヘルパーで `NaN`/`""` に変換
5. 8 カラムの table を返す

**出力スキーマ（8 カラム）**:

| カラム名 | 型 | ChEMBL フィールド |
|---|---|---|
| `ChEMBLID` | `string` | `molecule_chembl_id` |
| `Name` | `string` | `pref_name` |
| `MolecularWeight` | `double` | `molecule_properties.full_mwt` |
| `ALogP` | `double` | `molecule_properties.alogp` |
| `HBondDonors` | `double` | `molecule_properties.hbd` |
| `HBondAcceptors` | `double` | `molecule_properties.hba` |
| `SMILES` | `string` | `molecule_structures.canonical_smiles` |
| `InChIKey` | `string` | `molecule_structures.standard_inchi_key` |

**`/molecule/{id}.json` vs `/molecule.json?filter` の切り替え根拠**:
ChEMBL ID（例: `"CHEMBL25"`）は完全一致エンドポイントを使う方が高速かつ確実。
そのほかの `Type` はフィルタ API を使う。`limit=25` は結果数の上限（API の既定は 20）。

**`extractNumericField` ヘルパーの役割**:
ChEMBL API の数値フィールドは文字列として返される場合がある（例: `"329.37"` as string）。
`str2double` で変換し、失敗時は `NaN` を返す。型が `py.NoneType` の場合も `NaN` に変換する。

**引用文献**:
- Zdrazil, B. et al. (2024). The ChEMBL database in 2023: a drug discovery platform spanning multiple bioactivity complementary data sources. *Nucleic Acids Research* 52(D1):D1180–D1192.
- ChEMBL REST API Documentation: https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services

---

## 11.3 `searchChemblTarget`

**設計意図**: ChEMBL REST API の target エンドポイントを使ってタンパク質ターゲットを名前で検索し、
`TargetChEMBLID` を含む MATLAB table として返す。ユーザーは ChEMBL ID を事前知識なしに
発見できる。Python 不要（`webread` のみ）。

**アルゴリズム概要**:
1. `query` が string/char であることを確認
2. `pref_name__icontains={encoded}` フィルタで ChEMBL target エンドポイントに GET リクエスト  
   （`TargetType` はサーバー側のフィルタに使わない。理由は下の注意）
3. `TargetType` が非空の場合、サーバーから多めに取得してクライアントサイドで `strcmpi` フィルタリング
4. `webread` で JSON を取得し、`targets` 配列を struct array に正規化
5. 4 カラムの table を返す

> **注意**: ChEMBL REST API の `target_type` パラメータは、スペースを `+` にエンコードした値（例: `SINGLE+PROTEIN`）を渡すと
> HTTP 500 を返すことがある。そのため `TargetType` はクライアント側で `strcmpi` により絞り込む。

**出力スキーマ（4 カラム）**:

| カラム名 | 型 | ChEMBL フィールド |
|---|---|---|
| `TargetChEMBLID` | `string` | `target_chembl_id` |
| `PreferredName`  | `string` | `pref_name` |
| `Organism`       | `string` | `organism` |
| `TargetType`     | `string` | `target_type` |

**ChEMBL target エンドポイント**:
```
GET https://www.ebi.ac.uk/chembl/api/data/target.json
  ?pref_name__icontains={query}&limit={fetchLimit}
```
`TargetType` 指定時は `fetchLimit = min(MaxRows * 10, 100)` でサーバーから多めに取得し、クライアントで絞り込む。

**`pref_name__icontains` を選択した根拠**:
ChEMBL の `target_synonym` エンドポイントは関係テーブルの JOIN が必要で REST API では直接サポートされない。
`pref_name__icontains` は preferred name の部分一致で十分な発見性を提供する。
遺伝子シンボル（例: "EGFR"）は preferred name（例: "Epidermal growth factor receptor erbB1"）に
含まれないため、ユーザーには full name または部分 name で検索するよう案内する。

**引用文献**:
- ChEMBL REST API: https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services

---

## 11.4 `getChemblActivity`

**設計意図**: ChEMBL REST API の activity エンドポイントを使って、指定ターゲットの生物活性データ（IC50 等）
をダウンロードし、有効 SMILES を持つ nM 単位のレコードのみを MATLAB table として返す。
Python 不要（`webread` のみ）。SDF 保存・類似度解析との連携を想定した設計。

**アルゴリズム概要**:
1. `targetId` が string/char、`MaxRows` が正整数であることを確認
2. `standard_relation=%3D`（完全測定値のみ）でフィルタした URL を構築
3. `webread` で JSON を取得し、`activities` 配列を正規化
4. 各レコードから `molecule_chembl_id`, `molecule_pref_name`, `canonical_smiles`, `standard_type`, `standard_value`, `standard_units` を抽出
5. `standard_value` は JSON では文字列で返されるため `str2double` で変換
6. `canonical_smiles` が有効、`standard_value` が非 NaN、`standard_units == "nM"` の行のみ保持
7. `MinActivity_nM` 閾値を適用（`Value_nM <= MinActivity_nM`）
8. 5 カラムの table を返す

**出力スキーマ（5 カラム）**:

| カラム名 | 型 | ChEMBL フィールド |
|---|---|---|
| `MoleculeChEMBLID` | `string` | `molecule_chembl_id` |
| `Name`             | `string` | `molecule_pref_name` |
| `SMILES`           | `string` | `canonical_smiles` |
| `ActivityType`     | `string` | `standard_type` |
| `Value_nM`         | `double` | `standard_value`（nM 変換済み） |

**ChEMBL activity エンドポイント**:
```
GET https://www.ebi.ac.uk/chembl/api/data/activity.json
  ?target_chembl_id={targetId}&standard_type={ActivityType}
  &standard_relation=%3D&limit={MaxRows}
```

**`standard_relation=%3D` フィルタの根拠**:
`<` や `>` の関係記号は「測定値の上界・下界」を意味する（例: IC50 < 1000 nM）。
これらは正確な測定値でないため QSAR 解析に不適。`=`（URL エンコード: `%3D`）
のみを取得することで測定値の信頼性を確保する。

**nM フィルタの根拠**:
ChEMBL の `standard_value` は ChEMBL が標準化した nM 値であるが、
uM（マイクロモル）や mg/mL など変換されていないレコードが混在する場合がある。
`standard_units == "nM"` でフィルタすることで単位の一貫性を保証する。

**引用文献**:
- Mendez D et al. (2019) ChEMBL: towards direct deposition of bioassay data. *Nucleic Acids Res* 47:D930-D940.
- IC50 概念: Cheng Y & Prusoff WH (1973) Relationship between the inhibition constant (Ki) and the concentration of inhibitor which causes 50% inhibition (I50) of an enzymatic reaction. *Biochem Pharmacol* 22:3099-3108.

---

## 11.5 `pubchemFetch`

**設計意図**: `searchPubchem`（webread のみ）では取得できない拡張プロパティ（同義語・InChI/InChIKey・
XLogP・TPSA・HBD/HBA・Complexity 等）を PubChemPy Python ライブラリ経由で取得し MATLAB struct で返す。

**前提条件**: `emk.setup.installExtra("pubchempy")` で `pubchempy` を Embedded Python に pip install 済みであること。

**アルゴリズム概要**:
1. 識別子の型チェック（string/char/numeric scalar → string 変換）
2. `NameSpace` バリデーション（"name"/"smiles"/"cid"/"inchi"/"inchikey"/"formula"）
3. `py.importlib.import_module("pubchempy")` で可用性確認 → 不可なら `libraryNotFound`
4. `pcp.get_compounds(identifier, ns)` を呼び出し → PubChemPy が PubChem PUG REST に HTTP リクエスト
5. 結果が空なら `notFound`。先頭要素（最高スコア）の属性をプライベートヘルパーで変換:
   - `pyStr_()`: Python str/None → MATLAB string（None → `""`）
   - `pyDbl_()`: Python numeric/None → MATLAB double（None → NaN）
   - `pyStrDbl_()`: PubChemPy の `molecular_weight` は文字列 → `str2double` で変換
6. `synonyms` は `cell(c.synonyms)` → 先頭 `MaxSynonyms` 件を string 配列として返す

**PubChemPy vs. PUG REST（`searchPubchem`）の比較**:

| 特性 | `searchPubchem` | `pubchemFetch` |
|---|---|---|
| Python 要否 | 不要 (webread) | 要 (PubChemPy) |
| 返値型 | table | struct |
| 対応識別子 | name/smiles/cid/inchikey | name/smiles/cid/inchi/inchikey/formula |
| 同義語 | × | ✓ (up to MaxSynonyms) |
| InChI/InChIKey | × | ✓ |
| XLogP | × | ✓ |
| TPSA | × | ✓ |
| HBD/HBA | × | ✓ |
| Complexity | × | ✓ |

**Python None の変換方針**:
PubChemPy の一部プロパティ（`xlogp`, `iupac_name` 等）は化合物によって `None` が返る。
MATLAB 側で `double(None)` を試みると例外が発生するため、`try/catch` で NaN/"" に変換する。
`molecular_weight` は PubChemPy が文字列（`"46.07"`）として返すため `str2double` を使用。

**引用文献**:
- PubChemPy Documentation: https://pubchempy.readthedocs.io/
- Kim, S. et al. (2021). PubChem in 2021. *Nucleic Acids Research* 49(D1):D1388–D1395.
