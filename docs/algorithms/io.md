# Algorithm Guide — emk.io

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 7.1 `readSdf` / `writeSdf`

**設計意図**: SDF（Structure-Data File）ファイルの読み書きを提供する。
RDKit の `MolFromMolBlock` / `MolToMolBlock` を使い（理由は下記）、分子は Python 参照の MATLAB cell 配列として扱う。

**アルゴリズム概要 — `readSdf`**:
1. filePath が string/char であることを確認
2. `isfile(filePath)` でファイル存在確認
3. MATLAB `fileread(filePath)` で SDF 全体を文字列として読み込む
4. `strsplit(sdfText, '$$$$')` で mol ブロック列に分割する
5. 空ブロック（末尾の空要素）は `strtrim` 後にスキップ
6. 各ブロックを `Chem.MolFromMolBlock(char(blk))` で Mol に変換（IPC-safe な 1 回呼び出し）
7. `py.NoneType` の要素（パース失敗分子）をフィルタアウトし `logWarn` を出力
8. 有効な分子の **1×N** row cell 配列を返す

**OutOfProcess 制約と MolFromMolBlock 方式の採用根拠**:
`SDMolSupplier` は Boost.Python C++ 拡張型のイテラブルを返す。MATLAB OutOfProcess IPC がこのオブジェクトを
デシリアライズしようとして pickle に失敗し `クラス 'py.Boost.Python.class' が見つかりません` エラーが発生する。
MATLAB 側でテキスト分割してから `MolFromMolBlock()` を 1 分子ずつ呼ぶことで問題を回避する。
1 分子返し関数は `fromSmiles` と同じパターンで IPC-safe。

**RDKit デフォルト動作 (`readSdf`)**:
`MolFromMolBlock` は `sanitize=True, removeHs=True` で呼び出される（RDKit のデフォルト値）。
サニタイゼーションが通らない分子は `None` として返され、`logWarn` でスキップされる。

**アルゴリズム概要 — `writeSdf`**:
1. filePath が string/char であることを確認
2. mols が cell かつ非空であることを確認
3. 各 `mols{i}` が `py.*` で始まることを確認
4. `fileparts(filePath)` で親ディレクトリを確認。存在しない場合は `dirNotFound` エラー
5. MATLAB `fopen(filePath, 'w')` でファイルを開く
6. 各 mol を `Chem.MolToMolBlock(mols{i})` で mol ブロック文字列に変換（→ IPC 通過可な plain string）
7. `fwrite(fid, [mb, "$$$$\n"], 'char')` で SDF レコードを書き出す
8. 例外発生時はファイルをクローズしてから `rdkitError` に変換して再スロー

**OutOfProcess 制約と MolToMolBlock 方式の採用根拠**:
`SDWriter.write(mol)` を MATLAB の OutOfProcess モードから呼び出す場合、MATLAB は mol オブジェクトを
IPC 境界越しに渡すために pickle シリアライズを試みる。しかし RDKit の `rdchem.Mol` は Boost.Python
C++ 拡張型のため pickle 不可能であり、MATLAB が `クラス 'py.Boost.Python.class' が見つかりません`
エラーを送出する。  
`MolToMolBlock(mol)` は Python 文字列（pickle 可能）を返すためこの問題を回避できる。

**パラメータ選択の根拠**:
- `char()` 変換: MATLAB string → Python str はカーネルバージョンによって自動変換されない場合があるため明示的な変換を行う
- SDF レコード終端 `$$$$\n`: MDL SDF フォーマット仕様に従い各 mol ブロックの末尾に付加する

**引用文献**:
- MDL/Dassault SDF Format Specification (Accelrys, 2011). *CTfile Formats*.
- RDKit Documentation: [SDMolSupplier](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html#rdkit.Chem.rdmolfiles.SDMolSupplier)
- RDKit Documentation: [SDWriter](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html#rdkit.Chem.rdmolfiles.SDWriter)

---

## 7.2 `readSmilesList`

**設計意図**: SMILES リストファイル（1 行 1 分子のプレーンテキスト）を読み込み、Mol オブジェクトの
cell 配列として返す。SDF に比べて軽量なフォーマットで文献・データベースからの相互運用性が高い。

**アルゴリズム概要**:
1. filePath が string/char であることを確認
2. `isfile(filePath)` でファイル存在確認
3. `readlines(filePath)` で全行を MATLAB string 配列として読み込む
4. 各行を `strtrim` して先頭・末尾空白を除去
5. 空行（`strlength == 0`）・コメント行（`startsWith(raw, "#")`）をスキップ
6. `strsplit(raw, {" ", "\t"}, "CollapseDelimiters", true)` で最初のトークンを SMILES として抽出
7. `emk.mol.fromSmiles(smi)` を呼び出して Mol 変換
8. 変換失敗時は `logWarn` を出力してスキップ（例外を再スローしない）
9. 有効な分子の **1×N** row cell 配列を返す

**コメント行スキップを RDKit 呼び出し前に行う根拠**:
`#` で始まる行を先にフィルタすることで、不正な入力が `fromSmiles` に渡って `rdkitError` を発生させるのを防ぐ。

**`strsplit` による名前列無視の根拠**:
SMILES + 名前列（例: `"CCO\tEthanol"`, `"CCO Ethanol"`）は化学情報データベースの標準的な出力形式であるため、名前列を自動的に除去する設計が利便性を高める。

**引用文献**:
- Weininger, D. (1988). SMILES, a chemical language and information system. *JCICS* 28(1):31–36.
- Daylight SMILES format: [Daylight Theory Manual](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
