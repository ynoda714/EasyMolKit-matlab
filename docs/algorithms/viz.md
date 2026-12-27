# Algorithm Guide — emk.viz

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 8.1 `draw2d`

**設計意図**: RDKit の 2D 描画エンジンを使って分子の 2D 構造画像を生成し、MATLAB figure に表示する。
ユーザーが Python の PIL や BytesIO を一切意識せずに `emk.mol.fromSmiles("CCO")` で取得した
Mol オブジェクトをそのまま描画できる薄いラッパーを提供する。

**アルゴリズム概要**:
1. `isa(mol, "py.rdkit.Chem.rdchem.Mol")` で入力型を検証
2. `opts.Width < 1 || opts.Height < 1` で画像サイズを検証
3. `py.importlib.import_module("rdkit.Chem.AllChem")` で AllChem モジュールを動的インポート
4. `allchem.Compute2DCoords(mol)` で 2D 座標を付加（冪等。既存の場合は上書き）
5. `py.importlib.import_module("rdkit.Chem.Draw")` で Draw モジュールを動的インポート
6. `draw.MolToFile(mol, tmpFile, pyargs("size", imgSize))` で一時 PNG ファイルに直接書き出す
7. `imread(tmpFile)` で MATLAB uint8(H, W, 3) 配列として読み込む
8. `figure()` → `imshow(img)` → `axis off` → 任意で `title()` を設定
9. `delete(tmpFile)` で一時ファイルを削除

**`importlib` による動的インポートを使う根拠**:
`AllChem` と `Draw` は `rdkit.Chem` のサブモジュールであり、`py.rdkit.Chem.AllChem` のような
直接 MATLAB 名前空間アクセスでは MATLAB の Python インターフェースがサブモジュールを
自動的にロードしない場合がある。
`py.importlib.import_module("rdkit.Chem.AllChem")` は Python の明示的 import と同等であり、確実にロードできる。

**2D 座標付加の必要性**:
`emk.mol.fromSmiles()` が返す Mol オブジェクトには 2D/3D 座標が含まれない。
RDKit の `MolToFile` は座標がない場合、全原子を原点に配置して描画するため、
`Compute2DCoords` が必須となる。`Compute2DCoords` は冪等であるため同一 mol を
2 回 `draw2d` に渡しても安全。

**MolToFile を MolToImage+BytesIO より優先する根拠**:
`MolToImage` + `py.io.BytesIO` + `uint8(buf.read())` の変換パスは、`py.bytes` オブジェクトの
MATLAB `uint8` への変換で不正な型変換が発生し PNG バイト列が破損することが判明。
`MolToFile(mol, filePath, ...)` はファイルシステム経由で PNG を受け渡しするため、確実に動作する。

**一時ファイルの使用理由**:
MATLAB の `imread` は直接バイト配列を受け付けない。
`string(tempname()) + ".png"` のパターンは MATLAB の標準的な一時ファイル生成方法であり、
ユニークなパスを保証する。例外発生時も try/catch で `delete(tmpFile)` を実行してハンドルリークを防ぐ。

**引用文献**:
- RDKit Documentation: [Drawing Molecules](https://www.rdkit.org/docs/GettingStartedInPython.html#drawing-molecules)
- RDKit Documentation: [AllChem.Compute2DCoords](https://www.rdkit.org/docs/GettingStartedInPython.html#working-with-2d-molecules)
- Riniker, S. & Landrum, G.A. (2015). *J. Chem. Inf. Model.* 55(12):2562–2574.
