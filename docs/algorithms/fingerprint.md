# Algorithm Guide — emk.fingerprint

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 5.1 `morgan`

**設計意図**: Morgan（円形）フィンガープリントを生成する。

**アルゴリズム概要**:
- Extended-Connectivity Fingerprint (ECFP) の実装
- 各原子の近傍を半径 $r$ まで探索し、ハッシュ化して固定長ビットベクトルに折りたたむ

$$
\text{ECFP}_{2r} = \text{fold}\left(\bigcup_{a \in \text{atoms}} h(N_r(a))\right)
$$

ここで $N_r(a)$ は原子 $a$ の半径 $r$ の近傍、$h$ はハッシュ関数。

**パラメータ選択の根拠**:
- デフォルト半径 = 2（ECFP4 相当）: 医薬品化学で最も広く使用される設定
- デフォルトビット数 = 2048: 衝突率と計算コストのバランス

**引用文献**:
- Rogers, D. & Hahn, M. (2010). "Extended-Connectivity Fingerprints". *J. Chem. Inf. Model.* 50(5), 742-754. DOI: 10.1021/ci100050t
- Morgan, H.L. (1965). "The Generation of a Unique Machine Description for Chemical Structures". *J. Chem. Doc.* 5(2), 107-113.

**RDKit API**: `py.rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` → `gen.GetFingerprint(mol)`  
Generator API（rdkit 2022+ 推奨）を使用。非推奨の `GetMorganFingerprintAsBitVect` は使用しない。  
返り値は `py.rdkit.DataStructs.cDataStructs.ExplicitBitVect`（Python 参照保持）。  
Python キーワード引数は `pyargs("radius", int32(r), "fpSize", int32(n))` で渡す。

---

## 5.2 `toArray`

**設計意図**: Python `ExplicitBitVect` を MATLAB `logical(1, N)` 配列に変換し、MATLAB ネイティブの行列演算・`isequal` 比較・型アサーションを可能にする。

**アルゴリズム概要**:
1. 入力が Python オブジェクトでなければ即座に `invalidInput` を投げる
2. `fp.ToBitString()` を 1 回 IPC 呼び出しでビット文字列（例: `"01001..."`) を取得
3. `char(string(...))` で MATLAB `char` 配列に変換後、`== '1'` で `logical` に変換
4. `ToBitString()` を持たない Python オブジェクト（例: `Mol`）は `try/catch` で `invalidInput` に変換

**IPC 最小化**: Python ↔ MATLAB IPC は `ToBitString()` の 1 回のみ。ビット数分の個別アクセスは行わない。
