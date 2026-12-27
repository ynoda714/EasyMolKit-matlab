# Algorithm Guide — emk.similarity

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 6.1 `rankBy`

**設計意図**: クエリフィンガープリントとデータベース全体の類似度を一括計算し、
上位 N 件を降順で返す最上位 API。仮想スクリーニング・Top-N 候補選出の中核関数。

**アルゴリズム概要**:
1. Metric バリデーション（`"tanimoto"` または `"dice"`。arguments block 内で即チェック）
2. `queryFp` の型バリデーション（`startsWith(class(fp), "py.")` — RDKit 不要）
3. `dbFps` の型バリデーション（cell 配列 + 全要素が Python オブジェクト — RDKit 不要）
4. `N` のバリデーション（正整数スカラーまたは Inf）
5. `py.list(dbFps)` で MATLAB cell → Python list に変換（IPC 1 往復に集約）
6. `py.rdkit.DataStructs.BulkTanimotoSimilarity(queryFp, pyList)` または `BulkDiceSimilarity` を呼び出し
7. `double(py.array.array("d", pyScores))` で MATLAB double 行ベクトルに変換
8. `sort(..., "descend")` で降順ソート → 上位 K = min(N, M) 件を抽出
9. `result.Indices`, `result.Scores`, `result.Metric` を struct にまとめて返す

**Bulk API の数値的根拠（IPC 最小化）**:

| 実装 | IPC 往復数 | N=100 での概算時間 |
|---|---|---|
| `TanimotoSimilarity` のループ | M 回 | 1–5 s |
| `BulkTanimotoSimilarity()` | 1 回 | 数十 ms〜数百 ms |

**`py.array.array("d", ...)` 変換の根拠**:
Python list of float を MATLAB double に直接変換するには `py.array.array("d", list)` を経由する必要がある。
型コード `"d"` は C double（64-bit IEEE 754 浮動小数点）を指定する。

**ソート結果のインデックス仕様**:
`sort(scores, "descend")` の第 2 出力は MATLAB 1-based インデックス（dbFps の元の位置）を返す。
呼び出し元は `dbFps{result.Indices(k)}` で k 番目の分子を参照できる。

---

## 6.2 `matrix`

**目的**: N 個のフィンガープリントに対して N×N の全対型類似度行列を計算する。
ヒートマップ可視化、クラスタリング前処理、SAR 解析などで使用する。

**アルゴリズム概要**:
1. 入力バリデーション（fps が非空 cell、全要素が Python オブジェクト、Metric チェック）
2. `pyList = py.list(fps)` で全 FP を Python リストに変換
3. i=1..N のループで `BulkTanimotoSimilarity(fps{i}, pyList)` を 1 回呼び出し（N 回の IPC 往復）
4. `S = (S + S') / 2` で浮動小数点誤差による非対称性を除去
5. `S(1:N+1:end) = 1.0` で対角を厳密に 1.0 に固定

**計算量**: O(N²) の類似度評価、O(N) の IPC 往復。N > 1000 の場合は GPU Bulk 実装を推奨。

**対称性の強制**:
`(S + S') / 2` の操作は浮動小数点の往復誤差（± 1e-15 程度）による `S(i,j) ≠ S(j,i)` を防ぐ。
クラスタリングアルゴリズム（linkage 等）が対称性を仮定するため、強制しておく方が安全。

---

## 6.3 GPU Matrix Tanimoto（教材 R01）

**設計意図**: 100k〜1M 規模のライブラリを GPU で高速スクリーニングするための行列演算実装。
`emk.similarity.rankBy` の BulkTanimotoSimilarity（Tier 2）と同等の結果を MATLAB/GPU で得る。

**アルゴリズム**:

$$
T(i) = \frac{\mathbf{f}_i \cdot \mathbf{q}}{|\mathbf{f}_i| + |\mathbf{q}| - \mathbf{f}_i \cdot \mathbf{q}}
$$

行列形式（$F \in \mathbb{R}^{N \times B}$ single、$\mathbf{q} \in \mathbb{R}^{1 \times B}$ single）:

```
intersection = F * q'               % N x 1  (GEMV)
onBitsA      = sum(F, 2)            % N x 1
onBitsQ      = sum(q)               % scalar
T            = intersection ./ (onBitsA + onBitsQ - intersection)
```

**GPU 実装の要点**:
- `single` 精度（float32）を使用する。GPU GEMM は float32 で最大スループットを達成する
- `gpuArray(F_single)` でホスト→デバイス転送（100k × 2048 × 4 B = 819 MB）
- `gather()` で最終スコアのみデバイス→ホスト転送（N × 8 B = 0.8 MB）
- バッチ戦略: `gpuDevice().AvailableMemory * 0.8 / (B * 4)` でバッチサイズを動的決定

**精度について**:
float32 の累積誤差により RDKit 整数ビットカウントとの最大差は $\approx 10^{-6}$（2048 ビットの場合）。
スクリーニング用途ではトレラブル（最終精度確認は RDKit Bulk API 推奨）。

**スループット（参考値）**:

| 手法 | 概算スループット | 100k mol でのコスト |
|---|---|---|
| 単一 IPC ループ（Tier 1） | ~500 mol/s | ~200 s |
| RDKit BulkTanimoto（Tier 2） | ~200,000 mol/s | ~0.5 s |
| GPU GEMV（Tier 3） | >5,000,000 mol/s | ~0.05 s |

**引用文献**:
- Cao Y et al. (2008). ChemFP. *J Chem Inf Model* 48:2208–2215. DOI: 10.1021/ci8001854
- MATLAB Parallel Computing Toolbox: `gpuArray`, `gpuDevice`, `gputimeit`
