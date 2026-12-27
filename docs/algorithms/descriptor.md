# Algorithm Guide — emk.descriptor

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 4.2 `calculate`

**設計意図**: 10 種の代表的な physicochemical 記述子を一括計算し、MATLAB struct で返す。

**アルゴリズム概要**:
1. `isa(mol, "py.rdkit.Chem.rdchem.Mol")` で入力型を検証
2. `descriptorNames` が省略された場合は全 10 記述子を対象とする
3. 不明な記述子名 → `unknownDescriptor` エラー（RDKit 呼び出し前に弾く）
4. `for` ループで各記述子を `computeOne_()` で計算
5. 各記述子は RDKit API → Python 型 → `double()` 変換のパターンで実装
6. Python 例外は `rdkitError` に変換して返す

**記述子の定義・数学的根拠**:

| 記述子 | RDKit API | 定義・引用文献 |
|---|---|---|
| `MolWt` | `Descriptors.MolWt` | IUPAC 2021 平均原子量の総和（暗黙 H 含む） |
| `ExactMolWt` | `Descriptors.ExactMolWt` | モノアイソトピック質量（最も豊富な同位体の総和） |
| `LogP` | `Descriptors.MolLogP` | Wildman-Crippen 分配係数。Wildman & Crippen (1999) *J. Chem. Inf. Comput. Sci.* 39(5):868–873 |
| `TPSA` | `Descriptors.TPSA` | Ertl (2000) 寄与法による位相的極性表面積。*J. Med. Chem.* 43(20):3714–3717 |
| `NumHAcceptors` | `rdMolDescriptors.CalcNumHBA` | Ertl 定義 HBA (O, N で特定 SMARTS に合致する原子) |
| `NumHDonors` | `rdMolDescriptors.CalcNumHBD` | Ertl 定義 HBD (N-H, O-H を持つ原子) |
| `NumRotatableBonds` | `rdMolDescriptors.CalcNumRotatableBonds` | 末端重原子への単結合・環内結合を除いた単結合数 (strict definition) |
| `RingCount` | `rdMolDescriptors.CalcNumRings` | SSSR（最小スパニングリングセット）に基づく環数 |
| `FractionCSP3` | `Descriptors.FractionCSP3` | sp3 炭素数 / 全炭素数。Lovering et al. (2009) *J. Med. Chem.* 52(21):6752–6756 |
| `HeavyAtomCount` | `mol.GetNumHeavyAtoms()` | 水素を除く原子数 |
| `MolFormula` | `rdMolDescriptors.CalcMolFormula` | Hill 表記の分子式文字列 (例: "C2H6O")。戻り値は **string**（他は double）。デフォルトセット外。Hill (1900) *J. Am. Chem. Soc.* 22(8):478–494 |

**引用文献**:
- Wildman, S.A. & Crippen, G.M. (1999). *JCICS* 39(5):868–873
- Ertl, P. et al. (2000). *J. Med. Chem.* 43(20):3714–3717
- Lovering, F. et al. (2009). *J. Med. Chem.* 52(21):6752–6756
- RDKit Documentation: [List of Available Descriptors](https://www.rdkit.org/docs/GettingStartedInPython.html#list-of-available-descriptors)

**エタノール参考値（IUPAC 2021 原子量）**:

| 記述子 | 値 | 根拠 |
|---|---|---|
| MolWt | 46.069 g/mol ± 0.01 | IUPAC 原子量の総和、PubChem CID 702 |
| TPSA | 20.23 Å² ± 0.1 | Ertl 2000、PubChem CID 702 (20.2 Å²) |
| NumHAcceptors | 1 | O 原子 1 個（Ertl 定義） |
| NumHDonors | 1 | OH 基 1 個 |
| NumRotatableBonds | 0 | strict: 末端原子への結合を除外 |
| RingCount | 0 | 環なし |
| FractionCSP3 | 1.0 | 2 C / 2 C = 1.0（両炭素とも sp3） |
| HeavyAtomCount | 3 | 2 C + 1 O |

---

## 4.3 `batchCalculate`

**設計意図**: 複数分子の記述子を一括計算し MATLAB table で返す。
IPC 最小化原則に従い、Python 側ヘルパー `batch_descriptors.py` を
使って分子数 N の全計算を 1 回の IPC 往復で完了する。ヘルパーが利用できない場合はループ fallback を使用する。

**アルゴリズム概要**:
1. `mols` が cell array でない場合は `invalidInput` エラー
2. `descriptorNames` のバリデーション（`calculate` と同一の許容名リストを使用）
3. `NaN` で初期化した `nMols × nDesc` 行列を確保
4. Python バッチパス:
   - MATLAB 側で `isa(mol, "py.rdkit.Chem.rdchem.Mol")` を全要素に適用（Python 呼び出し不要）
   - 有効 mol を `py.list` に集約し `batch_descriptors.batch_calculate(pyMols, pyNames)` を 1 回呼び出し
   - 返値 `list[list[float]]` を MATLAB double 行列に変換
   - ヘルパーロード失敗時はループ fallback へ移行
5. ループ fallback: 各 `mols{i}` に `emk.descriptor.calculate` を適用（従来挙動）
6. 全分子が失敗した場合 (`nSkip == nMols && nMols > 0`) → `allMolsFailed` を throw
7. `array2table` で MATLAB table に変換

**IPC 最小化の数値的根拠**:
- OutOfProcess モードの IPC 往復コスト: ~10–50 ms/call（マシン依存）
- N=100 分子、10 記述子の場合:
  - ループ: 100 × 10 記述子計算 × IPC コスト ≈ 1–5 s
  - バッチ: 1 IPC 往復 + Python 内ループ ≈ 数十 ms〜数百 ms
- `emk.util.benchmarkBatch()` で実環境計測が可能

---

## 4.4 `benchmarkBatch` (`emk.util`)

**設計意図**: `batchCalculate` の実環境スループットを測定し、ループとバッチの差を確かめる。

**アルゴリズム概要**:
1. SMILES リストをパース（`emk.mol.fromSmiles` ループ）し、parse 時間を計測
2. `emk.descriptor.batchCalculate(mols, descriptorNames)` を呼び出し、batch 時間を計測
3. スループット統計（mol/s, sec/mol）を計算して struct で返す

**計測の根拠**:
- `tic`/`toc` は MATLAB の高分解能タイマー（通常 1 µs 以下の精度）
- 初回実行は Python 起動コストを含むため、ウォームアップ呼び出し後に計測することを推奨
- `parseSec`（SMILES→Mol）と `batchSec`（記述子計算）を分離することで、ボトルネックを特定できる

---

## 4.5 `mordred`

**設計意図**: Mordred（mordredcommunity フォーク）の 2D 記述子計算を MATLAB 関数として提供する。
RDKit が提供する 10 種の記述子（`calculate`）では不足する QSAR 前処理に対応する（確認した版では 1613 記述子）。

**前提条件**: `emk.setup.installExtra("mordred")` で `mordredcommunity` を Embedded Python に pip install 済みであること。

**アルゴリズム概要**:
1. `isa(mol, "py.rdkit.Chem.rdchem.Mol")` で入力型を検証（Python 不要）
2. `py.importlib.import_module("mordred")` で Mordred の可用性を確認 → 不可なら `libraryNotFound`
3. `run_mordred.py` ヘルパーを `src/+emk/+util/python/` からロード（`sys.path` 挿入、1 回のみ）
4. `mordred_calculate_list(mol, names)` を 1 IPC 往復で呼び出し → `(names_list, values_list)` を取得
5. MATLAB 側で struct に変換する。記述子名にはハイフンを含むものがあるので、フィールド名は `matlab.lang.makeValidName` で変換する（例: `AXp-0d` → `AXp_0d`）

**IPC 設計**:
- `mordred_calculate_list` は Python tuple `(names_list: list[str], values_list: list[float])` を返す
- MATLAB 側では `cell(pyTuple)` → `string(cell(names))` + `double(py.array.array("d", vals))` の 1 回変換のみ
- 全記述子を計算する場合でも IPC 往復は 1 回

**Mordred 記述子体系**:
- Moriwaki et al. (2018) が提案した Python ライブラリ。2D/3D 記述子を含む
- `ignore_3D=True` で 2D のみ計算（RDKit の 3D 座標生成不要）
- 記述子数: 2D のみで 1613 種（確認した版。版により変動する）
- 代表的な記述子: `MW`（分子量）, `ALogP`（Crippen LogP）, `nRot`（回転結合数）, `nHBd`（HBD）, `nHBa`（HBA）, `TPSA`（極性表面積）

**Calculator キャッシュ**:
`run_mordred.py` はモジュールレベルの `_CALC_ALL` 変数で Calculator を 1 回だけ初期化する。
MATLAB セッション中は同一 Python プロセスを使い回すため、2 回目以降の呼び出しはキャッシュから返す。

**引用文献**:
- Moriwaki H. et al. (2018). Mordred: a molecular descriptor calculator. *Journal of Cheminformatics* 10:4. https://doi.org/10.1186/s13321-018-0258-y
- mordredcommunity: https://github.com/JacksonBurns/mordred-community

---

## 4.6 `mordredBatch`

**設計意図**: `mordred` の複数分子版。`run_mordred.py` の `mordred_batch_matrix` を介して
N 分子の全記述子を 1 IPC 往復で計算し MATLAB table に変換する。

**アルゴリズム概要**:
1. `iscell(mols)` でバリデーション（Python 不要）
2. MATLAB 側で `isa(mols{i}, "py.rdkit.Chem.rdchem.Mol")` を全要素に適用してタイプチェック
3. 無効要素は `py.None` に置換した `py.list` を Python に渡す（NaN 行として返る）
4. `mordred_batch_matrix(pyMols, pyNames)` を 1 IPC 往復で呼び出し → `(names_list, matrix)` を取得
5. 各行を `double(py.array.array("d", pyRowCell{i}))` で変換
6. 全行が NaN なら `allMolsFailed` をスロー
7. `array2table` で table に変換
8. **空 cell の扱い**: `numel(mols) == 0` の場合、`allMolsFailed` はスローせず 0 行テーブルを返す（`nMols > 0 && nSkip == nMols` 条件が偽になる）

**IPC 往復数**:
- `mordred_batch_matrix` は Python tuple `(names: list[str], matrix: list[list[float]])` を返す
- MATLAB からの IPC 往復 = **O(N)**（行数分の `py.array.array` 変換）
- `mordred_calculate` を N 回ループした場合: **O(N × M)** IPC 往復（M は記述子数）

---

## 4.7 `mordredNames`

**設計意図**: `mordred` / `mordredBatch` の `descriptorNames` 引数に渡す名前リストをユーザーが
インタラクティブに探索できるようにする。記述子のフィルタリングや subset 計算の起点として利用する。

**アルゴリズム概要**:
1. `py.importlib.import_module("mordred")` で可用性を確認
2. `run_mordred.py` をロードし `mordred_list_names()` を呼び出す
3. Python 側の `_get_calc_all()` でキャッシュ済み Calculator から `sorted(str(d) for d in ...)` を返す
4. MATLAB 側で `string(cell(...))` に変換して返す（Python list → 1×N cell → 1×N string）
