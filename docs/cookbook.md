# 作法集: RDKit を MATLAB から呼ぶ

> 対象: MATLAB から RDKit を直接呼ぶ人
> 位置づけ: `emk` の関数を通さずに RDKit を呼ぶときの作法。API シグネチャは [function_reference.md](ja/function_reference.ja.md)
> 検証: このページの `matlab` コードは `tests/unit/TestCookbook.m` が実行して検査する。確認した環境は Desktop（Python 3.14、RDKit 2026.9.3）と MATLAB Online

## 0. 基本の形

RDKit の Python API は、そのまま `py.rdkit...` で呼べる。引数の文字列は MATLAB の `string` でよい。戻り値は Python のオブジェクトで、MATLAB の数値や文字列にするには変換が要る。

| RDKit が返す型 | MATLAB での扱い |
|---|---|
| 分子（`Mol`）、フィンガープリント | そのまま持ち回す。メソッドは `mol.GetNumAtoms()` のように呼ぶ |
| `py.int`、`py.float` | `double(...)` |
| `py.str` | `string(...)` |
| `py.list` | `double(...)`（数値の列）、`string(cell(...))`（文字列の列） |
| `py.set` | `string(...)` も `double(...)` も使えない。`py.list(...)` に変えてから `cell(...)` |
| `py.NoneType` | 失敗を表す。例外にならないので自分で確認する（§1） |

呼び出しに数値の引数を渡すときは、整数は `int32(...)` で包み、名前付き引数は `pyargs(...)` を使う（§3）。

## 1. SMILES から分子を作る（失敗の見分け方）

罠が 2 つある。**不正な SMILES は例外にならず `py.NoneType` が返る**ので、次の行まで失敗が伝わらない。**空文字は不正ではなく、原子が 0 個の分子になる**。

```matlab
% recipe: mol_from_smiles
mol = py.rdkit.Chem.MolFromSmiles("CCO");
nAtoms = double(mol.GetNumAtoms());          % py.int -> double

bad = py.rdkit.Chem.MolFromSmiles("not_a_smiles");
isNone = isa(bad, "py.NoneType");            % true: invalid SMILES

empty = py.rdkit.Chem.MolFromSmiles("");
nEmpty = double(empty.GetNumAtoms());        % 0: "valid" but empty
```

不正な入力で止めたい場合は、`emk.mol.fromSmiles`（不正・空なら `emk:mol:fromSmiles:invalidSmiles` で止まる）を使う。SMILES の妥当性を真偽値で調べるには `emk.mol.isValid` を使う。

## 2. 分子から SMILES を作る

```matlab
% recipe: mol_to_smiles
mol = py.rdkit.Chem.MolFromSmiles("c1ccccc1OCC");
smiles = string(py.rdkit.Chem.MolToSmiles(mol));     % canonical SMILES

% a different valid string for the same molecule (data augmentation)
randomSmiles = string(py.rdkit.Chem.MolToSmiles(mol, ...
    pyargs("canonical", false, "doRandom", true)));
```

`MolToSmiles` は `py.str` を返す。`string(...)` を忘れると、`==` や `strcmp` が期待どおりに動かない。

## 3. Morgan フィンガープリント（`int32` と `pyargs`）

`radius` と `fpSize` は **`int32` で、`pyargs` で渡す**。MATLAB の数値（`double`）のままだと `ArgumentError` になる。

```matlab
% recipe: morgan
mol = py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1");

failedWithDouble = false;
try
    py.rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator( ...
        pyargs("radius", 2, "fpSize", 2048));
catch
    failedWithDouble = true;                 % double is rejected
end

gen = py.rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator( ...
    pyargs("radius", int32(2), "fpSize", int32(2048)));
fp = gen.GetFingerprint(mol);
nBits = double(fp.GetNumBits());
nOn = double(fp.GetNumOnBits());
```

`emk.fingerprint.morgan(mol, Radius=2, NBits=2048)` は同じ結果を返す。ビットの配列が要るときは `emk.fingerprint.toArray` を使う。

## 4. MACCS キー

```matlab
% recipe: maccs
mol = py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1");
fp = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol);
nBits = double(fp.GetNumBits());             % 167 (bit 0 is unused)
nOn = double(fp.GetNumOnBits());
```

ビット数は 167 で、0 番は使われない（実質 166 キー）。資料によって 166 とも 167 とも書かれる。

## 5. 類似度（Tanimoto と Dice）

```matlab
% recipe: similarity
gen = py.rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator( ...
    pyargs("radius", int32(2), "fpSize", int32(2048)));
fpA = gen.GetFingerprint(py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1"));
fpB = gen.GetFingerprint(py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1C"));

tanimoto = double(py.rdkit.DataStructs.TanimotoSimilarity(fpA, fpB));
dice = double(py.rdkit.DataStructs.DiceSimilarity(fpA, fpB));
tanimotoSelf = double(py.rdkit.DataStructs.TanimotoSimilarity(fpA, fpA));   % 1
```

同じ分子どうしは 1、Dice は同じ組の Tanimoto 以上になる。**「高類似」の閾値（0.85 など）はフィンガープリントの種類ごとに分布が違う**ので、ECFP4 と MACCS で同じ値を使わない。教材で使う目安は下の表にまとめた。多数の分子の比較には `emk.similarity.rankBy` と `emk.similarity.matrix` を使う（1 回の呼び出しで済み、速い）。

### 類似度（Tanimoto）の目安の表

教材の本文で使う「高類似」などの線を 1 か所にまとめる。**文献で固定された値ではなく、教材内の目安**であり、フィンガープリントの種類（ECFP4 と MACCS）と目的（見逃したくないか、誤報を避けたいか）で変わる。ECFP4 は値が低く出る（C01 の 55 件では、1 位の T の中央値が ECFP4 で 0.25、MACCS で 0.60）ので、ECFP4 で 0.7 を超える組はまれである。

| T の目安 | 教材での呼び方 | 使っている教材 |
|---|---|---|
| 0.85 以上 | ほぼ同一・非常に類似 | a02、r01、r03（判定のコードも）、r04、s05 |
| 0.60〜0.70 | 近縁のアナログ・同じスキャフォールド | a02（0.70）、s05（0.65）、r01（0.60）。教材で幅がある |
| 0.40 | 同じ化学クラス・中程度の類似 | a02、r01、s07 |
| 0.30 | 弱い類似（ヒットは出るが非特異的） | r01 |

#### 中間の線が教材ごとに違う理由

0.60〜0.70 の幅は、**揃え忘れではなく目的の違い**である。どれが正しいという文献上の答えは無いので、値は教材ごとの目的に合わせてある。

| 教材 | 値 | 目的 | なぜその向きか |
|---|---|---|---|
| a02（クラスタリング） | 0.70 | 近縁アナログだけをまとめたい | 緩いと無関係な分子が同じクラスタに入り、デンドログラムの解釈が壊れる。**誤報を避ける**側に寄せる |
| s05（同定） | 0.65 | 「DB に近い一致が無い」と言い切る線 | 法科学の同定では、低い線で「一致あり」と言う方が危ない。T = 1.0 の確定一致が本命で、0.65 はその下の「同じ環系」の境界 |
| r01（バーチャルスクリーニング） | 0.60 | 候補を拾い上げたい | スクリーニングは次工程でふるいにかけるので、**見逃しを避ける**側に寄せる。r01 本文のとおり、特許新規性検索なら 0.85、リードホッピングなら 0.30 まで下げる |

つまり「見逃したくない用途ほど低く、誤報を避けたい用途ほど高く」が原則で、**同じ数値をすべての教材に当てはめるのは誤り**である。同一教材の中で線がぶれているのは単なる不整合なので、そちらは揃える。

#### 文献でどこまで裏づけがあるか

上の値は教材内の目安だが、よく使われる 0.85 がどこから来たのかは一次資料で確認できる。

- **0.85 は構造鍵型のフィンガープリントで校正された値**である。MACCS や UNITY では T ≥ 0.85 の組の約 85% が同じ活性を示したと報告されている。同じ 0.85 を原子経路型（Daylight 型）に当てはめると、その割合は約 30% に落ちる（Martin et al. 2002）。つまり **0.85 という数字はフィンガープリントとセットでしか意味を持たない**。
- **ECFP4 での実測値はもっと低い**。Jasial et al. (2016) は ChEMBL と ZINC の約 5000 万〜5500 万組を使い、活性の一致に意味が出てくる値を **ECFP4 で約 0.3、MACCS で約 0.8** と報告している。無関係な組の分布の中心は **ECFP4 で 0.11**（ほぼ 0.0〜0.2 に収まる）、MACCS で 0.40 である。
- 同じ著者らは「一般に使える閾値は存在せず、分布は化合物クラスとフィンガープリントに依存する」と書き、上記の値も検索の閾値としてそのまま使うことは勧めていない。
- この教材の実測（C01 の 55 件で 1 位の T の中央値が ECFP4 0.25・MACCS 0.60）は、この分布とよく合う。
- **未確認**: Jasial et al. の ECFP4 は原論文（Rogers & Hahn）からの再実装で、RDKit の Morgan フィンガープリントそのものではない。数値がそのまま移るかは確かめていない。

したがって、**ECFP4 で 0.85 を「高類似」の線に使うことには文献上の裏づけがない**。教材では線の意味を本文で説明したうえで使っており、r03 の判定コードの 0.85 もその扱いである。

出典:
- Martin YC, Kofron JL, Traphagen LM (2002) Do structurally similar molecules have similar biological activity? *J Med Chem* 45(19):4350-4358. doi:10.1021/jm020155c
- Jasial S, Hu Y, Vogt M, Bajorath J (2016) Activity-relevant similarity values for fingerprints and implications for similarity searching. *F1000Research* 5:591. doi:10.12688/f1000research.8357.2

## 6. 分子量と QED

```matlab
% recipe: descriptors
mol = py.rdkit.Chem.MolFromSmiles("CCO");
mw = py.rdkit.Chem.Descriptors.MolWt(mol);               % already double
qed = double(py.rdkit.Chem.QED.qed(mol));
```

`MolWt` は `double` で返る。個数を数える関数（`py.int` を返す）は `double(...)` で包む。多数の記述子をまとめて表にするときは `emk.descriptor.calculate` と `emk.descriptor.batchCalculate` を使う。

## 7. 骨格（Murcko と一般化 Murcko）

```matlab
% recipe: scaffold
mol = py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1");
scaf = py.rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol(mol);
scafSmiles = string(py.rdkit.Chem.MolToSmiles(scaf));

generic = py.rdkit.Chem.Scaffolds.MurckoScaffold.MakeScaffoldGeneric(scaf);
genericSmiles = string(py.rdkit.Chem.MolToSmiles(generic));
genericAtoms = double(generic.GetNumAtoms());
```

環のない分子では、骨格は原子 0 個の分子になる（エラーにならない）。使う側で `GetNumAtoms() == 0` を確認する。

## 8. BRICS 断片化（`py.set` の変換）

`BRICSDecompose` は Python の **set** を返す。`string(...)` では変換できない。**`py.list` にしてから `cell` → `string`** にする。

```matlab
% recipe: brics
mol = py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1C(=O)N");
pySet = py.rdkit.Chem.BRICS.BRICSDecompose(mol);

stringOfSetFailed = false;
try
    string(pySet);
catch
    stringOfSetFailed = true;
end

frags = string(cell(py.list(pySet)));
```

集合なので順序は決まっていない。比較するときは `sort(frags)` を使う。

## 9. 官能基と環の個数

```matlab
% recipe: fragments
mol = py.rdkit.Chem.MolFromSmiles("CC(=O)c1ccccc1");
nCarbonyl = double(py.rdkit.Chem.Fragments.fr_C_O(mol));
nRings = double(py.rdkit.Chem.rdMolDescriptors.CalcNumRings(mol));
```

`fr_*` は RDKit が定義する SMARTS の一致数を返す（`py.int`）。種類は `py.dir(py.rdkit.Chem.Fragments)` で調べられる。

## 10. BCUT2D

```matlab
% recipe: bcut
mol = py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1");
bcut = double(py.rdkit.Chem.rdMolDescriptors.BCUT2D(mol));   % 1 x 8
```

## 11. 合成容易性スコア（SA score）

```matlab
% recipe: sascore
mol = py.rdkit.Chem.MolFromSmiles("CCOc1ccccc1");
sa = double(py.rdkit.Contrib.SA_Score.sascorer.calculateScore(mol));   % 1 (easy) .. 10 (hard)
```

## 12. `py.rdkit...` が動かないとき

`emk.util.rdkitModule` のコメントは「`py.rdkit.*` の直接参照が TypeError になることがある」と記す。このページのコードの検査（Desktop と MATLAB Online）では起きなかった（原因・発生条件は未確認）。起きた場合は、次の形で同じ呼び出しができる（`emk` の内部はこの形）。

```matlab
% recipe: importlib_fallback
Chem = py.importlib.import_module("rdkit.Chem");
mol = Chem.MolFromSmiles("CCO");
```

`emk.util.rdkitModule()` は `Chem`、`DataStructs`、`Descriptors`、`rdMolDescriptors`、`rdFpGen`、`MACCSkeys` を一度だけ読み込んで返す。

## 13. 型の罠を吸収する `emk` の関数

| 関数 | 吸収する罠 |
|---|---|
| `emk.mol.fromSmiles` | `None` と空文字を `emk:mol:fromSmiles:invalidSmiles` にする |
| `emk.mol.isValid` | 上の失敗を真偽値にする |
| `emk.fingerprint.morgan` | `int32` と `pyargs` |
| `emk.scaffold.brics` | `py.set` → `string` |

BCUT2D と SA score には `emk` の関数は無い。素の呼び出しで足りる（§10、§11）。
