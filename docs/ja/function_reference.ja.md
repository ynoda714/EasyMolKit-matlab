# Function Reference — EasyMolKit

> 全関数のシグネチャ・オプション一覧。
> アルゴリズム根拠 → [algorithm_guide.md](../algorithm_guide.md)
>
> 用語: **Track 1** は Embedded Python に導入するライブラリ、**Track 2** は別の外部 Python（venv）で使うライブラリ。
> **RF02** は再現の版の固定、**RF03** は数値の合否基準。

```
src/+emk/+setup/       src/+emk/+mol/        src/+emk/+descriptor/
src/+emk/+fingerprint/ src/+emk/+similarity/  src/+emk/+filter/
src/+emk/+scaffold/    src/+emk/+dataset/     src/+emk/+cluster/
src/+emk/+diversity/   src/+emk/+conformer/   src/+emk/+shape/
src/+emk/+io/          src/+emk/+viz/         src/+emk/+util/
src/+emk/+repro/       src/config/            src/util/
```

---

## emk.setup

### `emk.setup.decideEnsureAction(isOnline, state, Force=false)`

状態から `none`、`installOnline`、`install` を選択する。不正な状態は `emk:setup:decideEnsureAction:invalidState`。

### `emk.setup.ensure(Config=struct(), Force=false)`

必要に応じて導入し、最終検証結果に `action` を追加して返す。導入後も利用できない場合は `emk:setup:ensure:notReady`。

### `emk.setup.smoke(Quiet=false)`

Python、RDKit、分子量、Morgan 指紋、自己類似度を確認し、`passed`・`checks`・`summary` を返す。Quiet で表示を抑制する。

### `emk.setup.formatReadyMessage(info)`

導入完了文を string 行ベクトルで返す。情報が不正な場合は `emk:setup:formatReadyMessage:invalidInfo`。

### `emk.setup.formatSmokeSummary(checks)`

検査結果と集計を string 行ベクトルで返す。不正な入力は `emk:setup:formatSmokeSummary:invalidChecks`、空の場合は `emk:setup:formatSmokeSummary:noChecks`。

### `emk.setup.decideInstallPlan(matlabRelease, pythonVersion, platform, hasPip, writableDirs, Compat=struct(), PreferPersistent=false)`

対応可否、理由と案内、Python・RDKit の版、インストール方式と場所、永続性、pip 準備・import 設定、警告を含む 13 フィールドの struct を返す。Python 版が空なら対応表の既定値を使う。`Compat` で表を指定でき、省略時は `config/compat.json` を読む。Online の保存先は通常 home、drive、tmp の順で、`PreferPersistent` は drive を優先する。Python や RDKit のインストールは不要。

形式違反は `emk:setup:decideInstallPlan:invalidRelease`、`invalidPythonVersion`、`invalidPlatform`、`invalidWritableDirs`（後者も同じ接頭辞）のエラーとなる。非対応の組み合わせは `supported=false` を返す。

### `emk.setup.install(Config=struct(), PythonVersion="", Offline="")`
Desktop 専用。`config/compat.json` で固定した embeddable Python（3.14.11、SHA-256 検証）と公式 `rdkit` を `python_env/` に配備する。pip は固定 wheel（SHA-256 検証）を `Lib/site-packages` に展開して導入。冪等。別の Python 版の既存 `python_env/` は削除せず `legacyPythonEnv` で停止。導入後に RDKit を読み込めない場合は、Smart App Control の案内（MATLAB Online か、SAC をオフにするかの選択肢）を警告で出す。  
Errors: `notDesktop`, `unsupported`, `pathTooLong` (>240chars), `legacyPythonEnv`, `downloadFailed`, `sha256Mismatch`, `extractFailed`, `pipBootstrapFailed`, `rdkitInstallFailed`.

`Offline` に一式のフォルダを指定すると全ファイルを導入前に検証し、ネットワークを使わず全 wheel を導入する。`bundleNotFound` または `bundleIncomplete` で事前検証が失敗する。オンラインもハッシュ固定の requirements を使う。

### `emk.setup.buildDesktopCommands(plan, PythonExe, Proxy="", Packages=strings(1,0), RequirementsFile="", FindLinks="")`
Embedded Python 向けの pip コマンド（`pipVersion`・`installRequirements`・`installPackages`）を struct で返す。実行はしない。Errors: `invalidPlan`, `unsupportedPlan`, `notEmbeddedMethod`, `missingPythonExe`.

`RequirementsFile` はハッシュ固定の導入コマンドを有効にし、`FindLinks` はインデックスとプロキシを使わない導入を指定する。

### `items = emk.setup.bundleItems(compat)`
固定された Python、pip、wheel の一覧を string 列の table で返す。

### `text = emk.setup.formatRequirements(items)`
wheel の版とハッシュを requirements 形式にする。wheel が無ければ `emk:setup:formatRequirements:invalidItems`。

### `report = emk.setup.checkBundle(folder, items)`
各ファイルを検証し、`ok`、ファイル名の列ベクトル `missing`・`mismatched` を返す。

### `emk.setup.downloadFile(url, path, Proxy="")`
ファイルを取得する。失敗は `emk:setup:downloadFile:failed`。

### `items = emk.setup.makeOfflineBundle(folder, Items=table(), Proxy="")`
固定ファイルを取得・検証し manifest CSV を書く。ハッシュ不一致は `emk:setup:makeOfflineBundle:sha256Mismatch`。

### `[text, changed] = emk.setup.enableImportSiteText(raw)`
`python3NN._pth` の文字列で `import site` を有効にする。改行コードは保つ。Error: `noImportSite`.

### `state = emk.setup.readDesktopState(embeddedDir)`
既存 `python_env/` の `pythonVersion`・`rdkitVersion`・`hasPip` をファイル名だけから読む（何も実行しない）。

### `action = emk.setup.decideDesktopAction(state, plan)`
`"install"` / `"installRdkit"` / `"skip"` / `"legacy"` を返す。Error: `emk:setup:decideDesktopAction:unsupportedPlan`.

### `lines = emk.setup.formatSacGuidance()`
Smart App Control が RDKit の DLL をブロックする可能性と、2 つの選択肢（MATLAB Online の `emk.setup.installOnline`、または SAC をオフにする。判断は利用者）を伝える利用者向けの行を返す。

### `emk.setup.buildOnlineCommands(plan, PipWheelPath="", Proxy="", Packages=strings(1,0))`
Online 向けの pip 確認、ディレクトリ作成、RDKit と任意パッケージのインストールコマンドを struct で返す。実行はしない。

### `emk.setup.verifySha256(file, expected)`
ファイルの SHA-256 が期待値と一致するか logical スカラーを返す。形式違反またはファイル不在の場合はエラー。

### `emk.setup.installOnline(Config=struct(), PreferPersistent=false)`
MATLAB Online で対応表に基づく対象ディレクトリへ RDKit と選択した任意ライブラリをインストールし、Python の検索パスに追加する。必要に応じて SHA-256 検証済み pip wheel を使用する。`PreferPersistent` は MATLAB Drive を優先する。

### `emk.setup.initPython()`
プラットフォーム検出 → `pyenv(Version=..., ExecutionMode="OutOfProcess")`。Loaded 状態なら冪等スキップ。  
Errors: `notInstalled` (Desktop + python_env/python.exe 不在), `pyenvFailed`.

### `emk.setup.verify(Quiet=false)`

`Quiet=true` で INFO ログを抑制する。警告は引き続き出力する。

戻り値には `rdkitVersion`（string スカラー、取得不可の場合は空）も含まれる。

Returns: `struct` — `.python` (logical), `.rdkit` (logical), `.version` (string)。例外を投げない（非スロー設計）。

### `emk.setup.installExtra(name)`
Track 1 オプションライブラリを Embedded Python (`python_env/`) に pip install する。MATLAB Online では `emk.setup.installOnline`（`pip --target`）に処理を渡す。  
`name`: `"pubchempy"` / `"mordred"` / `"biopython"` / `"scipy"` / `"gemmi"` / `"pandas"` / `"scikit_learn"` / `"shap"` / `"onnx"` / `"onnxscript"` / `"torch"` / `"torch_geometric"` / `"transformers"` / `"datasets"`、またはグループ名 `"repro"`。
`"repro"` は再現（`repro/`）に必要なものを、scipy、pandas、scikit_learn、shap、onnx、onnxscript、torch、torch_geometric、transformers、datasets の順に導入する（約 1.9 GB。torch が最大）。`emk.setup.install` で `cfg.useCase.repro = true` にしても同じ。  
バージョンは `config/settings.json` の `extraLibraries.<name>` フィールドで管理。インストール後に `import` で検証。  
`"torch_geometric"` は通常の `pip` で導入する（先に torch が必要）。  
Errors: `unknownLibrary`, `installFailed`, `importVerifyFailed`.

### `emk.setup.useExternal(pythonPath)`
Track 2 向け。`pythonPath` に指定した外部 CPython 実行ファイルで `pyenv` を切り替える。セッション中は冪等スキップ（既に Loaded なら警告のみ）。  
`pythonPath`: string or char（絶対パス）。`validate()` の呼び出しを推奨。  
Errors: `invalidInput` (非string/char or 空), `fileNotFound`, `pyenvFailed`.

### `emk.setup.validate(Libraries=string.empty)`
指定ライブラリの存在・バージョンを Python `importlib.metadata` で診断する。`Libraries` 省略時は RDKit + Track 1 インストール済みライブラリ全件を対象とする。  
Returns: `table` — 列: `Library`(string), `Installed`(logical), `Version`(string), `Track`(string)。例外を投げない（非スロー設計）。  
Errors: `invalidInput` (非string配列).

### `emk.setup.recipe(name)`
`name` に対応するライブラリのインストールレシピ（Track 分類・コマンド・ライセンス・注意事項）を MATLAB コマンドウィンドウに表示する。  
`name`: `"pubchempy"` / `"mordred"` / `"biopython"` / `"torch"` / `"torch_geometric"` / `"transformers"` / `"datasets"` / `"openbabel"` / `"mdanalysis"` / `"pymol"`。
Returns: なし（表示のみ）。  
Errors: `unknownLibrary`.

### `emk.setup.snapshot()`
Returns: `struct` — `.matlab` `.python` `.rdkit` `.commit` `.toolboxes` `.timestamp`。RF02 バージョンロック用の現在の環境情報。例外を投げない（非スロー設計）。  
See also: `emk.setup.lockfile`, `emk.setup.verifyLock`.

### `emk.setup.lockfile(snap, filePath)` / `emk.setup.lockfile(filePath)`
Save mode (2 args): `snap` を pretty-print JSON として `filePath` に書き出す。  
Load mode (1 string arg): JSON ファイルを読み込み struct を返す。  
Errors: `invalidInput`, `writeError`, `fileNotFound`.

### `emk.setup.verifyLock(lockRef)`
現在の環境を保存済みロックと照合する。`lockRef` は JSON ファイルパス (string) または lock struct。  
Returns: `struct` — `.pass` (logical), `.details` (per-field: `.expected .actual .match`), `.warnings` (string)。  
Critical fields: `matlab`, `python`, `rdkit`。Non-critical (warning only): `commit`。  
Errors: `invalidInput`.

### `emk.setup.installTrack2(name, BasePython="")`
Track 2 ライブラリ用の venv を `python_env_t2/<name>/` に自動生成し、pip install → `settings.json` の `python.external_path` を書込 → `useExternal()` で接続する。  
`name`: `"mdanalysis"` (LGPLv3+) / `"pymol"` (PSF/BSD)。Open Babel は MSI 必須のため対象外（`recipe("openbabel")` 参照）。
`BasePython`: 省略時は PATH から `py` / `python` を自動検出。  
次回セッションから `initPython()` が `external_path` を自動検出して `useExternal()` を呼び出す。  
Errors: `notDesktop`, `unknownLibrary`, `basePythonNotFound`, `venvFailed`, `installFailed`, `importVerifyFailed`, `settingsWriteFailed`.

---

## emk.mol

### `emk.mol.fromSmiles(smiles)`
Returns: `py.rdkit.Chem.rdchem.Mol` — RDKit Mol オブジェクト（Python参照）。入力: `string|char`。  
Errors: `invalidInput` (型不正), `invalidSmiles` (空 or RDKit が None を返す).

### `emk.mol.isValid(smiles)`
Returns: `logical` — 有効なSMILESなら `true`、無効なら `false`。例外を投げない（rdkitError のみ再スロー）。  
Errors: `invalidInput` (非string/char), `rdkitError` (RDKit未起動時のみ).

### `emk.mol.hasSubstruct(mol, query)`
Returns: `logical` or `logical(1,N)` — 部分構造マッチ結果。`query` は SMARTS文字列 or Mol。`mol` が cell配列なら1×N論理ベクトル。  
Errors: `invalidMol`, `invalidQuery` (無効SMARTS), `rdkitError`.

### `emk.mol.toTable(mols, Properties=["SMILES","MolWt",...all10])`
Returns: `table` (N×M) — SMILES(string) + 記述子(double)。無効Molの行はSMILES=`"<invalid>"`、記述子=NaN。  
Errors: `invalidInput`, `unknownProperty`, `emptyProperties`.

---

## emk.descriptor

### `emk.descriptor.calculate(mol, descriptorNames=<all10>)`
Returns: `struct` — フィールド名=記述子名、値=double（`MolFormula` のみ string）。  
デフォルト（引数省略時）は以下 10 種の数値記述子。`MolFormula` は明示指定時のみ返る。

| 名前 | 説明 | RDKit API | 型 |
|---|---|---|---|
| `MolWt` | 平均分子量 (g/mol) | `Descriptors.MolWt` | double |
| `ExactMolWt` | モノアイソトピック分子量 | `Descriptors.ExactMolWt` | double |
| `LogP` | Wildman-Crippen LogP | `Descriptors.MolLogP` | double |
| `TPSA` | 位相的極性表面積 (Å²) | `Descriptors.TPSA` | double |
| `NumHAcceptors` | H結合受容体数 | `rdMolDescriptors.CalcNumHBA` | double |
| `NumHDonors` | H結合供与体数 | `rdMolDescriptors.CalcNumHBD` | double |
| `NumRotatableBonds` | 回転可能結合数 | `rdMolDescriptors.CalcNumRotatableBonds` | double |
| `RingCount` | 総環数 (SSSR) | `rdMolDescriptors.CalcNumRings` | double |
| `FractionCSP3` | sp3炭素の割合 (Fsp3) | `Descriptors.FractionCSP3` | double |
| `HeavyAtomCount` | 重原子数 | `mol.GetNumHeavyAtoms()` | double |
| `MolFormula` | 分子式文字列 (例: "C2H6O") | `rdMolDescriptors.CalcMolFormula` | **string** |

Errors: `invalidInput`, `unknownDescriptor`.

### `emk.descriptor.batchCalculate(mols, descriptorNames=<all10>)`
Returns: `table` (N×M) — 複数分子の記述子を一括計算。列名=記述子名、値=double。無効molの行はNaN。  
Errors: `invalidInput` (非cell), `unknownDescriptor`, `allMolsFailed`.

### `emk.descriptor.mordred(mol, descriptorNames=[])`
Mordred 2D 記述子を計算しstruct で返す。`descriptorNames` 省略時は全種（確認した版では 1613 種）。失敗記述子は NaN。フィールド名は MATLAB で使える名前に変換する（`AXp-0d` は `AXp_0d`）。  
要件: `emk.setup.installExtra("mordred")` で事前インストール必須。  
Errors: `invalidInput` (非Mol), `libraryNotFound`, `pythonError`.

### `emk.descriptor.mordredBatch(mols, descriptorNames=[])`
Returns: `table` (N×M) — 複数分子の Mordred 記述子を一括計算。`run_mordred.py` ヘルパーで 1 IPC 往復。無効mol行はNaN。  
要件: `emk.setup.installExtra("mordred")` 必須。  
Errors: `invalidInput` (非cell), `libraryNotFound`, `allMolsFailed`, `pythonError`.

### `emk.descriptor.mordredNames()`
Returns: `string(1×N)` — 利用可能な 2D Mordred 記述子名の昇順ソート済みリスト（確認した版では 1613 件）。`mordred()`/`mordredBatch()` の `descriptorNames` 引数に渡す用途。  
要件: `emk.setup.installExtra("mordred")` 必須。  
Errors: `libraryNotFound`, `pythonError`.

---

## emk.fingerprint

### `emk.fingerprint.morgan(mol, Radius=2, NBits=2048)`
Returns: `py.rdkit.DataStructs.ExplicitBitVect` — Morgan (ECFP) FP。Radius=2 ≈ ECFP4。  
Errors: `invalidInput`, `rdkitError`.

### `emk.fingerprint.toArray(fp)`
Returns: `logical(1,N)` — FPをMATLAB論理配列に変換。N = `fp.GetNumBits()`。  
Errors: `invalidInput` (Python オブジェクトでない or `ToBitString()` を持たない).

---

## emk.similarity

### `emk.similarity.rankBy(queryFp, dbFps, N=Inf, Metric="tanimoto")`
Returns: `struct` — `.Indices(1×K)` `.Scores(1×K)` `.Metric(string)`。スコア降順。`BulkTanimotoSimilarity`使用（1回IPC往復）。  
Errors: `invalidQueryFp`, `invalidDbFps`, `invalidN` (0/負/非整数), `invalidMetric`, `rdkitError`.

### `emk.similarity.matrix(fps, Metric="tanimoto")`
Returns: `double(N×N)` — 対称類似度行列。対角=1.0。`(S+S')/2`で浮動小数点誤差を除去。  
Errors: `invalidInput` (非空cell), `invalidMetric`, `rdkitError`.

---

## emk.scaffold

### `emk.scaffold.brics(mol)`
Returns: `string(1,N)` — BRICS 分解フラグメントのSMILES配列（順序不定; frozenset起源）。  
`rdkit.Chem.BRICS.BRICSDecompose` 使用。非環状・小分子は1要素のみ返ることがある。  
Errors: `invalidInput`, `rdkitError`.

### `emk.scaffold.rgroup(mols, coreSmiles)`
Returns: `[tbl, unmatchedIdx]` — Rgroup分解結果。  
`tbl`: `table` — 列 `Core`, `R1`, `R2`, ... (string SMILES)。各列は 1R基に対応。  
`unmatchedIdx`: `double(1,K)` — コアにマッチしなかった分子の1-basedインデックス。  
`coreSmiles`: SMILES文字列（`[*:1]` スタイルのRmap付きコアを推奨）。  
`RGroupDecompose(cores, mols, asSmiles=true)` 使用。  
Errors: `invalidInput`, `invalidCore`, `noMatch` (全分子アンマッチ), `rdkitError`.

---

## emk.dataset

### `emk.dataset.esol(CacheDir="", ForceDownload=false)`
Returns: `table` — ESOL (Delaney) 水溶性データセット。列: `SMILES`(string), `Name`(string), `logS`(double), `logS_Delaney`(double), `MolWt`(double)。~1128 件。  
DeepChem S3 から `delaney-processed.csv` をダウンロード→`data/benchmark/esol.csv` にキャッシュ。再実行時はキャッシュを使用。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.freesolv(CacheDir="", ForceDownload=false)`
Returns: `table` — FreeSolv 自由エネルギーデータセット。列: `SMILES`(string), `Name`(string), `DeltaG_exp`(double), `DeltaG_calc`(double), `DeltaG_exp_sem`(double)。~643 件。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.lipophilicity(CacheDir="", ForceDownload=false)`
Returns: `table` — Lipophilicity（LogD, pH 7.4）データセット（MoleculeNet / ChEMBL 由来）。列: `SMILES`(string), `ChemblID`(string), `LogD`(double)。~4200 件。`data/benchmark/` にキャッシュ。再実行時はキャッシュを使用。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.bbbp(CacheDir="", ForceDownload=false)`
Returns: `table` — BBBP (Blood-Brain Barrier Permeability) データセット。列: `SMILES`(string), `Name`(string), `BBB`(logical)。~2050 件。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.bace(CacheDir="", ForceDownload=false)`
Returns: `table` — BACE β-セクレターゼ阻害剤分類データセット。列: `SMILES`(string), `Class`(logical, true=active), `Model`(string, scaffold split tag)。1513 件。  
DeepChem S3 から `bace.csv` をダウンロード→`data/benchmark/bace.csv` にキャッシュ。`Model` 列は MoleculeNet の固定 scaffold split 参照用（本 RP08 では 5-fold CV に使用せず）。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.tox21(CacheDir="", ForceDownload=false)`
Returns: `table` — Tox21 マルチターゲット毒性データセット。列: `SMILES`(string), `MolID`(string) + 12 エンドポイント(double, 0/1/NaN)。~7831 件。  
エンドポイント名: `NR_AR`, `NR_AR_LBD`, `NR_AhR`, `NR_Aromatase`, `NR_ER`, `NR_ER_LBD`, `NR_PPAR_gamma`, `SR_ARE`, `SR_ATAD5`, `SR_HSE`, `SR_MMP`, `SR_p53`。  
DeepChem S3 から `.gz` ダウンロード → `gunzip` で展開 → CSV 解析。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.clintox(CacheDir="", ForceDownload=false)`
Returns: `table` — ClinTox 2 タスク臨床毒性データセット。列: `SMILES`(string), `FDA_APPROVED`(logical), `CT_TOX`(logical)。現在配布 CSV は約 1484 件。  
DeepChem S3 から `.gz` ダウンロード → `gunzip` で展開 → CSV 解析。RP11 では SMILES パース成功分のみを学習対象に使う。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.chemblOralDrugs(CacheDir="", ForceDownload=false)`
Returns: `table` — ChEMBL FDA 承認経口小分子薬（max_phase=4, oral=true）。列: `SMILES`(string), `ChemblID`(string), `PrefName`(string)。  
modern ChEMBL から ~2000-4000 件（論文 Bickerton 2012 は ChEMBL 12 の ~670 件）。ChEMBL REST API でページ取得 → `data/benchmark/chembl_oral_drugs.csv` にキャッシュ。SMILES が空の化合物は除外済み。  
既定の場所にはリポジトリ同梱のスナップショット（CC BY-SA 3.0）があるため、引数なしの呼び出しはネットワークを使わない。既定の場所で `ForceDownload=true` にすると、そのファイルを上書きする。  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

---

## emk.filter

### `emk.filter.lipinski(tbl, MaxViolations=0)`
Returns: `table` — 入力tableに `Violations_Ro5`(double) と `Pass_Ro5`(logical) 列を追加。必須列: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`。

Ro5閾値: MW>500, LogP>5, HBD>5, HBA>10 で各1違反。`MaxViolations` の範囲は [0,4]。  
> NaN記述子は `NaN > 500 = false` のため「違反なし」と評価される（false negative に注意）。前処理に `rmmissing(tbl)` を推奨。  
Errors: `invalidInput` (非table), `invalidMaxViol` ([0,4]範囲外/NaN/Inf), `missingColumns`.

### `emk.filter.veber(tbl)`
Returns: `table` — 入力tableに `Violations_Veber`(double, 0-2) と `Pass_Veber`(logical) 列を追加。  
必須列: `NumRotatableBonds`, `TPSA`。  
Veber基準: `NumRotatableBonds > 10` または `TPSA > 140 Å²` で各1違反。純粋MATLAB、RDKit不要。  
Errors: `invalidInput`, `missingColumns`.

### `emk.filter.pains(tbl)`
Returns: `table` — 入力tableに `NumPainsAlerts`(double), `PainsAlerts`(string, カンマ区切り), `HasPains`(logical) 列を追加。  
必須列: `SMILES`。RDKit `FilterCatalog(PAINS)` を使用（初回呼出時にカタログ構築）。  
Errors: `invalidInput`, `missingColumns`, `rdkitError`.

### `emk.filter.reos(tbl)`
Returns: `table` — 入力tableに `Violations_REOS`(double, 0-6) と `Pass_REOS`(logical) 列を追加。  
必須列: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`, `NumRotatableBonds`, `HeavyAtomCount`。  
REOS基準（6/7; FormalCharge除く）: MW[200,500], LogP[-5,5], HBD[0,5], HBA[0,10], RotBonds[0,8], HeavyAtoms[15,50]。純粋MATLAB、RDKit不要。  
Errors: `invalidInput`, `missingColumns`.

---

## emk.cluster

### `emk.cluster.butina(fps, Threshold=0.2, Metric="tanimoto")`
Returns: `cell(1,C)` — C個のクラスタ。各要素は `double(1,K)` の1-basedインデックス配列（fps への参照）。`clusters{1}` が最大クラスタ。  
Butina (Taylor-Butina) 球排除クラスタリング。`Threshold` はTanimoto**距離**閾値（Tanimoto類似度の閾値 = 1 - Threshold）。  
下三角距離リストを `BulkTanimotoSimilarity` で構築 → `ML.Cluster.Butina.ClusterData` 呼出。  
`Metric`: `"tanimoto"` のみ。  
Errors: `invalidInput` (非空cell, 非Pyオブジェクト), `invalidThreshold` ((0,1]外), `invalidMetric`, `rdkitError`.

---

## emk.diversity

### `emk.diversity.pick(fps, N, Metric="tanimoto", Seed=-1)`
Returns: `double(1,N)` — 最大多様性 N 分子の1-basedインデックス。  
MaxMin (Kennard-Stone変形) アルゴリズム。`SimDivFilters.rdSimDivPickers.MaxMinPicker.LazyBitVectorPick` 使用。  
`Seed=-1` でランダム開始（再現不要時）、`Seed≥0` で再現可能。  
`Metric`: `"tanimoto"` のみ。  
Errors: `invalidInput`, `invalidN` (0/1以上M以下でない), `invalidMetric`, `rdkitError`.

---

## emk.conformer

### `emk.conformer.embed(mol, Method="ETKDGv3", RandomSeed=-1)`
Returns: `py.rdkit.Chem.rdchem.Mol` — 3Dコンフォーマー付きMol（H除去後）。  
`AddHs` → `EmbedMolecule(params)` → `RemoveHs`。コンフォーマー数=1。  
`Method`: `"ETKDGv3"` (推奨), `"ETKDGv2"`, `"ETKDG"`, `"KDG"`。  
`RandomSeed=-1`: 毎回ランダム。`RandomSeed≥0`: 再現可能。  
Errors: `invalidInput`, `invalidMethod`, `embeddingFailed` (RDKitが-1を返した場合), `rdkitError`.

### `emk.conformer.optimize(mol, ForceField="MMFF94", MaxIter=2000)`
Returns: `py.rdkit.Chem.rdchem.Mol` — 力場最小化後のMol（AddHs(addCoords=true) → 最小化 → RemoveHs）。  
`ForceField`: `"MMFF94"` (推奨, 創薬分子向け) or `"UFF"` (非標準元素のフォールバック)。  
未収束(status=1)時はlogWarnのみ（例外なし）。FF設定失敗(status=-1)時は `optimizeFailed` エラー。  
Errors: `invalidInput` (非Mol or コンフォーマーなし), `invalidForceField`, `optimizeFailed`, `rdkitError`.

---

## emk.shape

### `emk.shape.compare(mol1, mol2, Method="protrude")`
Returns: `double` ∈ [0,1] — 3D形状類似度スコア（高いほど類似）。両Molに3Dコンフォーマーが必要。  
`Method="protrude"`: `1 - ShapeProtrudeDist(mol1, mol2, allowReordering=false)`。  
`Method="tanimoto"`: `ShapeTverskyIndex(mol1, mol2, 1.0, 1.0)` (形状Tanimoto)。  
スコアは [0,1] にクランプ済み。  
Errors: `invalidInput` (非Mol or コンフォーマーなし), `invalidMethod`, `rdkitError`.

---

## emk.io

### `emk.io.readSdf(filePath)`
Returns: `1×N cell` — SDFファイルからMol cell配列。各レコードを `MolFromMolBlock` でパースします。パース失敗分子はスキップ+logWarn。  
Errors: `invalidInput`, `fileNotFound`, `rdkitError`.

### `emk.io.writeSdf(mols, filePath)`
SDF書き出し。親ディレクトリは事前に存在必須。既存ファイルは上書き。`writer.close()` はエラー時も実行。  
Errors: `invalidInput`, `invalidMol` (非Pythonオブジェクト要素), `dirNotFound`, `rdkitError`.

### `emk.io.readSmilesList(filePath)`
Returns: `1×N cell` — 1行1SMILES形式のファイルを読込。`#`コメント・空行スキップ。タブ/スペース後の名前列は無視。パース失敗行はlogWarnでスキップ。  
Errors: `invalidInput`, `fileNotFound`, `allLinesFailed`.

---

## emk.viz

### `emk.viz.draw2d(mol, Title="", Width=300, Height=300)`
Returns: `matlab.ui.Figure` — 2D構造をfigureに描画。`Compute2DCoords` → `MolToFile` → `imread` → `imshow`（tmpファイル経由）。  
Errors: `invalidInput` (非Mol or Width/Height < 1), `rdkitError`.

---

## emk.db

### `emk.db.searchPubchem(query, Type="name")`
Returns: `table` (5列: `CID` double, `IUPACName` `MolecularFormula` `IsomericSMILES` string, `MolecularWeight` double)。  
`Type`: `"name"` / `"smiles"` / `"cid"` / `"inchikey"`。`webread`のみ使用（Python不要）。  
Errors: `invalidInput`, `invalidType`, `notFound` (HTTP 404), `networkError`.

### `emk.db.pubchemFetch(identifier, NameSpace="name", MaxSynonyms=10)`
PubChemPy を使って PubChem から拡張プロパティセット（同義語・InChI/InChIKey・XLogP・TPSA・HBD/HBA 等）を取得し struct で返す。  
`searchPubchem` の上位版（Python必要）。`NameSpace`: `"name"` / `"smiles"` / `"cid"` / `"inchi"` / `"inchikey"` / `"formula"`。数値スカラー CID も受容。  
返り値 struct の主要フィールド: `CID`(double), `IUPACName` `MolecularFormula` `IsomericSMILES` `InChI` `InChIKey`(string), `MolecularWeight` `XLogP` `TPSA` `HBondDonors` `HBondAcceptors` `RotatableBonds` `HeavyAtomCount` `Charge` `Complexity`(double), `Synonyms`(string array).  
要件: `emk.setup.installExtra("pubchempy")` で事前インストール必須。  
Errors: `invalidInput`, `invalidNamespace`, `libraryNotFound`, `notFound`, `pythonError`.

### `emk.db.searchChembl(query, Type="name")`
Returns: `table` (8列: `ChEMBLID` `Name` `SMILES` `InChIKey` string, `MolecularWeight` `ALogP` `HBondDonors` `HBondAcceptors` double)。  
`Type`: `"name"` / `"chemblid"` / `"smiles"` / `"inchikey"`。`webread`のみ使用。  
Errors: `invalidInput`, `invalidType`, `notFound`, `networkError`.

### `emk.db.searchChemblTarget(query, TargetType="SINGLE PROTEIN", MaxRows=10)`
Returns: `table` (4列: `TargetChEMBLID` `PreferredName` `Organism` `TargetType` string)。`pref_name__icontains` で部分一致検索。`webread`のみ使用（Python不要）。  
Errors: `invalidInput`, `invalidOptions`, `notFound`, `networkError`.

### `emk.db.getChemblActivity(targetId, ActivityType="IC50", MaxRows=50, MinActivity_nM=Inf)`
Returns: `table` (5列: `MoleculeChEMBLID` `Name` `SMILES` `ActivityType` string, `Value_nM` double)。`standard_relation="="` かつ `nM` 単位の行のみ返す。`MinActivity_nM` 以下の行のみ保持（デフォルト: 全行）。`webread`のみ使用。  
Errors: `invalidInput`, `invalidOptions`, `notFound`, `networkError`.

---

## emk.repro

### `emk.repro.verify(metrics, criteria)`
RF03 数値検証基準との照合を行う。  
`metrics`: 数値フィールドを持つ struct（例: `metrics.rmse_cv = 1.017`）。  
`criteria`: 受け入れ基準の struct。各フィールドは `struct("upper", X)` または `struct("lower", X)` の形式。  
Returns: `struct` — `.pass` (logical), `.details` (per-metric: `.value .pass .criteria`), `.report` (char, 整形済み結果サマリ)。  
Errors: `invalidInput` (非struct), `missingMetric` (criteria フィールドが metrics に存在しない).

---

## emk.util

### `emk.util.isOnline()`
Returns: `logical` — MATLAB Online なら true。検出順: `ismatlabonline()` → `MATLAB_ONLINE` 環境変数 → Linux x64 heuristic。

### `emk.util.benchmarkBatch(smilesList, descriptorNames=<all10>)`
Returns: `struct` — `.nMols` `.parseSec` `.batchSec` `.totalSec` `.molsPerSec` `.tbl`。スループット計測用。  
Errors: `invalidInput`, `emptyInput`.

---

## src/config

### `emkLoadConfig()`
Returns: `struct` — `.python` `.rdkit` `.runtime` `.output` `.run`。優先順位: `EMK_<SECTION>_<KEY>` 環境変数 > `config/settings.json` > デフォルト。

---

## src/util

### `logInfo(msg, ...)` / `logWarn(msg, ...)` / `logError(msg, ...)` / `logDebug(msg, ...)`
`[HH:MM:SS][LEVEL]  message` 形式で出力。`logDebug` は `EMK_LOG_VERBOSE=1` 時のみ。

### `logProgress(i, n, label)`
ループ進捗バー表示。`i/n`の割合をパーセント表示。

### `logSection(scriptId, label, layer)`
チュートリアルスクリプトの各 `%%` セクション先頭で呼び出すバナーログ。  
出力例: `[11:36:40][INFO]  --- R01 | Section 0: Setup  [Research L4] ---`  
引数: `scriptId` = "F01"/"S01"/"R01"/"A01"、`label` = セクションヘッダーテキスト、`layer` = "Foundation L1" / "Stories L2" / "Analytics L3" / "Research L4"。

### `makeRunDir(Prefix="", BaseDir="result/runs")`
Returns: `char` — `result/runs/yyyyMMdd_HHmmss[_Prefix]` 形式のディレクトリを作成してパスを返す。

### `resolveProjectRoot()`
3-stage fallback でプロジェクトルートを特定して `cd()` し、ルートパスを返す。  
Stage 1: `pwd` に `src/` + `data/` が揃っていれば即返却。Stage 2: `which("logInfo")` から `fileparts×3` で遡上。Stage 3: `/MATLAB Drive` を dir-scan して `src/`+`data/` 持つフォルダを検索。Fallback: `pwd` をそのまま返す。  
Returns: `projectRoot` (string, 絶対パス)。Section 0 の bootstrap addpath 後に呼び出す。
