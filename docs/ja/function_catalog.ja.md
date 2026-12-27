# 関数カタログ — EasyMolKit

> `emk.*` の公開関数 74 個（と `src/config`・`src/util` のヘルパー 9 個）のコンパクトリファレンスです。
> 完全なシグネチャ・エラー ID → [function_reference.md](function_reference.ja.md)
> English version → [function_catalog.md](../function_catalog.md)

---

## emk.setup（30 関数）

| 関数 | 概要 |
|---|---|
| `install(Config=struct(), PythonVersion="", Offline="")` | Embedded Python 3.14 + RDKit を `python_env/` に自動配備（Desktop 専用） |
| `bundleItems(compat)` | 一式の固定一覧を作成 |
| `formatRequirements(items)` | ハッシュ付き requirements を整形 |
| `checkBundle(folder, items)` | 一式のファイルを検証 |
| `downloadFile(url, path, Proxy="")` | ファイルを取得 |
| `makeOfflineBundle(folder, ...)` | オフライン一式を作成 |
| `buildDesktopCommands(plan, PythonExe, ...)` | Desktop 用の pip コマンドを構築 |
| `enableImportSiteText(raw)` | `_pth` の文字列で `import site` を有効化 |
| `readDesktopState(embeddedDir)` | 既存 `python_env/` の状態を読む |
| `decideDesktopAction(state, plan)` | Desktop の導入動作を選択 |
| `formatSacGuidance()` | Smart App Control の案内を整形 |
| `decideEnsureAction(isOnline, state, Force=false)` | セットアップ動作を選択 |
| `ensure(Config=struct(), Force=false)` | セッションの RDKit を準備 |
| `smoke(Quiet=false)` | RDKit の基本動作を確認 |
| `formatReadyMessage(info)` | 完了メッセージを整形 |
| `formatSmokeSummary(checks)` | 動作確認結果を整形 |
| `decideInstallPlan(matlabRelease, pythonVersion, platform, hasPip, writableDirs, ...)` | RDKit のインストール計画を決定 |
| `buildOnlineCommands(plan, ...)` | Online インストール用コマンドを構築 |
| `verifySha256(file, expected)` | ファイルの SHA-256 を検証 |
| `installOnline(Config=struct(), PreferPersistent=false)` | MATLAB Online の対象ディレクトリに RDKit と任意ライブラリをインストール |
| `initPython()` | プラットフォーム検出 → `pyenv` 設定（冪等スキップあり） |
| `verify(Quiet=false)` | 環境状態の struct を返す。`Quiet=true` で INFO ログを抑制（警告は出力） |
| `installExtra(name)` | Track 1 アドオン（または `"repro"` グループ）を Embedded Python に pip インストール。Online では `installOnline` 経由 |
| `useExternal(pythonPath)` | 外部 CPython に `pyenv` を切り替える（Python ロード前に呼ぶこと） |
| `validate(Libraries=string.empty)` | ライブラリのインストール状況テーブルを返す（例外なし） |
| `recipe(name)` | インストール手順とライセンス情報をコマンドウィンドウに表示 |
| `installTrack2(name, BasePython="")` | Track 2 ライブラリ用 venv を作成し `settings.json` を更新 |
| `snapshot()` | RF02 用の環境スナップショット struct を返す（matlab/python/rdkit/toolboxes 等）|
| `lockfile(snap, filePath)` | スナップショット struct を RF02 lock JSON として保存 |
| `lockfile(filePath)` | RF02 lock JSON を読み込んで struct を返す |
| `verifyLock(lockRef)` | 現在の環境を保存済みロックと照合 → `.pass` `.details` `.warnings`（例外なし）|

---

## emk.mol（4 関数）

| 関数 | 概要 |
|---|---|
| `fromSmiles(smiles)` | SMILES 文字列 → `py.rdkit.Chem.Mol` |
| `isValid(smiles)` | `logical` を返す（`rdkitError` 以外は例外なし） |
| `hasSubstruct(mol, query)` | SMARTS / Mol で部分構造マッチ; cell 入力 → `logical(1,N)` |
| `toTable(mols, Properties=…)` | Mol の cell 配列 → table（SMILES + 選択した記述子） |

---

## emk.scaffold（2 関数）

| 関数 | 概要 |
|---|---|
| `brics(mol)` | BRICS フラグメント分解 → `string(1,N)` SMILES 配列（順序不定） |
| `rgroup(mols, coreSmiles)` | Rgroup分解 → `[table, unmatchedIdx]`（Core, R1, R2... 列） |

---

## emk.dataset（8 関数）

| 関数 | 概要 |
|---|---|
| `esol(CacheDir="", ForceDownload=false)` | ESOL 水溶性データセット → table（~1128 件、`logS` 列あり） |
| `freesolv(CacheDir="", ForceDownload=false)` | FreeSolv 溶媒和自由エネルギー → table（~643 件） |
| `lipophilicity(CacheDir="", ForceDownload=false)` | Lipophilicity（LogD, pH 7.4）データセット → table（~4200 件、`LogD` 列あり） |
| `bbbp(CacheDir="", ForceDownload=false)` | BBBP 血液脳関門透過性 → table（~2050 件、`BBB` logical列） |
| `bace(CacheDir="", ForceDownload=false)` | BACE β-セクレターゼ阻害剤分類 → table（1513 件、`Class` logical列、`Model` scaffold split列） |
| `tox21(CacheDir="", ForceDownload=false)` | Tox21 毒性 → table（~7831 件、12 エンドポイント double列） |
| `clintox(CacheDir="", ForceDownload=false)` | ClinTox 2 タスク毒性 → table（~1484 件、`FDA_APPROVED` / `CT_TOX` logical列） |
| `chemblOralDrugs(CacheDir="", ForceDownload=false)` | ChEMBL 経口承認薬 → table（~2000-4000 件、`SMILES` / `ChemblID` / `PrefName` 列）ChEMBL REST API 取得 |

---

## emk.descriptor（5 関数）

| 関数 | 概要 |
|---|---|
| `calculate(mol, descriptorNames=<all10>)` | 最大 11 種の標準記述子を計算 → struct |
| `batchCalculate(mols, descriptorNames=<all10>)` | 複数 Mol → table（無効 Mol の行は NaN） |
| `mordred(mol, descriptorNames=[])` | Mordred 2D 記述子の全種（確認した版で 1613） → struct（要 `installExtra("mordred")`） |
| `mordredBatch(mols, descriptorNames=[])` | Mordred 一括計算 → table（要 `installExtra("mordred")`） |
| `mordredNames()` | 利用可能な Mordred 記述子名の昇順リストを返す |

**標準記述子（all10）**: `MolWt`, `ExactMolWt`, `LogP`, `TPSA`, `NumHAcceptors`, `NumHDonors`,
`NumRotatableBonds`, `RingCount`, `FractionCSP3`, `HeavyAtomCount`。`MolFormula` は明示指定時のみ。

---

## emk.fingerprint（2 関数）

| 関数 | 概要 |
|---|---|
| `morgan(mol, Radius=2, NBits=2048)` | Morgan（ECFP4）フィンガープリント → `py.rdkit.DataStructs.ExplicitBitVect` |
| `toArray(fp)` | フィンガープリント → `logical(1,N)` MATLAB 配列に変換 |

---

## emk.similarity（2 関数）

| 関数 | 概要 |
|---|---|
| `rankBy(queryFp, dbFps, N=Inf, Metric="tanimoto")` | データベース FP を類似度でランキング → `.Indices` / `.Scores` / `.Metric` |
| `matrix(fps, Metric="tanimoto")` | N×N 対称ペアワイズ類似度行列 |

---

## emk.filter（4 関数）

| 関数 | 概要 |
|---|---|
| `lipinski(tbl, MaxViolations=0)` | `Violations_Ro5`（double）と `Pass_Ro5`（logical）列を table に追加 |
| `veber(tbl)` | `Violations_Veber`（double, 0-2）と `Pass_Veber`（logical）列を追加（純粋MATLAB） |
| `pains(tbl)` | `NumPainsAlerts`, `PainsAlerts`, `HasPains` 列を追加（RDKit FilterCatalog使用） |
| `reos(tbl)` | `Violations_REOS`（double, 0-6）と `Pass_REOS`（logical）列を追加（純粋MATLAB） |

Lipinski必須列: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`  
Veber必須列: `NumRotatableBonds`, `TPSA`  
PAINS必須列: `SMILES`  
REOS必須列: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`, `NumRotatableBonds`, `HeavyAtomCount`

---

## emk.cluster（1 関数）

| 関数 | 概要 |
|---|---|
| `butina(fps, Threshold=0.2, Metric="tanimoto")` | Butina球排除クラスタリング → `cell(1,C)`（各要素=1-basedインデックス `double(1,K)`） |

---

## emk.diversity（1 関数）

| 関数 | 概要 |
|---|---|
| `pick(fps, N, Metric="tanimoto", Seed=-1)` | MaxMin多様性選択 → `double(1,N)`（1-basedインデックス） |

---

## emk.conformer（2 関数）

| 関数 | 概要 |
|---|---|
| `embed(mol, Method="ETKDGv3", RandomSeed=-1)` | ETKDG 3Dコンフォーマー生成 → Mol with conformer |
| `optimize(mol, ForceField="MMFF94", MaxIter=2000)` | 力場最小化 (MMFF94/UFF) → Mol with optimized 3D coords |

---

## emk.shape（1 関数）

| 関数 | 概要 |
|---|---|
| `compare(mol1, mol2, Method="protrude")` | 3D形状類似度スコア ∈ [0,1]（protrude/tanimoto、要3Dコンフォーマー） |

---

## emk.io（3 関数）

| 関数 | 概要 |
|---|---|
| `readSdf(filePath)` | SDF ファイル → `1×N cell` の Mol 配列（失敗分子は警告でスキップ） |
| `writeSdf(mols, filePath)` | Mol cell 配列を SDF ファイルに書き出す |
| `readSmilesList(filePath)` | 1 行 1 SMILES ファイル → `1×N cell` の Mol 配列 |

---

## emk.viz（1 関数）

| 関数 | 概要 |
|---|---|
| `draw2d(mol, Title="", Width=300, Height=300)` | 2D 構造を MATLAB figure に描画 |

---

## emk.db（5 関数）

| 関数 | 概要 |
|---|---|
| `searchPubchem(query, Type="name")` | PubChem 検索 → 5 列 table（Python 不要） |
| `pubchemFetch(identifier, NameSpace="name", MaxSynonyms=10)` | PubChemPy で拡張プロパティを取得 → struct |
| `searchChembl(query, Type="name")` | ChEMBL 検索 → 8 列 table（Python 不要） |
| `searchChemblTarget(query, TargetType="SINGLE PROTEIN", MaxRows=10)` | ChEMBL ターゲット検索 → 4 列 table |
| `getChemblActivity(targetId, ActivityType="IC50", MaxRows=50, MinActivity_nM=Inf)` | ChEMBL バイオアクティビティデータ → 5 列 table |

`pubchemFetch` は `installExtra("pubchempy")` が必要。

---

## emk.repro（1 関数）

| 関数 | 概要 |
|---|---|
| `verify(metrics, criteria)` | RF03 数値検証基準との照合 → `.pass` `.details` `.report`（struct 入力必須）|

---

## emk.util（2 関数）

| 関数 | 概要 |
|---|---|
| `isOnline()` | MATLAB Online なら `true` を返す `logical` |
| `benchmarkBatch(smilesList, descriptorNames=<all10>)` | スループット計測 → タイミングフィールドを持つ struct |

---

## src/config（1 関数）

| 関数 | 概要 |
|---|---|
| `emkLoadConfig()` | 設定を読み込む（環境変数 > `settings.json` > デフォルト）→ struct |

---

## src/util（8 関数）

| 関数 | 概要 |
|---|---|
| `logInfo(msg, ...)` | `[HH:MM:SS][INFO]  メッセージ` をコンソールに出力 |
| `logWarn(msg, ...)` | `[HH:MM:SS][WARN]  メッセージ` をコンソールに出力 |
| `logError(msg, ...)` | `[HH:MM:SS][ERROR]  メッセージ` をコンソールに出力 |
| `logDebug(msg, ...)` | `EMK_LOG_VERBOSE=1` のときのみ出力 |
| `logProgress(i, n, label)` | ループの進捗バーを表示 |
| `logSection(scriptId, label, layer)` | チュートリアルスクリプトのセクションバナーを表示 |
| `makeRunDir(Prefix="", BaseDir="result/runs")` | タイムスタンプ付き実行ディレクトリを作成（`mkdir` 直書き禁止） |
| `resolveProjectRoot()` | 3 段階フォールバックでプロジェクトルートを特定し `cd` する |

セットアップ検証の既定対象は 8 ライブラリです。scipy と gemmi は個別に導入できます。

---

## 内部関数（公開 API ではない）

公開 API ではなく、互換性は保証しません。直接呼ぶ必要はありません。

| 関数 | 概要 |
|---|---|
| `emk.util.rdkitModule()` | RDKit サブモジュールの参照を、セッション内で 1 度だけ取得してキャッシュし struct で返す |
| `emk.setup.expandUseCases(cfg)` | `cfg.useCase.*` のグループ指定を `cfg.optionalLibraries.*` に展開する（`install` / `installOnline` が自動で呼ぶ） |
