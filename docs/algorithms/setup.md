# Algorithm Guide — emk.setup

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 2.1 `install()`

**設計意図**: ユーザーが Python の知識なしに RDKit 環境を構築できるようにする。

**アルゴリズム概要**:
1. Online ガード（Desktop 専用。Online では `notDesktop`）
2. 計画（`decideInstallPlan`。版と対応可否は `config/compat.json` が正。非対応は `unsupported`）
3. パス長チェック（MAX_PATH 対策。200 文字超で警告、240 文字超で `pathTooLong`）
4. 既存 `python_env/` の判定（`readDesktopState` はファイル名だけを読み、`decideDesktopAction` が `install` / `installRdkit` / `skip` / `legacy` を返す。`legacy`（旧 3.10 など）は自動削除せず `legacyPythonEnv` で停止）
5. Embedded Python zip を `compat.embeddable.url` からダウンロードし SHA-256 を照合 → `python_env/` に展開
6. `python314._pth` 編集（`enableImportSiteText`。`#import site` → `import site`。Embedded Python はデフォルトで site-packages が無効なため必須）
7. pip の wheel（`compat.pipWheel`、SHA-256 検証）を `Lib/site-packages` に展開して pip を導入
8. `pip install rdkit==<version>`（`buildDesktopCommands` が組み立てる。proxy 設定対応）
9. `emk.setup.initPython()` で pyenv を設定
10. `emk.setup.verify()` で最終確認。失敗時は Smart App Control の案内（`formatSacGuidance`）を警告表示
11. オプションライブラリ（`cfg.optionalLibraries`）

**引用文献**:
- [Python Embeddable Package](https://docs.python.org/3/using/windows.html#the-embeddable-package) — python.org 公式ドキュメント

---

## 2.2 `installOnline(Config=struct())`

**設計意図**: MATLAB Online ユーザーが Python の知識なしに毎セッション安全に RDKit を利用できるようにする。
Online セッションは揮発性があるため、毎回呼び出しが想定される。すでに正しいバージョンがインストール済みの場合は pip 処理をスキップして高速に完了する。
`Config` パラメータを受け取ることで、`main_emk.m` から一貫した設定を渡し、オプションライブラリも一括インストールできる。

**アルゴリズム概要**:
1. Online ガード（Desktop 専用チェック。`emk.util.isOnline()` が false → 即 error）
2. Config 解決（`options.Config` が空なら `emkLoadConfig()` を呼ぶ。空でなければそのまま使用）
3. 計画（`decideInstallPlan`。導入先は既定でホーム配下、`PreferPersistent` で MATLAB Drive 優先。版は `config/compat.json`）
4. 導入済みチェック（固定版の RDKit が導入先にあれば Step 5-6 をスキップ）
5. pip の wheel を PyPI から取得し SHA-256 を照合（`compat.pipWheel`）
6. `PYTHONPATH=<wheel> python3 -m pip install --target <導入先> rdkit==<version>`（`buildOnlineCommands` が組み立てる。`unset LD_LIBRARY_PATH;` が必須。proxy 設定対応）
7. `emk.setup.initPython()` で pyenv を設定（`py.sys.path` アクセスの前に必須）
8. `py.sys.path().insert(int32(0), 導入先)` でパスを挿入（MATLAB の pyenv は `--target` の導入先を自動認識しないため必須）
9. `emk.setup.verify()` で最終確認
10. オプションライブラリ — `cfg.optionalLibraries.<name>=true` のエントリを同じ導入先に `pip install --target` で導入。

**py.sys.path 挿入が必須な根拠**:
MATLAB Online の `pyenv` は `--target` の導入先を検索パスに含めない。明示的な挿入なしには `import rdkit` が失敗する。
パス追加後に `py.rdkit.*` の直接参照が解決できない場合があるため、`emk` の内部は `py.importlib.import_module("rdkit.Chem")` を使う。

**導入済みチェックの根拠**:
ホームはセッション終了で消えるため毎セッション呼ばれる想定だが、同一セッションでの再実行では pip を動かさず数秒を削減する。
既定の導入先をホームにするのは、MATLAB Drive に置くと残る代わりに再同期に時間がかかる（約 160 MB で約 2 分）ため。

**引用文献**:
- [pip install --target](https://pip.pypa.io/en/stable/cli/pip_install/#cmdoption-t) — pip 公式ドキュメント

---

## 2.3 `verify()`

**設計意図**: Python 環境と RDKit の可用性をユーザーに可視化する。
非スロー設計（エラーを投げず struct を返す）とすることで、`install()` の末尾や
診断スクリプトから安全に呼び出せる。

**アルゴリズム概要**:
1. `pyenv()` で現在の Status を確認
2. Status が `NotLoaded` なら `emk.setup.initPython()` を試みる
3. Python が起動したら `result.python = true` に設定
4. `py.importlib.import_module("rdkit.Chem")` で RDKit の import を試みる
   - 成功: `result.rdkit = true`
   - 失敗（ImportError 等）: catch して `logWarn` を出力し `result.rdkit = false` を維持

**非スロー設計の根拠**:
`install()` の最後の確認として呼ばれるため、verify() が例外を投げると
インストール成功後でも install() が失敗扱いになってしまう。
また、診断用途（スタンドアロン呼び出し）では呼び出し元が結果を元に判断できる方が柔軟性が高い。

---

## 2.4 `initPython()`

**設計意図**: `pyenv` の設定をプラットフォームに応じて自動化し、呼び出し元がプラットフォーム差異を意識しなくて済むようにする。

**アルゴリズム概要**:
1. `pyenv().Status` で二重呼び出しガード（最初に実行。Status ≠ "NotLoaded" → 冪等スキップ）
2. `emkLoadConfig()` で設定をロード
3. **Track 2 検出**: `cfg.python.external_path` が非空かつ非空白 → `emk.setup.useExternal(extPath)` を呼び出してリターン
   - `EMK_PYTHON_EXTERNAL_PATH` 環境変数（または `settings.json` の `python.external_path`）で有効化
   - 相対パスの場合はプロジェクトルートを基準に絶対パスへ変換
4. **Track 1**（Embedded Python）: `python_env/python.exe` の存在確認 → 不在なら `notInstalled`
5. MATLAB Online: ファイル確認をスキップし、システム Python で `pyenv` を設定
6. `pyenv(Version=pyPath, ExecutionMode=execMode)` でセッションを初期化

**二重呼び出し防御の根拠**:
MATLAB の `pyenv` はセッション中に一度しか `Version`/`ExecutionMode` を変更できない（Python が "Loaded" 状態になると設定変更不可）。`install()` の末尾や `main_emk.m` の Section 0a から繰り返し呼ばれる可能性があるため、冪等性を保証するガードが必要。

**実装上の制約（ガード優先の根拠）**:
ガードは関数の**最初**に置く必要がある。理由: Python が `Loaded` 状態でも `python_env/python.exe` が存在しない
デスクトップ環境（例: 別 PC で再実行、`install()` 後に `python_env/` を削除した場合）では
ファイルチェックが先に来ると `notInstalled` が誤発生する。冪等性を保証するにはガード最優先が必須。

---

## 2.5 `installExtra(name)`

**設計意図**: Track 1 オプションライブラリ（PubChemPy / mordred / Biopython / torch 系）を Embedded Python に追加インストールし、ユーザーが pip を意識せずに使えるようにする。

**アルゴリズム概要**:
1. `resolveLibInfo_()` でライブラリ名 → pip パッケージ名・import 名を解決（不明なら `unknownLibrary` エラー）
2. MATLAB Online なら `installOnline`（`pip --target`）に処理を渡して終了
3. `mfilename("fullpath")` から 4 階層上のプロジェクトルートを計算し `python_env/python.exe` を特定
4. `cfg.extraLibraries.<name>` からバージョンを取得。未定義ならバージョン未固定でインストール
5. `python.exe -m pip install <spec> --no-warn-script-location` を実行
   - `torch_geometric` は特殊フロー（下記 §2.5.1 参照）でこのステップを置き換える
6. `python.exe -c "import <importName>"` でインポート検証

**ライブラリ名マッピング**:

| 名前 (name) | pip パッケージ | import 名 | ライセンス |
|---|---|---|---|
| `pubchempy` | `pubchempy` | `pubchempy` | MIT |
| `mordred` | `mordredcommunity` | `mordred` | BSD-3 |
| `biopython` | `biopython` | `Bio` | Biopython License |
| `torch` | `torch` | `torch` | BSD-3 |
| `torch_geometric` | `torch_geometric` | `torch_geometric` | MIT |
| `transformers` | `transformers` | `transformers` | Apache-2.0 |
| `datasets` | `datasets` | `datasets` | Apache-2.0 |
| `scipy` | `scipy` | `scipy` | BSD-3 |
| `pandas` | `pandas` | `pandas` | BSD-3 |
| `scikit_learn` | `scikit-learn` | `sklearn` | BSD-3 |
| `shap` | `shap` | `shap` | MIT |
| `onnx` | `onnx` | `onnx` | Apache-2.0 |
| `onnxscript` | `onnxscript` | `onnxscript` | MIT |
| `gemmi` | `gemmi` | `gemmi` | MPL-2.0 |

グループ名 `repro` は、再現（`repro/`）に要るライブラリをまとめて順に導入する。

### §2.5.1 `torch_geometric` の導入

`torch_geometric` は通常の `pip install` で導入する。`repro/rp03_gnn` が使う `GCNConv`・`global_mean_pool` には、拡張パッケージ（`torch_scatter` など）は要らない。

1. `torch` が入っていなければエラー（`installExtra("torch")` を先に実行）
2. `python.exe -m pip install torch_geometric --no-warn-script-location`
3. `import torch_geometric` でインポート検証

**版の固定**: `config/settings.example.json` の `extraLibraries.torch` を `"2.15.0"` にする。torch 2.16.0 では PyG 2.8.1 が import できない（`torch.jit.script` が無い）。

**引用文献**:
- [PyTorch Geometric Installation Guide](https://pytorch-geometric.readthedocs.io/en/latest/install/installation.html)

---

## 2.6 `useExternal(pythonPath)`

**設計意図**: Track 2 ライブラリ（Open Babel, MDAnalysis, PyMOL-OSS 等）のために外部 CPython 環境に `pyenv` を切り替え、EasyMolKit の統一 API でアクセスできるようにする。

**アルゴリズム概要**:
1. 入力検証（string/char 型チェック・空文字ガード）
2. `pyenv().Status` が `NotLoaded` でなければ冪等警告のみで返す（pyenv 制約: 一度 Loaded になると変更不可）
3. `isfile(pythonPath)` で実行ファイルの存在確認
4. `pyenv(Version=pythonPath, ExecutionMode=cfg.python.execution_mode)` で外部 Python を設定

**冪等ガードの根拠**: `pyenv(Version=...)` はセッション中に一度しか有効でないため、すでに Loaded な場合に再実行してもエラーになるだけ。警告のみで処理を続行する方がユーザー体験が良い。

---

## 2.7 `installTrack2(name)`

**設計意図**: Track 2 ライブラリ（MDAnalysis / PyMOL-OSS）を 1 コマンドで導入できるようにする。
`python -m venv` + `pip install` の手動作業をラッパーが担い、`settings.json` に接続先を永続化することで
次回セッションから `initPython()` が自動検出する。

**アルゴリズム概要**:
1. ライブラリ名バリデーション（`unknownLibrary` を最初に発火させ精度の高いエラーを返す）
2. Desktop-only ガード（`emk.util.isOnline()` が true → `notDesktop`）
3. Base Python 解決 — `BasePython` 引数 > `py -3` ランチャー > `python` in PATH の順で検索
4. venv ディレクトリ決定: `<projectRoot>/python_env_t2/<name>/`（`mfilename` ベース）
5. ライセンス警告をログに出力（`logWarn`）
6. venv 作成（冪等: `Scripts/python.exe` が既存なら SKIP）: `basePy -m venv venvDir`
7. pip install（venv の pip を使用）
8. import 検証（`venvPy -c "import <name>"`）
9. `config/settings.json` に `python.external_path = venvPy` を書込（存在しなければ新規作成）
10. `emk.setup.useExternal(venvPy)` で接続

**次回セッションの自動検出フロー** (`initPython()` の拡張):
- `cfg.python.external_path` が非空の場合 → `useExternal(extPath)` を呼び出してリターン
- Track 1（Embedded Python）は `external_path` が空の場合にのみ使用される

**venv 冪等化の根拠**: `installTrack2()` は繰り返し呼び出されても安全でなければならない。
`Scripts/python.exe` が存在する場合は venv 作成をスキップし pip install のみ実行する。
これによりバージョン更新（`pip install --upgrade <pkg>`）にも対応できる。

**GPL 汚染回避の根拠**: EasyMolKit のソースコードには GPL コードを一切含まない。
Track 2 ライブラリはユーザーの外部 venv にインストールされるため、EasyMolKit MIT ライセンスへの汚染は生じない。
ただし `logWarn` でユーザーに GPL / LGPL などのライセンスを通知し、利用判断を促す。

**引用文献**:
- [Python venv](https://docs.python.org/3/library/venv.html) — python.org 公式ドキュメント
- [MDAnalysis Installation](https://userguide.mdanalysis.org/stable/installation.html) — MDAnalysis 公式
- [PyMOL Open-Source](https://github.com/schrodinger/pymol-open-source) — Schrodinger GitHub

---

## 2.8 `validate(Libraries=[])`

**設計意図**: 現在の Python 環境に必要なライブラリが揃っているかを一覧形式で診断し、Track 1 / Track 2 の区分と共に提示する。非スロー設計により `install()` の後処理や診断スクリプトから安全に呼べる。

**アルゴリズム概要**:
1. `Libraries` が指定されない場合、既知の全ライブラリリスト（rdkit / pubchempy / mordred / biopython / scipy / openbabel / mdanalysis / pymol）を使用
2. `resolvePythonExe_()` で現在の Python 実行ファイルを取得（非スロー; initPython 試行 → embedded fallback → "" の順）
3. 各ライブラリについて `python -m pip show <pip-show-name>` を実行し、Version フィールドをパース
4. `table(Library, Installed, Version, Track)` を返す

**pip show 名マッピング**:

| name | pip show 名 | Track |
|---|---|---|
| `rdkit` | `rdkit` | 1 |
| `pubchempy` | `pubchempy` | 1 |
| `mordred` | `mordredcommunity` | 1 |
| `biopython` | `biopython` | 1 |
| `scipy` | `scipy` | 1 |
| `openbabel` | `openbabel` | 2 |
| `mdanalysis` | `MDAnalysis` | 2 |
| `pymol` | `pymol` | 2 |

**非スロー設計の根拠**: Python が未設定の場合でも `Installed=false` の行を返すだけで済み、診断ツールとしての利用に支障がない。

---

## 2.9 `recipe(name)`

**設計意図**: Track 2 ライブラリの手動インストール手順（コマンド・ライセンス・注意事項）を MATLAB コマンドウィンドウに表示し、ドキュメントを開かなくても作業を進められるようにする。Track 1 ライブラリは `installExtra()` の呼び出し方を案内する。

**アルゴリズム概要**:
1. `name` を switch-case で照合し、Track 1 / Track 2 用のレシピ情報を選択
2. `printTrack1_()` または `printTrack2_()` で `logInfo()` を使い整形表示
3. 不明な名前は `unknownLibrary` エラー

**ライセンス表示ポリシー**: Track 2 のコピーレフトのライブラリ（openbabel: GPLv2 / mdanalysis: LGPLv3+）については、EasyMolKit 本体（MIT）とは独立している旨を明示的に Notes に含める。
