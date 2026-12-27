# クイックスタートガイド — EasyMolKit

> 英語版 → [../quickstart.md](../quickstart.md)

---

## 前提条件

| 項目 | Desktop | MATLAB Online |
|---|---|---|
| MATLAB | R2026b のみ | R2026b のみ |
| OS | Windows（macOS と Linux のデスクトップは非対応。MATLAB Online を使ってください） | — |
| ネットワーク | 初回のセットアップとデータの取得に必要 | 必要 |
| Python | 不要（自動配備） | システム Python が使用される |
| Toolbox | セットアップには不要。多くの再現は Statistics and Machine Learning を使う | 同じ |

R2025b 以前を使う場合は、公開タグ `v1.4.4`（保守しない）を使ってください。

---

## 初回セットアップ

### MATLAB Desktop

> **Windows の Smart App Control（SAC）がオンの PC では、そのままでは Desktop で RDKit を使えません。**
> RDKit に含まれる署名のない DLL を Windows がブロックするためです。SAC には、フォルダーやアプリ単位の除外がありません。
> オンかどうかは「Windows セキュリティ」→「アプリとブラウザー コントロール」→「スマート アプリ コントロール」で確認できます。
>
> 選び方は 2 つです。
> - **MATLAB Online を使う**: PC の設定は変えません。
> - **SAC をオフにして Desktop を使う**: SAC は PC 全体を保護する機能なので、オフにするかどうかはご自身で判断してください。会社や学校の PC では、組織の規定に従ってください。オフにしたら MATLAB を再起動し、下のセットアップを実行します。
>
> 最近の Windows の更新では、オフにした SAC を再インストールなしでオンに戻せます（条件があります。[Microsoft の FAQ](https://support.microsoft.com/ja-jp/windows/security/threat-malware-protection/smart-app-control-frequently-asked-questions)）。オンに戻すと、RDKit は再びブロックされます。

```matlab
% 1. リポジトリをクローン
%    git clone https://github.com/ynoda714/EasyMolKit-matlab.git

% 2. MATLAB で EasyMolKit フォルダを開く

% 3. セットアップを実行（1 回のみ — Python + RDKit を自動配備）
addpath(genpath("src"));
emk.setup.install();
```

> `emk.setup.install()` は以下を自動実行します:
> 1. プラットフォーム検出（Windows Desktop / MATLAB Online）
> 2. Embedded Python 3.14 をダウンロード（SHA-256 検証）して `python_env/` に展開
> 3. 固定した pip の wheel から pip を導入し、公式 `rdkit` をインストール（版は `config/compat.json` で固定）
> 4. `pyenv`（OutOfProcess モード）を設定
> 5. RDKit のインポートを検証
>
> 旧版（Python 3.10）で導入した環境が残っている場合、`install()` は止まり、古い `python_env/` フォルダを削除して再実行するよう案内します。

### MATLAB Online

[Open in MATLAB Online](https://matlab.mathworks.com/open/github/v1?repo=ynoda714/EasyMolKit-matlab) を開くとこのリポジトリのコピーが用意されるので、そのフォルダーで次を実行します。

```matlab
addpath(genpath("src"));
emk.setup.installOnline();
```

> MATLAB Online では、SHA-256 検証済みの pip wheel を PyPI から取得し、公式 `rdkit` を
> `pip install --target` でホームフォルダ内に導入します（数秒）。
> ホームはセッション終了時に消えるため、セッションの最初に `emk.setup.ensure()` を実行してください。

### 設定ファイル（任意）

なくても既定値で動きます。プロキシなどを変えるときだけ、例をコピーして編集します。

```powershell
copy config\settings.example.json config\settings.json
```

---

## 基本的な使い方

### Step 1. セクション実行で体験する

```matlab
addpath(genpath("src"));
main_emk
```

> ⚠️ **Run Section（Ctrl+Enter）** を使用してください。
> "Run"（F5）は全セクションを一括評価します。

### Step 2. API を直接呼び出す

セットアップ後、`src` をパスに入れた状態で、リポジトリのフォルダーで次を実行します。

```matlab
mol  = emk.mol.fromSmiles("CCO");
mw   = emk.descriptor.calculate(mol, "MolWt").MolWt;
logP = emk.descriptor.calculate(mol, "LogP").LogP;

mol2  = emk.mol.fromSmiles("CCCO");
fp    = emk.fingerprint.morgan(mol);
fp2   = emk.fingerprint.morgan(mol2);
score = double(py.rdkit.DataStructs.TanimotoSimilarity(fp, fp2));

sdfFile = fullfile(tempdir, "two_alcohols.sdf");
emk.io.writeSdf({mol, mol2}, sdfFile);
mols = emk.io.readSdf(sdfFile);
```

---

## 再現を実行する

1 本目は、上のセットアップと Statistics and Machine Learning Toolbox だけで動きます。2 本目には、`repro` グループの Python ライブラリ（約 1.9 GB）が必要です。

```matlab
run("repro/rp00_esol/rp00_esol_pilot.m")

emk.setup.installExtra("repro")
run("repro/rp02_bbbp/rp02_bbbp.m")
```

出力は `result/runs/` の下の、時刻の付いたフォルダーに保存されます。再現の一覧は [repro.ja.md](repro.ja.md) を参照してください。

---

## 企業 PC・制限付きネットワーク環境

企業 PC では、IT セキュリティポリシーによってローカル Python の配備がブロックされる場合があります。

| 問題 | 症状 | 対処法 |
|---|---|---|
| プロキシサーバー | `pip install` タイムアウト / SSL エラー | `main_emk.m` Section 0a で `cfg.python.proxy = "http://proxy.example.com:8080"` を設定 |
| Windows の Smart App Control（SAC） | RDKit に含まれる署名のない DLL がブロックされ、導入の確認に失敗する | 上の「MATLAB Desktop」の注意を参照 |
| IT ポリシー（実行ファイルダウンロード禁止） | セットアップのダウンロード手順で失敗 | **MATLAB Online** を使用 |
| ウイルス対策ソフトによる隔離 | 展開後に Python バイナリが消える | `python_env/` を除外対象に追加、または MATLAB Online を使用 |

---

## FAQ

**Q: `emk.setup.install()` が失敗する**
A: ネットワーク接続を確認してください。プロキシ環境の場合は `config/settings.json` の `python.proxy` を設定してください。フォルダーのパスが非常に長い（260 文字超）場合も失敗することがあります。

**Q: パスが認識されない**
A: `addpath(genpath("src"))` を実行してください。`main_emk.m` の Section 0a で自動実行されます。

**Q: `pyenv` からエラーが出る**
A: `pyenv` で別の Python がすでに設定されている場合は、MATLAB を再起動して `emk.setup.initPython()` を実行してください。
`pyenv` の Version は MATLAB セッション中に 1 度しか設定できません。

**Q: MATLAB Online で RDKit が使えない**
A: `emk.setup.ensure()`（または `emk.setup.installOnline()`）を実行してください。公式 `rdkit` を `pip install --target` で導入し、そのフォルダを Python の検索パスに追加します。

---

## Track 2: 外部 CPython 環境

GPL / LGPL ライセンスや技術的制約により、Open Babel・MDAnalysis・PyMOL は Embedded Python に
バンドルできません。**別途 CPython 3.10+ 環境**にインストールし、`emk.setup.useExternal()` で接続します。

> ⚠️ **重要な制約**: `emk.setup.useExternal()` は Python がロードされる **前**に呼び出してください。
> 一度ロードされると同一セッション内で変更できません（MATLAB `pyenv` の制限）。
> Track 2 使用時はスクリプト先頭の `addpath` 直後に呼び出してください。

### Step 1: 外部 Python 環境のセットアップ

ライブラリごとに独立した環境を推奨します。

**MDAnalysis（MD トラジェクトリ解析）**
```powershell
python -m venv C:\envs\mdenv
C:\envs\mdenv\Scripts\pip install MDAnalysis
```

**Open Babel（化学ファイル形式変換 & 3D 座標生成）**
```
1. https://github.com/openbabel/openbabel/releases から Windows インストーラー（Python バインディング付き）をダウンロード
2. CPython 3.10+ 環境にインストール（python_env/ には使用不可）
3. 以下の Step 2 で useExternal() を呼び出す
```

**PyMOL OSS（3D 可視化）**
```powershell
python -m venv C:\envs\pymolenv
C:\envs\pymolenv\Scripts\pip install pymol-open-source
```

### Step 2: MATLAB セッション開始時に接続

```matlab
addpath(genpath("src"));

% Python がロードされる前に useExternal() を呼び出す
emk.setup.useExternal("C:\envs\mdenv\python.exe")

% 以降は通常どおり emk.* 関数を使用
mol = emk.mol.fromSmiles("CCO");
```

> 毎回呼び出すのを省略するには `config/settings.json` に設定してください:
> ```json
> { "python": { "external_path": "C:\\envs\\mdenv\\python.exe" } }
> ```

### Step 3: 接続確認

```matlab
T = emk.setup.validate()
emk.setup.recipe("mdanalysis")   % ライブラリごとの詳細手順
```

### Track 2 利用可能ライブラリ

| ライブラリ | 用途 | ライセンス |
|---|---|---|
| **openbabel** | 化学ファイル変換（110 以上の形式）& 3D 座標生成 | GPLv2 |
| **mdanalysis** | MD トラジェクトリ解析（GROMACS / AMBER / NAMD 等） | LGPLv3+ |
| **pymol** | 3D 分子可視化（PyMOL Open-Source） | Python-2.0/BSD |

> ⚠️ Open Babel（GPLv2）と MDAnalysis（LGPLv3+）はコピーレフトのライブラリです。これらを利用するスクリプトは
> それぞれのライセンス条件に従う場合があります。商用利用前に [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を確認してください。
