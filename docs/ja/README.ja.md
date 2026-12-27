# EasyMolKit

🇬🇧 [English](../../README.md)

**公開されたケモインフォマティクス研究を、MATLAB で再現する**

> リポジトリをクローンしてセットアップコマンドを 1 本実行するだけで、RDKit が MATLAB 上で使えるようになります。再現実験は、Python を書かずに MATLAB のスクリプトから実行できます

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=ynoda714/EasyMolKit-matlab)

> *[MATLAB Home License](https://www.mathworks.com/products/matlab-home.html) を使った個人の余暇プロジェクトです。学習・趣味の目的で公開しており、MathWorks や商業組織とは無関係です。*

## 何の集まりか

EasyMolKit は、公開されているケモインフォマティクスの論文を、公開データで組み直した**再現集**です。`repro/` に RP00〜RP11 の 12 本を収録しています。

- **完全な再現ではありません。** 元のデータやコードがすべては手に入らないので、同じ系統の手法を公開データで組み直しています。
- **Python を書く必要はありません。** どの再現も MATLAB のスクリプトから始め、必要なところで内部から Python（RDKit など）を呼びます。化学系の研究者が、Python だけでなく MATLAB との組み合わせも含めて「自分にもできそう」と判断できることを目指しています。
- **結果は R2026b で実測しています**（Windows Desktop は 2026-12-25、MATLAB Online は 2026-12-26）。
- 再現を支える道具として `src/+emk`（17 モジュール 74 関数）があります。27 本の教材は付録の位置づけです。

想定する読者は、MATLAB を主な研究環境にしている化学・薬学・医学分野の研究者と、ケモインフォマティクスを学ぶ学生、Python の環境構築に時間をかけたくない MATLAB ユーザーです。

## 再現の一覧

| ID | 論文 | 内容 | 試しやすさ | 論文との比較 | Toolbox |
|---|---|---|---|---|---|
| [RP00](../../repro/rp00_esol/) | Delaney (2004) | 水溶性の回帰（ESOL） | E1 手軽 | C2 ベースライン | Statistics and ML |
| [RP01](../../repro/rp01_esol/) | Delaney (2004) 拡張 | 水溶性の回帰（記述子を追加） | E1 手軽 | C2 ベースライン | Statistics and ML |
| [RP02](../../repro/rp02_bbbp/) | Wu et al. (2018) MoleculeNet | 血液脳関門透過性の分類（BBBP） | E2 準備が必要 | C1 同じ分割 | Statistics and ML |
| [RP03](../../repro/rp03_gnn/) | Yang et al. (2019) | BBBP をグラフニューラルネット（GCN）で分類 | E3 重い | C2 ベースライン | Deep Learning（MATLAB 版） |
| [RP04](../../repro/rp04_chemberta/) | Chithrananda et al. (2020) | BBBP を ChemBERTa の埋め込みで分類 | E3 重い | C2 ベースライン | Statistics and ML、Deep Learning（MATLAB の経路） |
| [RP05](../../repro/rp05_shap/) | Rodriguez-Perez & Bajorath (2020) | 予測の説明（SHAP） | E2 準備が必要 | C3 論文に数値なし | Statistics and ML |
| [RP06](../../repro/rp06_freesolv/) | Mobley & Guthrie (2014) | 水和自由エネルギーの回帰（FreeSolv） | E1 手軽 | C2 ベースライン | Statistics and ML |
| [RP07](../../repro/rp07_lipophilicity/) | Wu et al. (2018) MoleculeNet | LogD の回帰（Lipophilicity） | E2 準備が必要 | C2 ベースライン | Statistics and ML |
| [RP08](../../repro/rp08_bace/) | Wu et al. (2018) MoleculeNet | BACE 阻害の分類 | E3 重い | C1 同じ分割 | Statistics and ML |
| [RP09](../../repro/rp09_qed/) | Bickerton et al. (2012) | 薬らしさ QED の検証 | E1 手軽 | C3 論文に数値なし | — |
| [RP10](../../repro/rp10_lipinski/) | Lipinski et al. (2001) | Rule of Five フィルターの検証 | E1 手軽 | C3 論文に数値なし | — |
| [RP11](../../repro/rp11_clintox/) | Wu et al. (2018) MoleculeNet | ClinTox（2 タスク）の分類 | E1 手軽 | C2 ベースライン | Statistics and ML |

各再現には 2 つの格付けを付けています。読み手がすることと、何を比べたかを表すもので、MATLAB と Python のどちらが優れているかは表しません。

| 格付け | 意味 |
|---|---|
| **E1 手軽** | RDKit のみ（`emk.setup.install`）。主スクリプトは 1 分以内 |
| **E2 準備が必要** | scikit-learn や shap などの小さな追加、または実行が 10 分以内 |
| **E3 重い** | PyTorch、PyTorch Geometric、transformers の追加、または実行が 10 分超 |
| **C1 同じ分割** | 論文と同じ split 方式で数値を並べる |
| **C2 ベースライン** | 同じ系統の手法を公開データで実行する。論文の数値は条件が違う |
| **C3 論文に数値なし** | 比べる数値がない |

「Toolbox」の列はスクリプトから読み取ったもので、Toolbox がない状態での実行は試していません。数値（Desktop と MATLAB Online の両方）、実行時間、論文の値との並べ方、各再現で Python が動く部分は [docs/ja/repro.ja.md](repro.ja.md) にあります。RP09 と RP10 はリポジトリに同梱した ChEMBL のスナップショットを読みます。ほかの再現は、初回にデータをダウンロードします。

## 動作要件

| 項目 | Desktop | MATLAB Online |
|---|---|---|
| MATLAB | R2026b のみ | R2026b のみ |
| Python | 自動配備（Embedded Python） | システム Python が使用される |
| RDKit | 自動配備 | `emk.setup.installOnline()` でインストール |
| OS | Windows（macOS と Linux のデスクトップは非対応） | — |
| MATLAB Toolbox | セットアップには不要。再現の一覧を参照 | 同じ |

多くの再現は Statistics and Machine Learning Toolbox を使います。RP03 と RP04 の MATLAB の経路は Deep Learning Toolbox を使い、`rp04_chemberta_f1a.m` はサポートパッケージ「Deep Learning Toolbox Converter for ONNX Model Format」も必要です。

R2025b 以前を使う場合は、公開タグ `v1.4.4`（保守しない）を使ってください。

## 使い始める

### MATLAB Online

1. このページの上にある **Open in MATLAB Online** を押します。このリポジトリのコピーが開きます。
2. `main_emk.m` を開き、Section 0a と 0b を **Ctrl+Enter** で実行します。Section 0b が RDKit を導入します。
3. 再現を 1 本実行します（下の手順 3）。

導入したライブラリはセッションが終わると消えるので、セッションごとに Section 0a と 0b を実行してください。

### Windows Desktop

```matlab
% 1. リポジトリをクローン
%    git clone https://github.com/ynoda714/EasyMolKit-matlab.git
%    cd EasyMolKit-matlab

% 2. main_emk.m を MATLAB で開き、Section 0a と 0b を Ctrl+Enter で実行
%    Section 0b が Python + RDKit を自動配備します（初回のみ; 約 2〜5 分）

% 3. 再現を 1 本実行（追加の Python ライブラリは不要です）
run("repro/rp00_esol/rp00_esol_pilot.m")

% 4. E2・E3 の再現に必要なライブラリは、まとめて導入できます（約 1.9 GB）
emk.setup.installExtra("repro")
```

> ⚠️ `main_emk.m` では **Ctrl+Enter（セクション実行）** を使用してください — **F5（ファイル全体実行）** は初回セットアップ時に失敗します。

企業 PC では、プロキシ、Windows の Smart App Control、IT ポリシーが Desktop のセットアップを妨げることがあります。MATLAB Online ならローカルの Python は要りません。[docs/ja/quickstart.ja.md](quickstart.ja.md) の「企業 PC・制限付きネットワーク環境」を参照してください。再現を MATLAB Online で実行するときの注意は [docs/ja/repro.ja.md](repro.ja.md) にあります。

## 道具（`src`）

`src/+emk` は、再現を支える道具として、RDKit の機能を通常の MATLAB 関数として提供します。結果は `table` / `struct` / `double` で返ります。

| モジュール | 主な関数 | 説明 |
|---|---|---|
| `emk.db` | `pubchemFetch()`, `searchChembl()` | PubChem と ChEMBL の利用 |
| `emk.util` | `isOnline()`, `benchmarkBatch()` | 実行環境の判定と時間の計測 |
| `emk.setup` | `install()`, `verify()`, `snapshot()`, `verifyLock()` | Python 環境配備・初期化・バージョンの固定 |
| `emk.mol` | `fromSmiles()`, `isValid()`, `hasSubstruct()` | 分子オブジェクトの作成 & 変換 |
| `emk.descriptor` | `calculate()`, `batchCalculate()`, `mordred()` | 分子記述子の計算 |
| `emk.fingerprint` | `morgan()`, `toArray()` | フィンガープリント生成 |
| `emk.similarity` | `rankBy()`, `matrix()` | 分子類似度計算 |
| `emk.scaffold` | `brics()`, `rgroup()` | Scaffold 分析・フラグメント分解 |
| `emk.dataset` | `esol()`, `freesolv()`, `bbbp()`, `tox21()`, `clintox()` | ベンチマークデータセット（ローカルキャッシュ付き） |
| `emk.filter` | `lipinski()`, `veber()`, `pains()`, `reos()` | 創薬化学フィルター |
| `emk.cluster` | `butina()` | Butina 球面排除クラスタリング |
| `emk.diversity` | `pick()` | MaxMin 多様性サブセット選択 |
| `emk.conformer` | `embed()`, `optimize()` | 3D コンフォーマー生成・力場最適化 |
| `emk.shape` | `compare()` | 3D 形状類似度比較 |
| `emk.repro` | `verify()` | 再現の成功条件の検証 |
| `emk.io` | `readSdf()`, `writeSdf()`, `readSmilesList()` | SDF / SMILES ファイル入出力 |
| `emk.viz` | `draw2d()` | 2D 構造描画（※） |

> **※ 描画に関する注意**: `emk.viz.draw2d()` は RDKit（Python）で PNG を生成し MATLAB に転送します。
> 描画には **1 分子あたり 0.5〜2 秒**かかります。MATLAB Online では
> プロセス間通信のオーバーヘッドがさらに加わります（構造上の制約であり改善不可）。

全 API の詳細は [docs/ja/function_reference.ja.md](function_reference.ja.md) を参照してください。

## 教材（付録）

`examples/` に、日英 27 本の教材があります。API を 1 つずつ学ぶものから、QSAR・クラスタリング・研究レベルの応用まで、段階的に並んでいます。再現集の本体ではなく、道具の使い方を学ぶための付録です。

*Foundation と Stories の教材は、追加の Toolbox なしで実行できます。Analytics と Research には Toolbox が必要な教材があり、[docs/ja/tutorials.ja.md](tutorials.ja.md) に 1 本ずつ記載しています。*

教材の一覧とプラットフォーム対応は [docs/ja/tutorials.ja.md](tutorials.ja.md) を参照してください。

## 追加ライブラリ

任意のライブラリ（PyTorch、scikit-learn、mordred など）は `emk.setup.installExtra()` で追加します。Open Babel、MDAnalysis、PyMOL は、コピーレフトか、別の CPython 環境が必要です。[docs/ja/quickstart.ja.md](quickstart.ja.md) の「Track 2」を参照してください。

## ディレクトリ構成

```
EasyMolKit/
├─ repro/                     # 再現集（RP00〜RP11。詳細は docs/ja/repro.ja.md）
├─ src/+emk/                  # 道具（17 モジュール、74 関数）
├─ examples/                  # 教材（日英、付録）
├─ main_emk.m                 # RDKit セットアップ & 基本操作（セクション実行）
├─ main_setup_extra.m         # 上級者向け: Track 2 ライブラリとインストール手順の確認
├─ config/                    # 設定テンプレート
├─ tests/                     # matlab.unittest のテスト
├─ data/                      # サンプルデータと ChEMBL のスナップショット
└─ docs/                      # ドキュメント
```

## ライセンス

EasyMolKit: [MIT License](../../LICENSE)

`data/` の ChEMBL 由来の CSV は、MIT ではなく CC BY-SA 3.0 です（[THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照）。

### サードパーティライセンス

| ライブラリ | ライセンス | 用途 |
|---|---|---|
| RDKit | BSD-3-Clause | ケモインフォマティクスコア |
| Python (CPython) | PSF License | ランタイム環境 |

詳細は [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md) を参照してください。

## コントリビューション

バグ報告と機能の要望を GitHub の Issue で受け付けます。プルリクエストは受け付けていません。
[CONTRIBUTING.md](../../CONTRIBUTING.md) を参照してください。

## ドキュメント

| ファイル | 説明 |
|---|---|
| [docs/ja/repro.ja.md](repro.ja.md) | 再現集の一覧（数値、論文との比較、格付けの読み方） |
| [docs/ja/quickstart.ja.md](quickstart.ja.md) | セットアップ手順・Track 2 設定・FAQ |
| [docs/ja/tutorials.ja.md](tutorials.ja.md) | 教材の全覧（F01〜R07） |
| [docs/ja/function_catalog.ja.md](function_catalog.ja.md) | コンパクト関数カタログ（74 関数） |
| [docs/ja/function_reference.ja.md](function_reference.ja.md) | 全関数シグネチャリファレンス |
| [docs/ja/test_catalog.ja.md](test_catalog.ja.md) | テストクラスカタログ |
| [docs/cookbook.md](../cookbook.md) | RDKit を直接呼ぶ作法集 |
| [docs/algorithm_guide.md](../algorithm_guide.md) | アルゴリズムの設計メモ |
| [CITATION.cff](../../CITATION.cff) | リポジトリの引用メタデータ |

### 英語版ドキュメント

| ファイル | 説明 |
|---|---|
| [README.md](../../README.md) | Repository overview (English) |
| [docs/tutorials.md](../tutorials.md) | Full tutorial listing (English) |
| [docs/quickstart.md](../quickstart.md) | Setup guide (English) |
| [docs/repro.md](../repro.md) | Reproductions (English) |
| [docs/test_catalog.md](../test_catalog.md) | Test class catalog (English) |
| [docs/function_catalog.md](../function_catalog.md) | Compact function catalog (English) |
| [docs/function_reference.md](../function_reference.md) | Full function reference (English) |
