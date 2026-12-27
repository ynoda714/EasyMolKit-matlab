# Algorithm Guide — emk.util / src/util / src/config

> アルゴリズム根拠インデックス → [algorithm_guide.md](../algorithm_guide.md)  
> API シグネチャ → [function_reference.md](../ja/function_reference.ja.md)

---

## 9.1 型変換

共通の変換関数は持たない。各 `emk.*` 関数が、返す前に MATLAB ネイティブ型へ変換する（`double()`、`string()` など）。
戻り値の型は、各関数のテストで確かめる。

---

## 9.2 `emk.util.isOnline`

**設計意図**: Desktop / MATLAB Online を自動判別し、`emk.setup.*` が適切なインストールパスを選択できるようにする。

**検出アルゴリズム（3 段階）**:

| 優先順位 | 手段 | 根拠 |
|---|---|---|
| 1 | `ismatlabonline()`（ある場合のみ） | R2026b の Desktop では認識されない。Online は未確認 |
| 2 | 環境変数 `MATLAB_ONLINE` | MATLAB Online インフラが自動設定 |
| 3 | `~ispc() && computer("arch")=="glnxa64"` heuristic | 1・2 で決まらない場合。Linux Desktop との区別は不能 |

---

## 9.3 `emkLoadConfig`

**設計意図**: 設定の優先順位（環境変数 > JSON > デフォルト）を一元管理し、全モジュールが同一の設定構造体を参照できるようにする。

**アルゴリズム概要**:
1. `buildDefaults()` でハードコードされたデフォルト値を生成
2. `config/settings.json` が存在すればパース → `mergeStruct` でデフォルトに上書き（未知キーは無視）
3. `EMK_<SECTION>_<KEY>` パターンの環境変数をスキャン → 型推論（logical / numeric / string）で上書き

**boolean 判定ルール**: `"true"` または `"1"` で `true`。`strcmp` を使用（`getenv` は常に char を返すため `isequal` との型不一致を回避）。

---

## 9.4 ログヘルパー群 (`logInfo`, `logWarn`, `logError`, `logDebug`, `logProgress`)

**設計意図**: `fprintf` 直書きを排除し、ログレベル・タイムスタンプ・verbose 制御を統一する。

**出力形式**: `[HH:MM:SS][LEVEL]  message`

**verbose 制御**: `logDebug` は環境変数 `EMK_LOG_VERBOSE=1` 時のみ出力。`strcmp` でチェック（char との型一致保証）。

---

## 9.5 `makeRunDir`

**設計意図**: 成果物ディレクトリのパス生成と作成を一元化し、固定パスや `mkdir` 直書きを排除する。

**アルゴリズム概要**:
- `datetime` の `yyyyMMdd_HHmmss` フォーマットでタイムスタンプを生成
- `Prefix` が指定された場合、`<timestamp>_<prefix>` をディレクトリ名とする
- `BaseDir` 配下に `mkdir` で作成（中間ディレクトリも含めて作成）
