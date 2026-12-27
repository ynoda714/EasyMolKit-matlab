# テストカタログ — EasyMolKit

> ユニットテスト 63 クラス + スモークテスト 2 スクリプト。
> English version → [../test_catalog.md](../test_catalog.md)

## テストの実行方法

```matlab
addpath(genpath("src"));
addpath(genpath("tests"));   % クラス名ルックアップに必要

% ユニットテストを全て実行
suite   = testsuite("tests/unit");
suite   = suite.selectIf(~matlab.unittest.selectors.HasTag("Network"));
runner  = matlab.unittest.TestRunner.withNoPlugins;
results = runner.run(suite);
fprintf("RESULT: %d PASS / %d FAIL / %d Total\n", ...
    sum([results.Passed]), sum([results.Failed]), numel(results));

% スモークテストを実行
run("tests/smoke/test_mvp_smoke.m");
run("tests/smoke/test_m2_smoke.m");
```

通常の実行では `Network` タグのテスト（外部サービスに接続する）を除く。実行する場合:

```matlab
results = runner.run(testsuite("tests/unit", Tag="Network"));
```

`test_mvp_smoke.m` は `emk.setup.install` を呼ぶので Desktop 専用。

---

## ユニットテスト（`tests/unit/`）— 63 クラス

| クラス | 対象モジュール | テスト内容 |
|---|---|---|
| `TestBuildOnlineCommands` | `emk.setup.buildOnlineCommands` | 導入計画から作るシェルコマンド文字列（純関数） |
| `TestC01` | Lesson C01 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestCluster` | `emk.cluster` | Butina 球排除クラスタリング・閾値・バリデーション |
| `TestConformer` | `emk.conformer` / `emk.shape` | embed / optimize / compare のバリデーション・統合・seed 再現性 |
| `TestContentLayout` | Repository content | 廃止した教材が戻っていないこと |
| `TestCookbook` | `docs/cookbook.md` | 作法集の MATLAB ブロックを全て実行して結果を確認 |
| `TestDataset` | `emk.dataset` | ESOL / FreeSolv / BBBP / BACE / Tox21 / chemblOralDrugs バリデーション・ダウンロードガード・BACE Model 列値・クラス比・chemblOralDrugs スキーマ |
| `TestDb` | `emk.db` | PubChem / ChEMBL 検索・フェッチ・エラーハンドリング |
| `TestDecideInstallPlan` | `emk.setup.decideInstallPlan` | 対応リリース・Python の版・導入先の判定（純関数） |
| `TestDescriptor` | `emk.descriptor` | 10 種標準記述子・バッチ計算・無効 Mol の NaN |
| `TestDescriptorValidation` | `emk.descriptor` | RDKit の参照値との RF03 相互検証 |
| `TestDescriptorsRo5` | Lesson F02 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestDesktopCommands` | `emk.setup` (Desktop helpers) | Desktop 導入のコマンド・`import site` の編集・Smart App Control の案内（純関数） |
| `TestDesktopInstall` | `emk.setup` (Desktop state) | 既存環境の状態判定と Embeddable Python の固定情報 |
| `TestDevSandboxSyntax` | Lessons under `examples/` | 全教材が構文解析できること（実行はしない） |
| `TestDiversity` | `emk.diversity` | MaxMin 多様性選択・Seed 再現性・バリデーション |
| `TestDocConsistency` | Documents and `src` | 関数カタログ・リファレンスと `src/+emk` の一致、書かれた関数名の実在 |
| `TestDocPairs` | English/Japanese documents | 対の有無・見出し・表の行数・数値・コードブロックの一致 |
| `TestEnsure` | `emk.setup.ensure`, `main_emk.m` | ensure の動作判定（導入は実行しない） |
| `TestEntryFiles` | Entry scripts | `main_emk.m` と `main_setup_extra.m` の役割 |
| `TestSectionRunPaths` | Entry and reproduction scripts | セクション実行でもスクリプトが自分のフォルダーを特定できる |
| `TestFilter` | `emk.filter` | Lipinski / Veber / REOS / PAINS・違反カウント・合否判定・エッジケース |
| `TestFingerprint` | `emk.fingerprint` | Morgan（radius / nBits）・`toArray` の型と形状（素の MACCS 入力を含む） |
| `TestFingerprintBasics` | Lesson F03 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestFormatReadyMessage` | `emk.setup.formatReadyMessage` | 導入完了の平易な案内文（純関数） |
| `TestInitPython` | `emk.setup.initPython` | プラットフォーム検出・冪等な `pyenv` 設定 |
| `TestExpandUseCases` | `emk.setup.expandUseCases` | 用途グループの展開（`repro` を含む） |
| `TestInstall` | `emk.setup.install` | Embedded Python 配備・パス長ガード |
| `TestInstallExtra` | `emk.setup.installExtra` | Track 1 ライブラリのインストールとインポート検証 |
| `TestInstallOnline` | `emk.setup.installOnline` | MATLAB Online ブートストラップ・バージョン一致時スキップ |
| `TestInstallTrack2` | `emk.setup.installTrack2` | venv 作成・`settings.json` 書き込み・useExternal 呼び出し |
| `TestIo` | `emk.io` | SDF ラウンドトリップ・SMILES リスト読み込み・無効 Mol スキップ |
| `TestIsOnline` | `emk.util.isOnline` | Desktop / Online 検出ヒューリスティック |
| `TestLessonPromotion` | Public lessons | 日英の公開教材が元の教材と同じコードであること |
| `TestLoadConfig` | `emkLoadConfig` | 環境変数オーバーライド・JSON 読み込み・デフォルト値 |
| `TestLogHelpers` | `logInfo / logWarn / logError / logDebug` | 出力フォーマット・verboseフラグ |
| `TestMakeRunDir` | `makeRunDir` | ディレクトリ作成・タイムスタンプ形式・プレフィックス |
| `TestMol` | `emk.mol` | fromSmiles / isValid / hasSubstruct |
| `TestMoleculeBasics` | Lesson F01 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestMordred` | `emk.descriptor.mordred*` | 1613 記述子名・バッチ処理・NaN ハンドリング |
| `TestNetworkTags` | Test suite | ネットワークが要るテストに `Network` タグがあること |
| `TestOfflineBundle` | `emk.setup` (offline) | 持ち込み一式の内容・ハッシュ照合・オフライン導入 |
| `TestPubchemFetch` | `emk.db.pubchemFetch` | 拡張フェッチ・全 NameSpace 型・notFound エラー |
| `TestRawRdkitContracts` | Raw RDKit calls | 削除した包み関数の代わりに使う呼び出しの挙動 |
| `TestRdkitModule` | `emk`（全般） | RDKit 利用可能確認・バージョン文字列 |
| `TestRecipe` | `emk.setup.recipe` | 全既知ライブラリ名の出力・unknownLibrary エラー |
| `TestReleaseDrift` | Release content | 版の表記・件数・clone の行・リンクの追いつき漏れ |
| `TestReproConsistency` | `repro/` | repro のソースが ASCII のみであること、スクリプトの RF03 しきい値が `lock_template.json` と一致すること |
| `TestReproRatings` | `docs/repro*.md` | 試しやすさと論文比較の格付けが日英で一致し決定どおりであること、Zone A-D が残っていないこと |
| `TestRp09DatasetHash` | `repro/rp09_qed` | RP09 の凍結データの SHA-256 が CRLF / LF に依存しないこと |
| `TestRemovedApi` | Removed functions | 削除した 12 関数とその参照が戻っていないこと |
| `TestScaffold` | `emk.scaffold` | brics / rgroup・バリデーション・SMARTS 一致 |
| `TestScaffoldAnalysis` | Lesson A07 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestSimilarity` | `emk.similarity` | rankBy（N・Metric）・matrix の対称性（期待値は素の DataStructs） |
| `TestSimilaritySearch` | Lesson F04 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestSmoke` | `emk.setup.smoke` | 5 項目のスモーク結果と要約文 |
| `TestSubstructureSearch` | Lesson F05 | 日英のコード一致・両スクリプトの実行と結果の一致 |
| `TestToTable` | `emk.mol.toTable` | 列名・型・無効 Mol の NaN・空入力 |
| `TestUseExternal` | `emk.setup.useExternal` | パス検証・fileNotFound・冪等スキップ |
| `TestValidate` | `emk.setup.validate` | テーブル構造・全ライブラリスキャン・個別名指定 |
| `TestVerify` | `emk.setup.verify` | struct フィールド・logical 値・例外なし保証 |
| `TestVerifySha256` | `emk.setup.verifySha256` | 取得したファイルの SHA-256 照合 |
| `TestViz` | `emk.viz` | draw2d の Figure 返却・無効入力エラー |

### テスト設計原則

- RDKit 不要テストは、各クラス内で RDKit 必要テストより **先に** 記述する。
- RDKit 必要な全テストメソッドの先頭に以下を記述:
  ```matlab
  tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
  ```
- 値の検証に加え `verifyClass` / `verifySize` で型・形状のバグを明示的に検出する。
- テストは `emk.*` を通す。`py.rdkit.*` を直接呼ぶのは、期待値の独立検算か、素の呼び出し自体を検査する場合だけ。

---

## スモークテスト（`tests/smoke/`）— 2 スクリプト

| スクリプト | 目的 | 主なステップ |
|---|---|---|
| `test_mvp_smoke.m` | コア機能のエンドツーエンド検証 | `install` → `isOnline` → `initPython` → `verify` → `fromSmiles` / `isValid` → `calculate` |
| `test_m2_smoke.m` | Milestone 2 ワークフロー検証 | `calculate` / `batchCalculate` → `morgan` / `toArray` → 類似度（素の RDKit）→ SDF・SMILES リストの入出力 → `draw2d` |
