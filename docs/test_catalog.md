# Test Catalog — EasyMolKit

> 63 unit test classes + 2 smoke scripts.
> Japanese version → [ja/test_catalog.ja.md](ja/test_catalog.ja.md)

## Running Tests

```matlab
addpath(genpath("src"));
addpath(genpath("tests"));   % required for class-name lookup

% Run all unit tests
suite   = testsuite("tests/unit");
suite   = suite.selectIf(~matlab.unittest.selectors.HasTag("Network"));
runner  = matlab.unittest.TestRunner.withNoPlugins;
results = runner.run(suite);
fprintf("RESULT: %d PASS / %d FAIL / %d Total\n", ...
    sum([results.Passed]), sum([results.Failed]), numel(results));

% Run smoke tests
run("tests/smoke/test_mvp_smoke.m");
run("tests/smoke/test_m2_smoke.m");
```

The default run excludes the tests tagged `Network` (they contact external services). To run them:

```matlab
results = runner.run(testsuite("tests/unit", Tag="Network"));
```

`test_mvp_smoke.m` calls `emk.setup.install`, so it runs on Desktop only.

---

## Unit Tests (`tests/unit/`) — 63 classes

| Class | Target Module | Scope |
|---|---|---|
| `TestBuildOnlineCommands` | `emk.setup.buildOnlineCommands` | Shell command strings built from an install plan (pure function) |
| `TestC01` | Lesson C01 | Japanese/English code match; both scripts run and give equal results |
| `TestCluster` | `emk.cluster` | Butina sphere-exclusion clustering, threshold, validation |
| `TestConformer` | `emk.conformer` / `emk.shape` | embed/optimize/compare: validation, integration, seed reproducibility |
| `TestContentLayout` | Repository content | Removed lessons stay removed |
| `TestCookbook` | `docs/cookbook.md` | Runs every MATLAB block of the cookbook and checks the results |
| `TestDataset` | `emk.dataset` | ESOL / FreeSolv / BBBP / BACE / Tox21 / chemblOralDrugs validation, download guards; BACE Model column values, class balance; chemblOralDrugs schema |
| `TestDb` | `emk.db` | PubChem / ChEMBL search, fetch, error handling |
| `TestDecideInstallPlan` | `emk.setup.decideInstallPlan` | Supported releases, Python versions and install targets (pure function) |
| `TestDescriptor` | `emk.descriptor` | 10 standard descriptors; batch, NaN for invalid mol |
| `TestDescriptorValidation` | `emk.descriptor` | RF03 cross-validation against RDKit reference values |
| `TestDescriptorsRo5` | Lesson F02 | Japanese/English code match; both scripts run and give equal results |
| `TestDesktopCommands` | `emk.setup` (Desktop helpers) | Desktop install commands, `import site` edit, Smart App Control guidance (pure functions) |
| `TestDesktopInstall` | `emk.setup` (Desktop state) | Existing-environment detection and the embeddable Python pin |
| `TestDevSandboxSyntax` | Lessons under `examples/` | Every lesson parses (not executed) |
| `TestDiversity` | `emk.diversity` | MaxMin diversity selection, Seed reproducibility, validation |
| `TestDocConsistency` | Documents and `src` | Function catalog and reference match `src/+emk`; named functions exist |
| `TestDocPairs` | English/Japanese documents | Pairs exist; headings, table lines, numbers and code blocks match |
| `TestEnsure` | `emk.setup.ensure`, `main_emk.m` | Ensure-action decision; no installation is triggered |
| `TestEntryFiles` | Entry scripts | `main_emk.m` and `main_setup_extra.m` keep their roles |
| `TestSectionRunPaths` | Entry and reproduction scripts | Sectioned scripts find their folder under Run Section |
| `TestFilter` | `emk.filter` | Lipinski / Veber / REOS / PAINS: violation count, pass/fail, edge cases |
| `TestFingerprint` | `emk.fingerprint` | Morgan (radius, nBits), `toArray` type/shape (incl. raw MACCS input) |
| `TestFingerprintBasics` | Lesson F03 | Japanese/English code match; both scripts run and give equal results |
| `TestFormatReadyMessage` | `emk.setup.formatReadyMessage` | Plain-language setup summary (pure function) |
| `TestInitPython` | `emk.setup.initPython` | Platform detection, idempotent `pyenv` configuration |
| `TestExpandUseCases` | `emk.setup.expandUseCases` | Use-case group expansion, including `repro` |
| `TestInstall` | `emk.setup.install` | Embedded Python deployment, path length guard |
| `TestInstallExtra` | `emk.setup.installExtra` | Track 1 library install and import verification |
| `TestInstallOnline` | `emk.setup.installOnline` | MATLAB Online bootstrap, skip-if-current logic |
| `TestInstallTrack2` | `emk.setup.installTrack2` | venv creation, `settings.json` write, useExternal call |
| `TestIo` | `emk.io` | SDF round-trip, SMILES list read, invalid mol skip |
| `TestIsOnline` | `emk.util.isOnline` | Desktop / Online detection heuristics |
| `TestLessonPromotion` | Public lessons | Japanese and English lessons keep the same code as their source |
| `TestLoadConfig` | `emkLoadConfig` | env var override, JSON loading, defaults |
| `TestLogHelpers` | `logInfo / logWarn / logError / logDebug` | Output format, verbose flag |
| `TestMakeRunDir` | `makeRunDir` | Directory creation, timestamp format, prefix |
| `TestMol` | `emk.mol` | fromSmiles, isValid, hasSubstruct |
| `TestMoleculeBasics` | Lesson F01 | Japanese/English code match; both scripts run and give equal results |
| `TestMordred` | `emk.descriptor.mordred*` | 1613 descriptor names, batch, NaN handling |
| `TestNetworkTags` | Test suite | Network-dependent tests carry the `Network` tag |
| `TestOfflineBundle` | `emk.setup` (offline) | Offline bundle contents, checksums and install |
| `TestPubchemFetch` | `emk.db.pubchemFetch` | Extended fetch, all NameSpace types, not-found error |
| `TestRawRdkitContracts` | Raw RDKit calls | Behaviour of the calls that replace removed wrappers |
| `TestRdkitModule` | `emk` (general) | RDKit availability check, version string |
| `TestRecipe` | `emk.setup.recipe` | Output for all known library names, unknownLibrary error |
| `TestReleaseDrift` | Release content | Versions, counts, clone lines and links that lag behind |
| `TestReproConsistency` | `repro/` | repro sources are ASCII only; RF03 thresholds in scripts equal `lock_template.json` |
| `TestReproRatings` | `docs/repro*.md` | Effort and paper-comparison ratings agree between languages and with the decision; no Zone A-D left |
| `TestRp09DatasetHash` | `repro/rp09_qed` | RP09 frozen-dataset SHA-256 is independent of CRLF / LF |
| `TestRemovedApi` | Removed functions | The 12 removed wrappers and references to them do not come back |
| `TestScaffold` | `emk.scaffold` | brics / rgroup: validation, SMARTS matching |
| `TestScaffoldAnalysis` | Lesson A07 | Japanese/English code match; both scripts run and give equal results |
| `TestSimilarity` | `emk.similarity` | rankBy (N, Metric), matrix symmetry (oracle: raw DataStructs) |
| `TestSimilaritySearch` | Lesson F04 | Japanese/English code match; both scripts run and give equal results |
| `TestSmoke` | `emk.setup.smoke` | Five-check smoke report and its summary text |
| `TestSubstructureSearch` | Lesson F05 | Japanese/English code match; both scripts run and give equal results |
| `TestToTable` | `emk.mol.toTable` | Column names, types, NaN for invalid mol, empty input |
| `TestUseExternal` | `emk.setup.useExternal` | Path validation, fileNotFound, idempotent skip |
| `TestValidate` | `emk.setup.validate` | Table structure, all-libraries scan, specific names |
| `TestVerify` | `emk.setup.verify` | Struct fields, logical values, no-throw guarantee |
| `TestVerifySha256` | `emk.setup.verifySha256` | SHA-256 verification of downloaded files |
| `TestViz` | `emk.viz` | draw2d returns Figure, invalid input errors |

### Testing Conventions

- Tests that do not require RDKit are ordered **before** RDKit-dependent tests within each class.
- Every RDKit-dependent test method begins with:
  ```matlab
  tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
  ```
- All tests use `verifyClass` / `verifySize` in addition to value checks (type/shape bugs are caught explicitly).
- Tests go through `emk.*`; `py.rdkit.*` is called directly only as an independent oracle or when the raw call itself is under test.

---

## Smoke Tests (`tests/smoke/`) — 2 scripts

| Script | Purpose | Key Steps |
|---|---|---|
| `test_mvp_smoke.m` | Core end-to-end workflow | `install` → `isOnline` → `initPython` → `verify` → `fromSmiles` / `isValid` → `calculate` |
| `test_m2_smoke.m` | Milestone 2 workflow | `calculate` / `batchCalculate` → `morgan` / `toArray` → similarity (raw RDKit) → SDF and SMILES list I/O → `draw2d` |
