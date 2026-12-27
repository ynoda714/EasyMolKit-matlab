# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [Unreleased]

---

## [2.0.1] - 2026-12-27

### Fixed

- `main_emk.m`, `main_setup_extra.m` and the reproduction scripts now find their folder when run section by section (Ctrl+Enter). Under Run Section `mfilename` points to a temporary file, so on a fresh session `main_emk.m` Section 0a stopped with an unrecognized `emkLoadConfig`. Workaround for 2.0.0: run `main_emk` as a whole.

---

## [2.0.0] - 2026-12-27

This release changes what the repository is for: it is now a **collection of reproductions of published chemoinformatics papers**. It also moves to MATLAB R2026b and Python 3.14.

The 27 lessons are closed at 27; no more will be added. They stay as a way to learn the basics, and errors and API changes will still be fixed. New work goes into the reproductions.

### Migrating from 1.4.4

- **Stay on R2025b or earlier:** keep using the public tag `v1.4.4` (no longer maintained).
- **Python environment:** delete the old `python_env/` folder, then run `emk.setup.install()`. On MATLAB Online, run `emk.setup.ensure()` in each session.
- **Configuration:** `python.version` and `rdkit.version` in `settings.json` are ignored and can be deleted.
- **Removed functions:** replace them with the RDKit calls in `docs/cookbook.md`. `emk.descriptor.calculate(mol, "MolWt")` replaces `emk.descriptor.molWeight`.
- **Reproductions:** run `emk.setup.installExtra("repro")` once for the Python libraries they need (about 1.9 GB). On MATLAB Online, repeat it in each session.
- **Lessons:** several were renamed, merged or removed (see Changed and Removed). Use the `v1.4.4` tag for the earlier layout.

### Breaking

- **MATLAB R2026b only.** R2025b and earlier are no longer supported; use the `v1.4.4` tag for older releases (unmaintained).
- **Python 3.14 and the official `rdkit` package.** The Desktop install now uses embeddable Python 3.14.11 and `rdkit` 2026.09.3 instead of Python 3.10 and `rdkit-pypi`. Versions are pinned in `config/compat.json`.
- `python.version` and `rdkit.version` were removed from the configuration (`emkLoadConfig`, `settings.json`); old keys in `settings.json` are ignored.
- An existing `python_env/` from an older release is not reused: `emk.setup.install()` stops with `emk:setup:install:legacyPythonEnv` and asks you to delete the folder and rerun.

### Removed

- `emk.mol.randomSmiles`, `emk.descriptor.molWeight`, `qed`, `saScore`, `bcut`, `fragmentCount`, and `emk.scaffold.genericMurcko`. They were thin wrappers over a single RDKit call. Replacements are in `docs/cookbook.md`; `emk.descriptor.calculate(mol, "MolWt")` replaces `molWeight`.
- `emk.similarity.tanimoto`, `emk.similarity.dice`, `emk.fingerprint.maccs`, `emk.mol.toSmiles`, and `emk.mol.scaffold`. They only forwarded to one RDKit call each; the raw calls are in `docs/cookbook.md` and `tests/unit/TestRawRdkitContracts.m` pins them. `rankBy`, `matrix`, and `toTable` call RDKit directly.
- The `r09_gnn_property` and `r10_chemberta` tutorials and their `gnn_property.py` and `chemberta.py` helpers: PyG fails to import on Python 3.14, and r10 depended on comparison with r09.

- The R08 docking tutorial and sample data, docking use case and recipes, and support for meeko, vina, and pdbfixer.
- Removed `data/list/chembl_phase3plus.csv`, which no code reads any more.
- Lessons: `s01_find_caffeine_cousins`, `s02_drug_filter_lipinski`, `s04_virtual_screening`, and the separate answer files of the lessons.
- The Zone A-D classification of the reproductions.
- Internal documents (platform support, Python integration, log format, compliance notes, paper selection criteria and the RP10/RP11 audit notes). License information is in `THIRD_PARTY_NOTICES.md`.

### Added

- Reproduction libraries in one step: `emk.setup.installExtra("repro")` and `useCase.repro`, with `pandas`, `scikit-learn`, `shap`, `onnx` and `onnxscript` as individual names. `installExtra` now also works on MATLAB Online. Versions are pinned where the latest release does not work (PyTorch 2.15.0).
- `emk.dataset.bace`, `emk.dataset.chemblOralDrugs`, `emk.dataset.clintox` and `emk.dataset.lipophilicity`.
- RP02: an evaluation on the fixed scaffold 80/10/10 split, the protocol of the paper. Test ROC-AUC is 0.683 (training set only) against 0.699 in the paper; most of the earlier gap came from the evaluation protocol.
- `docs/repro.md`: results on Windows Desktop and MATLAB Online side by side, a comparison with the numbers in the papers, how each CV value is aggregated, and notes for MATLAB Online.
- `emk.setup.makeOfflineBundle` and `emk.setup.install(Offline=folder)`: build a verified bundle on a connected PC and install from it without network access; wheels are now pinned by SHA-256.
- `emk.setup.ensure` and `emk.setup.smoke`: prepare RDKit for the session only when needed, and check the basic operations.
- Small testable helper functions behind the setup functions.
- `emk.setup.verify(Quiet=...)` and an `rdkitVersion` field in its result.
- Downloads of Python and pip are verified with pinned SHA-256 digests.
- Tests that need the network are tagged `Network` and excluded from the default run.
- The ChEMBL oral drug snapshot used by RP09 and RP10 (`data/benchmark/chembl_oral_drugs.csv`, 1,893 rows, CC BY-SA 3.0) is bundled, so both run without a data download. `RP09_REFRESH_DATASET=true` writes a new fetch to `data/benchmark/refresh/`.
- `docs/repro.md`: a table of the data each reproduction uses and how it is pinned.

### Fixed

- `emk.setup.installExtra("biopython")` and `installExtra("pubchempy")` work on Desktop again (pinned versions are now 1.89 and 1.0.5).
- `emk.descriptor.mordred(mol)` without descriptor names no longer fails. Characters that MATLAB does not allow in a field name become `_` (for example `AXp_0d`).
- RP00 runs to the end again (a row vector expanded into a matrix, and the `penalty=` argument is gone for scikit-learn 1.10).
- RP04: the ONNX path (`rp04_chemberta_f1a.m`) runs to the end, and stops early with a message when the ONNX converter support package is missing. The main script no longer picks up a MATLAB GCN run as its Python GCN baseline.
- RP09: the SHA-256 of the frozen dataset is compared after normalizing line endings, so a Linux checkout or download no longer fails the check.
- `emk.setup.install` no longer fails when a proxy is configured.
- `emk.mol.isValid` returned `false` for every input when RDKit could not be imported, so a broken environment looked like a string of invalid SMILES. Its own help already promised that environment failures are re-raised; now only a parse failure (`invalidSmiles`, `invalidInput`) gives `false`, and anything else - including a failed `rdkit` import - raises `emk:mol:isValid:rdkitError`. With RDKit present the behaviour is unchanged, non-string input included.
- `docs/cookbook.md` stated similarity cut-offs as lesson conventions only. It now records what the literature supports: the 0.85 cut-off was calibrated on structural-key fingerprints (MACCS, UNITY), drops to about 30% shared activity on atom-path fingerprints (Martin et al. 2002), and the activity-relevant value for ECFP4 is about 0.3, with unrelated pairs centred on 0.11 (Jasial et al. 2016). Both sources are cited, and the note says ECFP4 at 0.85 has no literature backing.

### Changed

- **The repository is a collection of reproductions**. The README is rewritten around RP00-RP11.
- **Ratings:** each reproduction now states how much effort it takes to try (E1-E3) and how far its result can be set beside the paper (C1-C3), instead of a Zone. No reproduction is called an exact reproduction.
- **All of RP00-RP11 were re-run on R2026b**, on Windows Desktop and MATLAB Online. Four values differ from the 1.4.x records (RP01 Model B, RP03 Python, RP08 0.8815 to 0.8755, RP10 0.9144 to 0.9186). The cause is not confirmed.
- **Lessons:** rebuilt as 27, in Japanese and English. `f06_file_io` is merged into `f01_molecules_and_files`; `f01`, `f02` and `f04` were renamed; `c01_forensic_screening` is new.
- `emk.setup.installOnline` installs RDKit with `pip install --target` using a SHA-256 verified pip wheel (a few seconds; the home folder is cleared when the session ends, so run `emk.setup.ensure()` each session). `get-pip.py` and `--user` are no longer used.
- `emk.setup.install` follows the same plan and pins as `installOnline`.
- Dataset license notes in `emk.dataset.*` were corrected against the upstream sources: `esol` is CC-BY-NC 4.0 (non-commercial, not public domain), `freesolv` is CC-BY 4.0 (not CC0), `tox21` has no published license, and `lipophilicity` is CC-BY-SA 3.0 (confirmed). The DeepChem packaging (MIT) covers the packaging and the splits only; it does not lift the conditions the original sources set.
- `THIRD_PARTY_NOTICES.md`: the table of datasets fetched at run time was rewritten around that two-layer structure (packaging license and original-source license), with the survey date and the note that EasyMolKit does not redistribute these datasets. The original terms of the BBBP, BACE and ClinTox sources could not be established from public information; check them directly before redistributing a derived work.
- The nine `TestPubchemFetch` tests that reach PubChem with a valid identifier now carry the `Network` tag, so the default run really is offline. The default non-network suite no longer contacts PubChem.
- `docs/cookbook.md`: the similarity-threshold table explains why the mid-range Tanimoto cut differs per lesson (0.70 clustering, 0.65 identification, 0.60 screening) instead of implying one universal value.
- `main_emk.m` enables no optional library groups by default; `main_setup_extra.m` Section R shows one recipe at a time.
- The quickstart describes the new setup.
- `docs/algorithm_guide.md` uses one term for canonical SMILES, the one the F01 lesson defines.

### Notes

- The license a dataset carries matters when you redistribute data or a derived work, not when you only run the lessons. `emk.dataset.*` now states the packaging license and the original-source license separately; `esol` (non-commercial) and `tox21` (no published license) are the two that most often break an assumption.
- Windows Smart App Control, when on, can block the unsigned DLLs in RDKit. The Desktop setup prints a hint with two choices: use MATLAB Online, or turn the feature off. Turning it off is your decision.

---

## [1.4.4] - 2026-07-13

### Added

**M-REPRO-SCALE3: RP10-RP11 public release**

- `repro/rp10_lipinski/` - Lipinski Rule of Five filter validation on a public ChEMBL oral-drug proxy dataset using RDKit descriptors and MATLAB `emk.filter.lipinski()`. Representative validated result: relaxed pass rate (`<= 1` violation) = `0.9144`, strict pass rate (`0` violations) = `0.7750`, `n=1893`.
- `repro/rp11_clintox/` - MoleculeNet ClinTox two-task classification with Morgan ECFP4 fingerprints and MATLAB logistic regression under nested stratified cross-validation. Representative validated results: `CT_TOX` ROC-AUC = `0.8072 +/- 0.0516`, `FDA_APPROVED` ROC-AUC = `0.8202 +/- 0.0513`.

### Changed

**v1.4.4 release-prep documentation sync**

- `docs/repro.md` / `docs/ja/repro.ja.md` - reproduction index expanded from RP00-RP09 to RP00-RP11

---

## [1.4.3] - 2026-07-05

### Added

**M-REPRO-SCALE2: RP08–RP09 public release**

- `repro/rp08_bace/` — MoleculeNet BACE classification with Morgan ECFP4 + `sklearn.RandomForestClassifier` and nested scaffold `GroupKFold` cross-validation. Representative validated result: nested scaffold CV ROC-AUC=`0.8815` (RF03 PASS, lower bound `0.78`); a DeepChem-like fixed scaffold 80/10/10 comparison gives test ROC-AUC=`0.8697`, close to the paper's reported Random Forest value `0.867`.
- `repro/rp09_qed/` — reassesses the QED workflow around Bickerton et al. (2012) on a frozen modern ChEMBL oral-drug snapshot, restructured around an explicit Tier1/Tier2/Tier3 evidence framework. Tier 1 (implementation sanity): PASS. Tier 2 (descriptive statistics, `n=1893`): `qed_mean=0.5300`, `qed_median=0.5482`, `frac(QED>0.67)=0.332`. Tier 3 (paper-level reproduction): intentionally `UNVERIFIED`.
- `CITATION.cff` — repository citation metadata for GitHub and downstream tools.

### Fixed

**RP00–RP07 documentation corrections (primary-source literature-fidelity audit)**

- `repro/rp02_bbbp/` — corrected method description from "Scaffold 5-fold" to nested CV with scaffold split kept as a diagnostic only; corrected headline ROC-AUC from `0.883` to `0.914` (in-sample vs held-out comparison-regime mismatch)
- `repro/rp03_gnn/` — corrected headline ROC-AUC from `0.915` to `0.904` (stale value from an earlier run)
- `repro/rp05_shap/` — corrected Spearman ρ from `0.902` to `0.927` (stale cross-RP constant)
- `docs/tutorials.md` / `docs/ja/tutorials.ja.md` — synced the RP02 method/metric row and added RP06–RP09 rows

### Changed

**v1.4.3 release-prep documentation sync**

- `docs/repro.md` / `docs/en/repro.md` / `docs/ja/repro.ja.md` — reproduction index expanded from RP00–RP07 to RP00–RP09
- `docs/en/README.md` / `docs/ja/README.ja.md` — reproduction count updated from 8 to 10 papers; added a "Repository Essentials" section (quickstart, LICENSE, CONTRIBUTING.md, CITATION.cff) and Japanese-README parity for it; corrected the RP09 fresh-clone note to reflect that the ChEMBL oral-drug CSV is a gitignored local cache (populated via `RP09_REFRESH_DATASET=true`), not a committed file
- `repro/rp09_qed/README.md` / `README.jp.md` — corrected "committed frozen CSV" claims to describe the actual gitignored local-cache behavior, and added an explicit fresh-clone first-run step

---

## [1.4.2] - 2026-07-04

### Added

**M-REPRO-SCALE1: RP06–RP07 public release**

- `repro/rp06_freesolv/` — FreeSolv hydration free energy regression with Morgan ECFP4 + explicit least-squares Ridge in MATLAB. Representative validated result: RMSE CV=`2.1021 +/- 0.3866`, R2 CV=`0.6985 +/- 0.0292` (RF03 PASS).
- `repro/rp07_lipophilicity/` — MoleculeNet Lipophilicity regression with Morgan ECFP4 + MATLAB `TreeBagger`. Representative validated result: pooled OOF RMSE CV=`0.8464` (RF03 PASS).

### Changed

**v1.4.2 release-prep documentation sync**

- `docs/repro.md` — public English reproduction index expanded from RP00–RP05 to RP00–RP07, with RP06/RP07 summary metrics aligned to the validated READMEs
- `docs/ja/repro.ja.md` — public Japanese reproduction index expanded from RP00–RP05 to RP00–RP07
- `repro/Template.md` / `repro/Template.jp.md` — template header notes aligned with the RP00–RP07 public release set

---

## [1.4.1] - 2026-07-01

### Added

**M-REPRO-REFINE: MATLAB capability extensions for RP02–RP05**

Post-v1.4.0 comparison experiments extending the MATLAB-side implementation of each reproduction entry.

- **RP02** `r1b_solver.m` — fitclinear solver/convergence comparison (R1-B): scans sgd / sparsa / lbfgs × IterationLimit to isolate the source of the AUC gap identified in R1. Confirms lbfgs as the effective solver choice.
- **RP02** `r1c_matlab_nested_cv.m` — MATLAB nested CV with fitclinear lbfgs (R1-C): outer folds matched to sklearn; inner stratified 3-fold for Lambda selection. Result: AUC=0.9084 vs sklearn 0.9143 (gap=0.0058, practical tie → Zone B).
- **RP03** `rp03_gnn_matlab.m` / `rp03_gnn_matlab_core.m` — MATLAB Deep Learning Toolbox GCN (R2): 3-layer GCNConv-equivalent trained on BBBP. AUC=0.8872±0.0151 vs Python 0.9038±0.0203 (Δ=−0.017 < 1σ → Zone C confirmed).
- **RP04** `rp04_chemberta_f1.m` — F1-b: Python ChemBERTa embeddings → MATLAB fitclinear LR. AUC=0.9138±0.0088 (RF03 PASS, Zone C).
- **RP04** `rp04_chemberta_f1a.m` — F1-a: MATLAB ONNX inference + fitclinear LR (Python handles tokenization only). AUC=0.9138, identical to F1-b; ONNX fidelity confirmed (Zone C).
- **RP05** F2 analytical SHAP added to `rp05_shap.m` — MATLAB closed-form linear SHAP vs Python `shap.LinearExplainer(C=1.0)`. Spearman ρ=0.9274 ≥ 0.85 threshold → Zone B confirmed.
- **RP05** F3 SHAP benchmarking added to `rp05_shap.m` — MATLAB `shapley` + TreeBagger RF; exploratory mode (`n_eval=[1,2,4]`, single repeat). Runtime guardrail triggered (projected >20 min); Zone D/B determination pending.

### Changed

**Documentation corrections and clarifications for RP00–RP05**

Post-v1.4.0 README improvements applied to all six reproduction entries.

- **RP00**: ESOL metrics and lock metadata clarified; descriptor definitions and tolerance rationale documented
- **RP01**: Validated RMSE details confirmed (Model A CV RMSE=1.017, Model B CV RMSE=0.980); TPSA sign diagnostic documented
- **RP02**: `README.en.md` renamed to `README.md`; provenance and molecule count (2,039) clarified
- **RP03**: Bilingual README aligned with validated run metadata and pinned artifact references
- **RP04**: Artifact provenance and ONNX pipeline description updated
- **RP05**: SHAP artifact references and validated run metadata updated

**Reproducibility templates**

- `repro/TEMPLATE.en.md` renamed to `repro/Template.md`
- `repro/Template.jp.md` added — Japanese companion template for new reproduction entries

**Japanese companion READMEs**

- `README.jp.md` added for RP00–RP05 (bilingual coverage complete)

---

## [1.4.0] - 2026-06-22

### Fixed

**Post-audit corrections for RP00–RP05** (applied before v1.4.0 release; pre-release tag moved to HEAD)

- **RP00**: calibration run added, OOF R² metric corrected
- **RP01**: CV seed fixed for reproducibility, section ordering corrected, error handling improved
- **RP02**: `rp02_sklearn_core.py` added (extracted from inline script), robustness and naming improved
- **RP03**: inner split fixed, reproducibility improvements, visualization corrections
- **RP04**: double tokenization bug fixed, robustness improvements
- **RP05**: train/test split corrected, SHAP leakage eliminated, MIS fallback added

### Added

**Reproducible Research Framework (Phase 3)**

Six reproductions of published Chemoinformatics papers, each with a locked environment snapshot (RF02),
defined success criteria (RF03), and a standardised directory layout under `repro/`.

| ID | Paper | Method | Result | RF03 |
|---|---|---|---|---|
| RP00 | Delaney (2004) ESOL — aqueous solubility | Linear regression on physicochemical descriptors | CV RMSE=1.017, R²=0.762 | PASS |
| RP01 | Delaney (2004) ESOL — extended with L05 descriptors | Linear regression + TPSA / QED / SA Score | CV RMSE=0.980, R²=0.780 | PASS |
| RP02 | Wu et al. (2018) MoleculeNet BBBP baseline | Morgan FP (ECFP4) + Random Forest | ROC-AUC CV=0.883 | PASS |
| RP03 | Yang et al. (2019) GNN on BBBP | Graph Convolutional Network (Chemprop-style) | ROC-AUC CV=0.915 | PASS |
| RP04 | Chithrananda et al. (2020) ChemBERTa | Frozen CLS embedding + Logistic Regression | ROC-AUC CV=0.927 | PASS |
| RP05 | SHAP explainability on BBBP | shap.LinearExplainer + BBBP LR model | ROC-AUC CV=0.909, Spearman ρ=0.902 | PASS |

Each `repro/rp*/` directory contains: `rp*.m` (MATLAB entry), `rp*_core.py` (where required),
`README.md` (canonical English context, method, results), optional `README.jp.md`, and `lock_template.json` (RF02 version snapshot).

**Reproducibility infrastructure (RF01–RF04)**
- `emk.setup.snapshot()` — capture current environment for RF02 version lock (matlab / python / rdkit / toolboxes / timestamp)
- `emk.setup.lockfile(snap, path)` / `emk.setup.lockfile(path)` — save / load RF02 lock JSON
- `emk.setup.verifyLock(lockRef)` — compare current environment to a saved lock → `.pass` `.details` `.warnings`
- `emk.repro.verify(result, criteria)` — assert reproduction success against RF03 numeric criteria
- `repro/Template.md` / `repro/Template.jp.md` — standardised bilingual templates for new reproduction entries

**New `emk.*` modules (M-INFRA library expansion)**
- `emk.scaffold.genericMurcko(mol)` — Generic Murcko scaffold (all atoms C, all bonds single)
- `emk.scaffold.brics(mol)` — BRICS fragment decomposition → SMILES string array
- `emk.scaffold.rgroup(mols, coreSmiles)` — R-group decomposition → `[table, unmatchedIdx]`
- `emk.dataset.esol()` / `freesolv()` / `bbbp()` / `tox21()` — benchmark dataset loaders with local cache
- `emk.descriptor.qed(mol)` — QED drug-likeness score ∈ [0,1]
- `emk.descriptor.saScore(mol)` — SA (Synthetic Accessibility) Score ∈ [1,10]
- `emk.descriptor.bcut(mol)` — BCUT2D descriptors → `double(1,8)`
- `emk.descriptor.fragmentCount(mol)` — ring and functional group fragment counts → struct
- `emk.filter.veber(tbl)` — Veber oral bioavailability filter
- `emk.filter.pains(tbl)` — PAINS structural alert filter (RDKit FilterCatalog)
- `emk.filter.reos(tbl)` — REOS medicinal chemistry filter
- `emk.cluster.butina(fps, cutoff)` — Butina sphere-exclusion clustering
- `emk.diversity.pick(fps, n)` — MaxMin diverse subset selection
- `emk.conformer.embed(mol)` / `optimize(mol)` — 3D conformer generation and force-field optimization
- `emk.shape.compare(mol1, mol2)` — 3D shape similarity (protrude distance)

**Tests**
- `tests/unit/TestScaffold.m` — `emk.scaffold.*` unit tests
- `tests/unit/TestDataset.m` — `emk.dataset.*` unit tests
- `tests/unit/TestCluster.m` — `emk.cluster.*` unit tests
- `tests/unit/TestDiversity.m` — `emk.diversity.*` unit tests
- `tests/unit/TestConformer.m` — `emk.conformer.*` unit tests

---

## [1.3.1] - 2026-06-19

### Changed

- **README / README.ja.md**: Rewrote Quick Start to center on `main_rdkit.m` section-by-section execution
  - Now guides users to open `main_rdkit.m` and run Section 0a (path & config) then Section 0b (Python setup) with Ctrl+Enter
  - Removed the standalone `emk.setup.install()` code snippet that bypassed the `cfg.useCase.*` configuration in Section 0a
  - Added explicit warning to use Ctrl+Enter (Run Section), not F5 (Run File)
- **README / README.ja.md**: Added "Corporate / Restricted Network Environments" guidance under Quick Start
  - Proxy configuration via `cfg.python.proxy` in Section 0a of `main_rdkit.m`
  - Windows Defender / Smart App Control may quarantine Embedded Python extraction; whitelist `python_env/` as workaround
  - IT policy blocking executable downloads — MATLAB Online recommended as an alternative
  - Antivirus quarantine of Python binaries — whitelist `python_env/` or use MATLAB Online

---

## [1.3.0] - 2026-06-16

### Added

**Tutorial content**
- **Layer 4: Research (R01–R10)** — 10 research-level tutorials (Japanese & English, 30–90 min each).
  - **R01** Large-scale Similarity Screening (GPU) — GPU-accelerated batch Tanimoto; requires Parallel Computing Toolbox (GPU); CPU fallback on MATLAB Online
  - **R02** PK/PD Simulation — pharmacokinetic/pharmacodynamic modeling; requires SimBiology
  - **R03** Forensic Chemometrics — mixture deconvolution and classification; requires Statistics and ML Toolbox + Parallel Computing Toolbox
  - **R04** Protein-Ligand Analysis † — PDB parsing and binding-site analysis; requires Bioinformatics Toolbox
  - **R05** Molecular Language Model: SMILES Generation — character-level RNN generative model; requires Deep Learning Toolbox
  - **R06** REINFORCE Molecular Design — policy-gradient de novo design; requires Deep Learning Toolbox + Reinforcement Learning Toolbox
  - **R07** Metabolomics † — untargeted metabolomics workflow; requires Bioinformatics Toolbox + SimBiology
  - **R08** Protein-Ligand Docking Simulation ‡ — automated docking via AutoDock Vina; MATLAB Online only (Track 1: meeko + vina + pdbfixer)
  - **R09** GNN Molecular Property Prediction § — message-passing GNN for property regression; requires Deep Learning Toolbox + PyTorch stack
  - **R10** ChemBERTa Transfer Learning § — HuggingFace transformer fine-tuning for SMILES; requires Deep Learning Toolbox + PyTorch stack

  > **†** Requires `emk.setup.installExtra("biopython")` before first run (Track 1 add-on).
  > **‡** MATLAB Online only (Windows Desktop unsupported: no Windows PyPI wheel for vina; pdbfixer's openmm blocked by Smart App Control). Setup: set `cfg.optionalLibraries.meeko/vina/pdbfixer = true` in `main_rdkit.m`, then run `installOnline(Config=cfg)`.
  > **§** Requires PyTorch + HuggingFace stack. Install in order: `torch` → `torch_geometric` → `transformers` → `datasets`. R10 requires R09's torch environment.

**README**
- Added "Open in MATLAB Online" badge to both English and Japanese READMEs — opens the full repository in MATLAB Online with one click

### Changed

- **Analytics (A01–A10) English** — Applied Step 2 English cultural adaptation (idiomatic phrasing, contextual rewrites throughout); fixed `logInfo` argument order

### Removed

- `emk.mol.randomSmiles`, `emk.descriptor.molWeight`, `qed`, `saScore`, `bcut`, `fragmentCount`, and `emk.scaffold.genericMurcko`. They were thin wrappers over a single RDKit call. Replacements are in `docs/cookbook.md`; `emk.descriptor.calculate(mol, "MolWt")` replaces `molWeight`.
- Answer scripts for Analytics modules (`examples/*/analytics/answers/`) — removed from distribution

---

## [1.2.0] - 2026-06-09

### Added

**Tutorial content**
- **Layer 3: Analytics (A01–A10)** — 10 analytical tutorials (Japanese & English, 30–60 min each).
  Requires Statistics and ML Toolbox (A01–A04, A07–A09), Deep Learning Toolbox (A05),
  Curve Fitting Toolbox (A06), and Optimization Toolbox (A09–A10, optional).
  All 10 modules run on MATLAB Online Basic (free tier).
  - **A01** Chemical Space Mapping by PCA — dimensionality reduction, chemical space visualization
  - **A02** Molecular Clustering — hierarchical clustering, structural similarity grouping
  - **A03** QSAR Regression — LogP prediction, regression model evaluation
  - **A04** Drug Classification — SVM / Random Forest, ROC curve analysis
  - **A05** Neural Network Property Prediction — feedforward NN, property regression
  - **A06** Dose-Response Curve Fitting — Hill equation, EC50 estimation
  - **A07** Scaffold Analysis & R-Group Decomposition — medicinal chemistry analytics
  - **A08** Mass Spectrometry × Cheminformatics — isotope pattern matching, MS annotation
  - **A09** PFAS & Environmental Screening — SMARTS-based screening, Pareto optimization
  - **A10** Lead Optimization — multi-objective optimization, Derringer-Suich desirability
  - Answer scripts for all Analytics modules (`examples/*/analytics/answers/`)

---

## [1.1.0] - 2026-05-31

### Added

**Tutorial content**
- **Layer 2: Application Stories (S01–S07)** — 7 story-based tutorials (Japanese & English, 20–40 min each).
  All modules require Base MATLAB only (no additional Toolboxes).
  - **S01** Finding Caffeine's Molecular Cousins — similarity search, top-N ranking
  - **S02** Drug-likeness Filter — Lipinski's Rule of Five
  - **S03** Structural Alert Detection for Safety Screening — SMARTS batch matching
  - **S04** Virtual Screening Workflow — fingerprint similarity, Top-N filtering
  - **S05** Unknown Compound Identification Challenge — forensic chemistry scenario
  - **S06** Search Compounds on PubChem — PUG REST API integration
  - **S07** Analyze ChEMBL Activity Data — bioactivity retrieval and analysis
  - Answer scripts for all Stories modules (`examples/*/stories/answers/`)

**Core API**
- `resolveProjectRoot()` (`src/util/resolveProjectRoot.m`) — Three-stage fallback for stable
  project root detection across Windows Desktop, MATLAB MCP, and MATLAB Online environments.

### Changed

- **Foundation (F01–F06) Section 0** — Replaced per-file inline root-detection block (~25 lines)
  with a concise 9-line template using `resolveProjectRoot()`. MATLAB Online path resolution is now stable.

---

## [1.0.0] - 2026-05-25

Initial public release. Includes the **Layer 1 Foundation** tutorial series (F01–F06)
and the complete `emk.*` API for RDKit-based Chemoinformatics from MATLAB.

### Added

**Core API (`src/+emk/`)**
- `emk.setup.install()` — One-command Embedded Python 3.10 + RDKit deployment for Windows Desktop
- `emk.setup.installOnline()` — Automated RDKit setup for MATLAB Online via `get-pip.py` bootstrap
- `emk.setup.initPython()` — Platform-aware `pyenv` configuration (OutOfProcess mode)
- `emk.setup.verify()` — Non-throwing Python/RDKit status check
- `emk.setup.installExtra()` — Track 1 optional library installer (pubchempy, mordred, biopython, torch, etc.)
- `emk.setup.useExternal()` — Track 2 external CPython connector for GPL libraries
- `emk.setup.validate()` — Installed library diagnostics table
- `emk.setup.recipe()` — Per-library installation guide display
- `emk.setup.installTrack2()` — Automated venv creation for Track 2 libraries
- `emk.mol.fromSmiles()` — SMILES → RDKit Mol object
- `emk.mol.toSmiles()` — Canonical SMILES from Mol
- `emk.mol.isValid()` — SMILES validity check (non-throwing)
- `emk.mol.hasSubstruct()` — SMARTS substructure matching
- `emk.mol.toStruct()` / `fromStruct()` — Mol serialization (molblock / pickle)
- `emk.mol.toTable()` — Mol array → MATLAB table with descriptors
- `emk.mol.scaffold()` — Bemis-Murcko scaffold extraction
- `emk.descriptor.molWeight()` — Average molecular weight
- `emk.descriptor.calculate()` — 10 standard descriptors (MolWt, LogP, TPSA, HBD/HBA, etc.)
- `emk.descriptor.batchCalculate()` — Batch descriptor calculation → table
- `emk.descriptor.mordred()` / `mordredBatch()` / `mordredNames()` — Mordred 2D descriptors (~1800)
- `emk.fingerprint.morgan()` — Morgan (ECFP) fingerprint (Radius=2, NBits=2048 default)
- `emk.fingerprint.maccs()` — 167-bit MACCS keys fingerprint
- `emk.fingerprint.toArray()` — Fingerprint → MATLAB logical array
- `emk.similarity.tanimoto()` / `dice()` — Pairwise similarity coefficients
- `emk.similarity.rankBy()` — Top-N similarity ranking against a database
- `emk.similarity.matrix()` — N×N symmetric similarity matrix
- `emk.filter.lipinski()` — Lipinski Rule of Five filter with violation count
- `emk.io.readSdf()` / `writeSdf()` — SDF file read/write
- `emk.io.readSmilesList()` — One-SMILES-per-line file reader
- `emk.viz.draw2d()` — 2D structure rendering via RDKit PNG → MATLAB figure
- `emk.db.searchPubchem()` / `pubchemFetch()` — PubChem compound search (REST + PubChemPy)
- `emk.db.searchChembl()` / `searchChemblTarget()` / `getChemblActivity()` — ChEMBL REST search
- `emk.util.isOnline()` — MATLAB Online detection
- `emk.util.benchmarkBatch()` — Throughput measurement utility

**Tutorial content (`examples/`)**
- **F01** Drawing Molecules with SMILES — molecular representation, SMILES syntax
- **F02** Calculating Molecular Properties — MW / LogP / TPSA
- **F03** Introduction to Fingerprints — bit vectors, Morgan vs MACCS
- **F04** Comparing Molecules by Similarity — Tanimoto / Dice
- **F05** Substructure Search — SMARTS pattern matching
- **F06** Reading Molecules from Files — SDF / SMILES file I/O
- Answer scripts for all Foundation modules (`examples/*/foundation/answers/`)
- Both Japanese (`examples/japanese/`) and English (`examples/english/`) versions provided

**Documentation**
- `docs/quickstart.md` — Setup steps & FAQ
- `docs/function_reference.md` — Full API signature reference
- `docs/algorithm_guide.md` — Algorithm rationale & test strategy
- `docs/python_integration.md` — Python integration architecture
- `docs/platform_support.md` — Desktop / Online platform details
- `docs/compliance.md` — License & compliance notes

**Infrastructure**
- `main_rdkit.m` — Section-executable entry point (Ctrl+Enter workflow)
- `config/settings.example.json` — Configuration template
- `data/list/` — Curated sample datasets (CC0 / BSD-3 / CC-BY-SA 3.0)
- `tests/unit/` — `matlab.unittest` class-based test suite
- `tests/smoke/` — Smoke test suite

### Notes

- Requires MATLAB R2025b or later
- Windows Desktop and MATLAB Online supported; macOS / Linux Desktop untested
- Layer 2 (Stories) was released in v1.1.0; Layer 3 (Analytics) in v1.2.0
- Layer 4 (Research) tutorials are planned for v1.3.0
