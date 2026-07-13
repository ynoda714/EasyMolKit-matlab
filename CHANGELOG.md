# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [Unreleased]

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

**M-REPRO-SCALE2: RP08窶迭P09 public release**

- `repro/rp08_bace/` 窶・MoleculeNet BACE classification with Morgan ECFP4 + `sklearn.RandomForestClassifier` and nested scaffold `GroupKFold` cross-validation. Representative validated result: nested scaffold CV ROC-AUC=`0.8815` (RF03 PASS, lower bound `0.78`); a DeepChem-like fixed scaffold 80/10/10 comparison gives test ROC-AUC=`0.8697`, close to the paper's reported Random Forest value `0.867`.
- `repro/rp09_qed/` 窶・reassesses the QED workflow around Bickerton et al. (2012) on a frozen modern ChEMBL oral-drug snapshot, restructured around an explicit Tier1/Tier2/Tier3 evidence framework. Tier 1 (implementation sanity): PASS. Tier 2 (descriptive statistics, `n=1893`): `qed_mean=0.5300`, `qed_median=0.5482`, `frac(QED>0.67)=0.332`. Tier 3 (paper-level reproduction): intentionally `UNVERIFIED`.
- `CITATION.cff` 窶・repository citation metadata for GitHub and downstream tools.

### Fixed

**RP00窶迭P07 documentation corrections (primary-source literature-fidelity audit)**

- `repro/rp02_bbbp/` 窶・corrected method description from "Scaffold 5-fold" to nested CV with scaffold split kept as a diagnostic only; corrected headline ROC-AUC from `0.883` to `0.914` (in-sample vs held-out comparison-regime mismatch)
- `repro/rp03_gnn/` 窶・corrected headline ROC-AUC from `0.915` to `0.904` (stale value from an earlier run)
- `repro/rp05_shap/` 窶・corrected Spearman ﾏ・from `0.902` to `0.927` (stale cross-RP constant)
- `docs/tutorials.md` / `docs/ja/tutorials.ja.md` 窶・synced the RP02 method/metric row and added RP06窶迭P09 rows

### Changed

**v1.4.3 release-prep documentation sync**

- `docs/repro.md` / `docs/ja/repro.ja.md` 窶・reproduction index expanded from RP00窶迭P07 to RP00窶迭P09
- `README.md` / `docs/ja/README.ja.md` 窶・reproduction count updated from 8 to 10 papers; added a "Repository Essentials" section (quickstart, LICENSE, CONTRIBUTING.md, CITATION.cff) and Japanese-README parity for it; corrected the RP09 fresh-clone note to reflect that the ChEMBL oral-drug CSV is a gitignored local cache (populated via `RP09_REFRESH_DATASET=true`), not a committed file
- `repro/rp09_qed/README.md` / `README.jp.md` 窶・corrected "committed frozen CSV" claims to describe the actual gitignored local-cache behavior, and added an explicit fresh-clone first-run step

---

## [1.4.2] - 2026-07-04

### Added

**M-REPRO-SCALE1: RP06窶迭P07 public release**

- `repro/rp06_freesolv/` 窶・FreeSolv hydration free energy regression with Morgan ECFP4 + explicit least-squares Ridge in MATLAB. Representative validated result: RMSE CV=`2.1021 +/- 0.3866`, R2 CV=`0.6985 +/- 0.0292` (RF03 PASS).
- `repro/rp07_lipophilicity/` 窶・MoleculeNet Lipophilicity regression with Morgan ECFP4 + MATLAB `TreeBagger`. Representative validated result: pooled OOF RMSE CV=`0.8464` (RF03 PASS).

### Changed

**v1.4.2 release-prep documentation sync**

- `docs/repro.md` 窶・public English reproduction index expanded from RP00窶迭P05 to RP00窶迭P07, with RP06/RP07 summary metrics aligned to the validated READMEs
- `docs/ja/repro.ja.md` 窶・public Japanese reproduction index expanded from RP00窶迭P05 to RP00窶迭P07
- `repro/Template.md` / `repro/Template.jp.md` 窶・template header notes aligned with the RP00窶迭P07 public release set

---

## [1.4.1] - 2026-07-01

### Added

**M-REPRO-REFINE: MATLAB capability extensions for RP02窶迭P05**

Post-v1.4.0 comparison experiments extending the MATLAB-side implementation of each reproduction entry.

- **RP02** `r1b_solver.m` 窶・fitclinear solver/convergence comparison (R1-B): scans sgd / sparsa / lbfgs ﾃ・IterationLimit to isolate the source of the AUC gap identified in R1. Confirms lbfgs as the effective solver choice.
- **RP02** `r1c_matlab_nested_cv.m` 窶・MATLAB nested CV with fitclinear lbfgs (R1-C): outer folds matched to sklearn; inner stratified 3-fold for Lambda selection. Result: AUC=0.9084 vs sklearn 0.9143 (gap=0.0058, practical tie 竊・Zone B).
- **RP03** `rp03_gnn_matlab.m` / `rp03_gnn_matlab_core.m` 窶・MATLAB Deep Learning Toolbox GCN (R2): 3-layer GCNConv-equivalent trained on BBBP. AUC=0.8872ﾂｱ0.0151 vs Python 0.9038ﾂｱ0.0203 (ﾎ・竏・.017 < 1ﾏ・竊・Zone C confirmed).
- **RP04** `rp04_chemberta_f1.m` 窶・F1-b: Python ChemBERTa embeddings 竊・MATLAB fitclinear LR. AUC=0.9138ﾂｱ0.0088 (RF03 PASS, Zone C).
- **RP04** `rp04_chemberta_f1a.m` 窶・F1-a: MATLAB ONNX inference + fitclinear LR (Python handles tokenization only). AUC=0.9138, identical to F1-b; ONNX fidelity confirmed (Zone C).
- **RP05** F2 analytical SHAP added to `rp05_shap.m` 窶・MATLAB closed-form linear SHAP vs Python `shap.LinearExplainer(C=1.0)`. Spearman ﾏ・0.9274 竕･ 0.85 threshold 竊・Zone B confirmed.
- **RP05** F3 SHAP benchmarking added to `rp05_shap.m` 窶・MATLAB `shapley` + TreeBagger RF; exploratory mode (`n_eval=[1,2,4]`, single repeat). Runtime guardrail triggered (projected >20 min); Zone D/B determination pending.

### Changed

**Documentation corrections and clarifications for RP00窶迭P05**

Post-v1.4.0 README improvements applied to all six reproduction entries.

- **RP00**: ESOL metrics and lock metadata clarified; descriptor definitions and tolerance rationale documented
- **RP01**: Validated RMSE details confirmed (Model A CV RMSE=1.017, Model B CV RMSE=0.980); TPSA sign diagnostic documented
- **RP02**: `README.en.md` renamed to `README.md`; provenance and molecule count (2,039) clarified
- **RP03**: Bilingual README aligned with validated run metadata and pinned artifact references
- **RP04**: Artifact provenance and ONNX pipeline description updated
- **RP05**: SHAP artifact references and validated run metadata updated

**Reproducibility templates**

- `repro/TEMPLATE.en.md` renamed to `repro/Template.md`
- `repro/Template.jp.md` added 窶・Japanese companion template for new reproduction entries

**Japanese companion READMEs**

- `README.jp.md` added for RP00窶迭P05 (bilingual coverage complete)

---

## [1.4.0] - 2026-06-22

### Fixed

**Post-audit corrections for RP00窶迭P05** (applied before v1.4.0 release; pre-release tag moved to HEAD)

- **RP00**: calibration run added, OOF Rﾂｲ metric corrected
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
| RP00 | Delaney (2004) ESOL 窶・aqueous solubility | Linear regression on physicochemical descriptors | CV RMSE=1.017, Rﾂｲ=0.762 | PASS |
| RP01 | Delaney (2004) ESOL 窶・extended with L05 descriptors | Linear regression + TPSA / QED / SA Score | CV RMSE=0.980, Rﾂｲ=0.780 | PASS |
| RP02 | Wu et al. (2018) MoleculeNet BBBP baseline | Morgan FP (ECFP4) + Random Forest | ROC-AUC CV=0.883 | PASS |
| RP03 | Yang et al. (2019) GNN on BBBP | Graph Convolutional Network (Chemprop-style) | ROC-AUC CV=0.915 | PASS |
| RP04 | Chithrananda et al. (2020) ChemBERTa | Frozen CLS embedding + Logistic Regression | ROC-AUC CV=0.927 | PASS |
| RP05 | SHAP explainability on BBBP | shap.LinearExplainer + BBBP LR model | ROC-AUC CV=0.909, Spearman ﾏ・0.902 | PASS |

Each `repro/rp*/` directory contains: `rp*.m` (MATLAB entry), `rp*_core.py` (where required),
`README.md` (canonical English context, method, results), optional `README.jp.md`, and `lock_template.json` (RF02 version snapshot).

**Reproducibility infrastructure (RF01窶迭F04)**
- `emk.setup.snapshot()` 窶・capture current environment for RF02 version lock (matlab / python / rdkit / toolboxes / timestamp)
- `emk.setup.lockfile(snap, path)` / `emk.setup.lockfile(path)` 窶・save / load RF02 lock JSON
- `emk.setup.verifyLock(lockRef)` 窶・compare current environment to a saved lock 竊・`.pass` `.details` `.warnings`
- `emk.repro.verify(result, criteria)` 窶・assert reproduction success against RF03 numeric criteria
- `repro/Template.md` / `repro/Template.jp.md` 窶・standardised bilingual templates for new reproduction entries

**New `emk.*` modules (M-INFRA library expansion)**
- `emk.scaffold.genericMurcko(mol)` 窶・Generic Murcko scaffold (all atoms C, all bonds single)
- `emk.scaffold.brics(mol)` 窶・BRICS fragment decomposition 竊・SMILES string array
- `emk.scaffold.rgroup(mols, coreSmiles)` 窶・R-group decomposition 竊・`[table, unmatchedIdx]`
- `emk.dataset.esol()` / `freesolv()` / `bbbp()` / `tox21()` 窶・benchmark dataset loaders with local cache
- `emk.descriptor.qed(mol)` 窶・QED drug-likeness score 竏・[0,1]
- `emk.descriptor.saScore(mol)` 窶・SA (Synthetic Accessibility) Score 竏・[1,10]
- `emk.descriptor.bcut(mol)` 窶・BCUT2D descriptors 竊・`double(1,8)`
- `emk.descriptor.fragmentCount(mol)` 窶・ring and functional group fragment counts 竊・struct
- `emk.filter.veber(tbl)` 窶・Veber oral bioavailability filter
- `emk.filter.pains(tbl)` 窶・PAINS structural alert filter (RDKit FilterCatalog)
- `emk.filter.reos(tbl)` 窶・REOS medicinal chemistry filter
- `emk.cluster.butina(fps, cutoff)` 窶・Butina sphere-exclusion clustering
- `emk.diversity.pick(fps, n)` 窶・MaxMin diverse subset selection
- `emk.conformer.embed(mol)` / `optimize(mol)` 窶・3D conformer generation and force-field optimization
- `emk.shape.compare(mol1, mol2)` 窶・3D shape similarity (protrude distance)

**Tests**
- `tests/unit/TestScaffold.m` 窶・`emk.scaffold.*` unit tests
- `tests/unit/TestDataset.m` 窶・`emk.dataset.*` unit tests
- `tests/unit/TestCluster.m` 窶・`emk.cluster.*` unit tests
- `tests/unit/TestDiversity.m` 窶・`emk.diversity.*` unit tests
- `tests/unit/TestConformer.m` 窶・`emk.conformer.*` unit tests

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
  - IT policy blocking executable downloads 窶・MATLAB Online recommended as an alternative
  - Antivirus quarantine of Python binaries 窶・whitelist `python_env/` or use MATLAB Online

---

## [1.3.0] - 2026-06-16

### Added

**Tutorial content**
- **Layer 4: Research (R01窶迭10)** 窶・10 research-level tutorials (Japanese & English, 30窶・0 min each).
  - **R01** Large-scale Similarity Screening (GPU) 窶・GPU-accelerated batch Tanimoto; requires Parallel Computing Toolbox (GPU); CPU fallback on MATLAB Online
  - **R02** PK/PD Simulation 窶・pharmacokinetic/pharmacodynamic modeling; requires SimBiology
  - **R03** Forensic Chemometrics 窶・mixture deconvolution and classification; requires Statistics and ML Toolbox + Parallel Computing Toolbox
  - **R04** Protein-Ligand Analysis 窶 窶・PDB parsing and binding-site analysis; requires Bioinformatics Toolbox
  - **R05** Molecular Language Model: SMILES Generation 窶・character-level RNN generative model; requires Deep Learning Toolbox
  - **R06** REINFORCE Molecular Design 窶・policy-gradient de novo design; requires Deep Learning Toolbox + Reinforcement Learning Toolbox
  - **R07** Metabolomics 窶 窶・untargeted metabolomics workflow; requires Bioinformatics Toolbox + SimBiology
  - **R08** Protein-Ligand Docking Simulation 窶｡ 窶・automated docking via AutoDock Vina; MATLAB Online only (Track 1: meeko + vina + pdbfixer)
  - **R09** GNN Molecular Property Prediction ﾂｧ 窶・message-passing GNN for property regression; requires Deep Learning Toolbox + PyTorch stack
  - **R10** ChemBERTa Transfer Learning ﾂｧ 窶・HuggingFace transformer fine-tuning for SMILES; requires Deep Learning Toolbox + PyTorch stack

  > **窶** Requires `emk.setup.installExtra("biopython")` before first run (Track 1 add-on).
  > **窶｡** MATLAB Online only (Windows Desktop unsupported: no Windows PyPI wheel for vina; pdbfixer's openmm blocked by Smart App Control). Setup: set `cfg.optionalLibraries.meeko/vina/pdbfixer = true` in `main_rdkit.m`, then run `installOnline(Config=cfg)`.
  > **ﾂｧ** Requires PyTorch + HuggingFace stack. Install in order: `torch` 竊・`torch_geometric` 竊・`transformers` 竊・`datasets`. R10 requires R09's torch environment.

**README**
- Added "Open in MATLAB Online" badge to both English and Japanese READMEs 窶・opens the full repository in MATLAB Online with one click

### Changed

- **Analytics (A01窶鄭10) English** 窶・Applied Step 2 English cultural adaptation (idiomatic phrasing, contextual rewrites throughout); fixed `logInfo` argument order

### Removed

- Answer scripts for Analytics modules (`examples/*/analytics/answers/`) 窶・removed from distribution

---

## [1.2.0] - 2026-06-09

### Added

**Tutorial content**
- **Layer 3: Analytics (A01窶鄭10)** 窶・10 analytical tutorials (Japanese & English, 30窶・0 min each).
  Requires Statistics and ML Toolbox (A01窶鄭04, A07窶鄭09), Deep Learning Toolbox (A05),
  Curve Fitting Toolbox (A06), and Optimization Toolbox (A09窶鄭10, optional).
  All 10 modules run on MATLAB Online Basic (free tier).
  - **A01** Chemical Space Mapping by PCA 窶・dimensionality reduction, chemical space visualization
  - **A02** Molecular Clustering 窶・hierarchical clustering, structural similarity grouping
  - **A03** QSAR Regression 窶・LogP prediction, regression model evaluation
  - **A04** Drug Classification 窶・SVM / Random Forest, ROC curve analysis
  - **A05** Neural Network Property Prediction 窶・feedforward NN, property regression
  - **A06** Dose-Response Curve Fitting 窶・Hill equation, EC50 estimation
  - **A07** Scaffold Analysis & R-Group Decomposition 窶・medicinal chemistry analytics
  - **A08** Mass Spectrometry ﾃ・Cheminformatics 窶・isotope pattern matching, MS annotation
  - **A09** PFAS & Environmental Screening 窶・SMARTS-based screening, Pareto optimization
  - **A10** Lead Optimization 窶・multi-objective optimization, Derringer-Suich desirability
  - Answer scripts for all Analytics modules (`examples/*/analytics/answers/`)

---

## [1.1.0] - 2026-05-31

### Added

**Tutorial content**
- **Layer 2: Application Stories (S01窶鉄07)** 窶・7 story-based tutorials (Japanese & English, 20窶・0 min each).
  All modules require Base MATLAB only (no additional Toolboxes).
  - **S01** Finding Caffeine's Molecular Cousins 窶・similarity search, top-N ranking
  - **S02** Drug-likeness Filter 窶・Lipinski's Rule of Five
  - **S03** Structural Alert Detection for Safety Screening 窶・SMARTS batch matching
  - **S04** Virtual Screening Workflow 窶・fingerprint similarity, Top-N filtering
  - **S05** Unknown Compound Identification Challenge 窶・forensic chemistry scenario
  - **S06** Search Compounds on PubChem 窶・PUG REST API integration
  - **S07** Analyze ChEMBL Activity Data 窶・bioactivity retrieval and analysis
  - Answer scripts for all Stories modules (`examples/*/stories/answers/`)

**Core API**
- `resolveProjectRoot()` (`src/util/resolveProjectRoot.m`) 窶・Three-stage fallback for stable
  project root detection across Windows Desktop, MATLAB MCP, and MATLAB Online environments.

### Changed

- **Foundation (F01窶擢06) Section 0** 窶・Replaced per-file inline root-detection block (~25 lines)
  with a concise 9-line template using `resolveProjectRoot()`. MATLAB Online path resolution is now stable.

---

## [1.0.0] - 2026-05-25

Initial public release. Includes the **Layer 1 Foundation** tutorial series (F01窶擢06)
and the complete `emk.*` API for RDKit-based Chemoinformatics from MATLAB.

### Added

**Core API (`src/+emk/`)**
- `emk.setup.install()` 窶・One-command Embedded Python 3.10 + RDKit deployment for Windows Desktop
- `emk.setup.installOnline()` 窶・Automated RDKit setup for MATLAB Online via `get-pip.py` bootstrap
- `emk.setup.initPython()` 窶・Platform-aware `pyenv` configuration (OutOfProcess mode)
- `emk.setup.verify()` 窶・Non-throwing Python/RDKit status check
- `emk.setup.installExtra()` 窶・Track 1 optional library installer (pubchempy, mordred, biopython, torch, etc.)
- `emk.setup.useExternal()` 窶・Track 2 external CPython connector for GPL libraries
- `emk.setup.validate()` 窶・Installed library diagnostics table
- `emk.setup.recipe()` 窶・Per-library installation guide display
- `emk.setup.installTrack2()` 窶・Automated venv creation for Track 2 libraries
- `emk.mol.fromSmiles()` 窶・SMILES 竊・RDKit Mol object
- `emk.mol.toSmiles()` 窶・Canonical SMILES from Mol
- `emk.mol.isValid()` 窶・SMILES validity check (non-throwing)
- `emk.mol.hasSubstruct()` 窶・SMARTS substructure matching
- `emk.mol.toStruct()` / `fromStruct()` 窶・Mol serialization (molblock / pickle)
- `emk.mol.toTable()` 窶・Mol array 竊・MATLAB table with descriptors
- `emk.mol.scaffold()` 窶・Bemis-Murcko scaffold extraction
- `emk.descriptor.molWeight()` 窶・Average molecular weight
- `emk.descriptor.calculate()` 窶・10 standard descriptors (MolWt, LogP, TPSA, HBD/HBA, etc.)
- `emk.descriptor.batchCalculate()` 窶・Batch descriptor calculation 竊・table
- `emk.descriptor.mordred()` / `mordredBatch()` / `mordredNames()` 窶・Mordred 2D descriptors (~1800)
- `emk.fingerprint.morgan()` 窶・Morgan (ECFP) fingerprint (Radius=2, NBits=2048 default)
- `emk.fingerprint.maccs()` 窶・167-bit MACCS keys fingerprint
- `emk.fingerprint.toArray()` 窶・Fingerprint 竊・MATLAB logical array
- `emk.similarity.tanimoto()` / `dice()` 窶・Pairwise similarity coefficients
- `emk.similarity.rankBy()` 窶・Top-N similarity ranking against a database
- `emk.similarity.matrix()` 窶・Nﾃ湧 symmetric similarity matrix
- `emk.filter.lipinski()` 窶・Lipinski Rule of Five filter with violation count
- `emk.io.readSdf()` / `writeSdf()` 窶・SDF file read/write
- `emk.io.readSmilesList()` 窶・One-SMILES-per-line file reader
- `emk.viz.draw2d()` 窶・2D structure rendering via RDKit PNG 竊・MATLAB figure
- `emk.db.searchPubchem()` / `pubchemFetch()` 窶・PubChem compound search (REST + PubChemPy)
- `emk.db.searchChembl()` / `searchChemblTarget()` / `getChemblActivity()` 窶・ChEMBL REST search
- `emk.util.isOnline()` 窶・MATLAB Online detection
- `emk.util.benchmarkBatch()` 窶・Throughput measurement utility

**Tutorial content (`examples/`)**
- **F01** Drawing Molecules with SMILES 窶・molecular representation, SMILES syntax
- **F02** Calculating Molecular Properties 窶・MW / LogP / TPSA
- **F03** Introduction to Fingerprints 窶・bit vectors, Morgan vs MACCS
- **F04** Comparing Molecules by Similarity 窶・Tanimoto / Dice
- **F05** Substructure Search 窶・SMARTS pattern matching
- **F06** Reading Molecules from Files 窶・SDF / SMILES file I/O
- Answer scripts for all Foundation modules (`examples/*/foundation/answers/`)
- Both Japanese (`examples/japanese/`) and English (`examples/english/`) versions provided

**Documentation**
- `docs/quickstart.md` 窶・Setup steps & FAQ
- `docs/function_reference.md` 窶・Full API signature reference
- `docs/algorithm_guide.md` 窶・Algorithm rationale & test strategy
- `docs/python_integration.md` 窶・Python integration architecture
- `docs/platform_support.md` 窶・Desktop / Online platform details
- `docs/compliance.md` 窶・License & compliance notes

**Infrastructure**
- `main_rdkit.m` 窶・Section-executable entry point (Ctrl+Enter workflow)
- `config/settings.example.json` 窶・Configuration template
- `data/list/` 窶・Curated sample datasets (CC0 / BSD-3 / CC-BY-SA 3.0)
- `tests/unit/` 窶・`matlab.unittest` class-based test suite
- `tests/smoke/` 窶・Smoke test suite

### Notes

- Requires MATLAB R2025b or later
- Windows Desktop and MATLAB Online supported; macOS / Linux Desktop untested
- Layer 2 (Stories) was released in v1.1.0; Layer 3 (Analytics) in v1.2.0
- Layer 4 (Research) tutorials are planned for v1.3.0

