# Reproducible Research: RP00–RP11

> Full listing of MATLAB reproductions of published Chemoinformatics papers.
> Each reproduction records its software versions and has its own success criteria. RP12 appears in the table, but its code is not published. The Effort and Paper comparison codes are explained in [How to read the ratings](#how-to-read-the-ratings).
> For methods, discussion, and reproduction steps, see the individual `repro/<id>/README.md`.

## Reproduction Index

All numbers below were measured on MATLAB R2026b with Python 3.14 and RDKit 2026.09.3: Windows Desktop on 2026-12-25 (GPU: RTX 3060, used only where noted) and MATLAB Online (Linux, CPU only) on 2026-12-26. The Online column also gives the run time.

| ID | Paper (Year) | Task | Method | Dataset | Result: Desktop | Result: MATLAB Online | Effort | Paper comparison |
|---|---|---|---|---|---|---|---|---|
| [RP00](../repro/rp00_esol/) | Delaney (2004) | Regression (solubility) | Linear regression on physicochemical descriptors | ESOL 1,128 cpds | CV RMSE=1.017, R²=0.765 | same (23 s) | E1 Light | C2 Baseline |
| [RP01](../repro/rp01_esol/) | Delaney (2004) extended | Regression (solubility) | Linear regression + TPSA / QED / SA Score | ESOL 1,128 cpds | CV RMSE=0.978, R²=0.781 | same (18 s) | E1 Light | C2 Baseline |
| [RP02](../repro/rp02_bbbp/) | Wu et al. (2018) MoleculeNet | Classification (BBBP) | ECFP4 (2048-bit) + Logistic Regression (nested CV; scaffold diagnostic) | BBBP 2,039 cpds | ROC-AUC CV=0.914 | same (145 s) | E2 Moderate | C1 Same split |
| [RP03](../repro/rp03_gnn/) (Python) | Yang et al. (2019) | Classification (BBBP) | Graph Convolutional Network (3-layer), PyTorch Geometric | BBBP 2,039 cpds | ROC-AUC CV=0.899 | 0.899 (98 s) | E3 Heavy | C2 Baseline |
| [RP03](../repro/rp03_gnn/) (MATLAB) | Yang et al. (2019) | Classification (BBBP) | 3-layer GCN in MATLAB Deep Learning Toolbox (without batch normalization) | BBBP 2,039 cpds | ROC-AUC CV=0.887 (GPU, 432 s) | 0.887 (CPU, 653 s) | E3 Heavy | C2 Baseline |
| [RP04](../repro/rp04_chemberta/) (main) | Chithrananda et al. (2020) | Classification (BBBP) | ChemBERTa CLS embedding + Logistic Regression (Python) | BBBP 2,039 cpds | ROC-AUC CV=0.927 | same (44 s) | E3 Heavy | C2 Baseline |
| [RP04](../repro/rp04_chemberta/) (MATLAB classifier) | Chithrananda et al. (2020) | Classification (BBBP) | Same embedding; MATLAB `fitclinear`, or ONNX inference in MATLAB (f1a) | BBBP 2,039 cpds | ROC-AUC CV=0.914 | same (30 s; f1a 377 s) | E3 Heavy | C2 Baseline |
| [RP05](../repro/rp05_shap/) | Rodriguez-Perez & Bajorath (2020) | Explainability | shap.LinearExplainer + LR model | BBBP 2,039 cpds | ROC-AUC CV=0.910, Spearman ρ=0.927 | same (514 s) | E2 Moderate | C3 No paper number |
| [RP06](../repro/rp06_freesolv/) | Mobley & Guthrie (2014) | Regression (hydration free energy) | Morgan ECFP4 + explicit least-squares Ridge | FreeSolv 642 cpds | RMSE CV=2.102, R² CV=0.699 | same (9 s) | E1 Light | C2 Baseline |
| [RP07](../repro/rp07_lipophilicity/) | Wu et al. (2018) MoleculeNet | Regression (LogD) | Morgan ECFP4 + MATLAB Random Forest (`TreeBagger`) | Lipophilicity 4,200 cpds | pooled OOF RMSE CV=0.846 | same (229 s) | E2 Moderate | C2 Baseline |
| [RP08](../repro/rp08_bace/) | Wu et al. (2018) MoleculeNet | Classification (BACE) | Morgan ECFP4 (2048-bit) + Random Forest (nested scaffold CV) | BACE 1,513 cpds | ROC-AUC CV=0.8755 | same (737 s) | E3 Heavy | C1 Same split |
| [RP09](../repro/rp09_qed/) | Bickerton et al. (2012) | Descriptor validation (QED) | RDKit QED (no ML) | ChEMBL oral drugs, frozen snapshot 1,893 cpds | Tier1=PASS, Tier2 mean=0.530, frac(QED>0.67)=0.332, Tier3=UNVERIFIED | same (10 s) | E1 Light | C3 No paper number |
| [RP10](../repro/rp10_lipinski/) | Lipinski et al. (2001) | Filter validation (Ro5) | RDKit descriptors + `emk.filter.lipinski()` | ChEMBL oral drugs, 1,893 cpds | pass_relaxed=0.919, pass_strict=0.775 | same (14 s) | E1 Light | C3 No paper number |
| [RP11](../repro/rp11_clintox/) | Wu et al. (2018) MoleculeNet | Classification (ClinTox, 2 tasks) | Morgan ECFP4 + MATLAB Logistic Regression (nested stratified CV) | ClinTox 1,480 valid / 1,484 raw cpds | CT_TOX AUC=0.807, FDA AUC=0.820 | same (44 s) | E1 Light | C2 Baseline |
| RP12 (code not published) | Wu et al. (2018) MoleculeNet / NIH Tox21 | Multitask classification (Tox21, 12 tasks) | Morgan ECFP4 + MATLAB Random Forest (`TreeBagger`; paper protocol + CV) | Tox21 7,831 cpds | not re-run on R2026b (earlier result: paper-protocol mean test AUC=0.819, CV mean AUC=0.820) | not run | not rated | not rated |

"same" means the values agree with the Desktop column at the precision shown. At four decimals the Python GCN of RP03 differs slightly (Desktop 0.8985, Online 0.8990). Only the main scripts were re-run; the supplementary diagnostic scripts (for example the RP02, RP06 and RP07 comparisons with scikit-learn) were not.

### Differences from earlier records

Four values differ from the numbers recorded earlier (MATLAB R2026a, RDKit 2024.03.6). The cause is not confirmed; the library versions are the only known change.

| RP | Earlier record | R2026b |
|---|---|---|
| RP01 Model B | CV RMSE=0.980, R²=0.780 | CV RMSE=0.978, R²=0.781 |
| RP03 Python | ROC-AUC CV=0.904 | ROC-AUC CV=0.899 (within 1σ) |
| RP08 | ROC-AUC CV=0.8815 | ROC-AUC CV=0.8755 |
| RP10 | pass_relaxed=0.914 | pass_relaxed=0.919 |

### Comparison with the papers

The "Result" columns above are EasyMolKit's own measurements. This table sets them next to the numbers the papers report, and says whether the protocol is the same. The PASS marks in each README are operational lower bounds set by EasyMolKit, not thresholds taken from the papers.

| RP | Paper value (protocol) | EasyMolKit value (protocol) | Same protocol? | Runs in Python (main path) |
|---|---|---|---|---|
| RP00 | R² 0.72 (in-sample, 2,874 cpds); R² 0.55 (blind test, 528 cpds) | R² 0.765 (5-fold CV) | No | RDKit descriptors; model in MATLAB |
| RP01 | R² 0.72 and 0.69 (in-sample) | R² 0.781 (5-fold CV) | No | RDKit descriptors; model in MATLAB |
| RP02 | ROC-AUC 0.699 (Wu et al. Table 6, Logreg, scaffold split, single test set) | 0.683 (fixed scaffold 80/10/10, test); 0.878 (scaffold 5-fold CV); 0.914 (random nested CV) | Yes for 0.683 only | RDKit and scikit-learn (the main model) |
| RP03 | Not compared (the paper's model is a directed MPNN; this RP uses a GCN) | ROC-AUC 0.899 (Python), 0.887 (MATLAB) | No | Python: PyTorch Geometric; MATLAB: RDKit only |
| RP04 | ROC-AUC 0.643 (ChemBERTa 10M, fine-tuned, scaffold 80/10/10) | 0.927 / 0.914 (frozen embedding + classifier, random CV) | No | transformers (embedding); classifier in Python or MATLAB |
| RP05 | None (the paper does not apply SHAP to logistic regression) | Spearman ρ 0.927 (linear SHAP versus the reference) | No | shap and scikit-learn |
| RP06 | RMSE 1.74 (MoleculeNet, XGBoost, random split) | RMSE 2.102 (Ridge, 5-fold CV) | No (different model) | RDKit fingerprints; model in MATLAB |
| RP07 | RMSE 0.799 (MoleculeNet, XGBoost, random split) | RMSE 0.846 (Random Forest, pooled OOF CV) | No (different model) | RDKit fingerprints; model in MATLAB |
| RP08 | ROC-AUC 0.867 (Wu et al. Table 3, Random Forest, scaffold split, test) | 0.8697 (fixed scaffold 80/10/10, test); 0.8755 (nested scaffold CV) | Yes for 0.8697 | RDKit and scikit-learn (the main model) |
| RP09 | Tier 3 not compared (UNVERIFIED) | Tier 1 PASS | Not applicable | RDKit (no ML) |
| RP10 | No numeric value to compare (rule definition) | pass_relaxed 0.919 | Not applicable | RDKit |
| RP11 | ROC-AUC 0.722 (Wu et al. Table 6, one aggregate over the two tasks) | 0.807 / 0.820 (two tasks, nested stratified CV) | No (different granularity) | RDKit fingerprints; model in MATLAB |

Two comparisons use the paper's own split scheme: RP02 (0.683 against 0.699) and RP08 (0.8697 against 0.867). Both are comparisons under the same split scheme; preprocessing and the choice of hyperparameters may still differ from the papers, so they are not claimed as exact reproductions. Every other row is a baseline built with the same family of method on public data. No row has been reproduced without Python: the featurization (RDKit) runs in Python in every RP, and the main model runs in Python for RP02, RP03 (Python), RP04, RP05 and RP08.

### Who does what (measured, not ranked)

- **Featurization** (SMILES to fingerprints, descriptors and graphs) uses RDKit, which runs in Python, in every reproduction. The statistics and the classical models of RP00, RP01, RP06, RP07 and RP11 run in MATLAB; the main model of RP02 and RP08 runs in scikit-learn.
- **GCN** (RP03): the MATLAB Deep Learning Toolbox 3-layer GCN reaches AUC = 0.887 ± 0.015 against Python 0.899 ± 0.017 (Δ = −0.011 < 1σ, a practical tie); graph featurization needs Python.
- **LLM embedding** (RP04): Python tokenizes, MATLAB runs ONNX inference and logistic regression, AUC = 0.914 ± 0.009 with the classifier in MATLAB (Python classifier: 0.927 ± 0.011; the two paths also differ in folds and regularization, see RP04); ONNX fidelity confirmed (the two ONNX paths give the same AUC, 0.9137).
- **SHAP** (RP05): linear SHAP in MATLAB agrees with Python (Spearman ρ = 0.927 at C=1.0 and 0.836 at C=0.10); `TreeExplainer` / `KernelExplainer` of the `shap` library are not available in MATLAB.

**Settings that matter when you train a linear model in MATLAB (RP02, RP05):**

1. Use the `lbfgs` solver explicitly — the default SGD solver fails on high-dimensional sparse features
2. Set the regularization scale explicitly — `Lambda = 1/n` (MATLAB) ≡ `C ≈ n` (sklearn) give equivalent performance despite opposite conventions
3. Preprocessing (SMILES → fingerprints) requires RDKit; only the ML training step runs in MATLAB

### How the numbers are aggregated

The "CV" values of different reproductions are not computed in exactly the same way. Read them as follows before setting two reproductions side by side.

| RP | Mean and spread of the CV result | Standard deviation (spread across folds) |
|---|---|---|
| RP00 | RMSE and R² pooled over all out-of-fold predictions (the fold average is only a reference) | sample (ddof=1), MATLAB |
| RP01 | mean of the fold values | sample (ddof=1), MATLAB |
| RP02 | mean of the outer-fold AUC | sample (ddof=1), Python; recorded in `metrics.json` |
| RP03 | mean of the fold AUC | Python: population (ddof=0); MATLAB: sample (ddof=1) |
| RP04 | mean of the fold AUC | Python: population (ddof=0); MATLAB: sample (ddof=1) |
| RP05 | mean of the fold AUC | Python: population (ddof=0) |
| RP06 | mean of the fold values | sample (ddof=1), MATLAB |
| RP07 | RMSE and R² pooled over all out-of-fold predictions (the acceptance check uses the pooled RMSE) | sample (ddof=1), MATLAB |
| RP08 | mean of the fold AUC | sample (ddof=1), Python |
| RP11 | mean of the fold AUC | sample (ddof=1), MATLAB |

- The population standard deviation of 5 folds is smaller than the sample one by a factor of 1.12. The RP03 Python value (0.0172) would be about 1.12 times larger as a sample standard deviation; the statement that the GCN difference (Δ = −0.011) is within 1σ holds under either definition.
- Pooled and fold-average values of the same model differ slightly, so RP00 (pooled) and RP01 (fold average) are not exactly like-for-like even for the same four descriptors.
- RP04: the Python path and the MATLAB path also differ in the fold assignment and in the regularization strength (see `repro/rp04_chemberta/README.md`), so the difference between them is not a pure classifier effect.
- For RP03, RP04 and RP05, `metrics.json` does not record which definition of the standard deviation was used; use this table.

### Data and how it is pinned

| Data | Used by | Obtained | Check |
|---|---|---|---|
| ChEMBL oral drugs (`data/benchmark/chembl_oral_drugs.csv`) | RP09, RP10 | Bundled with the repository | RP09 stops on a SHA-256 mismatch; RP10 records the hash |
| ESOL (DeepChem) | RP00, RP01 | Downloaded on first use | Hash recorded, not compared |
| BBBP (DeepChem) | RP02 to RP05 | Downloaded on first use | None |
| FreeSolv (DeepChem) | RP06 | Downloaded on first use | None |
| Lipophilicity (DeepChem) | RP07 | Downloaded on first use | Hash recorded, not compared |
| BACE (DeepChem) | RP08 | Downloaded on first use | Compared with a pinned SHA-256; a mismatch is reported as a fatal diagnostic |
| ClinTox (DeepChem) | RP11 | Downloaded on first use | Stops on a mismatch with a pinned SHA-256 |
| `seyonec/ChemBERTa-zinc-base-v1` (Hugging Face) | RP04 | Downloaded on first use | No revision specified |

The DeepChem files carry no version number, and a downloaded file is kept in `data/benchmark/`. Where no comparison is made, a change on the provider's side is not detected by the script, and the numbers can differ from the tables above. The diagnostic script `rp07_primary_source_check` also reads files from the `master` branch of DeepChem on GitHub.

### Running on MATLAB Online

- Install the Python libraries first with `emk.setup.installExtra("repro")` (about 2 minutes, about 1.9 GB in `~/emk_site`). The folder is deleted when the session ends, so repeat the installation in each session.
- RP03 (MATLAB) takes about 11 minutes on the CPU (about 7 minutes with a GPU on Desktop).
- RP05: the exploratory `shapley()` study (F3) stops at `n_eval` = 1 because the projected time exceeds its 600 s budget. The logistic-regression and linear-SHAP results are not affected.
- RP04: Hugging Face is reachable, and the support package "Deep Learning Toolbox Converter for ONNX Model Format" (needed by `rp04_chemberta_f1a.m`) is already installed.
- RP09 and RP10 read the bundled CSV, so no data download is needed for them.
- All of RP00–RP11 run in about 50 minutes in total, excluding the installation.

## How to read the ratings

Each reproduction carries two ratings. They describe what a reader has to do and what was compared; neither says that MATLAB or Python is better. Readers do not write Python: every reproduction is started from a MATLAB script, which calls Python internally where needed (the table "Comparison with the papers" shows which parts run in Python).

**Effort: how hard is it to try?** The heavier of the installation and the run time. The run time is the main script, the longer of Desktop and MATLAB Online.

| Code | Installation | Run time | Reproductions |
|---|---|---|---|
| E1 Light | `emk.setup.install` only (RDKit) | within 1 min | RP00, RP01, RP06, RP09, RP10, RP11 |
| E2 Moderate | plus small extras such as scikit-learn or shap | within 10 min | RP02, RP05, RP07 |
| E3 Heavy | plus PyTorch, PyTorch Geometric or transformers (about 1.9 GB for the whole `repro` group) | over 10 min | RP03, RP04, RP08 |

RP07 is E2 because of its run time, and RP08 is E3 because of its run time (737 s on MATLAB Online). The size of each package alone has not been measured.

**Paper comparison: how far can the result be set beside the paper?**

| Code | Meaning | Reproductions |
|---|---|---|
| C1 Same split | The numbers were set side by side under the paper's own split scheme | RP02, RP08 |
| C2 Baseline | A method of the same family was rebuilt on public data; the paper's number is a reference under different conditions | RP00, RP01, RP03, RP04, RP06, RP07, RP11 |
| C3 No paper number | There is no number to compare (a definition or rule check, or a method the paper does not use) | RP05, RP09, RP10 |

No reproduction is called an exact reproduction. The PASS mark in each README is a lower bound that EasyMolKit set for itself, not a threshold from the paper.
