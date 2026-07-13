# Reproducible Research: RP00–RP11

> Full listing of MATLAB reproductions of published Chemoinformatics papers.
> Each entry has a locked environment snapshot (RF02) and defined success criteria (RF03).
> For methods, discussion, and reproduction steps, see the individual `repro/<id>/README.md`.

## Reproduction Index

| ID | Paper (Year) | Task | Method | Dataset | Result | Zone |
|---|---|---|---|---|---|---|
| [RP00](../repro/rp00_esol/) | Delaney (2004) | Regression (solubility) | Linear regression on physicochemical descriptors | ESOL 1,128 cpds | CV RMSE=1.017, R²=0.762 | A |
| [RP01](../repro/rp01_esol/) | Delaney (2004) extended | Regression (solubility) | Linear regression + TPSA / QED / SA Score | ESOL 1,128 cpds | CV RMSE=0.980, R²=0.780 | A |
| [RP02](../repro/rp02_bbbp/) | Wu et al. (2018) MoleculeNet | Classification (BBBP) | ECFP4 (2048-bit) + Logistic Regression (nested CV; scaffold diagnostic) | BBBP 2,039 cpds | ROC-AUC CV=0.914 | B/C |
| [RP03](../repro/rp03_gnn/) | Yang et al. (2019) | Classification (BBBP) | Graph Convolutional Network (3-layer) | BBBP 2,039 cpds | ROC-AUC CV=0.904 | C |
| [RP04](../repro/rp04_chemberta/) | Chithrananda et al. (2020) | Classification (BBBP) | ChemBERTa CLS embedding + Logistic Regression | BBBP 2,039 cpds | ROC-AUC CV=0.927 | C |
| [RP05](../repro/rp05_shap/) | SHAP analysis on BBBP | Explainability | shap.LinearExplainer + LR model | BBBP 2,039 cpds | ROC-AUC CV=0.909, Spearman ρ=0.927 | B/D |
| [RP06](../repro/rp06_freesolv/) | Mobley & Guthrie (2014) | Regression (hydration free energy) | Morgan ECFP4 + explicit least-squares Ridge | FreeSolv 642 cpds | RMSE CV=2.102, R² CV=0.699 | B/C |
| [RP07](../repro/rp07_lipophilicity/) | Wu et al. (2018) MoleculeNet | Regression (LogD) | Morgan ECFP4 + MATLAB Random Forest (`TreeBagger`) | Lipophilicity 4,200 cpds | pooled OOF RMSE CV=0.846 | B/C |
| [RP08](../repro/rp08_bace/) | Wu et al. (2018) MoleculeNet | Classification (BACE) | Morgan ECFP4 (2048-bit) + Random Forest (nested scaffold CV) | BACE 1,513 cpds | ROC-AUC CV=0.8815 | C |
| [RP09](../repro/rp09_qed/) | Bickerton et al. (2012) | Descriptor validation (QED) | RDKit QED (no ML) | ChEMBL oral drugs, frozen snapshot 1,893 cpds | Tier1=PASS, Tier2 mean=0.530, frac(QED>0.67)=0.332, Tier3=UNVERIFIED | A |
| [RP10](../repro/rp10_lipinski/) | Lipinski et al. (2001) | Filter validation (Ro5) | RDKit descriptors + `emk.filter.lipinski()` | ChEMBL oral drugs, 1,893 cpds | pass_relaxed=0.914, pass_strict=0.775 | A |
| [RP11](../repro/rp11_clintox/) | Wu et al. (2018) MoleculeNet | Classification (ClinTox, 2 tasks) | Morgan ECFP4 + MATLAB Logistic Regression (nested stratified CV) | ClinTox 1,480 valid / 1,484 raw cpds | CT_TOX AUC=0.807, FDA AUC=0.820 | A |

## Zone Legend

Zone classification for "What MATLAB Can Cover" — see [README.md](../README.md#what-matlab-can-cover) for the full framework and Zone B conditions.

| Zone | Meaning |
|---|---|
| A | MATLAB native — no Python-side ML needed |
| B | Conditionally equivalent — solver and regularization configured explicitly |
| C | Division of labor — Python for featurization, MATLAB for model training |
| D | Python advantage — not feasible or impractical in MATLAB |

> Some RP entries span multiple zones — e.g., RP02 evaluates both Zone B (MATLAB LR) and Zone C (pipeline).
