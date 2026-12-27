# RP05: SHAP Reproduction for BBBP ECFP4

[Japanese README](./README.jp.md)

This reproduction studies how closely a MATLAB workflow can reproduce SHAP-style feature attribution for BBBP classification on Morgan ECFP4 fingerprints, using a Python SHAP pipeline as the operational reference.

---

## Key Takeaway

- The strongest validated result in this directory is the analytical MATLAB reproduction of linear SHAP for logistic regression -- but the paper itself never applies SHAP to logistic regression; it applies TreeSHAP to RF/ExtraTrees/GB and KernelSHAP to DNN. This RP's validated result therefore reproduces a SHAP formula for a model class the paper does not study.
- When the regularization setting is aligned to the Python reference, the resulting feature-importance ranking is close: **rho = 0.9274**.
- The tree-based comparison path, which corresponds to the paper's actual model classes, is not yet a completed reproduction result. In the representative run, the MATLAB `shapley()` study was stopped early because projected runtime exceeded the configured guardrail.

Minimal analytical formula used in the MATLAB linear path:

```matlab
shap_te = (X_te - mean(X_tr, 1)) .* beta';
```

For this linear-model case, the practical lesson is simple: the analytical formulation works well, and the remaining disagreement is more sensitive to model regularization choices than to the SHAP formula itself.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp05_shap/rp05_shap.m")
```

| Item | Details |
|---|---|
| Extra libraries | `emk.setup.installExtra("repro")`, run once beforehand |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 514 s |
| Main difference from the paper | BBBP data, and logistic regression, to which the paper does not apply SHAP |

---

## Overview

| Field | Value |
|---|---|
| Paper | Rodriguez-Perez, R. & Bajorath, J. (2020). Interpretation of Machine Learning Models Using Shapley Values: Application to Compound Potency and Multi-target Activity Predictions. *J. Comput.-Aided Mol. Des.* 34:1013-1026. |
| DOI | [10.1007/s10822-020-00314-0](https://doi.org/10.1007/s10822-020-00314-0) |
| Task | SHAP-based interpretation for BBBP classification |
| Model family | Logistic regression and random forest on Morgan ECFP4 fingerprints |
| Data | BBBP from MoleculeNet / DeepChem (`2039` valid molecules) |
| Paper context | Rodriguez-Perez & Bajorath study SHAP on ChEMBL/ZINC activity and potency tasks with folded ECFP4 (`1024` bits), analog-series-based train/test separation, and external test evaluation; this RP uses BBBP, `2048`-bit RDKit Morgan ECFP4, and local random splits. The paper applies TreeSHAP to RF/ExtraTrees/GB and KernelSHAP to DNN -- it never applies SHAP to logistic regression |
| Main result | MATLAB analytical linear-SHAP reaches **Spearman rho = 0.9274** against the matched Python linear-SHAP reference |

---

## Scope

This directory contains three related layers:

| Layer | Purpose | Status |
|---|---|---|
| Python linear-SHAP reference | Baseline logistic-regression SHAP workflow in Python | Validated |
| MATLAB analytical linear-SHAP | Main MATLAB-side reproduction against the Python linear reference | Validated |
| MATLAB `shapley()` tree study | Random-forest feasibility comparison against Python TreeSHAP | Exploratory only |

The current code does not run the larger benchmark grid of the exploratory tree-SHAP study by default.

---

## Environment

Actual runtime versions are written to a local `lock_snapshot.json` under the run directory after execution.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | EasyMolKit Embedded Python |
| Python packages | Installed by `emk.setup.installExtra("repro")` (measured: `shap` 0.54.1, `scikit-learn` 1.10.0) |
| Libraries | RDKit, NumPy, SciPy, pandas |
| Toolbox | Statistics and Machine Learning Toolbox |

### Descriptor Definition

| Descriptor | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit | Morgan fingerprint with `radius=2` and `nBits=2048` |

---

## Data

- **Source**: MoleculeNet / DeepChem BBBP
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: subject to the original dataset provider terms
- **Cache path**: `data/benchmark/bbbp.csv`
- **Count used here**: `2039` valid molecules after SMILES validation
- **SHAP comparison split**: stratified 80/20 train/test split with `seed=42` (`train=1631`, `test=408`)

The script also reports 5-fold cross-validation AUC on the full valid dataset for the logistic-regression baseline.

---

## Script

Main flow:

| Section | Content |
|---|---|
| Section 0 | Setup, Python initialization, environment capture |
| Section 1 | Resolve the BBBP dataset path |
| Section 2 | Run the Python logistic-regression SHAP reference |
| Section 2b | Run the revised logistic-regression comparison path |
| Section 2c | Run the analytical MATLAB linear-SHAP comparison |
| Section 2d | Run the exploratory MATLAB `shapley()` tree benchmark |
| Section 3-4 | Extract results and generate figures |
| Section 5 | Run local numeric checks |
| Section 6 | Save metrics and runtime metadata |

Main files:

| File | Content |
|---|---|
| `rp05_shap.m` | Main MATLAB reproduction script |
| `rp05_shap_core.py` | Python reference workflow and data export helpers |
| `lock_template.json` | Runtime metadata template |

---

## Expected Result

Representative validated run date: **2026-12-25** (R2026b, Desktop).

### Logistic-regression reference path

| Metric | Value | Interpretation |
|---|---|---|
| ROC-AUC CV | `0.9096 +/- 0.0083` | Baseline logistic-regression performance |
| Linear-SHAP vs LR-weight ranking rho | `0.8538` | Python internal consistency check for the baseline path |
| Revised LR ROC-AUC CV | `0.9143 +/- 0.0079` | Revised comparison path |
| Baseline vs revised ranking rho | `0.9149` | Ranking similarity across the two LR settings |
| Top-20 overlap | `14 / 20` | Shared top-ranked fingerprint bits |

### MATLAB analytical linear-SHAP

| Comparison | Spearman rho |
|---|---:|
| MATLAB analytical SHAP vs Python linear SHAP (`C=1.0`) | **`0.9274`** |
| MATLAB analytical SHAP vs Python linear SHAP (`C=0.10`) | `0.8355` |

Observed interpretation:

- The matched-regularization comparison (`C=1.0`) is the main validated MATLAB result.
- The lower `C=0.10` agreement suggests that regularization mismatch is a plausible explanation for much of the remaining disagreement.

### Exploratory tree-SHAP study

Representative benchmark outcome:

| Item | Value |
|---|---:|
| Configured mode | `exploratory` |
| Configured `n_eval` grid | `[1, 2, 4]` |
| Configured repeats | `1` |
| Benchmark `n_eval` | `1` |
| Benchmark runtime | `155.2 s` |
| Projected total runtime | `18.1 min` |
| Benchmark rho | `0.5823` |
| Outcome | Early stop |

This benchmark row is only a runtime guardrail measurement. It is not evidence that a larger tree-SHAP grid was completed.

On the R2026b re-run (Desktop, 2026-12-25) the exploratory grid reached `n_eval` = 1 and 2 before the 600 s budget stopped it (`formal_zone_evaluable` = false). On MATLAB Online (CPU) it stopped at `n_eval` = 1: the projected time of 782.8 s exceeded the 600 s budget.

---

## Verification

This directory uses simple local numerical checks for the validated linear paths:

| Metric | Acceptance rule |
|---|---|
| Logistic-regression ROC-AUC CV | `>= 0.85` |
| Revised logistic-regression ROC-AUC CV | `>= 0.85` |
| Python linear-SHAP consistency rho | `>= 0.85` |
| MATLAB analytical linear-SHAP match | matched-case rho should remain high; representative validated value is `0.9274` |

Interpretation:

- The logistic-regression baseline is strong enough for the intended comparison.
- The MATLAB analytical linear-SHAP path is the main validated reproduction result in this RP.
- The tree-based path is still exploratory and should not be read as a completed MATLAB-vs-Python equivalence claim.

---

## Differences from the Paper

| Difference | Details |
|---|---|
| Reference basis | This reproduction treats Python SHAP as the operational reference and asks how closely MATLAB can reproduce it |
| Linear path | MATLAB uses an analytical linear-SHAP formula rather than calling the Python explainer directly |
| Tree path | Tree-based SHAP is treated as a feasibility study, not as a full equivalence claim |
| Dataset/task choice | This RP focuses on BBBP classification with `2048`-bit RDKit Morgan ECFP4 fingerprints rather than the paper's ChEMBL/ZINC activity and potency tasks with folded `1024`-bit ECFP4 |
| Validation protocol | The paper uses analog-series-based external test separation, whereas this RP uses stratified random CV plus a local 80/20 SHAP comparison split |
| Model-class scope | The paper applies SHAP only to RF/ExtraTrees/GB (TreeSHAP) and DNN (KernelSHAP); it never applies SHAP to logistic regression. This RP's only `Validated` headline result (linear SHAP, rho = 0.9274) is for a model class the paper does not study, while the tree-SHAP path that corresponds to the paper's actual method remains `Exploratory only` (see Scope above) |

---

## Discussion

- This reproduction is already useful if your goal is to validate a MATLAB-side linear-SHAP workflow against a Python reference.
- The strongest result here is not that "MATLAB SHAP matches Python everywhere", but that the analytical linear case matches well when the model setup is aligned.
- The tree-based path remains limited by runtime in the current workflow. A broader benchmark design exists, but the default script path does not complete that larger study.
- Rodriguez-Perez & Bajorath (2020) never apply SHAP to logistic regression: their paper covers TreeSHAP on RF/ExtraTrees/GB and KernelSHAP on DNN. This RP's only `Validated` result therefore reproduces a SHAP formula for a model class outside the paper's own scope, while the tree-SHAP path that matches the paper's actual method is still exploratory. This RP should not be read as a validated reproduction of Rodriguez-Perez & Bajorath's own SHAP methodology.

---

## Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp05_shap.m` | Main MATLAB reproduction script |
| `rp05_shap_core.py` | Python reference workflow and export helpers |
| `lock_template.json` | Runtime metadata template |

Running the script also creates local runtime outputs such as metrics, plots, and environment snapshots under a run directory.
