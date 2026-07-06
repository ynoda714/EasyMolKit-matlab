# RP06: FreeSolv Hydration Free Energy Regression

[日本語 README](./README.jp.md)

This reproduction builds an EasyMolKit/MATLAB Ridge baseline for the MoleculeNet FreeSolv setting with Morgan ECFP4 fingerprints.
It documents both the corrected main reproduction path and the supplementary diagnostic that explains why an earlier, better score came from MATLAB's implicit SVM path rather than the intended least-squares Ridge model.

---

## Key Takeaway

- The main RP now uses explicit least-squares Ridge via `fitrlinear(..., "Learner", "leastsquares", "Regularization", "ridge")`.
- The previously reported stronger score (`RMSE CV = 1.8389`, `R2 CV = 0.7679`) was produced by MATLAB's implicit `svm/dual` path, not by the intended Ridge formulation.
- After correcting the implementation, the verified result is `RMSE CV = 2.1021 +/- 0.3866` and `R2 CV = 0.6985 +/- 0.0292`, which still passes this RP's acceptance criteria.

### Minimal Code Example

```matlab
mdl = fitrlinear(X, y, ...
    "Learner", "leastsquares", ...
    "Regularization", "ridge", ...
    "Lambda", lambda, ...
    "FitBias", true);
```

---

## Overview

| Field | Value |
|---|---|
| Dataset paper | Mobley, D.L. & Guthrie, J.P. (2014). *J. Comput.-Aided Mol. Des.* 28(7):711-720. |
| DOI | [10.1007/s10822-014-9747-x](https://doi.org/10.1007/s10822-014-9747-x) |
| Baseline reference | Wu, Z. et al. (2018). *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| Task | Regression of experimental hydration free energy `DeltaG_exp` (kcal/mol) |
| Model | Ridge regression with Morgan ECFP4 (`radius=2`, `nBits=2048`) |
| Data | FreeSolv / MoleculeNet (`642` molecules in this RP's cached CSV) |
| Paper context | Mobley & Guthrie report a FreeSolv database of `643` molecules, and MoleculeNet Table 1 also lists `643` compounds for FreeSolv (random split, RMSE) -- matching the original paper exactly, not `642`; MoleculeNet Table 3 reports FreeSolv conventional best `XGBoost: 1.74` and graph best `MPNN: 1.15`, so this RP is a local Ridge baseline in that benchmark setting rather than a paper-reported MoleculeNet Ridge result |
| Main takeaway | The corrected EasyMolKit/MATLAB Ridge baseline remains reproducible and passes this RP's acceptance criteria, while the supplementary diagnostic clarifies the MATLAB/sklearn parity conditions |

---

## What This Reproduction Covers

The main script constructs a fingerprint-based Ridge baseline for the public MoleculeNet/DeepChem FreeSolv setting:

- binary Morgan ECFP4 fingerprints generated with RDKit
- explicit least-squares Ridge with intercept
- 5-fold cross-validation with fold-specific `lambda = 1 / nTrainFold`
- saved predictions, metrics, figure, and runtime snapshot

This RP also includes a supplementary diagnostic to separate three cases clearly:

- implicit MATLAB `fitrlinear(..., "Regularization", "ridge")`
- explicit least-squares `fitrlinear(..., "Learner", "leastsquares")`
- sklearn and exact centered-Ridge reference solutions

Because of that separation, this RP is both a local benchmark construction and a methodological clarification for Ridge behavior in MATLAB.

---

## Environment

After execution, the scripts write a local environment snapshot to `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` in this README are local runtime artifact paths from this workspace, not assumed public repository links.

| Item | Requirement |
|---|---|
| MATLAB | R2025a or later |
| Python | 3.10 |
| RDKit | 2024.03.6 or later |
| Toolbox | Statistics and Machine Learning Toolbox |
| RNG seed | `42` for fold generation; `42 + fold` before each CV `fitrlinear` call |

### Descriptor Definition

| Descriptor | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit | `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` binary fingerprint |

---

## Data

- **Source**: FreeSolv database distributed through DeepChem / MoleculeNet
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/SAMPL.csv`
- **License**: CC0
- **Cache path**: `data/benchmark/freesolv.csv`
- **Count**: `642` molecules (row count of this RP's cached `SAMPL.csv`, loaded as-is with no additional filtering)
- **Paper discrepancy**: Mobley & Guthrie (2014) and MoleculeNet Table 1 both report `643` molecules for FreeSolv; the publicly distributed DeepChem `SAMPL.csv` used by this RP contains `642` data rows (one fewer than `643`), so the `642` figure reflects that CSV distribution, not a MoleculeNet Table 1 value
- **Target**: `DeltaG_exp`
- **Data hash**: stored as `dataset_sha256` in `lock_snapshot.json`

### `predictions.csv` Columns

| Column | Meaning |
|---|---|
| `SMILES` | Molecular structure |
| `Name` | Compound name |
| `DeltaG_exp` | Experimental hydration free energy |
| `DeltaG_calc_qm` | QM/MM value included in FreeSolv |
| `DeltaG_pred` | Ridge prediction from this RP |
| `residual` | `DeltaG_exp - DeltaG_pred` |

---

## How to Run

Run the main reproduction from the project root in MATLAB:

```matlab
run("repro/rp06_freesolv/rp06_freesolv.m")
```

Run the supplementary Ridge diagnostic if you want to inspect MATLAB/sklearn parity:

```matlab
run("repro/rp06_freesolv/d_sklearn_ridge.m")
```

Prerequisites:

- EasyMolKit project dependencies are installed
- Python initialization through `emk.setup.initPython()` succeeds
- RDKit is available in the configured Python environment

Main script:

```text
repro/rp06_freesolv/rp06_freesolv.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Load the FreeSolv dataset |
| Section 2 | Parse SMILES and compute ECFP4 |
| Section 3 | Fit the full-data Ridge model with `lambda = 1 / nValid` |
| Section 4 | Run 5-fold CV with fold-specific `lambda = 1 / nTrainFold` |
| Section 5 | Evaluate acceptance criteria |
| Section 6 | Save metrics, predictions, figure, and runtime outputs |

Supplementary diagnostic:

```text
repro/rp06_freesolv/d_sklearn_ridge.m
```

The diagnostic records solver identity, termination status, coefficient-space gaps, and the parity relation between MATLAB and sklearn Ridge.

---

## Result

Representative verified main run:

- `result/runs/20260703_113618_rp06_freesolv/metrics.json`
- `result/runs/20260703_113618_rp06_freesolv/lock_snapshot.json`

| Metric | Value | Note |
|---|---|---|
| RMSE train | `1.5168` kcal/mol | reference only |
| MAE train | `1.0271` kcal/mol | reference only |
| R2 train | `0.8444` | reference only |
| RMSE CV | `2.1021 +/- 0.3866` kcal/mol | main acceptance metric |
| MAE CV | `1.4454 +/- 0.2110` kcal/mol | reference summary |
| R2 CV | `0.6985 +/- 0.0292` | main acceptance metric |

Representative verified runtime for that run:

| Field | Value |
|---|---|
| Run date | `2026-07-03` |
| MATLAB | `R2026a` |
| Python | `3.10` |
| RDKit | `2024.03.6` |
| Commit | `adb041d` |
| Full-data lambda | `0.0015576324` |
| CV train counts | `[514, 513, 513, 514, 514]` |
| CV lambdas | `[0.0019455, 0.0019493, 0.0019493, 0.0019455, 0.0019455]` |

Representative verified supplementary diagnostic:

- `result/runs/20260703_113547_d_sklearn_ridge/d_results.json`
- `result/runs/20260703_113547_d_sklearn_ridge/lock_snapshot.json`

This diagnostic run uses the same commit (`adb041d`) as the representative main run.

| Diagnostic | Value |
|---|---|
| implicit `fitrlinear(lambda=1.0)` | learner `svm`, solver `dual`, RMSE `3.6574 +/- 0.5155` |
| exact centered Ridge (`3c`) | `3.3008 +/- 0.5014` |
| sklearn E2 (`alpha = n_train * lambda`) | `3.3008 +/- 0.5014` |
| explicit `LS_lbfgs` | `3.3008 +/- 0.5014` |
| explicit `LS_defaultSolver` | solver `sgd`, RMSE `3.3179 +/- 0.5025` |
| `E2 - 3c` | `+0.0000` at printed precision |
| implicit `MATLAB - 3c` | `+0.3565` |
| implicit relative `L2` gap | mean `0.7407`, max `0.7434` |
| explicit `LS_lbfgs` relative `L2` gap | mean `1.00e-05` |
| best `Lambda` sweep point for `LS_lbfgs` | multiplier `1.0` |

---

## Verification

This RP uses a single pass/fail acceptance gate for the main script.
The supplementary Ridge diagnostic supports interpretation, but it is not itself a PASS/FAIL gate.

| Metric | Practical target |
|---|---|
| RMSE CV | `<= 2.5` kcal/mol |
| R2 CV | `>= 0.50` |

These criteria are intentionally pragmatic engineering gates, not thresholds stated in the source papers:

- MoleculeNet does not publish a canonical FreeSolv Ridge score in Table 3, so this RP does not derive its acceptance thresholds from a paper Ridge benchmark
- the RMSE bound keeps the result within a usable error scale for this small-data FreeSolv fingerprint setting while leaving margin above the current verified run
- the `R2` bound is a conservative lower bound for this small-data fingerprint setting

Latest verified status:

- RMSE CV: `2.1021` -> PASS
- R2 CV: `0.6985` -> PASS
- Overall acceptance: PASS

---

## Discussion

### Main Fixes Applied

| Topic | Details |
|---|---|
| Ridge formulation | The main script now uses explicit least-squares Ridge with intercept |
| CV regularization | CV uses fold-specific `lambda = 1 / nTrainFold` |
| MATLAB default behavior | The diagnostic separates implicit `svm/dual` behavior from explicit least-squares Ridge |
| Reference mapping | The diagnostic supports the parity relation `sklearn alpha = n_train * lambda` for this RP |
| Source alignment | The RP now clarifies that MoleculeNet Table 1 reports `643` molecules for FreeSolv (matching Mobley & Guthrie exactly, not `642`); the `642` count used here comes from the publicly distributed DeepChem `SAMPL.csv` file itself, and Ridge is not presented as a paper-reported MoleculeNet canonical baseline |
| Maintenance | `batchMorganFP_` was consolidated into `batchMorganFPShared_.m` |

### What Changed Relative to the Earlier Score

- The earlier stronger score was not a better version of the same Ridge model.
- It came from MATLAB's implicit SVM regression path when `Learner` was left unspecified.
- After switching the main RP to the intended least-squares Ridge formulation, the score became worse but methodologically correct.

### Practical Interpretation

- The current RP result should be treated as the validated EasyMolKit/MATLAB Ridge baseline for the public MoleculeNet/DeepChem FreeSolv setting.
- The supplementary diagnostic supports the claim that explicit `fitrlinear(..., "Learner", "leastsquares", "Solver", "lbfgs")` matches the exact centered-Ridge reference and sklearn under the corrected mapping.
- The fact that the implicit `svm/dual` path performs better here is an observation, not a verified explanation of model superiority.

---

## Files

| File | Content |
|---|---|
| `README.md` | English canonical README |
| `README.jp.md` | Japanese companion README |
| `rp06_freesolv.m` | Main reproduction script |
| `d_sklearn_ridge.m` | Supplementary MATLAB diagnostic |
| `d_sklearn_ridge.py` | Supplementary sklearn diagnostic |
| `batchMorganFPShared_.m` | Shared Morgan fingerprint helper |
| `lock_template.json` | Runtime metadata template |

Running the scripts also creates local outputs under `result/runs/<ts>/`, including metrics, predictions, figures, and environment snapshots.
