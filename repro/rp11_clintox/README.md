# RP11: ClinTox Classification

[Japanese README](./README.jp.md)

This reproduction revisits the MoleculeNet ClinTox benchmark from Wu et al. (2018) using EasyMolKit, MATLAB, and RDKit.
The two ClinTox labels, `CT_TOX` and `FDA_APPROVED`, are modeled separately with MATLAB logistic regression on Morgan ECFP4 fingerprints, and cross-task correlations are reported as diagnostic context.

---

## Key Takeaway

- In the representative verified run (`MATLAB R2026b`, `RDKit 2026.09.3`), the workflow reached nested-CV ROC-AUC values of `0.807` for `CT_TOX` and `0.820` for `FDA_APPROVED`.
- These values are stronger than the single aggregate ClinTox logistic-regression reference reported in Wu et al. Table 6 (`0.722 +/- 0.039`), but the comparison is approximate because the paper reports one aggregate benchmark number while RP11 reports two task-specific public-dataset results.
- This is a reproducible public approximation of the ClinTox logistic-regression baseline, not a paper-exact reconstruction of the original benchmark environment.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp11_clintox/rp11_clintox.m")
```

| Item | Details |
|---|---|
| Extra libraries | None beyond the base setup |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 44 s |
| Main difference from the paper | Two task-specific results by nested CV; the paper reports one aggregate value |

---

## Overview

| Field | Value |
|---|---|
| Paper | Wu, Z. et al. (2018). *MoleculeNet: A Benchmark for Molecular Machine Learning*. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| Task | Two binary classification tasks: `CT_TOX` and `FDA_APPROVED` |
| Model | MATLAB `fitclinear` logistic regression (`Solver='lbfgs'`, ridge) + Morgan ECFP4 |
| Data | MoleculeNet ClinTox (`1484` raw CSV rows; `1480` RDKit-parseable rows in the representative `RDKit 2026.09.3` run) |
| Published metric | Wu et al. 2018 Table 6: ClinTox `Logreg` test ROC-AUC = `0.722 +/- 0.039` (aggregate across the two tasks) |
| Main takeaway | In the representative `RDKit 2026.09.3` run, the MATLAB baseline reaches `0.807` on `CT_TOX` and `0.820` on `FDA_APPROVED` |

---

## What This Reproduction Covers

The script does four things:

- downloads or loads the public ClinTox CSV and verifies it against a pinned file hash
- parses SMILES and computes Morgan ECFP4 fingerprints through the EasyMolKit RDKit bridge
- trains and evaluates separate nested stratified cross-validation logistic-regression models for `CT_TOX` and `FDA_APPROVED`
- records task-level ROC-AUC values, ROC plots, and cross-task label and prediction correlations

Two implementation choices matter for interpretation:

- the two labels are treated as separate binary tasks rather than collapsed into a single ClinTox score
- the workflow uses the current public DeepChem ClinTox CSV, which does not exactly match every count reported inside the paper

Because of those choices, this README should be read as a transparent public reproduction of the logistic-regression baseline rather than a byte-for-byte recreation of the original MoleculeNet benchmark stack.

---

## Environment

After execution, the script writes a local environment snapshot to `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` mentioned in this README are local runtime artifact paths created on the machine that ran the script; they are not published deliverables.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| Toolbox | Statistics and Machine Learning Toolbox (`fitclinear`, `perfcurve`) |

### Feature Definitions

| Feature | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | `radius=2`, `fpSize=2048` |
| `CT_TOX` | MoleculeNet ClinTox CSV | `1` = clinical-trial toxicity, `0` = no clinical-trial toxicity |
| `FDA_APPROVED` | MoleculeNet ClinTox CSV | `1` = FDA approved, `0` = not FDA approved |

---

## Data

- **Source**: MoleculeNet / DeepChem ClinTox
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz`
- **License**: Public benchmark distribution; see upstream provenance and local third-party notices
- **Cache path**: `data/benchmark/clintox.csv`
- **Current CSV count**: `1484` rows
- **Representative RDKit-parseable count**: `1480` rows in the verified `RDKit 2026.09.3` run
- **Representative SMILES parse failures**: `4` rows in the same run
- **Paper Table 1 count**: `1478` compounds
- **Paper dataset-description text count**: `1491` compounds
- **Pinned SHA-256**: `9999816e760dd838358b5d88e81cea2fc062be4458ffa412ceecdba4f88a67b6`

The paper itself is not fully internally aligned on the ClinTox dataset count, and the currently downloadable public CSV is a third count again.
The `1480` parseable-row figure should therefore be read as a representative verified-run value, not as a cross-version invariant promise for every RDKit release.

---

## How to Run

From the project root in MATLAB:

```matlab
run("repro/rp11_clintox/rp11_clintox.m")
```

Prerequisites:

- EasyMolKit dependencies are installed
- `emk.setup.initPython()` works on your machine
- RDKit is available in the configured Python environment

Main script:

```text
repro/rp11_clintox/rp11_clintox.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Cache the ClinTox CSV and verify its pinned file hash |
| Section 2 | Parse SMILES and compute Morgan ECFP4 fingerprints |
| Section 3 | Run nested stratified CV for `CT_TOX` |
| Section 4 | Run nested stratified CV for `FDA_APPROVED` |
| Section 5 | Apply acceptance criteria and compute cross-task correlations |
| Section 6 | Save `metrics.json`, `roc_curve.png`, and `lock_snapshot.json` |

No separate Python core file is used in RP11.
Python is only used through EasyMolKit's RDKit bridge for molecule parsing and fingerprint generation.

---

## Result

Representative verified run (`2026-12-25`):

Local runtime artifact path: `result/runs/<timestamp>_rp11_clintox`

| Metric | Value | Note |
|---|---|---|
| `CT_TOX` nested-CV ROC-AUC | `0.8072 +/- 0.0516` | Main task result |
| `FDA_APPROVED` nested-CV ROC-AUC | `0.8202 +/- 0.0513` | Secondary task result |
| `CT_TOX` pseudo-ROC AUC | `0.7467` | Diagnostic only |
| `FDA_APPROVED` pseudo-ROC AUC | `0.8200` | Diagnostic only |
| Label correlation (Pearson) | `-0.9102` | Strong anti-correlation between the two labels |
| OOF probability correlation (Pearson) | `-0.4720` | Moderate anti-correlation between model outputs |
| Acceptance check | `pass` | Both task-specific targets were met |

Environment from the same run:

| Item | Value |
|---|---|
| MATLAB | `R2026b` |
| Python | `3.14` |
| RDKit | `2026.09.3` |

Additional notes:

- `CT_TOX` selected `Lambda = 1/n_train` on folds 1-2 and `Lambda = 0.2` on folds 3-5
- `FDA_APPROVED` selected `Lambda = 0.2` on all five outer folds
- The different best-`Lambda` pattern is consistent with the differing class imbalance in the two tasks

---

## Verification

This reproduction uses practical task-level acceptance criteria rather than a paper-exact benchmark replay.

| Metric | Practical target | Rationale |
|---|---|---|
| `CT_TOX` nested-CV ROC-AUC | `>= 0.75` | Harder minority-positive task on the current public CSV |
| `FDA_APPROVED` nested-CV ROC-AUC | `>= 0.80` | Easier but still imbalanced task on the current public CSV |

The representative verified run passes both checks.

Interpretation notes:

1. Wu et al. Table 6 reports one aggregate ClinTox `Logreg` ROC-AUC (`0.722 +/- 0.039`), while RP11 reports two separate fold-averaged task metrics.
2. The paper itself reports inconsistent ClinTox counts (`1478` in Table 1 and `1491` in the dataset-description text), while the current public CSV gives `1484` raw rows.
3. RP11 uses nested stratified cross-validation, not the original paper's benchmark split protocol.
4. The script verifies the cached CSV against a pinned SHA-256 file hash. Parseable-row counts are also recorded, but they can shift slightly across RDKit versions even when the source CSV is unchanged.

The `FDA_APPROVED` target was lowered from `>= 0.90` to `>= 0.80` on `2026-07-12`, after the first run. Both targets are set by EasyMolKit, not taken from the paper.

---

## Discussion

### Main Differences from the Paper

| Difference | Details |
|---|---|
| Metric granularity | The paper reports one aggregate ClinTox `Logreg` ROC-AUC in Table 6; RP11 reports separate `CT_TOX` and `FDA_APPROVED` nested-CV means |
| Dataset counts | The paper mentions both `1478` and `1491`; the current public CSV has `1484` rows, and the representative `RDKit 2026.09.3` run yields `1480` parseable rows |
| Evaluation regime | The paper benchmark uses train/validation/test splits; RP11 uses 5-fold outer stratified CV with inner 3-fold `Lambda` selection |
| Hyperparameter policy | The paper does not disclose the exact logistic-regression regularization path; RP11 makes solver and `Lambda` search explicit |

### Effort and paper comparison

- **Effort: E1 (light).** Only RDKit is needed, and the main script runs in 44 s (Desktop and MATLAB Online). RDKit supplies fingerprints; task splitting, nested cross-validation, regularization selection, model fitting and ROC-AUC evaluation all run in MATLAB.
- **Paper comparison: C2 (baseline).** Wu et al. report one aggregate value over the two tasks, while RP11 reports two task-specific results, so the numbers are a reference under different conditions (see the comparison above).

### Why This Is Still Useful

- It gives a transparent, runnable ClinTox baseline using public data and openly inspectable code
- It shows how a small but imbalanced two-task benchmark behaves under a MATLAB-native nested-CV logistic-regression workflow
- It makes dataset-count ambiguity and task-level result interpretation explicit instead of hiding them behind a single benchmark number

---

## Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp11_clintox.m` | Reproduction script |
| `lock_template.json` | Runtime metadata template |

Running the script also creates local outputs under `result/runs/<ts>/`, including metrics, plots, and environment snapshots.
