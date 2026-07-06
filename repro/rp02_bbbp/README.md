# RP02: MoleculeNet BBBP Classification Baseline

[日本語README](./README.jp.md)

This reproduction provides a public EasyMolKit baseline for the MoleculeNet BBBP task from Wu et al. (2018).
The main path is a Morgan ECFP4 plus logistic-regression classifier evaluated with nested cross-validation in sklearn.
It also keeps a small set of supporting diagnostics that explain why this sklearn baseline replaced the earlier MATLAB `fitclinear` baseline.

---

## Overview

| Field | Value |
|---|---|
| Paper | Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| Task | Binary blood-brain barrier permeability classification (`BBB+` vs `BBB-`) |
| Model | Logistic regression (L2) with Morgan ECFP4 fingerprints |
| Data | MoleculeNet BBBP (`2,039` valid molecules) |
| Main takeaway | The representative sklearn nested-CV baseline reaches ROC-AUC `0.9143 +/- 0.0089` with `outer_seed=42` and `inner_seed=7`; the earlier MATLAB baseline was lower mainly because of solver and regularization behavior rather than a data issue |

---

## Scope

RP02 contains one main public baseline and three supporting diagnostics.

- Canonical baseline: sklearn `LogisticRegression` with outer 5-fold stratified CV and inner 3-fold `C` selection
- Historical baseline audit: comparison against the older MATLAB `fitclinear` path
- MATLAB parity study: diagnostic runs showing MATLAB `lbfgs` can approach the sklearn result when it selects its own regularization
- Scaffold-split study: a separate estimate of how much of the Wu et al. gap comes from split strategy

For ordinary downstream comparison, use the sklearn nested-CV baseline as the primary RP02 result.
Use the diagnostic scripts only when you need to understand solver sensitivity, regularization sensitivity, or the scaffold-split gap.

---

## Environment

Actual runtime versions are recorded after each run in a local artifact at `result/runs/<timestamp>/lock_snapshot.json`.
The representative values below come from the local run directory `result/runs/20260701_210031_rp02_bbbp/`.

| Item | Requirement |
|---|---|
| MATLAB | R2025a or later |
| Python | 3.10 (EasyMolKit embedded Python) |
| RDKit | 2024.03.6 or later in the representative run |
| Toolbox | Statistics and Machine Learning Toolbox |

### Fingerprint Definition

| Feature | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | Radius `2`, `2048` bits; radius 2 corresponds to ECFP4 |

---

## Data

- **Source**: DeepChem / MoleculeNet BBBP (`BBBP.csv`)
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: Distributed by DeepChem; see the upstream dataset and Martins et al. (2012) for original provenance
- **Cache path**: `data/benchmark/bbbp.csv`
- **Count used here**: `2,039` valid molecules (`metrics.json -> n_valid`)
- **Excluded rows**: `11` SMILES parse failures; the total count is tracked, but per-label exclusions are not saved as a dedicated published artifact in the current RP

---

## Script

Run the reproduction from the project root in MATLAB:

```matlab
cd repro/rp02_bbbp
edit rp02_bbbp.m
```

Then execute the script section by section.

Prerequisites:

- EasyMolKit project dependencies are installed
- `emk.setup.initPython()` works in your local environment
- RDKit is available in the configured Python environment

Main source files:

```text
repro/rp02_bbbp/rp02_bbbp.m
repro/rp02_bbbp/rp02_sklearn_core.py
repro/rp02_bbbp/a1_diagnosis_run.m
repro/rp02_bbbp/a1_diagnosis.py
repro/rp02_bbbp/r1b_solver.m
repro/rp02_bbbp/r1c_matlab_nested_cv.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Cache and validate the BBBP dataset |
| Section 2 | Run sklearn nested CV from `rp02_sklearn_core.py` |
| Section 2b | Re-run MATLAB `fitclinear` on the same folds for diagnosis |
| Section 2c | Run scaffold-based nested CV for comparison with Wu et al. |
| Section 3 | Check the acceptance metric |
| Section 4 | Save pseudo-ROC artifacts |
| Section 5 | Save metrics, fold indices, and version-lock data |

Running the script creates local outputs under `result/runs/<timestamp>/`, including metrics, pseudo-ROC artifacts, fold indices, diagnostic JSON files, and environment snapshots.

---

## Result

Representative validated local run: `result/runs/20260701_210031_rp02_bbbp` (`2026-07-01`)

| Metric | Value | Provenance |
|---|---|---|
| ROC-AUC (nested CV, outer 5-fold mean) | `0.9143 +/- 0.0089` | `rp02_bbbp.m` Section 2, `metrics.json -> auc_cv / auc_cv_std`, `rp02_sklearn_core.py` with `outer_seed=42`, `inner_seed=7` |
| Pseudo-ROC AUC | `0.9130` | `rp02_bbbp.m` Section 4, `metrics.json -> auc_pseudo_roc`; descriptive only |
| Scaffold 5-fold ROC-AUC | `0.8832 +/- 0.0173` | `rp02_bbbp.m` Section 2c, `metrics.json -> scaffold_cv.auc_cv / auc_cv_std` |
| Historical MATLAB `fitclinear` baseline | `0.8826 +/- 0.0220` | `a1_diagnosis_run.m`, local artifact `result/runs/20260621_204831_a1_auc_gap/a1_diagnosis.json -> auc_rp02_matlab` |
| MATLAB `lbfgs` diagnostic best case | `0.9084 +/- 0.0095` | `r1c_matlab_nested_cv.m` Section 3b, local artifact `result/runs/20260626_103836_r1c_nested/r1c_results.json -> section3b` |

Representative runtime environment from the same local run:

| Item | Value |
|---|---|
| MATLAB | `R2026a` |
| Python | `3.10` |
| RDKit | `2024.03.6` |
| Commit | `54ca766` |

Notes:

- The current headline value is pinned to the `inner_seed=7` run saved in `20260701_210031_rp02_bbbp`.
- `rp02_sklearn_core.py` also documents a historical run with `inner_seed=42` that produced `AUC=0.9118`; treat that as historical context, not as the README headline result.
- For the direct paper comparison, Wu et al. (2018) Table 6 reports BBBP scaffold-split test ROC-AUC `0.699 +/- 0.002` for `Logreg`. The `0.690 +/- 0.009` value in the same table belongs to `GC`, not `Logreg`.
- Scaffold 5-fold ROC-AUC (`0.8832`) and Wu et al.'s scaffold-split Logreg AUC (`0.699`) both use a scaffold-based split, but they are not directly comparable; see Discussion "Why the scaffold 5-fold gap does not fully close with Wu et al." for why the residual ~0.18 gap is not explained by split strategy alone.
- `GCN_AUC_RP03 = 0.9038` in `rp02_bbbp.m` Section 3 is a manually copied comparison constant from RP03's current canonical Python GCN ROC-AUC CV (`repro/rp03_gnn/README.md`, Run-12). An earlier `0.9151` value predated RP03's A3 test-leak fix and has been updated; if RP03 is re-run again, update this constant before reusing comparison text based on it.
- `r1c_matlab_nested_cv.m` Section 3a is intentionally secondary because it chooses Lambda while looking at outer-fold performance. Use Section 3b as the fairer MATLAB comparison.

---

## Verification

This reproduction uses one practical acceptance rule for the main public baseline:

| Metric | Criterion | Rationale |
|---|---|---|
| Nested-CV ROC-AUC | `>= 0.85` | Random stratified nested CV is easier than the fixed scaffold-split setting in Wu et al., and the representative sklearn baseline is stably around the low `0.91` range |

Interpretation notes:

- Pass/fail is based on the nested-CV mean ROC-AUC only.
- Pseudo-ROC AUC is descriptive and should not replace the nested-CV mean as the acceptance metric.
- Scaffold-split AUC is a diagnostic comparison to the paper, not the acceptance metric for this RP.

---

## Discussion

### Main differences from Wu et al.

| Difference | Details |
|---|---|
| Split strategy | Wu et al. report a scaffold-split test result; RP02 uses random nested CV as the canonical baseline and scaffold CV as a diagnostic |
| Evaluation style | Wu et al. report a fixed test-set result; RP02 emphasizes cross-validation stability |
| Hyperparameter handling | RP02 selects sklearn `C` by inner CV instead of relying on a fixed default |
| Fingerprint implementation | RP02 uses RDKit's current Morgan fingerprint generator API |

### Why the scaffold 5-fold gap does not fully close with Wu et al.

RP02's own scaffold 5-fold ROC-AUC (`0.8832 +/- 0.0173`) and Wu et al.'s scaffold-split Logreg result (`0.699 +/- 0.002`, Table 6) both use a scaffold-based split, yet a ~0.18 gap remains between them. This residual gap is separate from -- and not explained by -- the random-vs-scaffold `split_gap` reported above (`aucCV - aucScaffold`), since that diagnostic only isolates the effect of switching RP02's own split strategy, not the difference between RP02's protocol and Wu et al.'s.

Likely sources of the remaining gap, none of which this RP currently isolates:

- **Evaluation protocol**: Wu et al.'s scaffold-split number is a single (or few-replicate) held-out extrapolative test, not a fold-averaged cross-validation; RP02's `0.8832` averages 5 scaffold folds. Fold-averaged CV and a single extrapolative held-out split can differ substantially even under the same nominal split label.
- **Scaffold-splitter implementation**: DeepChem's scaffold splitter (used to build the Wu et al. benchmark) may generate Bemis-Murcko scaffolds, choose train/test ratios, and apply seeds differently from RP02's own scaffold-split implementation in Section 2c.
- **Fingerprint settings**: ECFP4 radius, bit count, and count-vs-binary handling may differ between RP02 and the paper's original featurization.

Readers should treat the `0.8832` vs `0.699` comparison as directionally informative only (both confirm that scaffold splits are harder than random splits) and not as a precise reproduction of Wu et al.'s evaluation protocol.

### Why the old MATLAB baseline was replaced

- The historical A1 audit isolates the old `0.8826` gap under fixed `C=1.0`, with `solver_contribution = +0.0191` and `fold_split_contribution = +0.0079` in the local artifact `result/runs/20260621_204831_a1_auc_gap/a1_diagnosis.json`.
- A positive `fold_split_contribution` means the sklearn stratified folds in that audit were slightly more favorable than the MATLAB `cvpartition` folds, raising mean AUC by about `0.0079`.
- The fair MATLAB parity check is `r1c_matlab_nested_cv.m` Section 3b, where MATLAB `lbfgs` selects its own `Lambda` by inner CV and reaches `0.9084 +/- 0.0095`, leaving a residual sklearn gap of `+0.0058`.
- `r1c_matlab_nested_cv.m` Section 3a is more optimistic because it chooses the best Lambda while looking at outer-fold performance. Treat Section 3b as the primary MATLAB comparison.
- The diagnostic terms are not interchangeable: A1 uses `solver_contribution` for a fixed-`C` historical audit, while `rp02_bbbp.m` Section 2b uses `solver_gap` and `regularization_gap` for a matched-fold diagnostic.

### Practical takeaway

If you need the main RP02 baseline for later comparisons, use the sklearn nested-CV ROC-AUC of `0.9143 +/- 0.0089` from `20260701_210031_rp02_bbbp`.
If you need to understand solver sensitivity, fold sensitivity, or the scaffold-split gap, use the diagnostic source files in this directory and treat their local runtime artifacts as supporting evidence rather than as the main benchmark.

---

## Related Files

| File | Content |
|---|---|
| `README.md` | English canonical README |
| `README.jp.md` | Japanese companion README |
| `rp02_bbbp.m` | Main reproduction script |
| `rp02_sklearn_core.py` | Python nested-CV core |
| `r1b_solver.m` | Solver comparison diagnostic |
| `r1c_matlab_nested_cv.m` | MATLAB nested-CV diagnostic |
| `a1_diagnosis_run.m` / `a1_diagnosis.py` | Historical audit scripts |
| `lock_template.json` | Version-lock schema template |
