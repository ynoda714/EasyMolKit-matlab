# RP02: MoleculeNet BBBP Classification Baseline

[日本語README](./README.jp.md)

This reproduction provides a public EasyMolKit baseline for the MoleculeNet BBBP task from Wu et al. (2018).
The main path is a Morgan ECFP4 plus logistic-regression classifier evaluated with nested cross-validation in sklearn.
It also keeps a small set of supporting diagnostics that explain why this sklearn baseline replaced the earlier MATLAB `fitclinear` baseline.

---

## Key Takeaway

- The sklearn nested-CV baseline reaches ROC-AUC `0.9143 +/- 0.0089`.
- On a fixed scaffold 80/10/10 split the test ROC-AUC is `0.6833`; Wu et al. report `0.699`. These two use the same split scheme; the nested-CV value above is not comparable with the paper's number.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp02_bbbp/rp02_bbbp.m")
```

| Item | Details |
|---|---|
| Extra libraries | `emk.setup.installExtra("repro")`, run once beforehand |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 145 s |
| Main difference from the paper | The main metric uses random stratified nested CV, not a scaffold split |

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
The representative values below come from the local run directory `result/runs/<timestamp>_rp02_bbbp/`.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (main script re-run, diagnostics not re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| Toolbox | Statistics and Machine Learning Toolbox |

### Fingerprint Definition

| Feature | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | Radius `2`, `2048` bits; radius 2 corresponds to ECFP4 |

---

## Data

- **Source**: DeepChem / MoleculeNet BBBP (`BBBP.csv`)
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: MIT for the MoleculeNet packaging; the original publication's terms are not verified. See [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)
- **Cache path**: `data/benchmark/bbbp.csv`
- **Count used here**: `2,039` valid molecules (`metrics.json -> n_valid`)
- **Excluded rows**: `11` SMILES parse failures; the total count is tracked, but per-label exclusions are not saved as a dedicated published artifact in the current RP

---

## Script

Main source files:

```text
repro/rp02_bbbp/rp02_bbbp.m
repro/rp02_bbbp/rp02_sklearn_core.py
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
| Section 2d | Evaluate on the fixed scaffold 80/10/10 split used by the benchmark |
| Section 3 | Check the acceptance metric |
| Section 4 | Save pseudo-ROC artifacts |
| Section 5 | Save metrics, fold indices, and version-lock data |

Running the script creates local outputs under `result/runs/<timestamp>/`, including metrics, pseudo-ROC artifacts, fold indices, diagnostic JSON files, and environment snapshots.

---

## Result

Representative validated local run: `result/runs/<timestamp>_rp02_bbbp` (`2026-12-25`)

| Metric | Value | Provenance |
|---|---|---|
| ROC-AUC (nested CV, outer 5-fold mean) | `0.9143 +/- 0.0089` | `rp02_bbbp.m` Section 2, `metrics.json -> auc_cv / auc_cv_std`, `rp02_sklearn_core.py` with `outer_seed=42`, `inner_seed=7` |
| Pseudo-ROC AUC | `0.9130` | `rp02_bbbp.m` Section 4, `metrics.json -> auc_pseudo_roc`; descriptive only |
| Scaffold 5-fold ROC-AUC | `0.8784 +/- 0.0380` | `rp02_bbbp.m` Section 2c, `metrics.json -> scaffold_cv.auc_cv / auc_cv_std` |
| Fixed scaffold 80/10/10 test ROC-AUC (train only) | `0.6833` | `rp02_bbbp.m` Section 2d, `metrics.json -> fixed_scaffold_split.test_auc_train_only`; `C=0.1` chosen on valid |
| Fixed scaffold 80/10/10 test ROC-AUC (refit train+valid) | `0.6929` | `rp02_bbbp.m` Section 2d, `metrics.json -> fixed_scaffold_split.test_auc_refit_train_valid` |
| Historical MATLAB `fitclinear` baseline | `0.8826 +/- 0.0220` | local artifact `result/runs/<timestamp>_a1_auc_gap/a1_diagnosis.json -> auc_rp02_matlab` |
| MATLAB `lbfgs` diagnostic best case | `0.9084 +/- 0.0095` | `r1c_matlab_nested_cv.m` Section 3b, local artifact `result/runs/<timestamp>_r1c_nested/r1c_results.json -> section3b` |

Representative runtime environment from the same local run:

| Item | Value |
|---|---|
| MATLAB | `R2026b` |
| Python | `3.14` |
| RDKit | `2026.09.3` |

Notes:

- The headline value comes from the `inner_seed=7` run of 2026-12-25.
- For the direct paper comparison, Wu et al. (2018) Table 6 reports BBBP scaffold-split test ROC-AUC `0.699 +/- 0.002` for `Logreg`. The `0.690 +/- 0.009` value in the same table belongs to `GC`, not `Logreg`.
- Scaffold 5-fold ROC-AUC (`0.8784`) and Wu et al.'s scaffold-split Logreg AUC (`0.699`) both use a scaffold-based split, but they are not directly comparable. Section 2d evaluates the same model on the fixed scaffold 80/10/10 split (test ROC-AUC `0.6833`, `-0.016` from Wu et al.); see Discussion "Why the scaffold 5-fold value is far above Wu et al., and what the fixed split shows".
- `GCN_AUC_RP03 = 0.8985` in `rp02_bbbp.m` Section 3 is a comparison constant copied from RP03's Python GCN ROC-AUC CV (`repro/rp03_gnn/README.md`).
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
| Split strategy | Wu et al. report a scaffold-split test result; RP02 uses random nested CV as the canonical baseline, and scaffold CV and the fixed scaffold split as diagnostics |
| Evaluation style | Wu et al. report a fixed test-set result; RP02 emphasizes cross-validation stability |
| Hyperparameter handling | RP02 selects sklearn `C` by inner CV instead of relying on a fixed default |
| Fingerprint implementation | RP02 uses RDKit's current Morgan fingerprint generator API |

### Why the scaffold 5-fold value is far above Wu et al., and what the fixed split shows

RP02's own scaffold 5-fold ROC-AUC (`0.8784 +/- 0.0380`) is about `0.18` above Wu et al.'s scaffold-split Logreg result (`0.699 +/- 0.002`, Table 6), although both use a scaffold-based split. Section 2d evaluates the same Logreg on a fixed scaffold 80/10/10 split that follows the DeepChem ScaffoldSplitter allocation, the scheme the MoleculeNet benchmark uses for BBBP: scaffold groups sorted by size (largest first) fill train, then valid, then test. Result:

- Split sizes `1631 / 204 / 204` (train / valid / test); the BBB+ fraction is 82% in train and 52% in test, so the test part is both more extrapolative and differently balanced than the training data.
- Test ROC-AUC `0.6833` (train only, `C=0.1` chosen on valid) and `0.6929` (refit on train+valid). The train-only value is `-0.016` from Wu et al.'s `0.699`.

So most of the ~0.18 gap comes from the evaluation protocol (fold-averaged scaffold GroupKFold versus a single DeepChem-style held-out test set), not from the model. The `0.8784` versus `0.699` comparison is therefore not like-for-like; the like-for-like comparison is the fixed split value `0.6833` versus `0.699`.

What this does not show (unconfirmed):

- DeepChem itself was not run. The allocation is reimplemented (same method as RP08's fixed split) and checked only by unit tests, so an exact match of the split to DeepChem's is not confirmed.
- Preprocessing, ECFP4 settings and the way `C` is chosen may differ from the paper's.
- One split with 204 test molecules gives no confidence interval; the closeness to `0.699` is not evidence of an exact reproduction.

Read the fixed split value as "a comparison under the same split scheme", not as a reproduction of Wu et al.'s number.

### Why the old MATLAB baseline was replaced

- The historical A1 audit isolates the old `0.8826` gap under fixed `C=1.0`, with `solver_contribution = +0.0191` and `fold_split_contribution = +0.0079` in the local artifact `result/runs/<timestamp>_a1_auc_gap/a1_diagnosis.json`.
- A positive `fold_split_contribution` means the sklearn stratified folds in that audit were slightly more favorable than the MATLAB `cvpartition` folds, raising mean AUC by about `0.0079`.
- The fair MATLAB parity check is `r1c_matlab_nested_cv.m` Section 3b, where MATLAB `lbfgs` selects its own `Lambda` by inner CV and reaches `0.9084 +/- 0.0095`, leaving a residual sklearn gap of `+0.0058`.
- `r1c_matlab_nested_cv.m` Section 3a is more optimistic because it chooses the best Lambda while looking at outer-fold performance. Treat Section 3b as the primary MATLAB comparison.
- The diagnostic terms are not interchangeable: A1 uses `solver_contribution` for a fixed-`C` historical audit, while `rp02_bbbp.m` Section 2b uses `solver_gap` and `regularization_gap` for a matched-fold diagnostic.

### Practical takeaway

If you need the main RP02 baseline for later comparisons, use the sklearn nested-CV ROC-AUC of `0.9143 +/- 0.0089` from the 2026-12-25 run.
If you need to understand solver sensitivity, fold sensitivity, or the scaffold-split gap, use the diagnostic source files in this directory and treat their local runtime artifacts as supporting evidence rather than as the main benchmark.

---

## Related Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp02_bbbp.m` | Main reproduction script |
| `rp02_sklearn_core.py` | Python nested-CV core |
| `r1b_solver.m` | Solver comparison diagnostic |
| `r1c_matlab_nested_cv.m` | MATLAB nested-CV diagnostic |
| `a1_diagnosis_run.m` | Historical AUC-gap audit. Diagnostic only; not re-run on R2026b |
| `a1_diagnosis.py` | Python side of the audit. Diagnostic only; not re-run on R2026b |
| `lock_template.json` | Version-lock schema template |
