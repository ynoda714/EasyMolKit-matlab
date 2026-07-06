# RP08: BACE Classification

[日本語版 README](./README.jp.md)

This reproduction revisits the MoleculeNet BACE benchmark from Wu et al. (2018) with EasyMolKit, MATLAB, RDKit, and a scaffold-aware Random Forest workflow.
The main goal is to document what is reproducible with Morgan ECFP4 plus `sklearn.RandomForestClassifier`, and to make the split-related caveats explicit for public readers.

---

## Key Takeaway

- The canonical EasyMolKit run uses 5-fold nested scaffold cross-validation and gives `ROC-AUC = 0.8815`, which clears the local acceptance floor of `0.78`.
- A DeepChem-like fixed scaffold `80/10/10` comparison gives `test ROC-AUC = 0.8697`, which is very close to the paper's reported Random Forest value `0.867`.
- The CSV `Model` column is not treated as the benchmark split because its `203/45/1265` partition is highly imbalanced and does not match the paper's described split protocol.

### Minimal Code Example

```matlab
run("repro/rp08_bace/rp08_bace.m")
```

The script writes local runtime artifacts under `result/runs/<timestamp>/`, including metrics, ROC plots, and environment snapshots.

---

## Overview

| Field | Value |
|---|---|
| Paper | Wu, Z. et al. (2018). *MoleculeNet: A Benchmark for Molecular Machine Learning*. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| Task | Binary classification of BACE1 inhibitory activity |
| Model | `sklearn.RandomForestClassifier` + Morgan ECFP4 (`radius=2`, `nBits=2048`) |
| Data | MoleculeNet BACE / UCSF (`1,513` molecules in the currently downloadable CSV; the paper's Table 1 and dataset-description text both consistently state `1,522`) |
| Published metric | Wu et al. 2018 Table 3: BACE Random Forest test ROC-AUC = `0.867` |
| Main takeaway | The fixed-scaffold comparison is near the paper result, while the canonical nested scaffold CV run is slightly higher and more conservative about split sensitivity |

---

## What This Reproduction Covers

This RP reproduces the standard BACE classification workflow with:

- RDKit Morgan ECFP4 fingerprints
- `sklearn.RandomForestClassifier`
- Bemis-Murcko scaffold grouping
- 5-fold outer scaffold GroupKFold with inner 3-fold model selection

It also makes three practical issues explicit:

- the paper reports a fixed scaffold split, while the canonical EasyMolKit run uses nested scaffold CV
- the public CSV `Model` column gives a very weak validation subset and is therefore treated as diagnostic only
- the current public CSV has `1,513` rows, not the `1,522` described in the paper

This should therefore be read as a public-dataset reproduction of the MoleculeNet BACE Random Forest setup, not as a byte-for-byte reconstruction of the original benchmark environment.

---

## Environment

After execution, the script writes a local environment snapshot to `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` in this README are local runtime artifact paths from this workspace, not assumed public repository links.

| Item | Requirement |
|---|---|
| MATLAB | R2025a or later |
| Python | 3.10 (EasyMolKit Embedded Python) |
| RDKit | 2022.03 or later |
| scikit-learn | 1.0 or later |
| Toolbox | Statistics and Machine Learning Toolbox (`perfcurve`) |

### Feature Definitions

| Feature | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit `rdFingerprintGenerator.GetMorganGenerator` | `radius=2`, `fpSize=2048` |
| Scaffold | RDKit `MurckoScaffold.MurckoScaffoldSmiles` | Bemis-Murcko scaffold with `includeChirality=False` |

---

## Data

- **Source**: UCSF BACE1 inhibitor dataset distributed through MoleculeNet / DeepChem
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/bace.csv`
- **License**: CC0 1.0
- **Cache path**: `data/benchmark/bace.csv`
- **Current CSV count**: `1,513` compounds
- **Paper Table 1 count**: `1,522` compounds
- **Paper text count**: `1,522` compounds in the BACE dataset-description text, consistent with Table 1
- **Class balance**: active `691` (45.7%), inactive `822` (54.3%)
- **Pinned SHA-256**: `f3fb9ce90bada3e2bd6148b0df13f8f8145a357bf87df0dd5b391ede974fc737`
- **Note**: The dataset hash is used for local drift detection; this README does not claim it is an official upstream checksum
- **Note**: The predefined CSV `Model` split is evaluated only as an auxiliary diagnostic, not as the canonical benchmark split
- **Note**: The current CSV `Model` partition is `Train=203`, `Valid=45`, `Test=1265`, and the validation subset has only one inactive sample
- **Note**: The paper's Table 1 and dataset-description text agree on `1,522`; the currently downloadable DeepChem/MoleculeNet CSV contains `1,513`. The discrepancy is between the original paper and the currently distributed CSV, not an inconsistency within the paper itself, and the reason for the count change remains unresolved

---

## How to Run

Use MATLAB from the project root and run:

```matlab
run("repro/rp08_bace/rp08_bace.m")
```

You can also open the script and execute it section by section if you want to inspect the scaffold diagnostics and comparison runs interactively.

Prerequisites:

- EasyMolKit project dependencies are installed
- Python initialization through `emk.setup.initPython()` works on your machine
- RDKit is available in the configured Python environment

Main script:

```text
repro/rp08_bace/rp08_bace.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Cache and validate the BACE CSV plus its SHA-256 hash |
| Section 2 | Run nested scaffold CV, seed sensitivity, scaffold-order sensitivity, CSV-split comparison, and fixed scaffold `80/10/10` comparison |
| Section 3 | Evaluate the acceptance gate and classify diagnostics |
| Section 4 | Save a diagnostic pseudo-ROC plot |
| Section 5 | Save `metrics.json` and `lock_snapshot.json` |

---

## Result

Latest verified run (`2026-07-05`):

Local runtime artifact path: `result/runs/20260705_180649_rp08_bace`

| Metric | Value | Note |
|---|---|---|
| Nested scaffold CV ROC-AUC | `0.8815` | Main canonical result |
| Overall pass | `true` | Passes with warnings |
| Fold std (`ddof=1`) | `0.0520` | Fold-summary diagnostic |
| Minimum outer-fold AUC | `0.7996` | Only `+0.0196` above the local lower bound |
| Paper gap | `+0.0145` vs `0.867` | Small positive gap |
| pseudo-ROC AUC | `0.8792` | Diagnostic only |
| Seed panel mean AUC | `0.8796 +/- 0.0019` | Low RF-randomness sensitivity |
| Scaffold-order panel mean AUC | `0.8854 +/- 0.0046` | Order sensitivity stays above the lower bound |
| CSV-native fixed split test AUC (train only) | `0.7599` | Exploratory only |
| Fixed scaffold `80/10/10` test AUC (train only) | `0.8697` | Near the paper's `0.867` |
| Fixed scaffold `80/10/10` test AUC (refit train+valid) | `0.8925` | Diagnostic only |
| Diagnostic summary | `fatal=0`, `warning=5` | Current status |

Environment from the same run:

| Item | Value |
|---|---|
| MATLAB | R2026a |
| Python | 3.10 |
| RDKit | 2024.03.6 |
| Commit | `8f1742f` |

Interpretation:

- The canonical nested scaffold CV result is stable enough to pass the local acceptance criterion
- The fixed-scaffold comparison is close to the published paper value
- The weak predefined CSV validation split is useful as a cautionary example, not as a headline benchmark

---

## Verification

This RP uses one primary acceptance gate and several secondary diagnostics.

Primary acceptance criterion:

| Metric | Criterion | Rationale |
|---|---|---|
| Nested scaffold CV ROC-AUC | `>= 0.78` | Conservative lower-bound guardrail kept below the paper's `0.867` |

Current diagnostic interpretation:

- `fatal`: none in the latest verified run
- `warning`: the canonical result is slightly above the paper value, one seed-panel fold is near the warning buffer, the CSV predefined validation split is severely imbalanced, the predefined refit underperforms train-only, and the fixed-split HP winner is near-tied
- `info`: dataset hash match, no scaffold errors, seed sensitivity summary, scaffold-order summary, and fixed-split comparison context

This means the reproduction is usable and numerically sound, but some interpretation still depends on diagnostic caveats rather than on a single clean benchmark path.

---

## Discussion

### Main Differences from the Paper

| Difference | Details |
|---|---|
| Split protocol | Wu et al. report a fixed scaffold `80/10/10` split; the canonical EasyMolKit run uses 5-fold nested scaffold CV |
| Hyperparameter selection | The paper does not disclose the exact validation protocol; this RP selects `n_estimators` by inner 3-fold scaffold GroupKFold |
| Reproducibility controls | This RP records dataset hash, fold diagnostics, seed sensitivity, scaffold-order sensitivity, and two fixed-split comparisons |

### Practical Interpretation

- The earlier RP08 comparison target `0.83` was incorrect; the paper's Table 3 Random Forest value is `0.867`
- With that correction, the canonical nested-CV result `0.8815` is only modestly above the paper value
- The DeepChem-like fixed scaffold comparison `0.8697` is effectively a near-match to the paper result
- The CSV `Model` split remains a poor validation path because its validation subset is too small and too imbalanced
- The fixed-split runner-up hyperparameter choice is also close to the selected one, so exact fixed-split conclusions should be read with moderate caution

### Remaining Open Points

- The provenance of the CSV `Model` column is still unconfirmed
- The paper reports `1,522` compounds, while the current public CSV contains `1,513`
- The paper does not disclose enough final-training detail to treat the refit result `0.8925` as the main published-style number

---

## Files

| File | Content |
|---|---|
| `README.md` | English canonical README |
| `README.jp.md` | Japanese companion README |
| `rp08_bace.m` | Main reproduction script |
| `rp08_bace_core.py` | Python implementation for fingerprints, scaffold CV, and comparison experiments |
| `lock_template.json` | Runtime metadata template and diagnostic configuration |

Running the script also creates local outputs under `result/runs/<ts>/`, including metrics, ROC plots, and environment snapshots.
