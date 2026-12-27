# RP07: Lipophilicity LogD Regression

[日本語 README](./README.jp.md)

This reproduction revisits the MoleculeNet Lipophilicity regression benchmark in EasyMolKit/MATLAB with Morgan ECFP4 fingerprints and Random Forest regression.
It defines one canonical MATLAB acceptance path for RP07 and keeps the cross-language checks, split-protocol checks, and DeepChem primary-source audit as supplementary diagnostics rather than as the main acceptance gate.

---

## Key Takeaway

- The canonical RP07 result is the MATLAB `TreeBagger` path in `rp07_lipophilicity.m`, evaluated by pooled out-of-fold RMSE.
- A representative validated run gives `RMSE CV = 0.8464`, which passes the current acceptance threshold of `<= 0.90`.
- Cross-language comparison and primary-source audit are useful interpretation tools, but RP07 does not treat them as proof of the exact historical code path behind Wu et al.'s reported Lipophilicity benchmark values.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp07_lipophilicity/rp07_lipophilicity.m")
```

| Item | Details |
|---|---|
| Extra libraries | None beyond the base setup |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 229 s |
| Main difference from the paper | Random Forest with 5-fold CV; the paper's best values come from XGBoost and graph models |

---

## Overview

| Field | Value |
|---|---|
| Paper | Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular Machine Learning. *Chem. Sci.* 9:513-530. |
| DOI | [10.1039/C7SC02664A](https://doi.org/10.1039/C7SC02664A) |
| Task | Regression of lipophilicity `LogD` at pH 7.4 |
| Model | MATLAB `TreeBagger` with Morgan ECFP4 (`radius=2`, `nBits=2048`), `nTrees=100`, `NumPredictorsToSample=round(nBits/3)`, `MinLeafSize=5` |
| Data | MoleculeNet Lipophilicity / ChEMBL (`4,200` molecules) |
| Paper context | MoleculeNet Table 1 lists Lipophilicity as `4,200` compounds with random split and RMSE; Table 3 reports `XGBoost: 0.799` as the best conventional result and `GC: 0.655` as the best graph-based result, so this RP should not describe `0.655` as a Random Forest benchmark |
| Main takeaway | The canonical MATLAB Random Forest path is reproducible and passes this RP's acceptance criteria, while the supporting diagnostics clarify split provenance and implementation-gap questions without redefining acceptance |

---

## What This Reproduction Covers

The canonical script reproduces a MoleculeNet-style lipophilicity baseline with:

- binary Morgan ECFP4 fingerprints generated with RDKit
- MATLAB Random Forest regression via `TreeBagger`
- 5-fold cross-validation with pooled out-of-fold evaluation
- dataset hashing and runtime lock snapshots

This RP also includes supplementary diagnostics for questions that are important but not part of canonical acceptance:

- MATLAB vs sklearn Random Forest comparison under matched rows and folds
- multiseed robustness checks for the canonical MATLAB setup
- split-protocol comparison between repeated random CV and repeated random 80/10/10 splits
- a DeepChem primary-source audit with staged benchmark-like reruns

Because of that separation, RP07 should be read as a validated MATLAB reproduction plus a set of interpretation aids, not as a fully provenance-closed reconstruction of the historical MoleculeNet benchmark pipeline.

---

## Environment

After execution, the scripts write a local environment snapshot to `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` are local outputs created when you run the script; they are not part of the repository.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (main script re-run, diagnostics not re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| Toolbox | Statistics and Machine Learning Toolbox |

### Feature Definition

| Feature | Tool | Definition |
|---|---|---|
| Morgan ECFP4 | RDKit | `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` binary 2048-bit fingerprint |

---

## Data

- **Source**: ChEMBL experimental `LogD` at pH 7.4, distributed through MoleculeNet / DeepChem
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv`
- **License**: CC BY-SA 3.0 (ChEMBL)
- **Cache path**: `data/benchmark/lipophilicity.csv`
- **Total source count**: `4,200` molecules
- **Data hash**: stored as `dataset_sha256` in `lock_snapshot.json`

---

## How to Run

Run the canonical reproduction from the project root in MATLAB:

```matlab
run("repro/rp07_lipophilicity/rp07_lipophilicity.m")
```

You can also open the script and execute it section by section if you want to inspect intermediate tables and diagnostics.

Prerequisites:

- EasyMolKit project dependencies are installed
- Python initialization through `emk.setup.initPython()` succeeds
- RDKit is available in the configured Python environment

Main script:

```text
repro/rp07_lipophilicity/rp07_lipophilicity.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Load the Lipophilicity dataset and compute the dataset hash |
| Section 2 | Parse SMILES and compute Morgan ECFP4 fingerprints |
| Section 3 | Fit the full-data Random Forest model |
| Section 4 | Run 5-fold cross-validation and collect pooled OOF predictions |
| Section 5 | Evaluate acceptance metrics |
| Section 6 | Save metrics, predictions, figures, and runtime outputs |

Supplementary scripts:

| Script | Role |
|---|---|
| `r3_sklearn_rf.m` / `r3_sklearn_rf.py` | Cross-language diagnostic under matched rows and matched folds |
| `rp07_multiseed_check.m` | Multiseed robustness check for the canonical MATLAB setting |
| `rp07_split_protocol_check.m` | Protocol comparison between repeated random 5-fold CV and repeated random 80/10/10 |
| `rp07_primary_source_check.m` / `rp07_primary_source_check.py` | DeepChem primary-source audit and staged benchmark-like rerun |

### `rp07_primary_source_check.*` Scope

- fetches fixed DeepChem source URLs and records SHA-256 hashes for the fetched files
- compares the local dataset hash against the canonical RP07 lock snapshot
- checks that the DeepChem-side source bit width matches the MATLAB-side `sourceNBits`
- uses five staged exploratory settings: `A_main_exact`, `B_max_features_only`, `C_bits_only_1024`, `D_bits_and_trees`, and `E_full_benchmark_like`
- treats `A -> B -> C -> D -> E` as the multiple-comparison family, while `A vs E` is reported only as an endpoint summary
- uses a separate seed panel `142:151`, distinct from the earlier `42:51` RP07 checks

---

## Result

Representative validated canonical run (`2026-07-03`):

- `result/runs/<timestamp>_rp07_lipophilicity/metrics.json`
- `result/runs/<timestamp>_rp07_lipophilicity/lock_snapshot.json`

| Metric | Value | Note |
|---|---|---|
| RMSE (full-data train) | `0.5375` | Descriptive only |
| MAE (full-data train) | `0.4074` | Descriptive only |
| R^2 (full-data train) | `0.8003` | Descriptive only |
| RMSE CV (fold mean) | `0.8459 +/- 0.0296` | Secondary diagnostic |
| RMSE CV (pooled OOF) | `0.8464` | Main acceptance metric |
| MAE CV (fold mean) | `0.6496 +/- 0.0293` | Reference summary |
| R^2 CV (fold average) | `0.5033 +/- 0.0302` | Secondary diagnostic |
| R^2 CV (pooled OOF) | `0.5049` | Secondary diagnostic |

Interpretation:

- The canonical MATLAB path passes the current RMSE-based acceptance gate with margin.
- `R^2` remains useful as context for model behavior, but it is no longer part of PASS/FAIL classification.

The R2026b re-run of 2026-12 gave pooled OOF RMSE `0.846` ([docs/repro.md](../../docs/repro.md)). The runtime details below belong to the run of 2026-07-03:

| Field | Value |
|---|---|
| Run date | `2026-07-03` |
| MATLAB | `R2026a` |
| Python | `3.10` |
| RDKit | `2024.03.6` |

---

## Verification

This RP uses a single RMSE-based acceptance gate on the canonical MATLAB path.
Current canonical acceptance depends on pooled OOF RMSE only.

| Metric | Practical target |
|---|---|
| RMSE CV (pooled OOF) | `<= 0.90` |

The RMSE threshold is a pragmatic engineering tolerance, not a direct paper-derived Random Forest acceptance bound.
MoleculeNet Table 3 reports `0.799` for the best conventional Lipophilicity result (`XGBoost`) and `0.655` for the best graph-based result (`GC`), so RP07 does not use either paper value as a literal acceptance constant.

Latest validated status:

- RMSE CV (pooled OOF): `0.8464` -> PASS
- Overall acceptance: PASS

Notes:

- `R^2` is retained as a secondary diagnostic and is not part of PASS/FAIL.
- The script records the dataset SHA-256 and stops if it cannot be computed; it does not compare it with a reference value.

---

## Discussion

### Canonical vs Exploratory Paths

| Path | Role | Canonical? |
|---|---|---|
| `rp07_lipophilicity.m` | Main MATLAB reproduction and acceptance path | Yes |
| `r3_sklearn_rf.*` | Cross-language implementation diagnostic | No |
| `rp07_multiseed_check.m` | Robustness diagnostic for seed sensitivity | No |
| `rp07_split_protocol_check.m` | Split-protocol sensitivity diagnostic | No |
| `rp07_primary_source_check.*` | Primary-source audit and staged benchmark-like rerun | No |

### Current Interpretation Boundaries

- The canonical RP07 claim is limited to the MATLAB path and its RMSE-based acceptance gate.
- The primary-source audit is exploratory and is intended to decompose benchmark-like differences rather than redefine acceptance.
- The staged audit isolates `max_features`, `nBits`, `n_estimators`, and `min_samples_leaf` as separate factors, and excludes `A vs E` from the multiple-comparison correction family.
- The paper benchmark values `0.799` (XGBoost) and `0.655` (GC) remain context only; this RP does not claim to have closed their exact generating code paths from historical source.

### Split Provenance Status

- MoleculeNet Table 1 supports a random split recommendation for Lipophilicity.
- The fetched `lipo_datasets.py` loader currently defaults to scaffold splitting.
- RP07 therefore treats split provenance as unresolved and does not claim that Wu et al.'s reported Lipophilicity benchmark values have been fully provenance-verified from source code alone.

### Cross-Language Interpretation Boundary

- `r3_sklearn_rf.*` supports the narrower claim that feature-sampling and leaf-size mismatches materially affect MATLAB/sklearn comparisons.
- It does not, by itself, prove that protocol choice explains most of the gap to the published benchmark.

---

## Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp07_lipophilicity.m` | Main reproduction script |
| `r3_sklearn_rf.m` / `r3_sklearn_rf.py` | Cross-language comparison diagnostic |
| `rp07_multiseed_check.m` | Multiseed robustness check |
| `rp07_split_protocol_check.m` | Split-protocol sensitivity check |
| `rp07_primary_source_check.m` / `rp07_primary_source_check.py` | Primary-source audit and staged benchmark-like rerun |
| `lock_template.json` | Runtime metadata template |

Running the scripts also creates local outputs under `result/runs/<ts>/`, including metrics, predictions, figures, lock snapshots, and primary-source audit summaries.
