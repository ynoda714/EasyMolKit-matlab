# RP00: ESOL Aqueous Solubility Prediction

[日本語版 README](./README.jp.md)

This reproduction revisits the ESOL linear model from Delaney (2004) using EasyMolKit, MATLAB, and RDKit-derived descriptors.
It is the baseline reproduction for the ESOL series: the main goal is to show what can be reproduced with a simple four-descriptor linear model and to document the expected accuracy range on the public MoleculeNet ESOL dataset.

---

## Key Takeaway

- This RP reproduces the ESOL idea on the public MoleculeNet ESOL dataset with RDKit descriptor definitions, not Delaney's original software environment.
- A representative 5-fold cross-validation result is `RMSE ~= 1.02` and pooled out-of-fold `R^2 ~= 0.76`.
- Exact coefficient or metric agreement with Delaney (2004) is not expected because both the descriptor definitions and the public dataset scope differ from the original paper.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp00_esol/rp00_esol_pilot.m")
```

| Item | Details |
|---|---|
| Extra libraries | None beyond the base setup |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 23 s |
| Main difference from the paper | Public MoleculeNet table and RDKit descriptors, evaluated by 5-fold CV instead of an in-sample fit |

---

## Overview

| Field | Value |
|---|---|
| Paper | Delaney, J.S. (2004). ESOL: Estimating Aqueous Solubility Directly from Molecular Structure. *J. Chem. Inf. Comput. Sci.* 44(3):1000-1005. |
| DOI | [10.1021/ci034243x](https://doi.org/10.1021/ci034243x) |
| Task | Aqueous solubility prediction (`logS`, mol/L) |
| Model | Linear regression with 4 molecular descriptors |
| Data | MoleculeNet ESOL (`1,128` molecules total; regression count may be smaller after filtering) |
| Main takeaway | The 5-fold CV error is of the same order as the errors Delaney reports; the protocols differ, so this is not a like-for-like comparison |

---

## What This Reproduction Covers

The script reproduces the standard ESOL workflow with these descriptors:

- `LogP`
- `MolWt`
- `NumRotatableBonds`
- `AromaticProportion`

It also documents two practical differences from the original paper:

- Delaney's original `clogP` source differs from RDKit `MolLogP`
- The public MoleculeNet/DeepChem ESOL table contains `1,128` molecules, while the paper trained across `2,874` molecules and separately exposed a `1,144`-molecule "small" subset in supporting information

Because of those differences, this RP should be read as a public-dataset reproduction of the ESOL idea, not as a byte-for-byte reconstruction of the original experimental environment.

---

## Environment

After execution, the script writes a local environment snapshot to `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` are local outputs created when you run the script; they are not part of the repository.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| Toolbox | Statistics and Machine Learning Toolbox |

### Descriptor Definitions

| Descriptor | Tool | Definition |
|---|---|---|
| LogP | RDKit `Descriptors.MolLogP` | Crippen-Wildman `MolLogP`; this is not the same as Delaney's original `clogP` source |
| MolWt | RDKit `Descriptors.MolWt` | Average molecular weight including implicit hydrogens (IUPAC atomic weights) |
| NumRotatableBonds | RDKit `rdMolDescriptors.CalcNumRotatableBonds` | Strict SMARTS-based rotatable-bond count |
| AromaticProportion | `pyrun` batch | Aromatic atom count divided by heavy-atom count |

---

## Data

- **Source**: DeepChem / MoleculeNet `delaney-processed.csv`
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv`
- **License**: CC-BY-NC 4.0 (noncommercial) on the ACS Figshare record of the paper's supporting dataset; DeepChem labels its CSV MIT. See [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)
- **Cache path**: `data/benchmark/esol.csv`
- **Total source count**: `1,128` molecules
- **Paper count note**: Delaney (2004) reports `2,874` training molecules across multiple subsets; the often-cited `1,144` figure corresponds to the supporting-information "small" subset, not the full training corpus
- **Actual regression count**: depends on the run after SMILES-parse and descriptor-NaN filtering; see `metrics.json` field `n_molecules` and `excluded.csv`

---

## How to Run

Use MATLAB from the project root and run:

```matlab
run("repro/rp00_esol/rp00_esol_pilot.m")
```

You can also open the script and execute it section by section if you want to inspect intermediate tables and plots.

Prerequisites:

- EasyMolKit project dependencies are installed
- Python initialization through `emk.setup.initPython()` works on your machine
- RDKit is available in the configured Python environment

Main script:

```text
repro/rp00_esol/rp00_esol_pilot.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Load the ESOL dataset and compute the dataset hash |
| Section 2 | Parse SMILES and compute descriptors |
| Section 3 | Fit the linear regression model on all molecules |
| Section 4 | Run 5-fold cross-validation |
| Section 5 | Summarize acceptance metrics |
| Section 6 | Save runtime outputs |

---

## Result

Representative result (the re-run on R2026b listed in [docs/repro.md](../../docs/repro.md) agrees with it at the precision shown there):

| Metric | Value | Note |
|---|---|---|
| RMSE (full dataset fit) | `1.0116` | Descriptive only |
| R^2 (full dataset fit) | `0.7680` | Descriptive only |
| RMSE (5-fold CV, pooled OOF) | about `1.02` | Main accuracy summary used by later ESOL reproductions |
| RMSE (5-fold CV, fold average) | `1.0166 +/- 0.0243` | Reference summary across folds |
| R^2 (5-fold CV, pooled OOF) | about `0.76` | Main cross-validation signal |

Interpretation:

- The error level is of the same order as in the original ESOL study (not a like-for-like comparison)
- The paper's `R^2 = 0.72` (Table 1, `n = 2,874`) and `R^2 = 0.69` (Table 3, the `1,305`-compound subset with measured melting points used for the GSE comparison) are in-sample fits, not held-out metrics
- The paper also reports a `528`-compound blind test with `R^2 = 0.55`, `SE = 0.96`, and `AAE = 0.83`; RP00's pooled OOF `R^2` (`~0.76`) is numerically higher, but it is still not a like-for-like comparison because the dataset scope, descriptor definitions, and evaluation protocol differ
- Coefficient direction is broadly consistent with the paper even when magnitudes differ

Example coefficients from the representative run:

```text
(Intercept)  +0.255
LogP         -0.745
MolWt        -0.0065
RotBonds     +0.0026
AroProp      -0.422
```

---

## Verification

This RP is a baseline calibration run for the ESOL workflow, not a pass/fail verification run by itself.
The acceptance range recorded here is set by EasyMolKit for the public MoleculeNet/RDKit setup; it is not taken from Delaney's paper:

| Metric | Practical target |
|---|---|
| 5-fold CV RMSE | `<= 1.20` |
| 5-fold CV R^2 | `>= 0.75` |

These bounds are intentionally looser than the representative RP00 local run (`RMSE ~= 1.02`, `R^2 ~= 0.76`) so that later ESOL reproductions can be compared under the same public-dataset protocol.
They should not be described as paper-derived thresholds.

---

## Discussion

### Main differences from the original paper

| Difference | Details |
|---|---|
| LogP implementation | Delaney used a different `clogP` source; this RP uses RDKit Crippen-Wildman `MolLogP` |
| Dataset scope | Paper training setup: `2,874` molecules across multiple subsets; public MoleculeNet version used here: `1,128` molecules |
| Evaluation style | The paper reports both in-sample fits (`R^2 = 0.72` in Table 1 and `R^2 = 0.69` in the `1,305`-compound melting-point subset in Table 3) and a `528`-compound blind test (`R^2 = 0.55`); this RP emphasizes 5-fold CV behavior instead |
| Rotatable-bond definition | RDKit strict rotatable-bond counting may differ from the paper's implicit definition |

### Why the coefficient match is imperfect

- `LogP` is one plausible source of systematic mismatch, but it is not sufficient by itself to explain all coefficient gaps
- `NumRotatableBonds` and `AromaticProportion` also show substantial deviations, which points to descriptor-definition differences and dataset-scope differences in addition to `LogP`
- Dataset curation differences between the public table and the paper further shift both the fit and the coefficient magnitudes

### Practical takeaway

If you want a compact public ESOL baseline in EasyMolKit, this RP is suitable.
If you want stronger ESOL performance, use later RP variants rather than expecting this exact four-descriptor model to close the remaining gap.

---

## Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp00_esol_pilot.m` | Reproduction script |
| `lock_template.json` | Runtime metadata template |

Running the script also creates local outputs under `result/runs/<ts>/`, including metrics, predictions, and environment snapshots.
