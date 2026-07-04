# RP03: Graph Neural Network - GCN on BBBP Classification

[Japanese README](./README.jp.md)

> **Goal**: Reproduce BBB permeability classification from Yang et al. (2019) with a GCN on the BBBP dataset, compare it against the RP02 ECFP4+LR baseline, and check whether a MATLAB Deep Learning Toolbox implementation remains numerically consistent with the Python reference.

---

## Overview

| Item | Content |
|---|---|
| Paper | Yang, K. et al. (2019). Analyzing Learned Molecular Representations for Property Prediction. *J. Chem. Inf. Model.* 59(8):3370-3388. |
| DOI | [10.1021/acs.jcim.9b00237](https://doi.org/10.1021/acs.jcim.9b00237) |
| Task | Binary classification of BBB permeability |
| Model | Python reference: 3-layer GCNConv + BatchNorm1d + ReLU + Dropout(0.3) + GlobalMeanPool + 2FC. MATLAB branch: same high-level topology in DLT, with the accepted Run-12 using `UseBN=false`. |
| Data | BBBP / MoleculeNet (2039 valid molecules; 2050 source rows) |
| Published metric | Yang et al. scaffold split: Chemprop 0.919, ECFP 0.877 |
| Local comparison target | RP02 random 5-fold CV, ECFP4 + sklearn LR: AUC = 0.9118 |

---

## Scope / Experiment Structure

This RP is a composite repro with two validated branches and one diagnostic history:

| Branch | Role | Canonical result | Status |
|---|---|---|---|
| Python GCN (`rp03_gnn.m`) | Main reproduction and acceptance branch | ROC-AUC CV = **0.9038 +/- 0.0203** | **Validated** |
| MATLAB DLT GCN (`rp03_gnn_matlab.m`) | Cross-implementation reproduction against the Python reference | ROC-AUC CV = **0.8872 +/- 0.0151** | **Validated** |
| `R2_SPEC.md` diagnostics | Design history, BUG-5 investigation, and run log | Run-12 accepted on **2026-06-27** | Reference document |

README keeps only stable guidance and accepted summary values. Detailed run history, failed runs, and the full BUG-5 investigation remain in `R2_SPEC.md`.

---

## Environment (RF02 Version Lock)

Actual versions are written after each run to `result/runs/<timestamp>/lock_snapshot.json`.

### Python GCN (`rp03_gnn.m`)

| Item | Requirement |
|---|---|
| MATLAB | R2025a or later |
| Python | 3.10 (EasyMolKit Embedded Python) |
| RDKit | 2022.03 or later |
| PyTorch | 2.0 or later |
| torch_geometric | 2.0 or later |
| Toolbox | None required for training; MATLAB calls Python through `pyrun` |

### MATLAB DLT GCN (`rp03_gnn_matlab.m`)

| Item | Requirement |
|---|---|
| MATLAB | R2025a or later |
| Toolbox | Deep Learning Toolbox |
| Python | 3.10 for featurization only |
| RDKit | 2022.03 or later |
| GPU | Recommended for the full 5-fold run; CPU is slower but supported |

### Feature Definition (RF01 Required)

| Feature | Tool | Version | Definition |
|---|---|---|---|
| Atom feature vector (25-dim) | RDKit | logged at runtime | Atom type onehot x12 + degree onehot x6 + formal charge onehot x5 + `is_aromatic` x1 + H count normalized x1 |

> `GCNConv` uses graph topology only; bond features are not passed explicitly in this RP.

---

## Data

- **Source**: MoleculeNet BBBP via DeepChem, same source file as RP02
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: MoleculeNet benchmark data for research and educational use
- **Cache path**: `data/benchmark/bbbp.csv`
- **Count**: 2050 source rows, 2039 valid SMILES retained for analysis
- **Data hash**: recorded as `dataset_sha256` in `result/runs/<ts>/lock_snapshot.json`

---

## Script

```text
repro/rp03_gnn/rp03_gnn.m
repro/rp03_gnn/rp03_gnn_core.py
repro/rp03_gnn/rp03_gnn_matlab.m
repro/rp03_gnn/rp03_gnn_matlab_core.m
```

Run from the project root in MATLAB and execute section by section with Ctrl+Enter.

### Python branch (`rp03_gnn.m`)

| Section | Content |
|---|---|
| Section 0 | Environment capture with `emk.setup.snapshot()` |
| Section 1 | Resolve BBBP data path and RP02 fold indices |
| Section 2 | Graph construction, leak-free nested CV training, and fold AUC calculation |
| Section 3 | Comparison report against RP02 baselines |
| Section 4 | RF03 Cat A verification with `emk.repro.verify()` |
| Section 5 | Learning-curve and fold-AUC visualization |
| Section 6 | Save `metrics.json`, `learning_curves.csv`, and `lock_snapshot.json` |

### MATLAB branch (`rp03_gnn_matlab.m`)

| Section | Content |
|---|---|
| Section 0a | Hyperparameter definition |
| Section 0b | Environment capture and run directory creation |
| Section 1 | Resolve RP02-compatible fold indices |
| Section 2 | Python featurization to `featurized.json` |
| Section 3 | MATLAB DLT GCN 5-fold CV training |
| Section 4 | Comparison report against the Python reference |
| Section 5 | Fold-AUC visualization |
| Section 6 | Save `metrics_matlab.json`, `fold_predictions.csv`, and `lock_snapshot.json` |

`lock_template.json` currently defines the Python reference lock schema. MATLAB-specific diagnostics and result fields are stored in `metrics_matlab.json`.

---

## Current Status (validated 2026-06-27)

### Accepted summary

| Branch | Metric | Canonical value | Acceptance role |
|---|---|---|---|
| Python GCN | ROC-AUC CV (5-fold) | **0.9038 +/- 0.0203** | Primary RP03 reference |
| MATLAB DLT GCN | ROC-AUC CV (5-fold) | **0.8872 +/- 0.0151** | Cross-implementation check |

### Canonical provenance

| Item | Provenance |
|---|---|
| Python reference | Pinned Run-12 reference described in `R2_SPEC.md`, with `seed=42`, `batch_size=64`, `dropout=0.3`, `StepLR`, `n_epochs=150` |
| MATLAB reference | Run-12 after the BUG-5 fix, recorded in `R2_SPEC.md` and emitted by `metrics_matlab.json` |
| MATLAB per-fold test AUC | `0.8994 / 0.8641 / 0.8796 / 0.8962 / 0.8967` |

The Python canonical value is intentionally pinned. Later ad hoc reruns may produce slightly different values and should not silently replace this README reference.

---

## Verification (RF03 Numerical Acceptance Criteria)

> RF03 role in this RP: **Cat A only** for pass/fail.  
> Comparisons to RP02 and to the MATLAB branch are contextual checks, not additional pass gates.

### Cat A - Absolute threshold

| Metric | Criterion | Rationale |
|---|---|---|
| ROC-AUC CV | `>= 0.85` | Same data family and split style as RP02, while allowing for architecture and implementation differences from the paper's directed MPNN setup |

**Result**: Python GCN `0.9038` and MATLAB DLT GCN `0.8872` both pass Cat A.

### Contextual comparisons (reference only)

| Comparison | Delta | Interpretation |
|---|---|---|
| Python GCN vs RP02 LR | `-0.0080` | Practically comparable on BBBP random 5-fold CV |
| MATLAB DLT GCN vs Python GCN | `-0.0166` | Within 1 standard deviation of the Python reference |

### Tolerance rationale

1. The paper uses directed MPNN/Chemprop on scaffold split, while RP03 uses GCN on random 5-fold CV.
2. The dataset is small enough that ECFP4 + LR can remain competitive with GNNs.
3. MATLAB and Python use different tensor and batching backends even when the high-level topology matches.

---

## Discussion

### Differences from the paper

| Difference | Details |
|---|---|
| Architecture | Paper: directed MPNN / Chemprop. RP03: 3-layer GCNConv without explicit edge features. |
| Split | Paper: scaffold split with repeated runs. RP03: random stratified 5-fold CV aligned to RP02. |
| Metric role | Paper: reported test-set benchmark. RP03: local CV acceptance metric plus cross-implementation comparison. |

### Interpretation

- RP03 reproduces a strong BBBP GNN baseline, but it does **not** support a stronger claim that graph learning clearly beats the RP02 fingerprint baseline on this random-CV setup.
- The accepted MATLAB port is numerically close to the Python reference, so this RP supports implementation-level reproducibility across the two stacks.
- Earlier MATLAB runs before **2026-06-27** are not valid acceptance evidence. `R2_SPEC.md` documents that BUG-5 in `gcnConvBatch` invalidated Run-1 through Run-11, and Run-12 is the accepted post-fix result.

---

## Related Files

| File | Content |
|---|---|
| `README.md` | English canonical README |
| `README.jp.md` | Japanese companion README |
| `rp03_gnn.m` | Python-branch orchestration |
| `rp03_gnn_core.py` | Python GCN core |
| `rp03_gnn_matlab.m` | MATLAB-branch orchestration |
| `rp03_gnn_matlab_core.m` | MATLAB GCN core |
| `diag1_matlab_forward.m` | Single-molecule MATLAB forward diagnostic |
| `diag1_python_forward.py` | Python counterpart for diag1 |
| `diag3_weight_transfer.py` | Diagnostic used to expose and verify the BUG-5 fix |
| `lock_template.json` | Python reference lock schema |
| `R2_SPEC.md` | Detailed run history, diagnostics, and BUG-5 investigation |
| `result/runs/<ts>/metrics.json` | Python branch metrics |
| `result/runs/<ts>/metrics_matlab.json` | MATLAB branch metrics |
