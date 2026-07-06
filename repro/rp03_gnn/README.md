# RP03: Graph Neural Network - GCN on BBBP Classification

[Japanese README](./README.jp.md)

This reproduction trains a Graph Convolutional Network (GCN) for blood-brain barrier (BBB) permeability classification on the MoleculeNet BBBP dataset, inspired by the graph-based molecular property models in Yang et al. (2019). It compares the GCN result against the RP02 ECFP4 + logistic-regression baseline, and checks whether a MATLAB Deep Learning Toolbox implementation stays numerically consistent with a Python reference implementation.

---

## Key Takeaway

- The GCN reaches ROC-AUC CV `0.9038 +/- 0.0203`, which is close to but not clearly better than the RP02 fingerprint + logistic-regression baseline (`0.9143`). On this dataset size, a simple fingerprint baseline remains competitive with graph learning.
- Two independent implementations are cross-checked: a Python (PyTorch Geometric) reference and a MATLAB Deep Learning Toolbox port. The MATLAB port reaches `0.8872 +/- 0.0151`, within about one standard deviation of the Python result.
- Implementation lesson: an early batch-normalization bug in the MATLAB implementation invalidated the first several training runs. Only the fixed implementation, validated on `2026-06-27`, should be used as the MATLAB reference. If you port a GCN with batch normalization to a new framework, verify the normalization statistics independently before trusting the trained result.

---

## Overview

| Item | Content |
|---|---|
| Paper | Yang, K. et al. (2019). Analyzing Learned Molecular Representations for Property Prediction. *J. Chem. Inf. Model.* 59(8):3370-3388. |
| DOI | [10.1021/acs.jcim.9b00237](https://doi.org/10.1021/acs.jcim.9b00237) |
| Task | Binary classification of BBB permeability |
| Model | Python reference: 3-layer GCNConv + BatchNorm1d + ReLU + Dropout(0.3) + GlobalMeanPool + 2FC. MATLAB branch: same high-level topology in Deep Learning Toolbox, with the validated configuration using `UseBN=false`. |
| Data | BBBP / MoleculeNet (2,039 valid molecules; 2,050 source rows) |
| Published comparison context | Yang et al. report BBBP results on a scaffold split for directed MPNN / Chemprop-style graph models and fingerprint baselines; this RP does not reuse the paper's exact architecture or split |
| Local comparison target | RP02 random 5-fold CV, ECFP4 + sklearn logistic regression: AUC = 0.9143 |

---

## Scope / Experiment Structure

This RP contains two validated implementations plus a diagnostic history kept for provenance:

| Branch | Role | Result | Status |
|---|---|---|---|
| Python GCN (`rp03_gnn.m`) | Main reproduction and acceptance branch | ROC-AUC CV = **0.9038 +/- 0.0203** | Validated |
| MATLAB DLT GCN (`rp03_gnn_matlab.m`) | Cross-implementation check against the Python reference | ROC-AUC CV = **0.8872 +/- 0.0151** | Validated |

The README keeps only stable guidance and the validated summary values. Earlier diagnostic runs, including the runs affected by the batch-normalization bug described above, are kept as internal development history and are not part of this public summary.

---

## Environment

Actual versions are written after each run to the local runtime artifact `result/runs/<timestamp>/lock_snapshot.json`.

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

### Feature Definition

| Feature | Tool | Definition |
|---|---|---|
| Atom feature vector (25-dim) | RDKit | Atom type one-hot x12 + degree one-hot x6 + formal charge one-hot x5 + `is_aromatic` x1 + normalized H count x1 |

> `GCNConv` uses graph topology only; bond features are not passed explicitly in this RP.

---

## Data

- **Source**: MoleculeNet BBBP via DeepChem, same source file as RP02
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: MoleculeNet benchmark data for research and educational use
- **Cache path**: `data/benchmark/bbbp.csv`
- **Count**: 2,050 source rows, 2,039 valid SMILES retained for analysis
- **Data hash**: recorded as `dataset_sha256` in the local runtime artifact `result/runs/<ts>/lock_snapshot.json`

---

## Script

```text
repro/rp03_gnn/rp03_gnn.m
repro/rp03_gnn/rp03_gnn_core.py
repro/rp03_gnn/rp03_gnn_matlab.m
repro/rp03_gnn/rp03_gnn_matlab_core.m
```

Run from the project root in MATLAB and execute section by section.

### Python branch (`rp03_gnn.m`)

| Section | Content |
|---|---|
| Section 0 | Environment capture with `emk.setup.snapshot()` |
| Section 1 | Resolve BBBP data path and RP02 fold indices |
| Section 2 | Graph construction, leak-free nested CV training, and fold AUC calculation |
| Section 3 | Comparison report against the RP02 baseline |
| Section 4 | Acceptance check with `emk.repro.verify()` |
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

| Branch | Metric | Value | Role |
|---|---|---|---|
| Python GCN | ROC-AUC CV (5-fold) | **0.9038 +/- 0.0203** | Primary RP03 reference |
| MATLAB DLT GCN | ROC-AUC CV (5-fold) | **0.8872 +/- 0.0151** | Cross-implementation check |

### Provenance

| Item | Provenance |
|---|---|
| Python reference | `seed=42`, `batch_size=64`, `dropout=0.3`, `StepLR`, `n_epochs=150` |
| MATLAB reference | Result recorded after the batch-normalization fix described above, emitted by `metrics_matlab.json` |
| MATLAB per-fold test AUC | `0.8994 / 0.8641 / 0.8796 / 0.8962 / 0.8967` |

The Python reference value is intentionally pinned. Later ad hoc reruns may produce slightly different values and should not silently replace this README reference.

---

## Verification (Numerical Acceptance Criteria)

> The only pass/fail gate in this RP is the ROC-AUC threshold below. Comparisons to RP02 and between the two branches are contextual checks, not additional pass gates.

### Primary threshold

| Metric | Criterion | Rationale |
|---|---|---|
| ROC-AUC CV | `>= 0.85` | Same data family and split style as RP02, while allowing for architecture and implementation differences from the paper's directed MPNN setup |

**Result**: Python GCN `0.9038` and MATLAB DLT GCN `0.8872` both pass.

### Contextual comparisons (reference only)

| Comparison | Delta | Interpretation |
|---|---|---|
| Python GCN vs RP02 LR | `-0.0105` | Practically comparable on BBBP random 5-fold CV |
| MATLAB DLT GCN vs Python GCN | `-0.0166` | Within 1 standard deviation of the Python reference |

### Tolerance rationale

1. The paper uses directed MPNN/Chemprop on a scaffold split, while RP03 uses a GCN on random 5-fold CV.
2. The dataset is small enough that ECFP4 + logistic regression can remain competitive with GNNs.
3. MATLAB and Python use different tensor and batching backends even when the high-level topology matches.

---

## Discussion

### Differences from the paper

| Difference | Details |
|---|---|
| Architecture | Paper: directed MPNN / Chemprop. RP03: 3-layer GCNConv without explicit edge features. |
| Split | Paper: scaffold split with repeated runs. RP03: random stratified 5-fold CV aligned with RP02. |
| Metric role | Paper: reported test-set benchmark. RP03: local CV acceptance metric plus cross-implementation comparison. |

### Interpretation

- RP03 reproduces a strong BBBP GNN baseline, but it does **not** support a stronger claim that graph learning clearly beats the RP02 fingerprint baseline on this random-CV setup.
- The MATLAB port is numerically close to the Python reference, so this RP supports implementation-level reproducibility across the two stacks.
- MATLAB runs before the batch-normalization fix (`2026-06-27`) are not valid acceptance evidence; only the post-fix result should be used for comparison.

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
| `diag1_python_forward.py` | Python counterpart for the forward diagnostic |
| `diag3_weight_transfer.py` | Diagnostic used to verify the batch-normalization fix |
| `lock_template.json` | Python reference lock schema |
| `result/runs/<ts>/metrics.json` | Python branch metrics (local runtime output) |
| `result/runs/<ts>/metrics_matlab.json` | MATLAB branch metrics (local runtime output) |
