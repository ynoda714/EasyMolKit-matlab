# RP03: Graph Neural Network - GCN on BBBP Classification

[Japanese README](./README.jp.md)

This reproduction trains a Graph Convolutional Network (GCN) for blood-brain barrier (BBB) permeability classification on the MoleculeNet BBBP dataset, inspired by the graph-based molecular property models in Yang et al. (2019). It compares the GCN result against the RP02 ECFP4 + logistic-regression baseline, and checks whether a MATLAB Deep Learning Toolbox implementation stays numerically consistent with a Python reference implementation.

---

## Key Takeaway

- The GCN reaches ROC-AUC CV `0.8985 +/- 0.0172`, which is close to but not clearly better than the RP02 fingerprint + logistic-regression baseline (`0.9143`). On this dataset size, a simple fingerprint baseline remains competitive with graph learning.
- Two independent implementations are cross-checked: a Python (PyTorch Geometric) reference and a MATLAB Deep Learning Toolbox port. The MATLAB port reaches `0.8872 +/- 0.0151`, within about one standard deviation of the Python result.
- Implementation lesson: a batch-normalization mistake can silently invalidate training. If you port a GCN with batch normalization to another framework, check the normalization statistics independently. The validated MATLAB configuration uses `UseBN=false`.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp03_gnn/rp03_gnn.m")
run("repro/rp03_gnn/rp03_gnn_matlab.m")
```

| Item | Details |
|---|---|
| Extra libraries | `emk.setup.installExtra("repro")`, run once beforehand |
| Run time on MATLAB Online (CPU only, 2026-12-26) | Python `98 s`; MATLAB `653 s` (`432 s` on Desktop with an RTX 3060) |
| Main difference from the paper | 3-layer GCN instead of a directed MPNN; random 5-fold CV instead of a scaffold split |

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

This RP contains two validated implementations plus diagnostic scripts:

| Branch | Role | Result | Status |
|---|---|---|---|
| Python GCN (`rp03_gnn.m`) | Main reproduction and acceptance branch | ROC-AUC CV = **0.8985 +/- 0.0172** | Validated |
| MATLAB DLT GCN (`rp03_gnn_matlab.m`) | Cross-implementation check against the Python reference | ROC-AUC CV = **0.8872 +/- 0.0151** | Validated |

Only the validated summary values are reported here.

---

## Environment

Actual versions are written after each run to the local runtime artifact `result/runs/<timestamp>/lock_snapshot.json`.

### Python GCN (`rp03_gnn.m`)

| Item | Requirement |
|---|---|
| MATLAB | R2026b (main script re-run, diagnostics not re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| PyTorch | 2.15.0, CPU build (installed by `emk.setup.installExtra("repro")`; 2.16.0 breaks torch_geometric) |
| torch_geometric | 2.8.1 (works without the scatter / sparse / cluster companion packages) |
| Toolbox | None required for training; MATLAB calls Python through `pyrun` |

### MATLAB DLT GCN (`rp03_gnn_matlab.m`)

| Item | Requirement |
|---|---|
| MATLAB | R2026b (main script re-run, diagnostics not re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Toolbox | Deep Learning Toolbox |
| Python | 3.14 for featurization only |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| GPU | Optional. The 5-fold run took `432 s` on Desktop with an RTX 3060 and `653 s` on MATLAB Online (CPU only) |

### Feature Definition

| Feature | Tool | Definition |
|---|---|---|
| Atom feature vector (25-dim) | RDKit | Atom type one-hot x12 + degree one-hot x6 + formal charge one-hot x5 + `is_aromatic` x1 + normalized H count x1 |

> `GCNConv` uses graph topology only; bond features are not passed explicitly in this RP.

---

## Data

- **Source**: MoleculeNet BBBP via DeepChem, same source file as RP02
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: MIT for the MoleculeNet packaging; the original publication's terms are not verified. See [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)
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

## Current Status (R2026b re-run, 2026-12-25)

### Accepted summary

| Branch | Metric | Value | Role |
|---|---|---|---|
| Python GCN | ROC-AUC CV (5-fold) | **0.8985 +/- 0.0172** | Primary RP03 reference |
| MATLAB DLT GCN | ROC-AUC CV (5-fold) | **0.8872 +/- 0.0151** | Cross-implementation check |

### Provenance

| Item | Provenance |
|---|---|
| Python reference | `seed=42`, `batch_size=64`, `dropout=0.3`, `StepLR`, `n_epochs=150` |
| MATLAB reference | `UseBN=false`, written to `metrics_matlab.json` |
| MATLAB per-fold test AUC | `0.8994 / 0.8641 / 0.8796 / 0.8962 / 0.8967` |

The Python values come from the R2026b re-run (`seed=42`, torch 2.15.0, torch_geometric 2.8.1). On MATLAB Online (CPU) the same scripts gave `0.8990 +/- 0.0170` (Python) and `0.8873 +/- 0.0146` (MATLAB). The earlier record (earlier library versions) was `0.9038 +/- 0.0203`; the difference of `-0.0053` is within one standard deviation, and the cause (library versions) is not confirmed.

---

## Verification (Numerical Acceptance Criteria)

> The only pass/fail gate in this RP is the ROC-AUC threshold below. Comparisons to RP02 and between the two branches are contextual checks, not additional pass gates.

### Primary threshold

| Metric | Criterion | Rationale |
|---|---|---|
| ROC-AUC CV | `>= 0.85` | Same data family and split style as RP02, while allowing for architecture and implementation differences from the paper's directed MPNN setup |

**Result**: Python GCN `0.8985` and MATLAB DLT GCN `0.8872` both pass.

### Contextual comparisons (reference only)

| Comparison | Delta | Interpretation |
|---|---|---|
| Python GCN vs RP02 LR | `-0.0158` | Practically comparable on BBBP random 5-fold CV |
| MATLAB DLT GCN vs Python GCN | `-0.0113` | Within 1 standard deviation of the Python reference |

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

---

## Related Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp03_gnn.m` | Python-branch orchestration |
| `rp03_gnn_core.py` | Python GCN core |
| `rp03_gnn_matlab.m` | MATLAB-branch orchestration |
| `rp03_gnn_matlab_core.m` | MATLAB GCN core |
| `diag1_matlab_forward.m` | Layer-wise forward export. Diagnostic only; not re-run on R2026b |
| `diag1_python_forward.py` | Forward comparison in Python. Diagnostic only; not re-run on R2026b |
| `diag3_weight_transfer.py` | MATLAB weights evaluated in Python. Diagnostic only; not re-run on R2026b |
| `rp03_gnn_matlab_smoke.m` | Small smoke run of the MATLAB branch. Diagnostic only; not re-run on R2026b |
| `KNOWN_ISSUE.md` | Known issues of the MATLAB branch |
| `lock_template.json` | Python reference lock schema |
| `result/runs/<ts>/metrics.json` | Python branch metrics (local runtime output) |
| `result/runs/<ts>/metrics_matlab.json` | MATLAB branch metrics (local runtime output) |
