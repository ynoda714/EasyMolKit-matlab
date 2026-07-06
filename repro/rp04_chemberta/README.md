# RP04: ChemBERTa BBBP Linear Probe

[Japanese README](./README.jp.md)

This reproduction tests whether a frozen ChemBERTa encoder plus a simple linear classifier is a strong BBBP baseline on the MoleculeNet/DeepChem BBBP dataset.

---

## Overview

| Field | Value |
|---|---|
| Paper | Chithrananda, S. et al. (2020). ChemBERTa: Large-Scale Self-Supervised Pretraining for Molecular Property Prediction. *arXiv*:2010.09885. |
| DOI | [10.48550/arXiv.2010.09885](https://doi.org/10.48550/arXiv.2010.09885) |
| Task | Binary BBB permeability classification |
| Model | `seyonec/ChemBERTa-zinc-base-v1` frozen encoder + logistic-regression linear probe |
| Data | BBBP from MoleculeNet / DeepChem (`2039` valid molecules from `2050` rows) |
| Paper context | Chithrananda et al. report BBBP on a scaffold-based `80/10/10` split with full-model fine-tuning; Table 1 gives ChemBERTa 10M `ROC-AUC = 0.643` and D-MPNN `ROC-AUC = 0.708` |
| Main result | The representative `max_length=512` run reaches **ROC-AUC CV = 0.9270 +/- 0.0107** |

> **Note**: The `ChemBERTa 10M ROC-AUC = 0.643` value above is cited for general paper context only, not as a same-model comparison. Chithrananda et al.'s `ChemBERTa 10M` was pretrained on a 10M-SMILES PubChem subset, while this RP's checkpoint (`seyonec/ChemBERTa-zinc-base-v1`) was pretrained on a different, smaller ZINC-~100K subset -- a different corpus and scale, not the same model lineage. See "Differences from the Paper" for detail.

---

## Key Takeaway

- Frozen ChemBERTa CLS embeddings already provide a strong BBBP baseline in this setup, outperforming the representative RP02 and RP03 baselines used for local comparison.
- Increasing the token limit from `128` to `512` removes all truncation, but the measured AUC change is negligible: `0.9271 -> 0.9270` (`delta = -0.0001`).

Minimal rerun entry point:

```matlab
result_json = run_rp04(csv_path, max_len=512);
```

The main practical lesson is that the earlier `max_length=128` truncation issue was real but small for BBBP in this frozen-embedding setting.

---

## Scope

This directory contains one main reproduction path and two follow-up variants:

| Path | Python role | MATLAB role | Purpose |
|---|---|---|---|
| `rp04_chemberta.m` | Tokenization, ChemBERTa embedding, logistic regression | Orchestration and reporting | Main public result |
| `rp04_chemberta_f1.m` | Tokenization and embedding | `fitclinear` logistic regression | Check that the classifier stage can move into MATLAB |
| `rp04_chemberta_f1a.m` | Tokenization only | ONNX ChemBERTa inference + `fitclinear` logistic regression | Check that almost the full downstream path can move into MATLAB |

This is not a byte-for-byte recreation of the original paper. The split protocol, checkpoint choice, and downstream training method differ from the paper and are documented below.

---

## Environment

Actual runtime versions are written to a local `lock_snapshot.json` under the run directory after execution.

| Item | Requirement |
|---|---|
| MATLAB | R2025a or later |
| Python | 3.10 |
| RDKit | 2022.03 or later |
| transformers | 5.0 or later |
| scikit-learn | 1.0 or later |
| onnx | Needed only for the `rp04_chemberta_f1a.m` ONNX path |
| Toolbox | Main path: none beyond MATLAB/Python interop. `rp04_chemberta_f1.m` needs Statistics and Machine Learning Toolbox. `rp04_chemberta_f1a.m` also needs Deep Learning Toolbox. |

### Feature Definition

| Feature | Tool | Definition |
|---|---|---|
| ChemBERTa CLS embedding | `seyonec/ChemBERTa-zinc-base-v1` | Final-layer `[CLS]` representation from a frozen RoBERTa-style encoder after SMILES tokenization |

---

## Data

- **Source**: MoleculeNet / DeepChem BBBP
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv`
- **License**: MoleculeNet benchmark data for research and educational use
- **Cache path**: `data/benchmark/bbbp.csv`
- **Count used here**: `2039` valid molecules from `2050` rows
- **Data hash**: recorded in the local runtime `lock_snapshot.json`

---

## How to Run

From the project root in MATLAB:

```matlab
cd repro/rp04_chemberta
edit rp04_chemberta.m
```

Run the script section by section with Ctrl+Enter.

Prerequisites:

- MATLAB can initialize the configured Python environment
- That Python environment includes RDKit, `transformers`, and `scikit-learn`
- The ChemBERTa checkpoint is available locally or can be downloaded from Hugging Face
- `onnx` is additionally required only for `rp04_chemberta_f1a.m`

Main script structure:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Load BBBP data and resolve paths |
| Section 2 | Load local RP02 / RP03 comparison baselines if available |
| Section 3 | Extract ChemBERTa embeddings and run 5-fold CV with `max_length=512` |
| Section 4 | Audit token lengths and compare `max_length=128` vs `512` |
| Section 5 | Summarize comparison against RP02 / RP03 |
| Section 6 | Save plots |
| Section 7 | Run the local AUC threshold check |
| Section 8 | Save metrics and runtime metadata |

---

## Expected Result

### Main path

Representative validated run date: **2026-06-26**.

| Metric | Value | Interpretation |
|---|---|---|
| ROC-AUC CV | **0.9270 +/- 0.0107** | Main ChemBERTa result |
| RP02 comparison baseline | `0.9143 +/- 0.0089` | Representative local LR+ECFP4 baseline loaded in that run |
| RP03 comparison baseline | `0.9038 +/- 0.0203` | Representative local GCN baseline |
| Delta vs RP02 | `+0.0128` | ChemBERTa is higher on this run |
| Delta vs RP03 | `+0.0232` | ChemBERTa is higher on this run |

These RP02 and RP03 comparison rows are run-dependent because the script loads the latest locally available upstream metrics when present. If those local upstream references change, the comparison values can also change.

### Token-length audit

| Setting | Truncated molecules | ROC-AUC CV |
|---|---:|---:|
| `max_length=128` | `26 / 2039` (`1.3%`) | `0.9271` |
| `max_length=512` | `0 / 2039` (`0.0%`) | `0.9270` |

Observed difference: **`delta_auc = -0.0001`**, which is negligible for this dataset and setup.

### Follow-up variants

| Variant | AUC CV | Status | Interpretation |
|---|---:|---|---|
| `rp04_chemberta_f1.m` | `0.9138 +/- 0.0088` | Reproducible follow-up | MATLAB can replace the classifier stage with a small drop from the Python main path |
| `rp04_chemberta_f1a.m` | `0.9138 +/- 0.0087` | Recorded follow-up | A successful run is noted in the script header, but the corresponding saved local artifact is not retained in the current workspace |

Because the F1-a saved artifact is not retained here, it should be treated as a recorded follow-up result rather than the primary published evidence for RP04.

---

## Verification

The practical acceptance check in this directory is a simple local threshold:

| Metric | Acceptance rule |
|---|---|
| ROC-AUC CV | `>= 0.85` |

Why this threshold is reasonable:

- The original paper reports scaffold-split results, which are typically harder than this random 5-fold CV setting.
- This reproduction uses a frozen-embedding linear probe rather than full fine-tuning.
- The checkpoint used here is a public ChemBERTa variant, not necessarily the exact paper configuration.

The representative main-path run passes this threshold. The retained F1 follow-up artifact also passes it.

---

## Differences from the Paper

| Difference | Details |
|---|---|
| Checkpoint | This reproduction uses `seyonec/ChemBERTa-zinc-base-v1`, pretrained on a ZINC `~100K`-SMILES subset. The paper's Table 1 `ChemBERTa 10M` (`ROC-AUC = 0.643`) was pretrained on a `10M`-SMILES PubChem subset -- a different corpus and scale, not the same model lineage. This checkpoint's Hugging Face model card also notes it is not the author's preferred checkpoint and recommends the DeepChem-hosted models instead. |
| Downstream method | Frozen embeddings plus logistic regression, rather than fine-tuning the full model |
| Split protocol | Random 5-fold CV, chosen for local comparability with RP02 and RP03; the paper uses scaffold-based `80/10/10` splits |
| Evaluation goal | Local comparative baseline study rather than exact replication of a paper table |

---

## Discussion

- The Overview's `ChemBERTa 10M ROC-AUC = 0.643` context value refers to a PubChem-10M-pretrained checkpoint that differs from the ZINC-`~100K`-pretrained checkpoint (`seyonec/ChemBERTa-zinc-base-v1`) used here, so RP04's result should not be read as beating that specific benchmarked model -- the paper number is context, not a same-model baseline.
- This reproduction shows that a frozen molecular language model is already competitive on BBBP without end-to-end fine-tuning.
- In the representative run, ChemBERTa is better than the local fingerprint and GCN baselines, but those margins are still comparison-to-local-run results, not a universal ranking claim across all split protocols.
- The F1 follow-up branches suggest that more of the workflow can be moved into MATLAB. That is a verified observation for the classifier stage and a recorded observation for the ONNX path.

---

## Files

| File | Content |
|---|---|
| `README.md` | English canonical README |
| `README.jp.md` | Japanese companion README |
| `rp04_chemberta.m` | Main ChemBERTa reproduction script |
| `rp04_chemberta_core.py` | Python helpers for embedding extraction, tokenization, and ONNX preparation |
| `rp04_chemberta_f1.m` | MATLAB-classifier follow-up variant |
| `rp04_chemberta_f1a.m` | ONNX-in-MATLAB follow-up variant |
| `lock_template.json` | Runtime metadata template |

Running the scripts also creates local runtime outputs such as metrics, plots, and environment snapshots under a run directory.
