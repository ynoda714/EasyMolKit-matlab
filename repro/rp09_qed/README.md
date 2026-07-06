# RP09: QED Descriptor Validation - Reassessment

[Japanese README](./README.jp.md)

This reproduction reassesses the QED workflow around Bickerton et al. (2012)
using EasyMolKit, MATLAB, and RDKit on a frozen modern ChEMBL oral-drug
dataset. The goal is not to over-claim paper-level reproduction, but to
separate what is already established from what remains open:
implementation sanity, observed frozen-dataset statistics, and
paper-level agreement.

---

## Key Takeaway

- RP09 defaults to a local frozen-CSV cache (`data/benchmark/chembl_oral_drugs.csv`),
  which is gitignored like the other RP benchmark datasets and is **not** shipped
  in a fresh clone. Run once with `RP09_REFRESH_DATASET=true` to populate it from
  the ChEMBL REST API, then Tier 1 and Tier 2 rerun against that local snapshot.
- Tier 1 implementation sanity is treated as the hard gate: batch-path and
  wrapper-path QED must agree on reference molecules and invalid inputs must
  produce the expected statuses.
- Tier 2 reports descriptive statistics on the frozen modern ChEMBL oral-drug
  dataset: `qed_mean = 0.5300`, `qed_median = 0.5482`, and
  `frac(QED > 0.67) = 0.332`.
- Tier 3 remains `UNVERIFIED` because the random-ChEMBL comparator and exact
  paper-level distribution-shape comparison have not yet been independently
  reproduced.

### Minimal Code Example

```matlab
mol = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
score = emk.descriptor.qed(mol);
```

---

## Overview

| Field | Value |
|---|---|
| Paper | Bickerton, G.R. et al. (2012). Quantifying the chemical beauty of drugs. *Nature Chemistry* 4:90-98. |
| DOI | [10.1038/nchem.1243](https://doi.org/10.1038/nchem.1243) |
| Task | Descriptor computation and distribution reporting for QED on approved oral drugs |
| Model / method | RDKit `rdkit.Chem.QED.qed(mol)` via the EasyMolKit MATLAB/Python bridge |
| Data | Frozen modern ChEMBL oral-drug dataset (`1,893` rows) |
| Main takeaway | Tier 1 pipeline sanity is reproducible from a fresh clone after one `RP09_REFRESH_DATASET=true` run populates the local dataset cache; Tier 3 paper-level reproduction remains intentionally `UNVERIFIED` |

---

## What This Reproduction Covers

RP09 covers three explicit layers:

- **Tier 1**: implementation sanity of the batch QED pipeline
- **Tier 2**: observed descriptive statistics on the frozen dataset
- **Tier 3**: paper-level reproduction status

This RP should therefore be read as a reproducible QED pipeline audit plus a
frozen-dataset observation report. It should not be read as a completed
reproduction of every claim in Bickerton et al. (2012).

---

## Environment

Actual runtime versions are recorded in `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` in this README are local runtime artifact paths
from this workspace, not assumed public repository links.

| Item | Requirement |
|---|---|
| MATLAB | R2025b or later |
| Python | 3.10 (EasyMolKit Embedded Python) |
| RDKit | QED-capable RDKit build |
| Toolbox | None |

### Descriptor Definitions

| Descriptor | Tool | Definition |
|---|---|---|
| QED | RDKit `rdkit.Chem.QED.qed` | Composite drug-likeness score based on the default Bickerton fitted weights |
| MW | RDKit internal QED component | Molecular weight term used inside the QED desirability function |
| ALOGP | RDKit internal QED component | Crippen-Wildman `MolLogP`-based QED component |
| HBA / HBD / PSA / ROTB / AROM / ALERTS | RDKit internal QED components | Standard RDKit QED component terms used by `QED.qed(mol)` |

---

## Data

- **Source**: Frozen modern ChEMBL oral small-molecule dataset, cached locally under `data/benchmark/` (gitignored, **not** committed to this repository — same policy as the other RP benchmark datasets)
- **URL**: Live refresh source is ChEMBL REST API `https://www.ebi.ac.uk/chembl/api/data/molecule/?molecule_type=Small+molecule&oral=true&max_phase=4&format=json`
- **License**: See ChEMBL terms of use for the live upstream source
- **Frozen path**: `data/benchmark/chembl_oral_drugs.csv` (author's snapshot; regenerate locally via `RP09_REFRESH_DATASET=true`, see How to Run)
- **Frozen row count**: `1,893`
- **Frozen SHA256**: `D7E942CF7B49B37BE09E4B33BC65E9D58FB5F939B9223219DF9A745A93468B67`
- **Duplicate counts**: `0` duplicate `SMILES`, `0` duplicate `ChemblID`

### Paper-count grounding

- The current primary-source grounding for the paper-side population count is
  the Nature article page Figure 1 caption: `771 orally absorbed small molecule drugs`.
- Methods and supplementary-table cross-audit is still pending.
- Earlier values such as `670`, random-ChEMBL `~0.34`, or literature-style
  `QED(aspirin) ~ 0.55` are not claimed here as independently re-established RP09 results.

---

## How to Run

Use MATLAB from the project root and run:

```matlab
addpath(genpath("src"));
run("repro/rp09_qed/rp09_qed.m")
```

You can also open the script and execute it section by section if you want to
inspect the dataset table, batch records, and histogram before the final save step.

Prerequisites:

- EasyMolKit one-time setup is complete; see `docs/quickstart.md`
- `emk.setup.initPython()` works on your machine
- RDKit is available in the configured Python environment

### Fresh-clone first run

`data/benchmark/chembl_oral_drugs.csv` is gitignored and is not present in a
fresh clone, so the default (non-refresh) run fails fast with
`emk:rp09:frozenDatasetMissing`. Populate the local cache once before the
first run:

```matlab
setenv("RP09_REFRESH_DATASET", "true");
run("repro/rp09_qed/rp09_qed.m")
```

This fetches the current oral-drug list from the ChEMBL REST API and writes
it to `data/benchmark/chembl_oral_drugs.csv`. Subsequent default runs (with
`RP09_REFRESH_DATASET` unset) reuse that local file. Because ChEMBL's live
oral-drug list can drift over time, a freshly fetched snapshot is not
guaranteed to match the author's frozen SHA256 above; the exact published
`n_total=1893` / `qed_mean=0.5300` values are reproducible bit-for-bit only
with the author's frozen snapshot.

Main files:

```text
repro/rp09_qed/rp09_qed.m
repro/rp09_qed/rp09_qed_core.py
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup, lock-template load, Python initialization, environment snapshot |
| Section 1 | Load the frozen CSV or explicitly refresh from ChEMBL |
| Section 2 | Run batch QED computation and strict status-count validation |
| Section 3 | Run Tier 1 validation and assemble Tier 2 / Tier 3 status blocks |
| Section 4 | Prepare histogram bins |
| Section 5 | Save `metrics.json`, `failure_records.csv`, plot, and lock snapshot |

The default path uses the locally cached frozen CSV, which must be populated
once via the fresh-clone step above; it is not committed to the repository.
Live refresh is optional and is only enabled through `RP09_REFRESH_DATASET=true`.

---

## Result

Representative frozen-dataset observation set:

| Metric | Value | Note |
|---|---|---|
| `n_total` | `1893` | Frozen CSV row count |
| `qed_mean` | `0.5300` | Tier 2 observation |
| `qed_median` | `0.5482` | Tier 2 observation |
| `frac_drug_like` (`QED > 0.67`) | `0.332` | Tier 2 observation |
| Tier 1 | `PASS` | Batch-path and wrapper-path parity confirmed on reference molecules |
| Tier 3 | `UNVERIFIED` | Paper-level claim intentionally left open |

Interpretation:

- RP09 now demonstrates a stable, rerunnable QED pipeline over a locally
  frozen dataset snapshot (populated once via `RP09_REFRESH_DATASET=true`,
  then reused; not committed to the repository).
- The observed modern oral-drug distribution is recorded, but not used as a
  substitute for paper-level reproduction.
- The most important correction is scope control: implementation sanity and
  paper-level agreement are no longer conflated.

### Output Artifacts

`metrics.json` contains the top-level sections below:

```json
{
  "repro_id": "rp09_qed",
  "dataset": {
    "source": "frozen_csv",
    "csv_path": "data/benchmark/chembl_oral_drugs.csv",
    "row_count": 1893
  },
  "status_counts": {
    "ok": 1893,
    "empty": 0,
    "parse_fail": 0,
    "qed_nan": 0,
    "exception": 0
  },
  "tier1": { "pass": true },
  "tier2": { "status": "OBSERVED", "qed_mean": 0.53 },
  "tier3": { "status": "UNVERIFIED" }
}
```

`failure_records.csv` is only populated for non-`ok` rows and uses this header:

```text
ChemblID,PrefName,TableSMILES,PythonSMILES,Status,Message
```

---

## Verification

This RP does not use a single headline PASS/FAIL claim anymore. Instead, it
uses a tiered verification policy.

### Tier 1 - Implementation Sanity

Tier 1 is the hard gate for this RP.

| Check | Criterion |
|---|---|
| Valid reference molecules | Every valid case returns status `ok` |
| Invalid reference molecules | Empty input -> `empty`; malformed SMILES -> `parse_fail` |
| Batch vs wrapper parity | Absolute difference `<= 1e-12` for valid reference molecules |

Reference valid cases currently include:

- simple molecules such as methane and ethanol
- aromatic molecules such as benzene
- aspirin and caffeine
- a charged multi-fragment case
- a stereochemistry-bearing amino acid
- a macrocyclic case

### Tier 2 - Descriptive Statistics

Tier 2 is report-only. No PASS/FAIL threshold is applied.

Bias-monitoring sidecars are also recorded for `qed_nan` and `parse_fail`
groups. `qed_nan` receives molecular-weight and SMILES-shape summaries;
`parse_fail` receives SMILES-shape summaries only.

### Tier 3 - Paper-Level Reproduction

Current status: `UNVERIFIED`

Reason:

- the random-ChEMBL comparator was not independently reproduced here
- the exact paper-level distribution-shape comparison was not independently reproduced here
- the corrected `771` count is currently grounded by the Figure 1 caption only

---

## Discussion

### Main differences from the paper

| Difference | Details |
|---|---|
| Dataset basis | This RP uses a frozen modern ChEMBL oral-drug CSV, not the original 2012 paper environment |
| Claim scope | RP09 explicitly separates pipeline sanity, frozen-dataset observation, and paper-level reproduction |
| Count grounding | `771` is currently grounded by the Figure 1 caption, with Methods/supplement audit still pending |
| Comparator scope | Random-ChEMBL comparison is not yet independently reproduced in this RP |

### What changed relative to the earlier RP09 version

- post-hoc NaN count adjustment was removed in favor of strict fail-fast validation
- live-API default behavior was replaced by frozen-CSV default behavior
- hash enforcement is now active, not merely recorded
- the old threshold-centered framing was removed
- batch/wrapper parity replaced the old single-value-style sanity check

### Remaining open work

- Independently verify or discard the random-ChEMBL comparator claim
- Add a separate task if full paper-level distribution comparison is needed
- Document or automate frozen-dataset promotion after `RP09_REFRESH_DATASET=true`
  refresh runs
- Add one or two extra Tier 1 valid reference molecules to create slack above
  the current exact minimum
- Re-audit the `771` grounding against Methods and supplementary material

---

## Files

| File | Content |
|---|---|
| `README.md` | English canonical README |
| `README.jp.md` | Japanese companion README |
| `rp09_qed.m` | Main RP09 script |
| `rp09_qed_core.py` | Batch QED helper with explicit per-record status |
| `lock_template.json` | RP09 metadata and tier-policy template |

Running the script also creates local outputs under `result/runs/<ts>/`,
including `metrics.json`, `failure_records.csv`, `qed_distribution.png`, and
`lock_snapshot.json`.
