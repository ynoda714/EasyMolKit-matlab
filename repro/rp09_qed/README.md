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

- RP09 reads a frozen CSV that is bundled with the repository
  (`data/benchmark/chembl_oral_drugs.csv`, CC BY-SA 3.0, see `THIRD_PARTY_NOTICES.md`),
  so the default run needs no network access for data.
- Tier 1 implementation sanity is treated as the hard gate: batch-path and
  wrapper-path QED must agree on reference molecules and invalid inputs must
  produce the expected statuses.
- Tier 2 reports descriptive statistics on the frozen modern ChEMBL oral-drug
  dataset: `qed_mean = 0.5300`, `qed_median = 0.5482`, and
  `frac(QED > 0.67) = 0.332`.
- Tier 3 remains `UNVERIFIED` because the random-ChEMBL comparator and exact
  paper-level distribution-shape comparison have not yet been independently
  reproduced.

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp09_qed/rp09_qed.m")
```

| Item | Details |
|---|---|
| Extra libraries | None beyond the base setup |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 10 s |
| Main difference from the paper | A frozen modern ChEMBL oral-drug set; agreement with the paper is `UNVERIFIED` |

---

## Overview

| Field | Value |
|---|---|
| Paper | Bickerton, G.R. et al. (2012). Quantifying the chemical beauty of drugs. *Nature Chemistry* 4:90-98. |
| DOI | [10.1038/nchem.1243](https://doi.org/10.1038/nchem.1243) |
| Task | Descriptor computation and distribution reporting for QED on approved oral drugs |
| Model / method | RDKit `rdkit.Chem.QED.qed(mol)` via the EasyMolKit MATLAB/Python bridge |
| Data | Frozen modern ChEMBL oral-drug dataset (`1,893` rows) |
| Main takeaway | Tier 1 pipeline sanity is reproducible from a fresh clone with the bundled dataset; Tier 3 paper-level reproduction remains intentionally `UNVERIFIED` |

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
Paths under `result/runs/...` are local outputs created when you run the script; they are not part of the repository.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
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

- **Source**: Frozen modern ChEMBL oral small-molecule dataset, bundled with the repository; fetched 2026-06-23, same content as a ChEMBL_37 fetch on 2026-12-26
- **URL**: Live refresh source is ChEMBL REST API `https://www.ebi.ac.uk/chembl/api/data/molecule/?molecule_type=Small+molecule&oral=true&max_phase=4&format=json`
- **License**: CC BY-SA 3.0 (https://creativecommons.org/licenses/by-sa/3.0/); filtered and formatted to 3 columns. Cite Mendez D. et al. (2019) ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Research 47(D1), D930-D940. https://doi.org/10.1093/nar/gky1075
- **Frozen path**: `data/benchmark/chembl_oral_drugs.csv`
- **Frozen row count**: `1,893`
- **Frozen SHA256**: `7BD5DC21BA3F73F5C5758CBF4123E9E34AAA5B37B4957B15C07AFADDE46FA648` (of the file with CRLF normalized to LF, so Windows and Linux / MATLAB Online give the same value; the raw CRLF bytes of the author's file hash to `D7E942CF7B49B37BE09E4B33BC65E9D58FB5F939B9223219DF9A745A93468B67`)
- **Duplicate counts**: `0` duplicate `SMILES`, `0` duplicate `ChemblID`

### Paper-count grounding

- The current primary-source grounding for the paper-side population count is
  the Nature article page Figure 1 caption: `771 orally absorbed small molecule drugs`.
- Methods and supplementary-table cross-audit is still pending.
- Values such as `670`, random-ChEMBL `~0.34`, or literature-style
  `QED(aspirin) ~ 0.55` are not claimed here as independently established RP09 results.

---

## Script

You can also open the script and execute it section by section to inspect the dataset table, batch records, and histogram before the final save step (keep the project root as the current folder).

### Refreshing from ChEMBL (optional)

The default run reads the bundled file. To fetch the current list instead:

```matlab
setenv("RP09_REFRESH_DATASET", "true");
run("repro/rp09_qed/rp09_qed.m")
```

The fetched list is written to `data/benchmark/refresh/` (not tracked by git);
the bundled file is not changed. ChEMBL changes over time, so a later fetch can
give different rows and different statistics. The values published here
(`n_total=1893`, `qed_mean=0.5300`) belong to the bundled snapshot.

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

- RP09 demonstrates a stable, rerunnable QED pipeline over a bundled frozen dataset snapshot.
- The observed modern oral-drug distribution is recorded, but not used as a substitute for paper-level reproduction.
- Implementation sanity and paper-level agreement are reported separately.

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

This RP does not use a single headline PASS/FAIL claim. It uses a tiered
verification policy.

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
- the `771` count is currently grounded by the Figure 1 caption only

---

## Discussion

### Main differences from the paper

| Difference | Details |
|---|---|
| Dataset basis | This RP uses a frozen modern ChEMBL oral-drug CSV, not the original 2012 paper environment |
| Claim scope | RP09 explicitly separates pipeline sanity, frozen-dataset observation, and paper-level reproduction |
| Count grounding | `771` is currently grounded by the Figure 1 caption, with Methods/supplement audit still pending |
| Comparator scope | Random-ChEMBL comparison is not yet independently reproduced in this RP |

### Open points

- The random-ChEMBL comparator claim is not independently verified
- A full paper-level distribution comparison has not been done
- The `771` count is grounded by the Figure 1 caption only

---

## Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp09_qed.m` | Main RP09 script |
| `rp09_qed_core.py` | Batch QED helper with explicit per-record status |
| `lock_template.json` | RP09 metadata and tier-policy template |

Running the script also creates local outputs under `result/runs/<ts>/`,
including `metrics.json`, `failure_records.csv`, `qed_distribution.png`, and
`lock_snapshot.json`.
