# RP<XX>: <Title> — Standard Reproduction Template (RF01)

> **Purpose**: RF01 standard reproduction template. Every reproduction study must follow this structure.
> Use `README.md` as the English canonical README and `README.jp.md` as the Japanese companion, with mutual links between them.
> The two README files should, in principle, remain symmetric in section order, table granularity, and covered content.

## Reproduction Framework Summary (RF00–RF04)

| # | Name | Definition | Main artifact |
|---|---|---|---|
| RF00 | Paper selection criteria | Scoring policy for choosing target papers | — |
| RF01 | Reproduction template | This document (README structure and descriptor definition table) | `repro/Template.md` / `repro/Template.jp.md` |
| RF02 | Version lock | Record runtime environment in `lock_snapshot.json` | `emk.setup.snapshot()` / `emk.setup.lockfile()` |
| RF03 | Verification criteria | Three-category validation of evaluation metrics (see below) | `emk.repro.verify()` |
| RF04 | External reproduction protocol | Procedure for external contributors to submit a reproduction (see below) | `CONTRIBUTING.md` |

### RF03 Verification Categories

| Category | Name | Content | Impact on RP PASS |
|---|---|---|---|
| **Cat A** | Absolute thresholds | Check upper/lower bounds with `emk.repro.verify()` (RMSE ≤ X, R² ≥ Y, AUC ≥ Z, etc.) | **Required**. Every metric must satisfy the criterion |
| **Cat B** | Relative comparison | Paired t-test and p-value based significance test between two conditions (e.g., Model A vs B) | **Reference only**. Not a direct PASS/FAIL gate |
| **Cat C** | Implementation sanity | Mathematical correctness sanity checks (e.g., SHAP Spearman ρ) | **Required when applicable** |

> **RP PASS rule**: All Cat A checks must pass, and all Cat C checks must pass when applicable. Cat B is recorded as contextual information for comparative studies.

### RF04 External Reproduction Protocol

**Definition of RF04 compliance**: An RP is recognized as externally reproducible only when all three requirements below are met.

| Requirement | Content | How to confirm |
|---|---|---|
| RF01 ✓ | `README.md` and `README.jp.md` exist in this template format | Overview / Environment / Data / Script / Result / Verification / Discussion are all filled in for both languages |
| RF02 ✓ | `lock_snapshot.json` exists under `result/runs/<ts>/` | `emk.setup.lockfile()` has been called |
| RF03 ✓ | Cat A (and Cat C when applicable) passed | `metrics.json` contains `rf03_pass: true` |

> For the procedure external contributors should follow when submitting a new reproduction, see `CONTRIBUTING.md` under "Submitting a Reproduction (RF04)".

---

## Key Takeaway

- (conclusion: the main result and what it does and does not show)

---

## Run It

After setup (`docs/quickstart.md`), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp<XX>_<name>/rp<XX>_<name>.m")
```

| Item | Details |
|---|---|
| Extra libraries | (none, or the setup call to run once) |
| Run time | (measured time and where it was measured) |
| Main difference from the paper | (one sentence) |

---

## Overview

| Field | Value |
|---|---|
| Paper | Author(s) (Year). Title. *Journal* Vol(Issue):Pages. |
| DOI | [10.xxxx/yyyy](https://doi.org/10.xxxx/yyyy) |
| Task | Regression / Classification / Descriptor calculation / Other |
| Model | Model name / method |
| Data | Dataset name (number of molecules) |
| Reported metric | Evaluation metric and value as reported in the paper |

---

## Environment (RF02 Version Lock)

Actual versions are recorded in `result/runs/<timestamp>/lock_snapshot.json` after execution.

| Item | Requirement |
|---|---|
| MATLAB | R2026b |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | Specify version (e.g., 2026.09.3) |
| Toolbox | List required toolboxes |

### Descriptor Definitions (RF01 Required)

For each descriptor used in the reproduction, specify the following three items.

| Descriptor | Tool | Version | Definition |
|---|---|---|---|
| LogP | RDKit | To be recorded | Crippen-Wildman `MolLogP`. Different from clogP / ALogP / XLogP |
| MolWt | RDKit | To be recorded | `Descriptors.MolWt` (IUPAC average atomic weight of all heavy atoms + implicit H) |
| NumRotatableBonds | RDKit | To be recorded | `CalcNumRotatableBonds` strict SMARTS definition (excludes terminal bonds) |
| (additional descriptor) | (tool) | — | (definition) |

> **Note**: Some APIs may not exist in older RDKit versions.
> If an alternative was used, document it here (e.g., `CalcNumAromaticAtoms` absent → replaced with `pyrun` batch).

---

## Data

- **Source**: Dataset name and provider
- **URL**: Download URL (or note if unavailable due to license restrictions)
- **License**: License name and conditions
- **Cache path**: `data/benchmark/<name>.csv` (auto-downloaded on first run)
- **Count**: N molecules (explain any discrepancy with the paper's count)
- **Data hash**: See `dataset_sha256` field in `result/runs/<ts>/lock_snapshot.json`

---

## Script

```
repro/rp<XX>_<name>/rp<XX>_<name>.m
```

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture (`emk.setup.snapshot()`) |
| Section 1 | Dataset loading |
| Section 2 | Preprocessing and descriptor/feature computation |
| Section 3 | Model training |
| Section 4 | Evaluation (CV / test set) |
| Section 5 | RF03 verification (`emk.repro.verify()`) |
| Section 6 | Save results (`makeRunDir()` → `emk.setup.lockfile()`) |

---

## Result (First run: YYYY-MM-DD)

| Metric | Value | Pass/Fail |
|---|---|---|
| (metric name) | (value) | ✅ PASS / ❌ FAIL |

**Environment (from lock_snapshot.json):**

| Item | Value |
|---|---|
| MATLAB | (version at runtime) |
| Python | (version at runtime) |
| RDKit | (version at runtime) |
| Commit | (commit hash at runtime) |

---

## Verification (RF03 Numerical Acceptance Criteria)

> RF03 category: **Cat A (absolute threshold)**. Add Cat B / Cat C subsections when applicable.
> RF04: mark as compliant only when RF01 / RF02 / RF03 Cat A are satisfied.

### Cat A — Absolute Thresholds (required)

| Metric | Criterion | Rationale |
|---|---|---|
| (metric name) | (upper or lower bound) | (rationale: paper value and tolerance justification) |

**Tolerance rationale**:
1. (Descriptor implementation differences, etc.)
2. (Dataset version differences, etc.)

> **Note**: If the threshold was adjusted based on the first-run results, record the reasoning here.

<!-- Add this only when a two-model comparison is needed -->
<!-- ### Cat B — Relative Comparison (reference only) -->
<!-- | Metric | Model A | Model B | delta | t(df) | p (one-sided) | -->

<!-- Add this when an implementation sanity check is required -->
<!-- ### Cat C — Implementation Sanity (required when applicable) -->

---

## Discussion

### Differences from the Paper

| Difference | Details |
|---|---|
| (type of difference) | (details and impact) |

### Lessons Learned (handoff to subsequent RP)

- [ ] (lesson / open issue)

---

## Related Files

| File | Content |
|---|---|
| `rp<XX>_<name>.m` | Reproduction script |
| `lock_template.json` | RF02 version lock schema template |
| `result/runs/<ts>/lock_snapshot.json` | Actual version information recorded at runtime |
| `result/runs/<ts>/metrics.json` | Evaluation metrics |
