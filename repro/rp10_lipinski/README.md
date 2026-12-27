# RP10: Lipinski Rule of 5 Filter Validation

[日本語版 README](./README.jp.md)

This reproduction revisits the Rule of Five summary from Lipinski et al. (2001) using EasyMolKit, MATLAB, and RDKit-based descriptors on a public ChEMBL oral-drug proxy dataset.
The main goal is to show how often modern oral small molecules remain within the relaxed Ro5 criterion of no more than one violation.

---

## Key Takeaway

- On the ChEMBL oral small-molecule proxy used here, `91.9%` of molecules pass the relaxed Ro5 rule (`<= 1` violation).
- The strict all-four-criteria pass rate is `77.5%`.
- This is a practical public-dataset reproduction of the Ro5 idea, not a like-for-like reconstruction of the original WDI-based paper environment.

### Minimal Code Example

```matlab
descTbl = table(557.6, 4.2, 3, 8, ...
    "VariableNames", ["MolWt", "LogP", "NumHDonors", "NumHAcceptors"]);
outTbl = emk.filter.lipinski(descTbl, MaxViolations=1);
```

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp10_lipinski/rp10_lipinski.m")
```

| Item | Details |
|---|---|
| Extra libraries | None beyond the base setup |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 14 s |
| Main difference from the paper | A ChEMBL proxy instead of WDI, and RDKit `MolLogP` instead of cLogP |

---

## Overview

| Field | Value |
|---|---|
| Paper | Lipinski CA et al. (2001). Experimental and computational approaches to estimate solubility and permeability in drug discovery and development settings. *Adv. Drug Delivery Rev.* 46:3-26. |
| DOI | [10.1016/S0169-409X(00)00129-0](https://doi.org/10.1016/S0169-409X(00)00129-0) |
| Task | Count Ro5 violations and measure pass rates for oral small molecules |
| Method | Lipinski Rule of Five: MW<=500, LogP<=5, HBD<=5, HBA<=10 |
| Data | ChEMBL oral small molecules (`oral=true`, `max_phase=4`; `n=1893` in the verified run) |
| Main takeaway | Most molecules pass the relaxed criterion (`91.9%`), while the strict pass rate is materially lower (`77.5%`) |

---

## What This Reproduction Covers

The script does three things:

- downloads or loads a cached ChEMBL oral-drug table
- computes Ro5 descriptors in a single Python batch call
- applies the EasyMolKit MATLAB Ro5 filter and summarizes the violation distribution

Two implementation choices matter for interpreting the result:

- multi-fragment SMILES are reduced to the largest fragment before descriptor calculation
- HBA and HBD use RDKit's traditional Lipinski definitions

Because of those choices, and because the public ChEMBL proxy is not the original WDI dataset, this README should be read as a reproducible public approximation of the paper's headline claim.

---

## Environment

After execution, the script writes a local environment snapshot to `result/runs/<timestamp>/lock_snapshot.json`.
Paths under `result/runs/...` mentioned in this README are local runtime artifact paths created on the machine that ran the script.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| Toolbox | None required for the filter itself |

### Descriptor Definitions

| Descriptor | Tool | Definition |
|---|---|---|
| MolWt | RDKit `Descriptors.MolWt` | Average molecular weight computed on the largest fragment after salt/counterion reduction |
| LogP | RDKit `Descriptors.MolLogP` | Wildman-Crippen LogP; this is not the same as the paper's cLogP source |
| NumHDonors | RDKit `Lipinski.NumHDonors` | Traditional Lipinski hydrogen-bond donor count |
| NumHAcceptors | RDKit `Lipinski.NumHAcceptors` | Traditional Lipinski hydrogen-bond acceptor count |

---

## Data

- **Source**: ChEMBL REST API
- **Filters**: `molecule_type=Small molecule`, `oral=true`, `max_phase=4`
- **Data file**: `data/benchmark/chembl_oral_drugs.csv`, bundled with the repository (CC BY-SA 3.0; see `THIRD_PARTY_NOTICES.md`). The default run does not call ChEMBL
- **Verified count**: `1893` molecules with SMILES in the verified run
- **Paper-side population**: the original paper discussed WDI oral drugs rather than this ChEMBL subset

---

## How to Run

From the project root in MATLAB:

```matlab
run("repro/rp10_lipinski/rp10_lipinski.m")
```

Prerequisites:

- EasyMolKit dependencies are installed
- `emk.setup.initPython()` works on your machine
- RDKit is available in the configured Python environment

Main script:

```text
repro/rp10_lipinski/rp10_lipinski.m
```

High-level flow:

| Section | Content |
|---|---|
| Section 0 | Setup and environment capture |
| Section 1 | Load the ChEMBL oral-drug dataset and compute the dataset hash |
| Section 2 | Compute descriptors in Python |
| Section 3 | Apply the MATLAB Ro5 filter |
| Section 4 | Check acceptance criteria and an aspirin sanity example |
| Section 5 | Save the violation distribution plot |
| Section 6 | Save local runtime outputs |

---

## Result

Representative verified run (`2026-12-25`):

| Metric | Value | Note |
|---|---|---|
| `n_valid` | `1893` | All molecules in the verified run produced descriptors |
| Relaxed pass rate (`<= 1` violation) | `0.9186` (`91.9%`) | Main result |
| Strict pass rate (`0` violations) | `0.7750` (`77.5%`) | Descriptive comparison |
| Aspirin violations | `0` | Sanity check |

Violation distribution:

| Violations | Count | Fraction |
|---|---|---|
| `0` | `1467` | `77.5%` |
| `1` | `272` | `14.4%` |
| `2` | `136` | `7.2%` |
| `3` | `14` | `0.7%` |
| `4` | `4` | `0.2%` |

Interpretation:

- The relaxed result supports the familiar Ro5 summary that most oral drugs fall within `<= 1` violation.
- The strict rate is much lower, which is one reason this reproduction emphasizes the relaxed criterion instead of claiming an exact paper-side benchmark match.
- On R2026b (RDKit 2026.09.3) the relaxed rate is `91.9%`; the earlier run on RDKit 2024.03.6 gave `91.4%`, and the strict rate was `77.5%` both times. The cause is not confirmed (the RDKit version is the only known change).

---

## Verification

This reproduction uses practical checks rather than a quoted paper-exact benchmark ratio.

| Metric | Practical target |
|---|---|
| `n_valid` | `>= 500` |
| Relaxed pass rate | `>= 0.80` |
| Aspirin violations | `= 0` |

The verified run passes all three checks.

---

## Discussion

### Main differences from the paper

| Difference | Details |
|---|---|
| Dataset | The paper discussed WDI oral drugs; this RP uses a public ChEMBL oral-drug proxy |
| LogP source | The paper used cLogP/CLOGP; this RP uses RDKit `MolLogP` |
| Salt handling | This RP uses a largest-fragment heuristic before descriptor calculation |
| HBA/HBD definition | This RP uses RDKit's traditional Lipinski donor/acceptor counts |

### Effort and paper comparison

- **Effort: E1 (light).** Only RDKit is needed, and the main script runs in 14 s (Desktop and MATLAB Online). RDKit supplies the raw descriptor inputs (MW, LogP, HBA, HBD); applying the Ro5 thresholds and summarizing the pass rates runs entirely in MATLAB via `emk.filter.lipinski()`.
- **Paper comparison: C3 (no paper number).** The paper defines a rule rather than a model, so there is no number to set beside the result; the differences in dataset and definitions are listed above.

### Why this is still useful

- It gives a transparent, runnable Ro5 example using public data and openly inspectable code
- It demonstrates a practical MATLAB workflow for descriptor calculation and rule-based filtering
- It shows how implementation details such as fragment handling and descriptor definitions can change the final pass rate

### One caveat

Largest-fragment selection is a practical salt-handling heuristic, not a full replacement for curated salt-removal workflows such as RDKit `SaltRemover`.

---

## Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp10_lipinski.m` | Reproduction script |
| `rp10_lipinski_core.py` | Batch descriptor helper |
| `lock_template.json` | Runtime metadata template |

Running the script also creates local outputs under `result/runs/<ts>/`, including metrics, plots, and environment snapshots.
