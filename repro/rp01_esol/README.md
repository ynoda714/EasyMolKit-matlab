# RP01: ESOL Classical QSAR + L05 Extended Descriptors

[日本語版 README](README.jp.md)

> **Purpose**: Reproduce the Delaney (2004) ESOL linear QSAR on EasyMolKit and evaluate whether the `L05` descriptor extension (`TPSA`, `HBD`, `HBA`, `FractionCSP3`, `QED`) improves `logS` prediction.

---

## Key Takeaway

This reproduction shows that the original 4-descriptor ESOL model is reproducible on EasyMolKit, and that the 9-descriptor `L05` extension gives a modest but consistent improvement in 5-fold CV on the MoleculeNet ESOL table (`RMSE 1.0166 -> 0.9781`, `R^2 0.7638 -> 0.7813`). Most of that improvement traces to `FractionCSP3` and `QED`; Delaney's own descriptor screening found `TPSA`, `HBD`, and `HBA` non-significant, and this RP's `HBD` coefficient is likewise non-significant (see Discussion).

One implementation detail matters for reruns: the RNG is re-seeded immediately before `cvpartition`, so the fold split remains stable even if earlier sections later start consuming RNG state.

```matlab
rng(42, "twister");
cv = cvpartition(nValid, "KFold", 5);
```

---

## Run It

After [setup](../../docs/quickstart.md), open MATLAB with the project root as the current folder.

```matlab
run("repro/rp01_esol/rp01_esol.m")
```

| Item | Details |
|---|---|
| Extra libraries | None beyond the base setup |
| Run time on MATLAB Online (CPU only, 2026-12-26) | 18 s |
| Main difference from the paper | Same as RP00, plus five added descriptors |

---

## Overview

| Item | Details |
|---|---|
| Paper | Delaney, J.S. (2004). *ESOL: Estimating Aqueous Solubility Directly from Molecular Structure.* *J. Chem. Inf. Comput. Sci.* 44(3):1000-1005 |
| DOI | [10.1021/ci034243x](https://doi.org/10.1021/ci034243x) |
| Task | Aqueous solubility prediction (regression, `logS`) |
| Model A | 4-descriptor linear regression: `LogP + MolWt + RotBonds + AroProp` |
| Model B | 9-descriptor linear regression: Model A + `TPSA + HBD + HBA + FractionCSP3 + QED` |
| Data | ESOL / MoleculeNet (1,128 molecules) |
| Published metric | Delaney reports `R^2 = 0.72, SE = 0.97` for the larger training table and `R^2 = 0.69, SE = 1.01` for the ESOL subset table |

---

## Environment

Actual runtime versions are recorded in the local runtime artifact `result/runs/<timestamp>/lock_snapshot.json`.

| Item | Requirement |
|---|---|
| MATLAB | R2026b (re-run on R2026b, Desktop and MATLAB Online, 2026-12; see [docs/repro.md](../../docs/repro.md)) |
| Python | 3.14 (EasyMolKit Embedded Python) |
| RDKit | 2026.09.3 (the version set up by EasyMolKit and used for the measurements) |
| Toolbox | Statistics and Machine Learning Toolbox |

### Reproducibility Controls

- MATLAB RNG is initialized with `rng(42, "twister")` in Section 0.
- Before `cvpartition` in Section 5, the script re-applies `rng(42, "twister")` so the 5-fold split stays reproducible even if earlier sections consume RNG state.

### Descriptor Definitions

| Descriptor | Tool | Version | Definition |
|---|---|---|---|
| LogP | RDKit | recorded at runtime | Wildman-Crippen `MolLogP` |
| MolWt | RDKit | recorded at runtime | `Descriptors.MolWt` |
| NumRotatableBonds | RDKit | recorded at runtime | `CalcNumRotatableBonds` strict SMARTS |
| HeavyAtomCount | RDKit | recorded at runtime | number of non-hydrogen atoms |
| AromaticProportion | RDKit | recorded at runtime | `NumAromaticAtoms / HeavyAtomCount` |
| TPSA | RDKit | recorded at runtime | `CalcTPSA` |
| NumHDonors | RDKit | recorded at runtime | `CalcNumHBD` |
| NumHAcceptors | RDKit | recorded at runtime | `CalcNumHBA` |
| FractionCSP3 | RDKit | recorded at runtime | `CalcFractionCSP3` |
| QED | RDKit | recorded at runtime | `rdkit.Chem.QED.qed` |

> **Note**: `AromaticProportion` is computed from RDKit `GetIsAromatic()`. Delaney's original `clogP` and this RP's RDKit `MolLogP` are not identical.

---

## Data

- **Source**: Delaney (2004) ESOL dataset, hosted by DeepChem / MoleculeNet
- **URL**: `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv`
- **License**: CC-BY-NC 4.0 (noncommercial) on the ACS Figshare record of the paper's supporting dataset; DeepChem labels its CSV MIT. See [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)
- **Cache path**: `data/benchmark/esol.csv`
- **Count**: 1,128 molecules in the public MoleculeNet table; Delaney's full training setup spans 2,874 molecules, while the often-cited 1,144 count refers only to the supporting-information "small" subset
- **Data hash**: `dataset_sha256` in the local runtime artifact `result/runs/<ts>/lock_snapshot.json`

---

## Script

```text
repro/rp01_esol/rp01_esol.m
```

| Section | Content |
|---|---|
| Section 0 | setup, environment capture, load CV criteria from `lock_template.json`, and initialize `rng(42, "twister")` |
| Section 1 | load ESOL data and compute dataset SHA-256 |
| Section 2 | parse SMILES and compute descriptors |
| Section 3 | train Model A / Model B, compute full-dataset fit metrics, extract coefficients, and run TPSA sign verification |
| Section 4 | inspect multicollinearity via VIF |
| Section 5 | re-seed with `rng(42, "twister")` and run 5-fold CV |
| Section 6 | paired t-test for Model A vs Model B |
| Section 7 | evaluate acceptance thresholds |
| Section 8 | save local outputs (`metrics.json`, `predictions.csv`, `lock_snapshot.json`) |

### Section 3 diagnostic note

Section 3 includes a `TPSA` sign verification (`B2`) diagnostic. The script compares the marginal Pearson correlation `corr(TPSA, logS)` with the partial regression coefficient sign of `TPSA` in Model B. If the signs reverse, the script logs the correlations of `TPSA` with `LogP`, `HBD`, and `HBA` to support a multicollinearity-based interpretation. The same summary is stored in the local runtime output `metrics.json` under `tpsa_b2`.

---

## Result

The values below are from a run on 2026-12-25. Its outputs are written to `result/runs/<timestamp>_rp01_esol/`.

### Expected result from a representative local run

| Metric | Value | Status |
|---|---|---|
| Model A RMSE (full-dataset fit) | 1.0094 | reference to Delaney training RMSE |
| Model B RMSE (full-dataset fit) | 0.9641 | reference |
| Model A RMSE CV | 1.0166 +/- 0.024 | PASS (`<= 1.20`) |
| Model A R^2 CV | 0.7638 +/- 0.022 | PASS (`>= 0.75`) |
| Model B RMSE CV | 0.9781 +/- 0.024 | PASS (`<= 1.20`) |
| Model B R^2 CV | 0.7813 +/- 0.021 | PASS (`>= 0.75`) |
| L05 delta RMSE | -0.0385 | reference |
| L05 delta R^2 | +0.0175 | reference |

### Direct comparison to the paper

| Metric | Paper | This RP | Note |
|---|---|---|---|
| Training fit reference | `R^2 = 0.72`, `SE = 0.97` (larger training table) | Model A: `R^2 = 0.7680`, `RMSE = 1.0094` | similar scale, but not a like-for-like comparison because both data scope and descriptor definitions differ |
| Training fit reference | not reported for L05 | Model B: `RMSE = 0.9641` | extension model used only in this RP |

### Environment from the representative local run

| Item | Value |
|---|---|
| MATLAB | R2026b |
| Python | 3.14 |
| RDKit | 2026.09.3 |

---

## Acceptance Criteria

The primary acceptance check is whether both models remain within the CV thresholds below. The Model A vs Model B comparison is reference information for interpreting the `L05` extension, not a pass/fail criterion by itself.

### Primary thresholds

| Metric | Criterion | Rationale |
|---|---|---|
| RMSE CV | `<= 1.20` | Threshold set by EasyMolKit for the public MoleculeNet/RDKit workflow; intentionally looser than the representative RP00 public rerun |
| R^2 CV | `>= 0.75` | Threshold set by EasyMolKit carried forward from RP00's public-dataset baseline, not a direct paper threshold |

### Reference comparison

| Metric | Model A | Model B | Delta | t(4) | p(one-sided) |
|---|---|---|---|---|---|
| CV RMSE | 1.0166 | 0.9781 | -0.0385 | 9.263 | 0.0004 |
| CV R^2 | 0.7638 | 0.7813 | +0.0175 | -9.634 | 0.0003 |

**Interpretation**: The L05 extension reduces CV RMSE and increases CV R^2. Both effects are significant in the fold-wise paired t-test.

### TPSA sign verification

This diagnostic is not part of the primary pass/fail gate, but it is part of the interpretation record for Model B. It checks whether the partial `TPSA` coefficient in the multivariate fit keeps the same sign as the marginal `TPSA`-`logS` correlation. When the sign reverses, the script logs `TPSA` correlations with `LogP`, `HBD`, and `HBA`. A plausible explanation is multicollinearity rather than a chemically meaningful isolated effect. See the local runtime outputs `metrics.json` field `tpsa_b2` and `model_b_coefficients.csv`.

### Tolerance rationale

1. Delaney used `clogP`, while this RP uses RDKit `MolLogP`.
2. The MoleculeNet ESOL table contains 1,128 molecules, whereas the paper's full training setup spans 2,874 molecules; the often-cited 1,144 count is only the supporting-information "small" subset.
3. Rotatable-bond and aromatic-proportion definitions may differ and can affect both coefficients and explained variance.

---

## Discussion

### Differences from the paper

| Difference | Details |
|---|---|
| Evaluation setup | the paper emphasizes training-set fit; this RP uses 5-fold CV as the primary metric, but also records full-dataset fit metrics for direct comparison |
| LogP implementation | the paper used `clogP`; this RP uses RDKit `MolLogP` |
| Dataset scope | paper: 2,874-molecule training setup with a 1,144-molecule SI small subset; this RP: MoleculeNet version with 1,128 |
| Diagnostic scope | this RP adds VIF and TPSA sign-verification diagnostics that were not part of the original paper |

### L05 overlaps with descriptors the paper already tested and discarded

Delaney's METHOD section screened nine candidate parameters and kept only four: "It was found that only the first four parameters (clogP, MWT, RB, and AP) made significant contributions to the model (absolute t-statistic > 2), and the other five parameters were discarded." The discarded set includes `H-bond donor count`, `H-bond acceptor count`, and `Polar surface area` (computed with Ertl's method, effectively the same quantity as `TPSA`) -- three of the five descriptors in this RP's `L05` extension. The paper's DISCUSSION section goes further: "Another interesting point is the complete lack of explicit H-bonding variables in the final model. They did not contribute in a significant way to the regression equation and other attempts to introduce them, such as multiplying donor and acceptor counts, failed to improve matters."

In this RP's Model B, `HBD` is in fact not statistically significant (`p = 0.153`), consistent with Delaney's finding. `TPSA` (`p = 3.7e-9`) and `HBA` (`p = 1.2e-7`) are statistically significant here, but `TPSA`'s partial coefficient is sign-reversed relative to its marginal correlation, which the Section 3 diagnostic already attributes to multicollinearity rather than an isolated chemical effect. Because two of the three H-bond/PSA descriptors do not behave as genuinely new signal, the CV improvement reported above should be attributed mainly to `FractionCSP3` and `QED` -- the two `L05` descriptors Delaney's paper never tested -- rather than read as evidence against Delaney's own negative result for H-bonding/PSA descriptors.

### QED overlaps structurally with six of Model B's other eight descriptors

`QED` (Bickerton et al., *Nat. Chem.* 2012, "Quantifying the chemical beauty of drugs") is itself a composite desirability score computed from `MW, ALOGP, HBA, HBD, PSA, ROTB`, aromatic-ring count, and structural alerts. Six of those eight inputs (`MolWt, LogP, HBA, HBD, TPSA, RotBonds`) are already present as independent columns in Model B, so adding `QED` layers a fixed nonlinear transform of existing descriptors on top of the model rather than introducing chemistry Model B could not already access in raw form.

Despite that structural overlap, `QED`'s own VIF in the representative run is `1.14` -- well below the moderate-collinearity threshold of `5` used elsewhere in this README (compare `TPSA` at `12.12` and `HBA` at `8.72`) -- and its coefficient is the most significant of the five `L05` additions (`p = 3.0e-11`). This indicates `QED` behaves mostly as a nonlinear/interaction term on Model A's descriptors rather than duplicated information, but the part of Model B's improvement attributable to `QED` should be interpreted as this composite/interaction effect, distinct from `FractionCSP3`, which is the only `L05` descriptor that is both statistically independent of the other eight and not covered by the paper's own screening.

### Main takeaways

- The original 4-descriptor Delaney model is reproducible on EasyMolKit.
- The L05 extension improves predictive accuracy under this implementation and dataset configuration, but the improvement is best attributed to `FractionCSP3` and `QED` rather than to `TPSA`/`HBD`/`HBA`, which Delaney's own descriptor screening found non-significant (see above).
- Model B shows substantial multicollinearity around `TPSA`; the `tpsa_b2` diagnostic is included so coefficient-sign interpretation is not detached from that context.

---

## Related Files

| File | Content |
|---|---|
| `README.md` | This README (English) |
| `README.jp.md` | Japanese README |
| `rp01_esol.m` | main reproduction script |
| `lock_template.json` | schema for runtime metadata and acceptance thresholds |
| `repro/rp00_esol/` | earlier pilot RP |

## Local Outputs Generated at Runtime

These files are generated locally when the script runs and are useful for provenance or further inspection:

| Local artifact path | Content |
|---|---|
| `result/runs/<ts>/metrics.json` | evaluation metrics, including `tpsa_b2` |
| `result/runs/<ts>/predictions.csv` | measured values, predictions, and descriptors |
| `result/runs/<ts>/model_b_coefficients.csv` | Model B coefficient table |
| `result/runs/<ts>/predicted_vs_actual.png` | predicted vs actual scatter plot |
