# Tutorial Index — EasyMolKit

There are 27 tutorials, each in Japanese and English. **The set is closed at these 27**; no more will be added (errors will still be fixed, and changes in MATLAB or the API followed).
The center of this repository is the [collection of reproductions](repro.md) of published papers.
For an overview, see [README.md](../README.md). Japanese: [ja/tutorials.ja.md](ja/tutorials.ja.md).

To start, run Section 0a and 0b of `main_emk.m`, then open a tutorial file. The file name begins with the number in the tables (for example `f01_molecules_and_files.m`), in the folder linked in each section.

- The supported MATLAB release is R2026b.
- All 27 tutorials, in both languages, were run on MATLAB Online (R2026b Update 2, no GPU).
- The tutorials of the earlier layout are in the public tag [v1.4.4](https://github.com/ynoda714/EasyMolKit-matlab/tree/v1.4.4) (unmaintained).

Using a Toolbox requires a license for it.
"Required Toolbox" means that all or part of the tutorial cannot run without it. With "Used if present", the tutorial switches to an alternative or skips that section when it is missing.
Both were judged by reading the tutorial code; runs without a Toolbox were not tested.

---

## Foundation

[examples/english/foundation/](../examples/english/foundation/). No additional Toolbox is needed (MATLAB only).

| # | Title | What you learn |
|---|---|---|
| F01 | Make, draw, read and write molecules | SMILES, molecule objects, SDF files |
| F02 | Turn molecular properties into numbers | Descriptors and Lipinski's Ro5 |
| F03 | Turn a molecule into a string of 0s and 1s | Fingerprints |
| F04 | Similarity search | Putting a number on "similar" |
| F05 | Find substructures | SMARTS and PAINS |

---

## Stories

[examples/english/stories/](../examples/english/stories/). No additional Toolbox is needed (MATLAB only).

| # | Title | What you learn | Network |
|---|---|---|---|
| C01 | Screening seized material | Narrowing down candidates by structural similarity | Not needed |
| S03 | Structural alerts | Detecting problem compounds | Not needed |
| S05 | Identify an unknown substance | Matching against a forensic reference database | Not needed |
| S06 | Search compounds in PubChem | Database search | Needed |
| S07 | Get bioactivity data from ChEMBL | Retrieving and organizing activity data | Needed |

---

## Analytics

[examples/english/analytics/](../examples/english/analytics/)

| # | Title | What you learn | Required Toolbox | Used if present |
|---|---|---|---|---|
| A01 | Mapping chemical space with PCA | Dimensionality reduction and plots | Statistics and Machine Learning | — |
| A02 | Molecular clustering | Hierarchical clustering and k-means | Statistics and Machine Learning | — |
| A03 | QSAR regression | Predicting LogP from descriptors | Statistics and Machine Learning | — |
| A04 | Drug classification | Classifiers and ROC curves | Statistics and Machine Learning | — |
| A05 | Predict molecular properties with a neural network | Training, validation and test splits | Deep Learning, Statistics and Machine Learning | — |
| A06 | Dose-response curve fitting | Hill equation and EC50 estimation | Curve Fitting | — |
| A07 | Counting scaffolds | Murcko scaffolds and R groups | — | — |
| A08 | Mass spectrometry x cheminformatics | Peak detection and matching | Signal Processing | — |
| A09 | PFAS and environmental chemical screening | SMARTS and prioritization | — | Optimization, Statistics and Machine Learning |
| A10 | Lead optimization | Multi-objective property optimization | — | Optimization |

---

## Research

[examples/english/research/](../examples/english/research/)

| # | Title | What you learn | Required Toolbox | Used if present |
|---|---|---|---|---|
| R01 | Large-scale similarity screening with GPU | Speed-up by matrix operations | — | Parallel Computing (CUDA GPU) |
| R02 | PK/PD simulation | 1-compartment model | Statistics and Machine Learning | SimBiology |
| R03 | Forensic chemometrics | Multi-class classification and batch processing | Statistics and Machine Learning | — |
| R04 | Protein-ligand analysis | Sequence analysis and ligand comparison | — | Bioinformatics, Biopython |
| R05 | Molecular language model | SMILES generation | Deep Learning, Statistics and Machine Learning | — |
| R06 | REINFORCE | Tuning generation toward molecular properties | Deep Learning, Statistics and Machine Learning | Reinforcement Learning |
| R07 | Metabolomics | Plasma biomarker analysis | — | Statistics and Machine Learning, Bioinformatics, SimBiology, Biopython |

> Biopython is a Python library (on Desktop: `emk.setup.installExtra("biopython")`).
>
> When Biopython is present, R07 calls the KEGG API. The KEGG API is [limited to academic use by academic users](https://www.kegg.jp/kegg/rest/).

---

## Reproducible research

For the list of papers, methods, datasets and results, see [repro.md](repro.md).
