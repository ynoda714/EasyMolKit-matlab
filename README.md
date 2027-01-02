# EasyMolKit

🇯🇵 [日本語はこちら](docs/ja/README.ja.md)

**Reproducing published Chemoinformatics studies in MATLAB**

> Clone the repo, run one setup command, and RDKit is ready to use in MATLAB. The reproductions run from MATLAB scripts; you do not write Python

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=ynoda714/EasyMolKit-matlab)

> *A personal hobby project built with [MATLAB Home License](https://www.mathworks.com/products/matlab-home.html), shared for personal enjoyment and learning. Not affiliated with MathWorks.*

## What This Is

EasyMolKit is a **collection of reproductions**: published Chemoinformatics papers rebuilt on public data. `repro/` holds 12 of them, RP00 to RP11.

- **None is an exact reproduction.** The original data and code are not all available, so a method of the same family is rebuilt on public data.
- **You do not write Python.** Every reproduction starts from a MATLAB script and calls Python (RDKit and others) internally where needed. The aim is that a chemist can judge "I could do this" for the combination of MATLAB and Python, not for Python alone.
- **The results were measured on R2026b** (Windows Desktop on 2026-12-25, MATLAB Online on 2026-12-26).
- `src/+emk` (17 modules, 74 functions) is the toolbox that supports the reproductions. The 27 tutorials are an appendix.

The intended readers are researchers in chemistry, pharmacy and medicine who use MATLAB as their main environment, students learning Chemoinformatics, and MATLAB users who do not want to spend time on a Python setup.

## Reproductions

| ID | Paper | Content | Effort | Paper comparison | Toolbox |
|---|---|---|---|---|---|
| [RP00](repro/rp00_esol/) | Delaney (2004) | Aqueous solubility regression (ESOL) | E1 Light | C2 Baseline | Statistics and ML |
| [RP01](repro/rp01_esol/) | Delaney (2004) extended | Solubility regression (added descriptors) | E1 Light | C2 Baseline | Statistics and ML |
| [RP02](repro/rp02_bbbp/) | Wu et al. (2018) MoleculeNet | Blood-brain barrier classification (BBBP) | E2 Moderate | C1 Same split | Statistics and ML |
| [RP03](repro/rp03_gnn/) | Yang et al. (2019) | BBBP with a graph neural network (GCN) | E3 Heavy | C2 Baseline | Deep Learning (MATLAB version) |
| [RP04](repro/rp04_chemberta/) | Chithrananda et al. (2020) | BBBP with ChemBERTa embeddings | E3 Heavy | C2 Baseline | Statistics and ML, Deep Learning (MATLAB paths) |
| [RP05](repro/rp05_shap/) | Rodriguez-Perez & Bajorath (2020) | Explaining predictions (SHAP) | E2 Moderate | C3 No paper number | Statistics and ML |
| [RP06](repro/rp06_freesolv/) | Mobley & Guthrie (2014) | Hydration free energy regression (FreeSolv) | E1 Light | C2 Baseline | Statistics and ML |
| [RP07](repro/rp07_lipophilicity/) | Wu et al. (2018) MoleculeNet | LogD regression (Lipophilicity) | E2 Moderate | C2 Baseline | Statistics and ML |
| [RP08](repro/rp08_bace/) | Wu et al. (2018) MoleculeNet | BACE inhibitor classification | E3 Heavy | C1 Same split | Statistics and ML |
| [RP09](repro/rp09_qed/) | Bickerton et al. (2012) | Validation of the drug-likeness score QED | E1 Light | C3 No paper number | — |
| [RP10](repro/rp10_lipinski/) | Lipinski et al. (2001) | Validation of the Rule of Five filter | E1 Light | C3 No paper number | — |
| [RP11](repro/rp11_clintox/) | Wu et al. (2018) MoleculeNet | ClinTox classification (2 tasks) | E1 Light | C2 Baseline | Statistics and ML |

Each reproduction carries two ratings. They describe what a reader has to do and what was compared; neither says that MATLAB or Python is better.

| Rating | Meaning |
|---|---|
| **E1 Light** | RDKit only (`emk.setup.install`); the main script runs within 1 min |
| **E2 Moderate** | Small extras such as scikit-learn or shap, or a run of up to 10 min |
| **E3 Heavy** | PyTorch, PyTorch Geometric or transformers, or a run of over 10 min |
| **C1 Same split** | The numbers are set side by side under the paper's own split scheme |
| **C2 Baseline** | A method of the same family on public data; the paper's number was obtained under different conditions |
| **C3 No paper number** | There is no number to compare |

The "Toolbox" column was read from the scripts; runs without a Toolbox were not tested. The numbers (Desktop and MATLAB Online), the run times, how each result is set beside the paper and which parts run in Python are in [docs/repro.md](docs/repro.md). RP09 and RP10 read a ChEMBL snapshot bundled with the repository; the other reproductions download their data on first use.

## Requirements

| Item | Desktop | MATLAB Online |
|---|---|---|
| MATLAB | R2026b only | R2026b only |
| Python | Auto-deployed (Embedded Python) | Pre-installed |
| RDKit | Auto-deployed | Installed via `emk.setup.installOnline()` |
| OS | Windows (macOS and Linux desktops are not supported) | — |
| MATLAB Toolbox | None for setup; see the reproduction table | Same |

Most reproductions use the Statistics and Machine Learning Toolbox. The MATLAB paths of RP03 and RP04 use the Deep Learning Toolbox, and `rp04_chemberta_f1a.m` also needs the support package "Deep Learning Toolbox Converter for ONNX Model Format".

For R2025b or earlier, use the public tag `v1.4.4` (no longer maintained).

## Getting Started

### MATLAB Online

1. Click **Open in MATLAB Online** at the top of this page. It opens a copy of this repository.
2. Open `main_emk.m` and run Section 0a and 0b with **Ctrl+Enter**. Section 0b installs RDKit.
3. Run one reproduction (step 3 below).

The installed libraries are removed when the session ends, so run Section 0a and 0b again in each session.

### Windows Desktop

```matlab
% 1. Clone the repository
%    git clone https://github.com/ynoda714/EasyMolKit-matlab.git
%    cd EasyMolKit-matlab

% 2. Open main_emk.m in MATLAB and run Section 0a and 0b with Ctrl+Enter
%    Section 0b deploys Python + RDKit automatically (first time only; ~2-5 min)

% 3. Run one reproduction (no further Python library is needed)
run("repro/rp00_esol/rp00_esol_pilot.m")

% 4. The libraries for the E2 and E3 reproductions install in one step (about 1.9 GB)
emk.setup.installExtra("repro")
```

> ⚠️ In `main_emk.m`, use **Ctrl+Enter (Run Section)**, not **F5 (Run File)**. Running all sections at once will fail on first setup.

On a corporate PC, a proxy, Windows Smart App Control or an IT policy can block the Desktop setup; MATLAB Online needs no local Python. See "Corporate / Restricted Network Environments" in [docs/quickstart.md](docs/quickstart.md). For notes on running the reproductions on MATLAB Online, see [docs/repro.md](docs/repro.md).

## Toolbox (`src`)

`src/+emk` provides RDKit functionality as standard MATLAB functions to support the reproductions. Results come back as MATLAB `table` / `struct` / `double`.

| Module | Example functions | Description |
|---|---|---|
| `emk.db` | `pubchemFetch()`, `searchChembl()` | PubChem and ChEMBL access |
| `emk.util` | `isOnline()`, `benchmarkBatch()` | Platform detection and timing |
| `emk.setup` | `install()`, `verify()`, `snapshot()`, `verifyLock()` | Python environment deployment, initialization and version lock |
| `emk.mol` | `fromSmiles()`, `isValid()`, `hasSubstruct()` | Molecular object creation & conversion |
| `emk.descriptor` | `calculate()`, `batchCalculate()`, `mordred()` | Molecular descriptor calculation |
| `emk.fingerprint` | `morgan()`, `toArray()` | Fingerprint generation |
| `emk.similarity` | `rankBy()`, `matrix()` | Molecular similarity calculation |
| `emk.scaffold` | `brics()`, `rgroup()` | Scaffold analysis & fragment decomposition |
| `emk.dataset` | `esol()`, `freesolv()`, `bbbp()`, `tox21()`, `clintox()` | Benchmark dataset loaders with local cache |
| `emk.filter` | `lipinski()`, `veber()`, `pains()`, `reos()` | Medicinal chemistry filters |
| `emk.cluster` | `butina()` | Butina sphere-exclusion clustering |
| `emk.diversity` | `pick()` | MaxMin diverse subset selection |
| `emk.conformer` | `embed()`, `optimize()` | 3D conformer generation & force-field optimization |
| `emk.shape` | `compare()` | 3D shape similarity comparison |
| `emk.repro` | `verify()` | Check of a reproduction's success criteria |
| `emk.io` | `readSdf()`, `writeSdf()`, `readSmilesList()` | SDF / SMILES file I/O |
| `emk.viz` | `draw2d()` | 2D structure rendering (※) |

> **※ Rendering note**: `emk.viz.draw2d()` generates a PNG via RDKit (Python) and transfers it to MATLAB.
> Rendering takes **0.5–2 seconds per molecule**. On MATLAB Online, inter-process communication overhead
> adds further latency when rendering many molecules in sequence (this is a structural constraint and
> cannot be improved).

For full API details, see [docs/function_reference.md](docs/function_reference.md).

## Tutorials (Appendix)

`examples/` holds 27 tutorials in Japanese and English, from single-concept API lessons to QSAR, clustering and research-level applications. They are an appendix for learning to use the toolbox, not the core of the collection.

*The Foundation and Stories tutorials need no additional toolbox. Several Analytics and Research tutorials do; [docs/tutorials.md](docs/tutorials.md) lists them one by one.*

See [docs/tutorials.md](docs/tutorials.md) for the listing and platform support.

## Additional Libraries

Optional libraries (PyTorch, scikit-learn, mordred and others) are added with `emk.setup.installExtra()`. Open Babel, MDAnalysis and PyMOL are copyleft or need a separate CPython environment. See "Track 2" in [docs/quickstart.md](docs/quickstart.md).

## Directory Structure

```
EasyMolKit/
├─ repro/                     # The reproductions (RP00-RP11; see docs/repro.md)
├─ src/+emk/                  # Toolbox (17 modules, 74 functions)
├─ examples/                  # Tutorials (Japanese and English, appendix)
├─ main_emk.m                 # RDKit setup & basic operations (run section by section)
├─ main_setup_extra.m         # Advanced: Track 2 libraries and install recipes
├─ config/                    # Configuration template
├─ tests/                     # matlab.unittest tests
├─ data/                      # Sample data and the ChEMBL snapshot
└─ docs/                      # Documentation
```

## Other projects

By the same author: [AnyNMR](https://github.com/ynoda714/AnyNMR-matlab) (NMR data processing) · [AnyResearch](https://github.com/ynoda714/AnyResearch-matlab) (literature trend analysis) · [ElabftwKit](https://github.com/ynoda714/ElabftwKit-matlab) (eLabFTW records, unofficial)

## License

EasyMolKit: [MIT License](LICENSE)

The ChEMBL-derived CSV files under `data/` are licensed under CC BY-SA 3.0, not MIT (see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

### Third-party licenses

| Library | License | Purpose |
|---|---|---|
| RDKit | BSD-3-Clause | Chemoinformatics core |
| Python (CPython) | PSF License | Runtime environment |

For details, see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Contributing

Bug reports and feature requests are welcome as GitHub Issues. Pull requests are not accepted.
See [CONTRIBUTING.md](CONTRIBUTING.md).

## Documents

| File | Description |
|---|---|
| [docs/repro.md](docs/repro.md) | The reproductions (numbers, paper comparison, how to read the ratings) |
| [docs/quickstart.md](docs/quickstart.md) | Setup steps, Track 2 setup & FAQ |
| [docs/tutorials.md](docs/tutorials.md) | Full tutorial listing (F01–R07) |
| [docs/function_reference.md](docs/function_reference.md) | Full function signature reference |
| [docs/function_catalog.md](docs/function_catalog.md) | Compact function catalog (74 functions) |
| [docs/test_catalog.md](docs/test_catalog.md) | Test class catalog |
| [docs/cookbook.md](docs/cookbook.md) | Raw RDKit recipes (Japanese) |
| [docs/algorithm_guide.md](docs/algorithm_guide.md) | Design notes on the algorithms (Japanese) |
| [CITATION.cff](CITATION.cff) | Repository citation metadata |

### Japanese Documents

| File | Description |
|---|---|
| [docs/ja/README.ja.md](docs/ja/README.ja.md) | このリポジトリの概要（日本語版） |
| [docs/ja/repro.ja.md](docs/ja/repro.ja.md) | 再現集の一覧（日本語版） |
| [docs/ja/tutorials.ja.md](docs/ja/tutorials.ja.md) | チュートリアル一覧（日本語版） |
| [docs/ja/quickstart.ja.md](docs/ja/quickstart.ja.md) | セットアップ手順・Track 2・FAQ（日本語版） |
| [docs/ja/function_catalog.ja.md](docs/ja/function_catalog.ja.md) | コンパクト関数カタログ・74 関数（日本語版） |
| [docs/ja/function_reference.ja.md](docs/ja/function_reference.ja.md) | 関数シグネチャ詳細リファレンス（日本語版） |
| [docs/ja/test_catalog.ja.md](docs/ja/test_catalog.ja.md) | テストクラスカタログ（日本語版） |
