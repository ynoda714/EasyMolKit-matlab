# Function Reference — EasyMolKit

> Complete list of function signatures and options.
> Algorithm rationale (Japanese only) → [algorithm_guide.md](algorithm_guide.md)
>
> Terms used below: **Track 1** libraries are installed into the Embedded Python; **Track 2** libraries run in a separate external Python (a venv).
> **RF02** is the version lock of a reproduction, **RF03** its numerical acceptance criteria.

```
src/+emk/+setup/       src/+emk/+mol/        src/+emk/+descriptor/
src/+emk/+fingerprint/ src/+emk/+similarity/  src/+emk/+filter/
src/+emk/+scaffold/    src/+emk/+dataset/     src/+emk/+cluster/
src/+emk/+diversity/   src/+emk/+conformer/   src/+emk/+shape/
src/+emk/+io/          src/+emk/+viz/         src/+emk/+util/
src/+emk/+repro/       src/config/            src/util/
```

---

## emk.setup

### `emk.setup.decideEnsureAction(isOnline, state, Force=false)`

Selects `none`, `installOnline`, or `install`; invalid or inconsistent state raises `emk:setup:decideEnsureAction:invalidState`.

### `emk.setup.ensure(Config=struct(), Force=false)`

Verifies and installs as needed, returning the final verification struct with `action`. Raises `emk:setup:ensure:notReady` if installation does not make RDKit available.

### `emk.setup.smoke(Quiet=false)`

Checks Python, RDKit, molecular weight, Morgan fingerprint and self-similarity. Returns `passed`, `checks` and `summary`; Quiet suppresses the summary display.

### `emk.setup.formatReadyMessage(info)`

Formats setup details as a string row vector. Missing or invalid information raises `emk:setup:formatReadyMessage:invalidInfo`.

### `emk.setup.formatSmokeSummary(checks)`

Formats check results and totals as a string row vector. Invalid checks raise `emk:setup:formatSmokeSummary:invalidChecks`; empty checks raise `emk:setup:formatSmokeSummary:noChecks`.

### `emk.setup.decideInstallPlan(matlabRelease, pythonVersion, platform, hasPip, writableDirs, Compat=struct(), PreferPersistent=false)`

Returns a 13-field installation plan struct, including support status, reason and hint, Python and RDKit versions, installation method and directory, persistence, bootstrap and import settings, and warnings. Empty Python version uses the compatibility table default; `Compat` injects a table, otherwise `config/compat.json` is read. Online directory preference defaults to home, drive, then tmp; `PreferPersistent` prioritizes drive. No Python or RDKit installation is required.

Invalid release, Python version, platform or directory structure raises `emk:setup:decideInstallPlan:invalidRelease`, `invalidPythonVersion`, `invalidPlatform` or `invalidWritableDirs`, respectively (all share the same prefix). Unsupported combinations return `supported=false`.

### `emk.setup.install(Config=struct(), PythonVersion="", Offline="")`
Desktop only. Deploys the embeddable Python and the official `rdkit` pinned in `config/compat.json` (Python 3.14.11, SHA-256 verified) into `python_env/`. pip is supplied by the pinned wheel (SHA-256 verified) and extracted into `Lib/site-packages`. Idempotent. An existing `python_env/` of another Python version is never deleted (`legacyPythonEnv`). If RDKit cannot be loaded after installation, a Smart App Control hint (use MATLAB Online, or turn SAC off) is logged as a warning.  
Errors: `notDesktop`, `unsupported`, `pathTooLong` (>240 chars), `legacyPythonEnv`, `downloadFailed`, `sha256Mismatch`, `extractFailed`, `pipBootstrapFailed`, `rdkitInstallFailed`.

`Offline` selects a bundle whose files are checked before installation; all wheels are installed without network access. Preflight failures raise `bundleNotFound` or `bundleIncomplete`. Online installation also uses hash-pinned requirements.

### `emk.setup.buildDesktopCommands(plan, PythonExe, Proxy="", Packages=strings(1,0), RequirementsFile="", FindLinks="")`
Returns a struct (`pipVersion`, `installRequirements`, `installPackages`) of pip commands for the embedded Python without executing them. Errors: `invalidPlan`, `unsupportedPlan`, `notEmbeddedMethod`, `missingPythonExe`.

`RequirementsFile` enables the hash-pinned command; `FindLinks` selects an index-free install without a proxy.

### `items = emk.setup.bundleItems(compat)`
Returns a string-column table of pinned Python, pip and wheel files.

### `text = emk.setup.formatRequirements(items)`
Formats wheel versions and hashes as requirements; no wheels raises `emk:setup:formatRequirements:invalidItems`.

### `report = emk.setup.checkBundle(folder, items)`
Checks each file and returns `ok` and filename string columns `missing` and `mismatched`.

### `emk.setup.downloadFile(url, path, Proxy="")`
Downloads a file, optionally through a proxy. Failure raises `emk:setup:downloadFile:failed`.

### `items = emk.setup.makeOfflineBundle(folder, Items=table(), Proxy="")`
Downloads and verifies pinned files and writes a manifest CSV. A hash mismatch raises `emk:setup:makeOfflineBundle:sha256Mismatch`.

### `[text, changed] = emk.setup.enableImportSiteText(raw)`
Uncomments `import site` in the text of `python3NN._pth`, keeping line endings. Error: `noImportSite`.

### `state = emk.setup.readDesktopState(embeddedDir)`
Reads `pythonVersion`, `rdkitVersion` and `hasPip` of an existing `python_env/` from file names only (nothing is executed).

### `action = emk.setup.decideDesktopAction(state, plan)`
Returns `"install"`, `"installRdkit"`, `"skip"` or `"legacy"`. Error: `emk:setup:decideDesktopAction:unsupportedPlan`.

### `lines = emk.setup.formatSacGuidance()`
Returns user-facing lines explaining that Smart App Control may block RDKit DLLs and giving two choices: MATLAB Online (`emk.setup.installOnline`) or turning SAC off (the user decides).

### `emk.setup.buildOnlineCommands(plan, PipWheelPath="", Proxy="", Packages=strings(1,0))`
Returns a struct of pip check, directory creation, RDKit and optional package installation commands without executing them.

### `emk.setup.verifySha256(file, expected)`
Returns a logical scalar indicating whether the file SHA-256 matches the expected digest. Invalid hashes and missing files raise errors.

### `emk.setup.installOnline(Config=struct(), PreferPersistent=false)`
On MATLAB Online, installs RDKit and selected optional libraries into a compatible target directory and adds it to Python's search path. When needed, pip is supplied by a SHA-256 verified wheel. `PreferPersistent` prioritizes MATLAB Drive.

### `emk.setup.initPython()`
Detects the platform → calls `pyenv(Version=..., ExecutionMode="OutOfProcess")`.
Idempotent: skips silently if Python is already Loaded.  
Errors: `notInstalled` (Desktop + `python_env/python.exe` missing), `pyenvFailed`.

### `emk.setup.verify(Quiet=false)`

`Quiet=true` suppresses INFO logs; warnings remain enabled.

The result also contains `rdkitVersion` (string scalar, empty when unavailable).

Returns: `struct` — `.python` (logical), `.rdkit` (logical), `.version` (string).
Never throws (non-throwing design).

### `emk.setup.installExtra(name)`
Installs a Track 1 optional library into the Embedded Python (`python_env/`) via pip. On MATLAB Online it hands the request to `emk.setup.installOnline` (`pip --target`).  
`name`: `"pubchempy"` / `"mordred"` / `"biopython"` / `"scipy"` / `"gemmi"` / `"pandas"` / `"scikit_learn"` / `"shap"` / `"onnx"` / `"onnxscript"` / `"torch"` / `"torch_geometric"` / `"transformers"` / `"datasets"`, or the group name `"repro"`.
`"repro"` installs everything the reproductions (`repro/`) need, in this order: scipy, pandas, scikit_learn, shap, onnx, onnxscript, torch, torch_geometric, transformers, datasets (about 1.9 GB; torch is the largest). `cfg.useCase.repro = true` does the same during `emk.setup.install`.
Versions are managed via `config/settings.json` under `extraLibraries.<name>`. Verifies via `import` after installation.  
`"torch_geometric"` is installed with plain `pip` (it needs torch first).  
Errors: `unknownLibrary`, `installFailed`, `importVerifyFailed`.

### `emk.setup.useExternal(pythonPath)`
For Track 2. Switches `pyenv` to the external CPython executable at `pythonPath`.
Idempotent within a session (logs a warning if Python is already Loaded).  
`pythonPath`: string or char (absolute path). Calling `validate()` afterwards is recommended.  
Errors: `invalidInput` (non-string/char or empty), `fileNotFound`, `pyenvFailed`.

### `emk.setup.validate(Libraries=string.empty)`
Diagnoses the presence and version of specified libraries using Python `importlib.metadata`.
When `Libraries` is omitted, checks RDKit + all currently installed Track 1 libraries.  
Returns: `table` — columns: `Library`(string), `Installed`(logical), `Version`(string), `Track`(string).
Never throws (non-throwing design).  
Errors: `invalidInput` (non-string array).

### `emk.setup.recipe(name)`
Displays the installation recipe (track classification, commands, license, notes) for the specified
library in the MATLAB Command Window.  
`name`: `"pubchempy"` / `"mordred"` / `"biopython"` / `"torch"` / `"torch_geometric"` / `"transformers"` / `"datasets"` /
`"openbabel"` / `"mdanalysis"` / `"pymol"`.
Returns: nothing (display only).  
Errors: `unknownLibrary`.

### `emk.setup.snapshot()`
Returns: `struct` — `.matlab` `.python` `.rdkit` `.commit` `.toolboxes` `.timestamp`.
Captures current environment for RF02 version lock. Never throws (non-throwing design).  
See also: `emk.setup.lockfile`, `emk.setup.verifyLock`.

### `emk.setup.lockfile(snap, filePath)` / `emk.setup.lockfile(filePath)`
Save mode (2 args): serialises `snap` struct as pretty-printed JSON to `filePath`.  
Load mode (1 string arg): reads a lock JSON file and returns the struct.  
Errors: `invalidInput`, `writeError`, `fileNotFound`.

### `emk.setup.verifyLock(lockRef)`
Compares the current environment against a saved RF02 lock.
`lockRef`: a JSON file path (string/char) or lock struct.  
Returns: `struct` — `.pass` (logical), `.details` (per-field: `.expected .actual .match`), `.warnings` (string).  
Critical fields: `matlab`, `python`, `rdkit`. Non-critical (warning only): `commit`.  
Errors: `invalidInput`.

---

### `emk.setup.installTrack2(name, BasePython="")`
Creates a venv at `python_env_t2/<name>/` for Track 2 libraries, runs pip install, writes
`settings.json` with `python.external_path`, and connects via `useExternal()`.  
`name`: `"mdanalysis"` (LGPLv3+) / `"pymol"` (PSF/BSD). Open Babel is excluded (requires MSI — see `recipe("openbabel")`).
`BasePython`: if omitted, auto-detects `py` / `python` from PATH.  
On subsequent sessions, `initPython()` auto-detects `external_path` and calls `useExternal()`.  
Errors: `notDesktop`, `unknownLibrary`, `basePythonNotFound`, `venvFailed`, `installFailed`, `importVerifyFailed`, `settingsWriteFailed`.

## emk.mol

### `emk.mol.fromSmiles(smiles)`
Returns: `py.rdkit.Chem.rdchem.Mol` — RDKit Mol object (Python reference). Input: `string|char`.  
Errors: `invalidInput` (wrong type), `invalidSmiles` (empty or RDKit returns None).

### `emk.mol.isValid(smiles)`
Returns: `logical` — `true` if the SMILES is valid, `false` otherwise. Never throws (only rethrows `rdkitError`).  
Errors: `invalidInput` (non-string/char), `rdkitError` (only when RDKit is not running).

### `emk.mol.hasSubstruct(mol, query)`
Returns: `logical` or `logical(1,N)` — Substructure match result. `query` is a SMARTS string or Mol.
When `mol` is a cell array, returns a 1×N logical vector.  
Errors: `invalidMol`, `invalidQuery` (invalid SMARTS), `rdkitError`.

### `emk.mol.toTable(mols, Properties=["SMILES","MolWt",...all10])`
Returns: `table` (N×M) — SMILES (string) + descriptors (double).
Invalid Mol rows have SMILES=`"<invalid>"` and descriptor=NaN.  
Errors: `invalidInput`, `unknownProperty`, `emptyProperties`.

---

## emk.descriptor

### `emk.descriptor.calculate(mol, descriptorNames=<all10>)`
Returns: `struct` — field names = descriptor names, values = double (`MolFormula` only is string).  
Default (no argument) computes the following 10 numeric descriptors. `MolFormula` is returned only when explicitly requested.

| Name | Description | RDKit API | Type |
|---|---|---|---|
| `MolWt` | Average molecular weight (g/mol) | `Descriptors.MolWt` | double |
| `ExactMolWt` | Monoisotopic molecular weight | `Descriptors.ExactMolWt` | double |
| `LogP` | Wildman-Crippen LogP | `Descriptors.MolLogP` | double |
| `TPSA` | Topological polar surface area (Å²) | `Descriptors.TPSA` | double |
| `NumHAcceptors` | H-bond acceptor count | `rdMolDescriptors.CalcNumHBA` | double |
| `NumHDonors` | H-bond donor count | `rdMolDescriptors.CalcNumHBD` | double |
| `NumRotatableBonds` | Rotatable bond count | `rdMolDescriptors.CalcNumRotatableBonds` | double |
| `RingCount` | Total ring count (SSSR) | `rdMolDescriptors.CalcNumRings` | double |
| `FractionCSP3` | Fraction of sp3 carbons (Fsp3) | `Descriptors.FractionCSP3` | double |
| `HeavyAtomCount` | Heavy atom count | `mol.GetNumHeavyAtoms()` | double |
| `MolFormula` | Molecular formula string (e.g., "C2H6O") | `rdMolDescriptors.CalcMolFormula` | **string** |

Errors: `invalidInput`, `unknownDescriptor`.

### `emk.descriptor.batchCalculate(mols, descriptorNames=<all10>)`
Returns: `table` (N×M) — Batch descriptor calculation for multiple molecules.
Column names = descriptor names, values = double. Invalid mol rows are NaN.  
Errors: `invalidInput` (non-cell), `unknownDescriptor`, `allMolsFailed`.

### `emk.descriptor.mordred(mol, descriptorNames=[])`
Calculates Mordred 2D descriptors and returns a struct. Computes all of them (1613 in the tested version) when
`descriptorNames` is omitted. Failed descriptors are NaN. Field names are made valid MATLAB names (`AXp-0d` becomes `AXp_0d`).  
Requires: `emk.setup.installExtra("mordred")` must be installed first.  
Errors: `invalidInput` (non-Mol), `libraryNotFound`, `pythonError`.

### `emk.descriptor.mordredBatch(mols, descriptorNames=[])`
Returns: `table` (N×M) — Batch Mordred descriptor calculation. Uses a `run_mordred.py` helper
for a single IPC round trip. Invalid mol rows are NaN.  
Requires: `emk.setup.installExtra("mordred")` must be installed.  
Errors: `invalidInput` (non-cell), `libraryNotFound`, `allMolsFailed`, `pythonError`.

### `emk.descriptor.mordredNames()`
Returns: `string(1×N)` — Sorted list of available 2D Mordred descriptor names (1613 entries in the tested version).
Use as the `descriptorNames` argument to `mordred()` / `mordredBatch()`.  
Requires: `emk.setup.installExtra("mordred")` must be installed.  
Errors: `libraryNotFound`, `pythonError`.

---

## emk.fingerprint

### `emk.fingerprint.morgan(mol, Radius=2, NBits=2048)`
Returns: `py.rdkit.DataStructs.ExplicitBitVect` — Morgan (ECFP) fingerprint. Radius=2 ≈ ECFP4.  
Errors: `invalidInput`, `rdkitError`.

### `emk.fingerprint.toArray(fp)`
Returns: `logical(1,N)` — Converts a fingerprint to a MATLAB logical array. N = `fp.GetNumBits()`.  
Errors: `invalidInput` (not a Python object or does not have `ToBitString()`).

---

## emk.similarity

### `emk.similarity.rankBy(queryFp, dbFps, N=Inf, Metric="tanimoto")`
Returns: `struct` — `.Indices(1×K)` `.Scores(1×K)` `.Metric(string)`. Sorted in descending score order.
Uses `BulkTanimotoSimilarity` (single IPC round trip).  
Errors: `invalidQueryFp`, `invalidDbFps`, `invalidN` (0/negative/non-integer), `invalidMetric`, `rdkitError`.

### `emk.similarity.matrix(fps, Metric="tanimoto")`
Returns: `double(N×N)` — Symmetric similarity matrix. Diagonal = 1.0. Floating-point errors removed via `(S+S')/2`.  
Errors: `invalidInput` (non-empty cell), `invalidMetric`, `rdkitError`.

---

## emk.scaffold

### `emk.scaffold.brics(mol)`
Returns: `string(1,N)` — BRICS fragment SMILES array (non-deterministic order; frozenset origin).
Uses `rdkit.Chem.BRICS.BRICSDecompose`.  
Errors: `invalidInput`, `rdkitError`.

### `emk.scaffold.rgroup(mols, coreSmiles)`
Returns: `[tbl, unmatchedIdx]` — R-group decomposition result.  
`tbl`: `table` with columns `Core`, `R1`, `R2`, ... (string SMILES for each R-group).  
`unmatchedIdx`: `double(1,K)` — 1-based indices of molecules that did not match the core.  
Recommend using `[*:1]`-style R-mapped cores in `coreSmiles`.  
Errors: `invalidInput`, `invalidCore`, `noMatch` (all molecules unmatched), `rdkitError`.

---

## emk.dataset

### `emk.dataset.esol(CacheDir="", ForceDownload=false)`
Returns: `table` — ESOL (Delaney) aqueous solubility dataset (~1128 compounds). Columns: `SMILES`,
`Name` (string), `logS`, `logS_Delaney`, `MolWt` (double). Downloads `delaney-processed.csv` from
DeepChem S3; caches to `data/benchmark/esol.csv`.  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.freesolv(CacheDir="", ForceDownload=false)`
Returns: `table` — FreeSolv hydration free energy dataset (~643 compounds). Columns: `SMILES`,
`Name` (string), `DeltaG_exp`, `DeltaG_calc`, `DeltaG_exp_sem` (double).  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.lipophilicity(CacheDir="", ForceDownload=false)`
Returns: `table` — Lipophilicity (LogD at pH 7.4) dataset from MoleculeNet / ChEMBL (~4200 compounds). Columns: `SMILES`, `ChemblID` (string), `LogD` (double). Cached under `data/benchmark/`.  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.bbbp(CacheDir="", ForceDownload=false)`
Returns: `table` — BBBP blood-brain barrier permeability dataset (~2050 compounds). Columns:
`SMILES`, `Name` (string), `BBB` (logical, true = permeable).  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.bace(CacheDir="", ForceDownload=false)`
Returns: `table` — BACE β-secretase inhibitor classification dataset (1513 compounds). Columns:
`SMILES` (string), `Class` (logical, true = active BACE1 inhibitor), `Model` (string, MoleculeNet scaffold split tag).  
Downloads `bace.csv` from DeepChem S3 → cached at `data/benchmark/bace.csv`. `Model` column reflects MoleculeNet's fixed scaffold split (not used in RP08 nested CV).  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.tox21(CacheDir="", ForceDownload=false)`
Returns: `table` — Tox21 multi-target toxicity dataset (~7831 compounds). Columns: `SMILES`,
`MolID` (string) + 12 toxicity endpoints (double, 0/1/NaN). Downloads `.csv.gz`, decompresses
with `gunzip`.  
Endpoints: `NR_AR`, `NR_AR_LBD`, `NR_AhR`, `NR_Aromatase`, `NR_ER`, `NR_ER_LBD`,
`NR_PPAR_gamma`, `SR_ARE`, `SR_ATAD5`, `SR_HSE`, `SR_MMP`, `SR_p53`.  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.clintox(CacheDir="", ForceDownload=false)`
Returns: `table` — ClinTox two-task clinical-toxicity dataset. Columns: `SMILES` (string),
`FDA_APPROVED` (logical), `CT_TOX` (logical). The currently downloadable CSV is about 1484 rows.  
Downloads `.csv.gz`, decompresses with `gunzip`, then parses the CSV. RP11 fits models only on
rows whose SMILES RDKit can parse successfully.  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

### `emk.dataset.chemblOralDrugs(CacheDir="", ForceDownload=false)`
Returns: `table` — ChEMBL FDA-approved oral small molecule drugs (max_phase=4, oral=true).
Columns: `SMILES` (string), `ChemblID` (string), `PrefName` (string).  
Modern ChEMBL yields ~2000-4000 entries (paper Bickerton 2012 used ~670 from ChEMBL 12).
Downloads via ChEMBL REST API with pagination → cached at `data/benchmark/chembl_oral_drugs.csv`.
Molecules with empty SMILES are excluded.  
The repository bundles a snapshot at the default location (CC BY-SA 3.0), so a default call does not use the network; `ForceDownload=true` on the default location overwrites that file.  
Errors: `invalidInput`, `downloadFailed`, `parseFailed`.

---

## emk.filter

### `emk.filter.lipinski(tbl, MaxViolations=0)`
Returns: `table` — Input table with `Violations_Ro5`(double) and `Pass_Ro5`(logical) columns appended.
Required columns: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`.

Ro5 thresholds: one violation each for MW>500, LogP>5, HBD>5, HBA>10.
Valid range for `MaxViolations` is [0,4].  
> NaN descriptors evaluate as `NaN > 500 = false`, so they count as "no violation" (false negative risk).
> Using `rmmissing(tbl)` as pre-processing is recommended.  
Errors: `invalidInput` (non-table), `invalidMaxViol` (outside [0,4] / NaN / Inf), `missingColumns`.

### `emk.filter.veber(tbl)`
Returns: `table` — Input table with `Violations_Veber`(double, 0-2) and `Pass_Veber`(logical) appended.
Required columns: `NumRotatableBonds`, `TPSA`. Pure MATLAB; no RDKit required.  
Veber criteria: `NumRotatableBonds > 10` or `TPSA > 140 Å²` counts as one violation each.  
Errors: `invalidInput`, `missingColumns`.

### `emk.filter.pains(tbl)`
Returns: `table` — Input table with `NumPainsAlerts`(double), `PainsAlerts`(string, comma-separated),
and `HasPains`(logical) columns appended. Required column: `SMILES`.
Uses RDKit `FilterCatalog(PAINS)`.  
Errors: `invalidInput`, `missingColumns`, `rdkitError`.

### `emk.filter.reos(tbl)`
Returns: `table` — Input table with `Violations_REOS`(double, 0-6) and `Pass_REOS`(logical) appended.
Required columns: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`, `NumRotatableBonds`, `HeavyAtomCount`.
Pure MATLAB; no RDKit required.  
REOS ranges (6/7 criteria; FormalCharge excluded): MW [200,500], LogP [-5,5], HBD [0,5],
HBA [0,10], RotBonds [0,8], HeavyAtoms [15,50].  
Errors: `invalidInput`, `missingColumns`.

---

## emk.cluster

### `emk.cluster.butina(fps, Threshold=0.2, Metric="tanimoto")`
Returns: `cell(1,C)` — C clusters. Each element is a `double(1,K)` array of 1-based indices
into `fps`. `clusters{1}` is the largest cluster; the first index in each cluster is the centroid.  
Butina sphere-exclusion clustering. `Threshold` is a Tanimoto **distance** threshold
(the similarity cutoff is 1 - `Threshold`).  
`Metric`: `"tanimoto"` only.  
Errors: `invalidInput`, `invalidThreshold` (outside (0,1]), `invalidMetric`, `rdkitError`.

---

## emk.diversity

### `emk.diversity.pick(fps, N, Metric="tanimoto", Seed=-1)`
Returns: `double(1,N)` — 1-based indices of N maximally diverse molecules selected from `fps`.  
MaxMin (Kennard-Stone variant) algorithm via `MaxMinPicker.LazyBitVectorPick`.  
`Seed=-1`: random start; `Seed≥0`: reproducible.  
`Metric`: `"tanimoto"` only.  
Errors: `invalidInput`, `invalidN` (outside [1,M]), `invalidMetric`, `rdkitError`.

---

## emk.conformer

### `emk.conformer.embed(mol, Method="ETKDGv3", RandomSeed=-1)`
Returns: `py.rdkit.Chem.rdchem.Mol` — Molecule with one 3D conformer (hydrogens removed).
Pipeline: `AddHs` → `EmbedMolecule(params)` → `RemoveHs`.  
`Method`: `"ETKDGv3"` (recommended), `"ETKDGv2"`, `"ETKDG"`, `"KDG"`.
`RandomSeed=-1`: random; `RandomSeed≥0`: reproducible.  
Errors: `invalidInput`, `invalidMethod`, `embeddingFailed` (RDKit returned -1), `rdkitError`.

### `emk.conformer.optimize(mol, ForceField="MMFF94", MaxIter=2000)`
Returns: `py.rdkit.Chem.rdchem.Mol` — Force-field minimized molecule.
Pipeline: `AddHs(addCoords=true)` → minimize → `RemoveHs`.  
`ForceField`: `"MMFF94"` (recommended for drug-like molecules) or `"UFF"` (fallback for unusual elements).
Non-convergence (status=1) logs a warning only; FF setup failure (status=-1) raises `optimizeFailed`.  
Errors: `invalidInput` (non-Mol or no conformer), `invalidForceField`, `optimizeFailed`, `rdkitError`.

---

## emk.shape

### `emk.shape.compare(mol1, mol2, Method="protrude")`
Returns: `double` ∈ [0,1] — 3D shape similarity score (higher = more similar). Both molecules
must have at least one 3D conformer (from `emk.conformer.embed`).  
`Method="protrude"`: `1 - ShapeProtrudeDist(mol1, mol2, allowReordering=false)`.  
`Method="tanimoto"`: `ShapeTverskyIndex(mol1, mol2, 1.0, 1.0)` (shape Tanimoto).  
Score is clamped to [0,1] for floating-point safety.  
Errors: `invalidInput` (non-Mol or no conformer), `invalidMethod`, `rdkitError`.

---

## emk.io

### `emk.io.readSdf(filePath)`
Returns: `1×N cell` — Mol cell array loaded from an SDF file.
Parses each record with `MolFromMolBlock`. Failed molecules are skipped with `logWarn`.  
Errors: `invalidInput`, `fileNotFound`, `rdkitError`.

### `emk.io.writeSdf(mols, filePath)`
Writes molecules to an SDF file. The parent directory must exist. Overwrites existing files.
`writer.close()` is always called, even on error.  
Errors: `invalidInput`, `invalidMol` (non-Python-object element), `dirNotFound`, `rdkitError`.

### `emk.io.readSmilesList(filePath)`
Returns: `1×N cell` — Reads a one-SMILES-per-line file. Skips `#` comments and blank lines.
The name column after tab/space is ignored. Failed lines are skipped with `logWarn`.  
Errors: `invalidInput`, `fileNotFound`, `allLinesFailed`.

---

## emk.viz

### `emk.viz.draw2d(mol, Title="", Width=300, Height=300)`
Returns: `matlab.ui.Figure` — Renders a 2D structure in a MATLAB figure.
Pipeline: `Compute2DCoords` → `MolToFile` → `imread` → `imshow` (via temp file).  
Errors: `invalidInput` (non-Mol or Width/Height < 1), `rdkitError`.

---

## emk.db

### `emk.db.searchPubchem(query, Type="name")`
Returns: `table` (5 columns: `CID` double, `IUPACName` `MolecularFormula` `IsomericSMILES` string, `MolecularWeight` double).  
`Type`: `"name"` / `"smiles"` / `"cid"` / `"inchikey"`. Uses `webread` only (no Python required).  
Errors: `invalidInput`, `invalidType`, `notFound` (HTTP 404), `networkError`.

### `emk.db.pubchemFetch(identifier, NameSpace="name", MaxSynonyms=10)`
Uses PubChemPy to fetch an extended property set from PubChem (synonyms, InChI/InChIKey, XLogP, TPSA, HBD/HBA, etc.) and returns a struct.
An enhanced version of `searchPubchem` (requires Python).  
`NameSpace`: `"name"` / `"smiles"` / `"cid"` / `"inchi"` / `"inchikey"` / `"formula"`. Also accepts a numeric scalar CID.  
Main struct fields: `CID`(double), `IUPACName` `MolecularFormula` `IsomericSMILES` `InChI` `InChIKey`(string),
`MolecularWeight` `XLogP` `TPSA` `HBondDonors` `HBondAcceptors` `RotatableBonds` `HeavyAtomCount` `Charge` `Complexity`(double),
`Synonyms`(string array).  
Requires: `emk.setup.installExtra("pubchempy")` must be installed first.  
Errors: `invalidInput`, `invalidNamespace`, `libraryNotFound`, `notFound`, `pythonError`.

### `emk.db.searchChembl(query, Type="name")`
Returns: `table` (8 columns: `ChEMBLID` `Name` `SMILES` `InChIKey` string,
`MolecularWeight` `ALogP` `HBondDonors` `HBondAcceptors` double).  
`Type`: `"name"` / `"chemblid"` / `"smiles"` / `"inchikey"`. Uses `webread` only.  
Errors: `invalidInput`, `invalidType`, `notFound`, `networkError`.

### `emk.db.searchChemblTarget(query, TargetType="SINGLE PROTEIN", MaxRows=10)`
Returns: `table` (4 columns: `TargetChEMBLID` `PreferredName` `Organism` `TargetType` string).
Partial-match search via `pref_name__icontains`. Uses `webread` only (no Python required).  
Errors: `invalidInput`, `invalidOptions`, `notFound`, `networkError`.

### `emk.db.getChemblActivity(targetId, ActivityType="IC50", MaxRows=50, MinActivity_nM=Inf)`
Returns: `table` (5 columns: `MoleculeChEMBLID` `Name` `SMILES` `ActivityType` string, `Value_nM` double).
Returns only rows where `standard_relation="="` and units are nM. Retains only rows with `Value_nM <= MinActivity_nM` (default: all rows).
Uses `webread` only.  
Errors: `invalidInput`, `invalidOptions`, `notFound`, `networkError`.

---

## emk.repro

### `emk.repro.verify(metrics, criteria)`
Validates reproduction metrics against RF03 acceptance criteria.  
`metrics`: struct with numeric metric fields (e.g. `metrics.rmse_cv = 1.017`).  
`criteria`: struct of acceptance bounds; each field is a sub-struct with `"upper"` and/or `"lower"` keys.  
Returns: `struct` — `.pass` (logical), `.details` (per-metric: `.value .pass .criteria`), `.report` (char, formatted summary).  
Errors: `invalidInput` (non-struct), `missingMetric` (criteria field absent from metrics).

---

## emk.util

### `emk.util.isOnline()`
Returns: `logical` — `true` on MATLAB Online. Detection order: `ismatlabonline()` → `MATLAB_ONLINE` env var → Linux x64 heuristic.

### `emk.util.benchmarkBatch(smilesList, descriptorNames=<all10>)`
Returns: `struct` — `.nMols` `.parseSec` `.batchSec` `.totalSec` `.molsPerSec` `.tbl`. For throughput measurement.  
Errors: `invalidInput`, `emptyInput`.

---

## src/config

### `emkLoadConfig()`
Returns: `struct` — `.python` `.rdkit` `.runtime` `.output` `.run`.
Priority: `EMK_<SECTION>_<KEY>` environment variables > `config/settings.json` > defaults.

---

## src/util

### `logInfo(msg, ...)` / `logWarn(msg, ...)` / `logError(msg, ...)` / `logDebug(msg, ...)`
Outputs in `[HH:MM:SS][LEVEL]  message` format. `logDebug` only outputs when `EMK_LOG_VERBOSE=1`.

### `logProgress(i, n, label)`
Displays a loop progress bar as a percentage of `i/n`.

### `logSection(scriptId, label, layer)`
Banner log called at the beginning of each `%%` section in tutorial scripts.  
Example output: `[11:36:40][INFO]  --- R01 | Section 0: Setup  [Research L4] ---`  
Arguments: `scriptId` = "F01"/"S01"/"R01"/"A01", `label` = section header text,
`layer` = "Foundation L1" / "Stories L2" / "Analytics L3" / "Research L4".

### `makeRunDir(Prefix="", BaseDir="result/runs")`
Returns: `char` — Creates and returns the path `result/runs/yyyyMMdd_HHmmss[_Prefix]`.

### `resolveProjectRoot()`
Returns: `projectRoot` (string, absolute path) — 3-stage fallback to locate the project root and `cd()` to it. Call it after the bootstrap addpath in Section 0.  
Stage 1: return at once if `pwd` contains both `src/` and `data/`. Stage 2: climb with `fileparts` ×3 from `which("logInfo")`. Stage 3: dir-scan `/MATLAB Drive` for a folder holding `src/` and `data/`. Fallback: return `pwd` unchanged.
