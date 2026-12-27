# Function Catalog — EasyMolKit

> Compact reference for the 74 public `emk.*` functions (plus 9 helpers in `src/config` and `src/util`).
> Full signatures and error IDs → [function_reference.md](function_reference.md)
> Japanese version → [function_catalog.ja.md](ja/function_catalog.ja.md)

---

## emk.setup (30 functions)

| Function | Summary |
|---|---|
| `install(Config=struct(), PythonVersion="", Offline="")` | Deploy Embedded Python 3.14 + RDKit to `python_env/` (Desktop only) |
| `bundleItems(compat)` | Build the pinned bundle inventory |
| `formatRequirements(items)` | Format hash-pinned requirements |
| `checkBundle(folder, items)` | Verify bundle files |
| `downloadFile(url, path, Proxy="")` | Download a file |
| `makeOfflineBundle(folder, ...)` | Create an offline bundle |
| `buildDesktopCommands(plan, PythonExe, ...)` | Build Desktop pip commands |
| `enableImportSiteText(raw)` | Enable `import site` in a `_pth` text |
| `readDesktopState(embeddedDir)` | Read the state of an existing `python_env/` |
| `decideDesktopAction(state, plan)` | Select the Desktop install action |
| `formatSacGuidance()` | Format the Smart App Control hint |
| `decideEnsureAction(isOnline, state, Force=false)` | Select setup action |
| `ensure(Config=struct(), Force=false)` | Prepare RDKit for this session |
| `smoke(Quiet=false)` | Check basic RDKit operations |
| `formatReadyMessage(info)` | Format setup completion messages |
| `formatSmokeSummary(checks)` | Format smoke check results |
| `decideInstallPlan(matlabRelease, pythonVersion, platform, hasPip, writableDirs, ...)` | Decide an RDKit installation plan |
| `buildOnlineCommands(plan, ...)` | Build Online installation commands |
| `verifySha256(file, expected)` | Verify a file SHA-256 digest |
| `installOnline(Config=struct(), PreferPersistent=false)` | Install RDKit and optional libraries into an Online target directory |
| `initPython()` | Detect platform and configure `pyenv` (idempotent) |
| `verify(Quiet=false)` | Returns environment status; `Quiet=true` suppresses INFO logs, but retains warnings |
| `installExtra(name)` | pip-install a Track 1 add-on (or the `"repro"` group) into Embedded Python; on Online, via `installOnline` |
| `useExternal(pythonPath)` | Switch `pyenv` to an external CPython (Track 2; must be called before Python loads) |
| `validate(Libraries=string.empty)` | Returns install-status table for all or specified libraries; never throws |
| `recipe(name)` | Print installation recipe and license info to Command Window |
| `installTrack2(name, BasePython="")` | Create venv for a Track 2 library and write `settings.json` |
| `snapshot()` | Return RF02 environment snapshot struct (matlab/python/rdkit/toolboxes/timestamp) |
| `lockfile(snap, filePath)` | Save snapshot struct to a pretty-printed RF02 lock JSON file |
| `lockfile(filePath)` | Load an RF02 lock JSON file and return the struct |
| `verifyLock(lockRef)` | Compare current environment to a saved lock → `.pass` `.details` `.warnings` |

---

## emk.mol (4 functions)

| Function | Summary |
|---|---|
| `fromSmiles(smiles)` | Parse SMILES string → `py.rdkit.Chem.Mol` |
| `isValid(smiles)` | Returns `logical`; never throws (except `rdkitError`) |
| `hasSubstruct(mol, query)` | SMARTS/Mol substructure match; cell input → `logical(1,N)` |
| `toTable(mols, Properties=…)` | Cell of Mols → table (SMILES + selected descriptors) |

---

## emk.scaffold (2 functions)

| Function | Summary |
|---|---|
| `brics(mol)` | BRICS fragment decomposition → `string(1,N)` SMILES array (non-deterministic order) |
| `rgroup(mols, coreSmiles)` | R-group decomposition → `[table, unmatchedIdx]` (Core, R1, R2… columns) |

---

## emk.dataset (8 functions)

| Function | Summary |
|---|---|
| `esol(CacheDir="", ForceDownload=false)` | ESOL aqueous solubility dataset → table (~1128 compounds, `logS` column) |
| `freesolv(CacheDir="", ForceDownload=false)` | FreeSolv solvation free energy → table (~643 compounds) |
| `lipophilicity(CacheDir="", ForceDownload=false)` | Lipophilicity (LogD at pH 7.4) dataset → table (~4200 compounds, `LogD` column) |
| `bbbp(CacheDir="", ForceDownload=false)` | BBBP blood-brain barrier permeability → table (~2050 compounds, `BBB` logical) |
| `bace(CacheDir="", ForceDownload=false)` | BACE β-secretase inhibitor classification → table (1513 compounds, `Class` logical, `Model` scaffold split tag) |
| `tox21(CacheDir="", ForceDownload=false)` | Tox21 toxicity → table (~7831 compounds, 12 double endpoint columns) |
| `clintox(CacheDir="", ForceDownload=false)` | ClinTox two-task toxicity → table (~1484 compounds, `FDA_APPROVED` / `CT_TOX` logical columns) |
| `chemblOralDrugs(CacheDir="", ForceDownload=false)` | ChEMBL approved oral drugs → table (~2000-4000 compounds, `SMILES`/`ChemblID`/`PrefName` columns); ChEMBL REST API |

---

## emk.descriptor (5 functions)

| Function | Summary |
|---|---|
| `calculate(mol, descriptorNames=<all10>)` | Compute up to 11 standard descriptors → struct |
| `batchCalculate(mols, descriptorNames=<all10>)` | Multiple Mols → table (NaN for invalid rows) |
| `mordred(mol, descriptorNames=[])` | All Mordred 2D descriptors (1613 in the tested version) → struct; requires `installExtra("mordred")` |
| `mordredBatch(mols, descriptorNames=[])` | Batch Mordred computation → table; requires `installExtra("mordred")` |
| `mordredNames()` | Returns sorted `string(1×N)` list of the available Mordred descriptor names (1613 in the tested version) |

**Standard descriptors** (`all10`): `MolWt`, `ExactMolWt`, `LogP`, `TPSA`, `NumHAcceptors`, `NumHDonors`,
`NumRotatableBonds`, `RingCount`, `FractionCSP3`, `HeavyAtomCount`. `MolFormula` available on explicit request.

---

## emk.fingerprint (2 functions)

| Function | Summary |
|---|---|
| `morgan(mol, Radius=2, NBits=2048)` | Morgan (ECFP4) fingerprint → `py.rdkit.DataStructs.ExplicitBitVect` |
| `toArray(fp)` | Convert fingerprint → `logical(1,N)` MATLAB array |

---

## emk.similarity (2 functions)

| Function | Summary |
|---|---|
| `rankBy(queryFp, dbFps, N=Inf, Metric="tanimoto")` | Rank database FPs by similarity; returns `.Indices`, `.Scores`, `.Metric` |
| `matrix(fps, Metric="tanimoto")` | N×N symmetric pairwise similarity matrix |

---

## emk.filter (4 functions)

| Function | Summary |
|---|---|
| `lipinski(tbl, MaxViolations=0)` | Add `Violations_Ro5` (double) and `Pass_Ro5` (logical) columns to an input table |
| `veber(tbl)` | Add `Violations_Veber` (double, 0-2) and `Pass_Veber` (logical) — pure MATLAB |
| `pains(tbl)` | Add `NumPainsAlerts`, `PainsAlerts`, `HasPains` (logical) — RDKit FilterCatalog |
| `reos(tbl)` | Add `Violations_REOS` (double, 0-6) and `Pass_REOS` (logical) — pure MATLAB |

Lipinski requires: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`  
Veber requires: `NumRotatableBonds`, `TPSA`  
PAINS requires: `SMILES`  
REOS requires: `MolWt`, `LogP`, `NumHDonors`, `NumHAcceptors`, `NumRotatableBonds`, `HeavyAtomCount`

---

## emk.cluster (1 function)

| Function | Summary |
|---|---|
| `butina(fps, Threshold=0.2, Metric="tanimoto")` | Butina sphere-exclusion clustering → `cell(1,C)` (each element = 1-based index `double(1,K)`) |

---

## emk.diversity (1 function)

| Function | Summary |
|---|---|
| `pick(fps, N, Metric="tanimoto", Seed=-1)` | MaxMin diversity selection → `double(1,N)` 1-based indices |

---

## emk.conformer (2 functions)

| Function | Summary |
|---|---|
| `embed(mol, Method="ETKDGv3", RandomSeed=-1)` | ETKDG 3D conformer generation → Mol with conformer |
| `optimize(mol, ForceField="MMFF94", MaxIter=2000)` | Force-field minimization (MMFF94/UFF) → Mol with optimized 3D coords |

---

## emk.shape (1 function)

| Function | Summary |
|---|---|
| `compare(mol1, mol2, Method="protrude")` | 3D shape similarity score ∈ [0,1] (protrude/tanimoto; requires 3D conformers) |

---

## emk.io (3 functions)

| Function | Summary |
|---|---|
| `readSdf(filePath)` | SDF file → `1×N cell` of Mol objects (failed molecules skipped with warning) |
| `writeSdf(mols, filePath)` | Write Mol cell array to SDF file |
| `readSmilesList(filePath)` | One-SMILES-per-line file → `1×N cell` of Mol objects |

---

## emk.viz (1 function)

| Function | Summary |
|---|---|
| `draw2d(mol, Title="", Width=300, Height=300)` | Render 2D structure to a MATLAB figure window |

---

## emk.db (5 functions)

| Function | Summary |
|---|---|
| `searchPubchem(query, Type="name")` | PubChem search → 5-column table; no Python required |
| `pubchemFetch(identifier, NameSpace="name", MaxSynonyms=10)` | Extended PubChem fetch via PubChemPy → struct |
| `searchChembl(query, Type="name")` | ChEMBL search → 8-column table; no Python required |
| `searchChemblTarget(query, TargetType="SINGLE PROTEIN", MaxRows=10)` | ChEMBL target search → 4-column table |
| `getChemblActivity(targetId, ActivityType="IC50", MaxRows=50, MinActivity_nM=Inf)` | ChEMBL bioactivity data → 5-column table |

`pubchemFetch` requires `installExtra("pubchempy")`.

---

## emk.repro (1 function)

| Function | Summary |
|---|---|
| `verify(metrics, criteria)` | RF03 numerical verification — compare metrics to acceptance criteria → `.pass` `.details` `.report` |

---

## emk.util (2 functions)

| Function | Summary |
|---|---|
| `isOnline()` | Returns `logical` — `true` when running on MATLAB Online |
| `benchmarkBatch(smilesList, descriptorNames=<all10>)` | Throughput benchmark → struct with timing fields |

---

## src/config (1 function)

| Function | Summary |
|---|---|
| `emkLoadConfig()` | Load settings (env vars > `settings.json` > defaults) → struct |

---

## src/util (8 functions)

| Function | Summary |
|---|---|
| `logInfo(msg, ...)` | `[HH:MM:SS][INFO]  message` to console |
| `logWarn(msg, ...)` | `[HH:MM:SS][WARN]  message` to console |
| `logError(msg, ...)` | `[HH:MM:SS][ERROR]  message` to console |
| `logDebug(msg, ...)` | Output only when `EMK_LOG_VERBOSE=1` |
| `logProgress(i, n, label)` | Progress bar for loop iterations |
| `logSection(scriptId, label, layer)` | Section banner for tutorial scripts |
| `makeRunDir(Prefix="", BaseDir="result/runs")` | Create timestamped run directory; never use `mkdir` directly |
| `resolveProjectRoot()` | 3-stage fallback to locate and `cd` to project root |

Setup validation covers eight standard libraries; optional packages include standalone scipy and gemmi.

---

## Internal functions (not public API)

Not part of the public API; no compatibility guarantee. You do not need to call them directly.

| Function | Summary |
|---|---|
| `emk.util.rdkitModule()` | Returns a struct of RDKit submodule references, imported once per session and cached |
| `emk.setup.expandUseCases(cfg)` | Expands `cfg.useCase.*` group flags into `cfg.optionalLibraries.*` (called automatically by `install` / `installOnline`) |
