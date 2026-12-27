# Quick Start Guide — EasyMolKit

> Japanese → [ja/quickstart.ja.md](ja/quickstart.ja.md)

---

## Prerequisites

| Item | Desktop | MATLAB Online |
|---|---|---|
| MATLAB | R2026b only | R2026b only |
| OS | Windows (macOS and Linux desktops are not supported; use MATLAB Online) | — |
| Network | Required for initial setup and data downloads | Required |
| Python | Not required (auto-deployed) | Pre-installed |
| Toolbox | None for setup. Most reproductions use Statistics and Machine Learning | Same |

For R2025b or earlier, use the public tag `v1.4.4` (no longer maintained).

---

## Initial Setup

### MATLAB Desktop

> **On a PC where Windows Smart App Control (SAC) is on, RDKit does not work on Desktop as is.**
> Windows blocks the unsigned DLLs inside RDKit. SAC has no exclusion for a folder or an app.
> You can check whether it is on under Windows Security → App & browser control → Smart App Control.
>
> You have two choices.
> - **Use MATLAB Online**: your PC settings stay unchanged.
> - **Turn SAC off and use Desktop**: SAC protects the whole PC, so whether to turn it off is your decision. On a work or school PC, follow your organization's rules. After turning it off, restart MATLAB and run the setup below.
>
> Recent Windows updates let you turn SAC back on without reinstalling Windows (conditions apply; see [Microsoft's FAQ](https://support.microsoft.com/en-us/windows/security/threat-malware-protection/smart-app-control-frequently-asked-questions)). Once it is on again, RDKit is blocked again.

```matlab
% 1. Clone the repository
%    git clone https://github.com/ynoda714/EasyMolKit-matlab.git

% 2. Open the EasyMolKit folder in MATLAB

% 3. Run setup (one time only — automatically deploys Python + RDKit)
addpath(genpath("src"));
emk.setup.install();
```

> `emk.setup.install()` performs the following automatically:
> 1. Platform detection (Windows Desktop / MATLAB Online)
> 2. Download Embedded Python 3.14 (SHA-256 verified) and extract it into `python_env/`
> 3. Install pip from a pinned wheel, then the official `rdkit` (versions are pinned in `config/compat.json`)
> 4. Configure `pyenv` (OutOfProcess mode)
> 5. Verify the RDKit import
>
> If you set up this project with an older version (Python 3.10), `install()` stops and asks you to
> delete the old `python_env/` folder and rerun it.

### MATLAB Online

Click [Open in MATLAB Online](https://matlab.mathworks.com/open/github/v1?repo=ynoda714/EasyMolKit-matlab) to open a copy of this repository, then run the following in its folder.

```matlab
addpath(genpath("src"));
emk.setup.installOnline();
```

> On MATLAB Online, a SHA-256 verified pip wheel is fetched from PyPI and the official `rdkit` is
> installed with `pip install --target` into a folder in your home directory (a few seconds).
> The home folder is wiped when the session ends, so run `emk.setup.ensure()` at the start of each session.

### Configuration file (optional)

The defaults work without it. To change settings such as a proxy, copy the example and edit the copy.

```powershell
copy config\settings.example.json config\settings.json
```

---

## Basic Usage

### Step 1. Experience it with section execution

```matlab
addpath(genpath("src"));
main_emk
```

> ⚠️ Use **Run Section (Ctrl+Enter)**, not "Run" (F5).
> Pressing F5 evaluates all sections at once.

### Step 2. Use the API directly

After the setup, run the following in the repository folder with `src` on the path.

```matlab
mol  = emk.mol.fromSmiles("CCO");
mw   = emk.descriptor.calculate(mol, "MolWt").MolWt;
logP = emk.descriptor.calculate(mol, "LogP").LogP;

mol2  = emk.mol.fromSmiles("CCCO");
fp    = emk.fingerprint.morgan(mol);
fp2   = emk.fingerprint.morgan(mol2);
score = double(py.rdkit.DataStructs.TanimotoSimilarity(fp, fp2));

sdfFile = fullfile(tempdir, "two_alcohols.sdf");
emk.io.writeSdf({mol, mol2}, sdfFile);
mols = emk.io.readSdf(sdfFile);
```

---

## Run a Reproduction

The first script needs only the setup above and the Statistics and Machine Learning Toolbox. The second one needs the `repro` group of Python libraries (about 1.9 GB).

```matlab
run("repro/rp00_esol/rp00_esol_pilot.m")

emk.setup.installExtra("repro")
run("repro/rp02_bbbp/rp02_bbbp.m")
```

Outputs are written to a time-stamped folder under `result/runs/`. See [repro.md](repro.md) for the list of reproductions.

---

## Corporate / Restricted Network Environments

On a corporate PC, local Python deployment may be blocked by IT policy.

| Issue | Symptom | Solution |
|---|---|---|
| Proxy server | `pip install` times out / SSL error | Set `cfg.python.proxy = "http://proxy.example.com:8080"` in Section 0a of `main_emk.m` |
| Windows Smart App Control (SAC) | Unsigned DLLs in RDKit are blocked and the installation check fails | See the note under "MATLAB Desktop" above |
| IT policy (executable downloads blocked) | Setup fails at the download step | Use **MATLAB Online** |
| Quarantine by antivirus software | Python binaries disappear after extraction | Whitelist `python_env/`, or use MATLAB Online |

---

## FAQ

**Q: `emk.setup.install()` fails**
A: Check your network connection. In a proxy environment, set `python.proxy` in `config/settings.json`. A very long folder path (over 260 characters) can also cause failures.

**Q: Path is not recognized**
A: Run `addpath(genpath("src"))`. This is automatically executed in Section 0a of `main_emk.m`.

**Q: Error from `pyenv`**
A: If another Python is already configured in `pyenv`, restart MATLAB and run `emk.setup.initPython()`.
The `pyenv` Version can only be set once per MATLAB session.

**Q: RDKit is not available on MATLAB Online**
A: Run `emk.setup.ensure()` (or `emk.setup.installOnline()`). It installs the official `rdkit` with `pip install --target` and adds the folder to Python's search path.

---

## Track 2: External CPython Environment

Open Babel, MDAnalysis, and PyMOL cannot be bundled with Embedded Python due to GPL / LGPL licensing
or technical constraints. Install them in a **separate CPython 3.10+ environment** and connect
via `emk.setup.useExternal()`.

> ⚠️ **Important constraint**: `emk.setup.useExternal()` must be called **before Python is loaded**
> in the MATLAB session. Once loaded, it cannot be changed within the same session (MATLAB `pyenv`
> limitation). Call it immediately after `addpath` at the top of your script.

### Step 1: Set up an external Python environment

We recommend separate environments for each library.

**MDAnalysis (MD trajectory analysis)**
```powershell
python -m venv C:\envs\mdenv
C:\envs\mdenv\Scripts\pip install MDAnalysis
```

**Open Babel (chemical file format conversion & 3D coordinate generation)**
```
1. Download the Windows installer (with Python bindings) from
   https://github.com/openbabel/openbabel/releases
2. Install into a CPython 3.10+ environment (python_env/ cannot be used)
3. Follow Step 2 below to connect
```

**PyMOL OSS (3D visualization)**
```powershell
python -m venv C:\envs\pymolenv
C:\envs\pymolenv\Scripts\pip install pymol-open-source
```

### Step 2: Connect at the start of a MATLAB session

```matlab
addpath(genpath("src"));

% Call useExternal() before Python is loaded
emk.setup.useExternal("C:\envs\mdenv\python.exe")

% Use emk.* functions normally from here
mol = emk.mol.fromSmiles("CCO");
```

> To persist the setting across sessions, add it to `config/settings.json`:
> ```json
> { "python": { "external_path": "C:\\envs\\mdenv\\python.exe" } }
> ```

### Step 3: Verify the connection

```matlab
T = emk.setup.validate()
emk.setup.recipe("mdanalysis")   % detailed instructions per library
```

### Available Track 2 libraries

| Library | Purpose | License |
|---|---|---|
| **openbabel** | Chemical file conversion (110+ formats) & 3D coordinate generation | GPLv2 |
| **mdanalysis** | MD trajectory analysis (GROMACS / AMBER / NAMD, etc.) | LGPLv3+ |
| **pymol** | 3D molecular visualization (PyMOL Open-Source) | Python-2.0/BSD |

> ⚠️ Open Babel (GPLv2) and MDAnalysis (LGPLv3+) are copyleft libraries. Scripts that use them may be subject
> to their license conditions. See [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) before commercial use.
