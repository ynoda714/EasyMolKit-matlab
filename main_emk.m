%% EasyMolKit -- Main Entry Point
% Run each section with Ctrl+Enter (MATLAB Run Section).
% Always run Section 0a first to initialize paths and configuration.
%
% Usage:
%   1. Open this file in MATLAB
%   2. Edit Section 0a: toggle optional libraries on/off
%   3. Run Section 0a (Ctrl+Enter) -- path setup & config
%   4. Run Section 0b (Ctrl+Enter) -- Python setup (every Online session)
%   5. Run subsequent sections as needed

%% Section 0a: Path Setup & User Configuration  [RUN THIS FIRST]
% ---------------------------------------------------------
% Edit the "User Settings" block below to choose optional libraries
% and adjust settings.  No settings.json file is required.

emkRoot = fileparts(mfilename('fullpath'));
if ~isfolder(fullfile(emkRoot, "src", "+emk")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    emkRoot = fileparts(matlab.desktop.editor.getActiveFilename);
end
addpath(genpath(fullfile(emkRoot, "src")));
cfg = emkLoadConfig();   % loads defaults (+ settings.json if present)

% ---- User Settings: edit this block --------------------------------
%
%   Use-case groups -- set only the workflows you need to true.
%   Install order: torch is resolved before torch_geometric automatically.
%
%   qsar    : pubchempy + mordred               (~6 MB)
%   bio     : biopython                          (~50 MB)
%   ml      : torch (CPU-only) + torch_geometric (~800 MB)  -- optional ML libraries
%   nlp     : transformers + datasets            (~2 GB)    -- optional NLP libraries
%
cfg.useCase.qsar    = false;   % pubchempy + mordred
cfg.useCase.bio     = false;   % biopython
cfg.useCase.ml      = false;   % torch (CPU-only) + torch_geometric  -- optional ML libraries
cfg.useCase.nlp     = false;  % transformers + datasets              -- optional NLP libraries
%
%   Individual overrides (optional -- prefer useCase above for group installs):
% cfg.optionalLibraries.scipy = true;   % standalone scipy
%
%   Proxy (uncomment and fill in if behind a corporate/university proxy):
% cfg.python.proxy = "http://proxy.example.com:8080";
%
%   The RDKit version is pinned in config/compat.json.
%
% --------------------------------------------------------------------

logInfo("EasyMolKit initialized");
logInfo("  Platform : %s (Online=%d)", computer("arch"), emk.util.isOnline());
ucNames_ = fieldnames(cfg.useCase);
ucParts_ = cellfun(@(f) sprintf('%s=%d', f, cfg.useCase.(f)), ucNames_, "UniformOutput", false);
logInfo("  UseCases : %s", strjoin(ucParts_, "  "));
clear ucNames_ ucParts_;
logInfo("  Mode     : %s", cfg.runtime.eval_mode);

%% Section 0b: Python Environment Setup
% Install if needed; do nothing when ready. Run every Online session.
emk.setup.ensure(Config=cfg);

%% Section 0c: Optional Smoke Check
% Run this section to check basic RDKit operations.
emk.setup.smoke();

%% Section 1: Basic Molecule Operations
% ---------------------------------------------------------

mol    = emk.mol.fromSmiles("CCO");
smiles = string(py.rdkit.Chem.MolToSmiles(mol));
logInfo("Canonical SMILES: %s", smiles);

%% Section 2: Descriptor Calculation
% ---------------------------------------------------------

mw  = emk.descriptor.calculate(mol, "MolWt").MolWt;
logInfo("Molecular Weight: %.3f", mw);

%% Section 3: Fingerprint & Similarity
% ---------------------------------------------------------

mol2 = emk.mol.fromSmiles("CCCO");
fp1  = emk.fingerprint.morgan(mol);
fp2  = emk.fingerprint.morgan(mol2);
sim  = double(py.rdkit.DataStructs.TanimotoSimilarity(fp1, fp2));
logInfo("Tanimoto similarity: %.4f", sim);

