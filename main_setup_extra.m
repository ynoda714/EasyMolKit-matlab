%% EasyMolKit -- Advanced Setup (Track 2 and install recipes)
% Most users do NOT need this file.  For everyday setup use main_emk.m:
%   set the cfg.useCase.* flags you need to true in Section 0a, then run
%   Section 0b (works on Desktop and MATLAB Online).
%
% This file is for advanced use only:
%   Section R : show the install recipe of ONE library (commands, license, notes)
%   Section T : Track 2 libraries in a separate venv (Desktop only, GPL / special builds)
%   Section U : connect to an external CPython environment
%
% Track 2 libraries (separate venv, Desktop only):
%   mdanalysis      GPL-2.0
%   pymol           PSF (open-source build)
%
% Run each section with Ctrl+Enter (MATLAB Run Section).
% Always run Section 0 first.

%% Section 0: Path Init  [RUN THIS FIRST]
% ---------------------------------------------------------
emkRoot = fileparts(mfilename('fullpath'));
if ~isfolder(fullfile(emkRoot, "src", "+emk")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    emkRoot = fileparts(matlab.desktop.editor.getActiveFilename);
end
addpath(genpath(fullfile(emkRoot, "src")));

%% Section R: Show Install Recipe (reference only, no install)
% ---------------------------------------------------------
% Displays install commands, license notes, and usage hints for ONE library.
% Set recipeName, then run this section.  Available names:
%   pubchempy, mordred, biopython, torch, torch_geometric, transformers,
%   datasets, openbabel, mdanalysis, pymol

recipeName = "openbabel";
emk.setup.recipe(recipeName)

%% Section T: Track 2 -- separate venv (Desktop only)
% ---------------------------------------------------------
% Creates python_env_t2/<name>/ and updates settings.json.
% Uncomment the library you want, then run this section.
% emk.setup.installTrack2("mdanalysis")   % GPL-2.0
% emk.setup.installTrack2("pymol")        % PSF (open-source build)

%% Section U: Connect to an external CPython environment
% ---------------------------------------------------------
% Must be called BEFORE Python is loaded in this MATLAB session.
% emk.setup.useExternal("C:\path\to\venv\Scripts\python.exe")
