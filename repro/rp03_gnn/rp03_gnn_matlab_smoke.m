% rp03_gnn_matlab_smoke.m  Quick smoke test for RP03 MATLAB GCN optimizations.
%
% Verifies Idea 1+2 (3D padded tensors + pagemtimes, dlfeval x1/epoch)
% + Idea 4 (val eval_freq) are functioning correctly, before the full 5-fold run.
%
%   Smoke config: 50 molecules, 1 fold, 5 epochs, hidden=128, eval_freq=1
%   Expected runtime: < 30 sec on CPU (batch mode; much faster than per-molecule loop)
%
% If this passes, run rp03_gnn_matlab.m for the full 5-fold CV.
%
% Run: Ctrl+Enter each section, or press Run to execute all at once.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp03_gnn_matlab_smoke.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));
addpath(thisDir);

logSection("RP03-SMOKE", "Setup", "MATLAB GCN optimization smoke test");
emk.setup.initPython();
molWarmup = emk.mol.fromSmiles("C");
clear molWarmup;

coreScript = fullfile(thisDir, "rp03_gnn_core.py");
runDir    = makeRunDir("Prefix", "rp03_gnn_matlab_smoke");
runDirStr = char(runDir);
if startsWith(runDirStr, '/') || (numel(runDirStr) >= 2 && runDirStr(2) == ':')
    absRunDir = runDirStr;
else
    absRunDir = char(fullfile(pwd(), runDir));
end
csvPath = fullfile(pwd(), "data", "benchmark", "bbbp.csv");
logInfo("Run dir: %s", absRunDir);
logInfo("useGPU = %d", canUseGPU());

%% Section 1: Load featurized molecules (use cached JSON if available)
logSection("RP03-SMOKE", "Featurization", "MATLAB GCN optimization smoke test");

% Search for a featurized.json from a prior rp03_gnn_matlab run
existingRuns = dir(fullfile("result", "runs", "*rp03_gnn_matlab_*"));
cachedJson   = "";
if ~isempty(existingRuns)
    [~, sortIdx] = sort([existingRuns.datenum], "descend");
    for k = 1:numel(sortIdx)
        candidate = fullfile("result", "runs", existingRuns(sortIdx(k)).name, "featurized.json");
        if isfile(candidate)
            cachedJson = string(candidate);
            break;
        end
    end
end

tmpJson = fullfile(absRunDir, "featurized.json");
if strlength(cachedJson) > 0
    logInfo("Reusing featurized.json from %s", cachedJson);
    copyfile(cachedJson, tmpJson);
else
    logInfo("No cached featurized.json found. Running featurize_bbbp() ...");
    pyrun(["exec(open(core_script).read()); " ...
           "import json, pathlib; " ...
           "pathlib.Path(tmp).write_text(json.dumps(featurize_bbbp(csv_path)), 'utf-8')"], ...
          core_script=coreScript, tmp=tmpJson, csv_path=csvPath);
    logInfo("featurized.json written to %s", tmpJson);
end

data      = jsondecode(fileread(tmpJson));
molecules = data.molecules;
logInfo("Total molecules in dataset: %d", numel(molecules));

%% Section 2: Build smoke-test fold and run
logSection("RP03-SMOKE", "Smoke Run", "MATLAB GCN optimization smoke test");

SMOKE_N    = 50;    % number of molecules to use
SMOKE_EP   = 5;     % max epochs (enough to exercise all code paths)
SMOKE_PAT  = 100;   % patience >> SMOKE_EP so early stop never fires
SMOKE_FREQ = 1;     % eval every epoch (exercises Idea 4 at every step)

if numel(molecules) < SMOKE_N
    error("emk:repro:rp03:smoke:tooFewMol", ...
        "Dataset has only %d molecules (need >= %d).", numel(molecules), SMOKE_N);
end

mols_smoke = molecules(1:SMOKE_N);

% Single fold: first 80% train, last 20% test (0-based indices)
n_tr = floor(SMOKE_N * 0.8);
foldIdx_smoke = struct(...
    "fold1_train", int32((0 : n_tr - 1)'), ...
    "fold1_test",  int32((n_tr : SMOKE_N - 1)'));

logInfo("Smoke config: %d mol | 1 fold | %d epochs | eval_freq=%d | patience=%d", ...
    SMOKE_N, SMOKE_EP, SMOKE_FREQ, SMOKE_PAT);
logInfo("Train=%d  Test=%d", n_tr, SMOKE_N - n_tr);

t_smoke = tic;
res = rp03_gnn_matlab_core(mols_smoke, foldIdx_smoke, ...
    "Hidden",      128, ...
    "LR",          1e-3, ...
    "NEpochs",     SMOKE_EP, ...
    "Patience",    SMOKE_PAT, ...
    "Seed",        42, ...
    "UseGPU",      canUseGPU(), ...
    "WeightDecay", 1e-5, ...
    "EvalFreq",    SMOKE_FREQ);
elapsed_smoke = toc(t_smoke);

%% Section 3: Results and pass/fail verdict
logSection("RP03-SMOKE", "Results", "MATLAB GCN optimization smoke test");

logInfo("=== Smoke Test Results ===");
logInfo("  AUC      = %.4f  (50 mol / 5 ep; absolute value not meaningful)", res.auc_cv);
logInfo("  Elapsed  = %.2f sec", elapsed_smoke);
logInfo("");

ok_auc     = ~isnan(res.auc_cv) && res.auc_cv >= 0 && res.auc_cv <= 1;
ok_preds   = ~isempty(res.all_preds{1}) && size(res.all_preds{1}, 2) == 4;
ok_precomp = isfield(res, "n_precomputed") && res.n_precomputed == SMOKE_N;  % Idea 1+2 check

logInfo("  [%s] AUC in [0,1]          (basic forward pass OK)", tf2str(ok_auc));
logInfo("  [%s] fold_predictions 4-col (output format OK)", tf2str(ok_preds));
logInfo("  [%s] 3D tensors precomputed  (Idea 1+2: n_precomputed=%d)", tf2str(ok_precomp), res.n_precomputed);

all_pass = ok_auc && ok_preds && ok_precomp;

if all_pass
    logInfo("");
    logInfo(">> SMOKE PASS (%.2f sec).", elapsed_smoke);
    logInfo(">> Ready for full run: open rp03_gnn_matlab.m and run Section 3.");
else
    logWarn(">> SMOKE FAIL: one or more checks did not pass. Review logs above.");
end

function s = tf2str(v)
if v; s = "PASS"; else; s = "FAIL"; end
end
