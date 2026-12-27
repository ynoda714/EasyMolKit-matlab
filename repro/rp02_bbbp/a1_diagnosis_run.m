% a1_diagnosis_run.m  A1 audit: AUC gap diagnosis (RP02 vs RP05)
%
% Diagnoses the +0.027 AUC gap between:
%   RP02: MATLAB fitclinear (Lambda=1/n), cvpartition(seed=42)     -> AUC=0.8826
%   RP05: sklearn LR (C=1.0, lbfgs),     StratifiedKFold(seed=42) -> AUC=0.9096
%
% Decomposes the gap into:
%   solver contribution    = AUC(E4) - AUC(RP02)   same folds, sklearn vs fitclinear
%   fold split contribution = AUC(E1) - AUC(E4)    same solver, sklearn KFold vs MATLAB cvpartition
%
% Output: result/runs/a1_auc_gap_<ts>/a1_diagnosis.json
%
% Run: Ctrl+Enter in MATLAB with project root as CWD.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "a1_diagnosis_run.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

logSection("A1", "Section 0: Setup", "AUC Gap Diagnosis");
emk.setup.initPython();
molWarmup = emk.mol.fromSmiles("C");
clear molWarmup;

%% Section 1: Load BBBP and compute ECFP4 (identical to RP02 Section 2)
logSection("A1", "Section 1: Load BBBP + ECFP4", "AUC Gap Diagnosis");

tbl    = emk.dataset.bbbp();
nTotal = height(tbl);
nBits  = 2048;
radius = 2;

mols      = cell(1, nTotal);
validMask = false(1, nTotal);
for i = 1:nTotal
    try
        mols{i}      = emk.mol.fromSmiles(tbl.SMILES(i));
        validMask(i) = true;
    catch
        logWarn("SMILES parse failed [%d]: %s", i, tbl.SMILES(i));
    end
end
validMols = mols(validMask);
y      = double(tbl.BBB(validMask));
nValid = sum(validMask);
logInfo("BBBP: %d valid / %d total  (BBB+=%.0f, BBB-=%.0f)", ...
    nValid, nTotal, sum(y == 1), sum(y == 0));

X = batchMorganFP_(validMols, radius, nBits);
logInfo("Fingerprint matrix: %d x %d", size(X, 1), size(X, 2));

%% Section 2: RP02 reference CV (MATLAB fitclinear + cvpartition -- identical to RP02)
logSection("A1", "Section 2: RP02 MATLAB reference CV", "AUC Gap Diagnosis");

rng(42, "twister");
cv = cvpartition(y, "KFold", 5);

aucs_matlab = zeros(cv.NumTestSets, 1);
for fold = 1:cv.NumTestSets
    trainIdx = training(cv, fold);
    testIdx  = test(cv, fold);
    mdl = fitclinear(X(trainIdx,:), y(trainIdx), ...
        "Learner", "logistic", "Regularization", "ridge");
    pIdx = find(mdl.ClassNames == 1, 1);
    [~, sc] = predict(mdl, X(testIdx,:));
    [~,~,~, aucs_matlab(fold)] = perfcurve(y(testIdx), sc(:, pIdx), 1);
    logInfo("  fold %d: AUC=%.4f  (train=%d, test=%d)", ...
        fold, aucs_matlab(fold), sum(trainIdx), sum(testIdx));
end
auc_matlab = mean(aucs_matlab);
logInfo("MATLAB fitclinear CV: AUC=%.4f +/- %.4f  [RP02 reference: 0.8826]", ...
    auc_matlab, std(aucs_matlab));

%% Section 3: Export MATLAB fold indices for Python (0-indexed)
logSection("A1", "Section 3: Export MATLAB fold indices", "AUC Gap Diagnosis");

runDir = makeRunDir("Prefix", "a1_auc_gap");

foldData = struct();
for fold = 1:cv.NumTestSets
    foldData.(sprintf("fold%d_train", fold)) = find(training(cv, fold)) - 1;
    foldData.(sprintf("fold%d_test",  fold)) = find(test(cv, fold))     - 1;
end
foldJsonPath = fullfile(runDir, "matlab_folds.json");
fid = fopen(foldJsonPath, "w");
fprintf(fid, "%s\n", jsonencode(foldData, "PrettyPrint", true));
fclose(fid);
logInfo("Fold indices saved: %s", foldJsonPath);

%% Section 4: Python sklearn diagnosis (E1-E4)
logSection("A1", "Section 4: Python sklearn experiments", "AUC Gap Diagnosis");

diagScript = fullfile(thisDir, "a1_diagnosis.py");
csvPath    = fullfile(pwd(), "data", "benchmark", "bbbp.csv");
foldPath   = fullfile(pwd(), foldJsonPath);

logInfo("Running Python diagnosis (E1-E4) ...");
resultJson = pyrun([ ...
    "exec(open(script_path).read()); " ...
    "result_json = run_a1_diagnosis(csv_path, matlab_fold_path)"], ...
    "result_json", ...
    script_path=diagScript, ...
    csv_path=csvPath, ...
    matlab_fold_path=foldPath);

diag = jsondecode(char(string(resultJson)));
logInfo("Python: n_valid=%d  BBB+=%.0f  BBB-=%.0f", ...
    diag.n_valid, diag.n_bbb_pos, diag.n_bbb_neg);

%% Section 5: Gap decomposition report
logSection("A1", "Section 5: Gap Decomposition Report", "AUC Gap Diagnosis");

e1_mean  = diag.E1_rp05_repro.mean;
e2       = diag.E2_fold_variance;
e3       = diag.E3_C_grid;
e4_avail = isfield(diag.E4_matlab_folds, "mean") && ~isempty(diag.E4_matlab_folds.mean);
if e4_avail
    e4_mean = diag.E4_matlab_folds.mean;
end

logInfo("");
logInfo("===== A1 AUC GAP DECOMPOSITION REPORT =====");
logInfo("");
logInfo("  RP02  MATLAB fitclinear + cvpartition(42) :  AUC = %.4f  [reported: 0.8826]", auc_matlab);
logInfo("  E1    sklearn LR C=1.0 + KFold(42)        :  AUC = %.4f  [RP05 target: 0.9096]", e1_mean);
logInfo("  Gap total (E1 - RP02)                      :  %+.4f", e1_mean - auc_matlab);
logInfo("");

if e4_avail
    logInfo("  E4    sklearn LR C=1.0 + MATLAB folds     :  AUC = %.4f", e4_mean);
    solver_gap = e4_mean - auc_matlab;
    fold_gap   = e1_mean - e4_mean;
    logInfo("  --> Solver contribution   (E4 - RP02) = %+.4f", solver_gap);
    logInfo("  --> Fold split contribution (E1 - E4) = %+.4f", fold_gap);
    if abs(fold_gap) >= abs(solver_gap)
        logInfo("  >> PRIMARY CAUSE: fold split difference  (|%.4f| >= |%.4f|)", ...
            abs(fold_gap), abs(solver_gap));
    else
        logInfo("  >> PRIMARY CAUSE: solver difference       (|%.4f| > |%.4f|)", ...
            abs(solver_gap), abs(fold_gap));
    end
else
    logWarn("  E4 not available (fold path not found)");
end

logInfo("");
logInfo("  E2 fold variance (sklearn seeds 0-9):  %.4f +/- %.4f  [%.4f, %.4f]", ...
    e2.mean, e2.std, e2.min, e2.max);
logInfo("  (total gap %.4f within/outside natural seed variance %.4f)", ...
    abs(e1_mean - auc_matlab), e2.max - e2.min);

logInfo("");
logInfo("  E3 C grid (sklearn StratifiedKFold seed=42):");
for k = 1:numel(e3.results)
    g = e3.results(k);
    marker = "";
    if g.C == 1.0; marker = " <-- RP02/RP05 default"; end
    logInfo("     C=%-6.3g  AUC=%.4f +/- %.4f%s", g.C, g.mean, g.std, marker);
end
logInfo("  --> Best C=%.4g  AUC=%.4f", e3.best_C, e3.best_auc);
logInfo("  (optimal C differs from default 1.0: %s)", ...
    string(e3.best_C ~= 1.0));

logInfo("");
logInfo("  Conclusion:");
logInfo("  - If fold gap >> solver gap:  fix by A2 (unified fold indices).");
logInfo("  - If solver gap significant:  A2 resolves comparison; fitclinear behavior documented.");
logInfo("  - If E3 best_C >> 1.0:        C=1.0 may be under-regularized; explore in RP02 revision.");
logInfo("=============================================");

%% Section 6: Save results
diagSummary = struct( ...
    "auc_rp02_matlab",        auc_matlab, ...
    "auc_rp02_folds",         aucs_matlab', ...
    "auc_e1_sklearn_kfold42", e1_mean, ...
    "gap_total",              e1_mean - auc_matlab, ...
    "python_results",         diag);

if e4_avail
    diagSummary.auc_e4_matlab_folds = e4_mean;
    diagSummary.gap_solver          = e4_mean - auc_matlab;
    diagSummary.gap_fold_split      = e1_mean - e4_mean;
    if abs(e1_mean - e4_mean) >= abs(e4_mean - auc_matlab)
        diagSummary.primary_cause = "fold_split";
    else
        diagSummary.primary_cause = "solver";
    end
end

fid = fopen(fullfile(runDir, "a1_diagnosis.json"), "w");
fprintf(fid, "%s\n", jsonencode(diagSummary, "PrettyPrint", true));
fclose(fid);
logInfo("Results saved: %s", fullfile(runDir, "a1_diagnosis.json"));
logInfo("A1 complete.  run_dir=%s", runDir);

% ===========================================================================
function X = batchMorganFP_(mols, radius, nBits)
    n = numel(mols);
    pyMolList = py.list();
    for i = 1:n
        pyMolList.append(mols{i});
    end
    pyAllBits = pyrun([ ...
        "from rdkit.Chem import rdFingerprintGenerator as _rfg;" ...
        "gen = _rfg.GetMorganGenerator(radius=int(fp_r), fpSize=int(fp_nb));" ...
        "fps = ''.join(gen.GetFingerprint(m).ToBitString() for m in mols)"], ...
        "fps", mols=pyMolList, fp_r=int32(radius), fp_nb=int32(nBits));
    allBits = char(string(pyAllBits)) == '1';
    X = double(reshape(allBits, nBits, n)');
end
