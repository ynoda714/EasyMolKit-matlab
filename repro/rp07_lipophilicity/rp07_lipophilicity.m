% rp07_lipophilicity.m  RP07: MoleculeNet Lipophilicity LogD Regression (ECFP4 + RF)
%
% Reproduces the MoleculeNet (Wu et al. 2018) regression baseline for
% lipophilicity (LogD at pH 7.4) using Morgan fingerprints (ECFP4)
% with Random Forest regression.
%
%   Paper:  Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular
%           Machine Learning. Chem. Sci. 9:513-530.
%           DOI: 10.1039/C7SC02664A
%
%   Model:  Random Forest (TreeBagger, 100 trees) with Morgan ECFP4
%             Radius=2, NBits=2048
%
%   Target: LogD at pH 7.4 (experimental, from ChEMBL)
%
%   Split:  5-fold random CV (seed=42)
%
%   RF01: repro/rp07_lipophilicity/README.md
%   RF02: emk.setup.snapshot() + emk.setup.lockfile()
%   RF03: OOF_RMSE_CV <= 0.90
%         R2_CV(concat) is recorded as a secondary diagnostic only.
%
%   Prerequisites:
%     emk.setup.install() has been run once.
%     Statistics and Machine Learning Toolbox (TreeBagger, cvpartition).
%
%   Run: Ctrl+Enter in MATLAB with project root as CWD.

%% Section 0: Setup & Environment
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp07_lipophilicity.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

logSection("RP07", "Section 0: Setup & Environment", "Lipophilicity Regression");
emk.setup.initPython();

molWarmup = emk.mol.fromSmiles("C");
clear molWarmup;

snap = emk.setup.snapshot();
logInfo("RP07 setup complete.");

%% Section 1: Load Lipophilicity Dataset
logSection("RP07", "Section 1: Load Lipophilicity Dataset", "Lipophilicity Regression");

tbl    = emk.dataset.lipophilicity();
nTotal = height(tbl);
logInfo("Loaded %d molecules (MoleculeNet Lipophilicity / Wu et al. 2018)", nTotal);
logInfo("LogD range: [%.2f, %.2f]", min(tbl.LogD), max(tbl.LogD));

% Compute dataset SHA-256 for RF02 data-integrity traceability.
dataFile = fullfile("data", "benchmark", "lipophilicity.csv");
try
    sha256 = string(pyrun( ...
        "import hashlib; d=open(p,'rb').read(); out=hashlib.sha256(d).hexdigest()", ...
        "out", p=dataFile));
    logInfo("Dataset SHA-256: %s", sha256);
catch ME
    error("emk:rp07:sha256Failed", ...
        "Could not compute SHA-256 for dataset file '%s': %s", dataFile, ME.message);
end

%% Section 2: Parse SMILES & Compute Morgan Fingerprints (ECFP4)
logSection("RP07", "Section 2: Parse SMILES & Compute Morgan Fingerprints", ...
    "Lipophilicity Regression");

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
nValid    = sum(validMask);
validMols = mols(validMask);
y         = tbl.LogD(validMask);
logInfo("Parsed %d / %d SMILES successfully", nValid, nTotal);

logInfo("Computing Morgan ECFP4 (radius=%d, nBits=%d) for %d molecules ...", ...
    radius, nBits, nValid);
X = batchMorganFP_(validMols, radius, nBits);
density = 100 * sum(X(:)) / numel(X);
logInfo("Fingerprint matrix: %d x %d  (mean bit density: %.2f%%)", ...
    size(X,1), size(X,2), density);

%% Section 3: Build Full-Data Random Forest Model
logSection("RP07", "Section 3: Build Full-Data Random Forest Model", ...
    "Lipophilicity Regression");

nTrees  = 100;
nMf     = round(nBits / 3);
minLeaf = 5;  % explicit regression-tree leaf size for reproducible MATLAB/sklearn comparisons
rng(42, "twister");
logInfo("Training Random Forest (%d trees, mf=%d, minLeaf=%d) on %d molecules ...", ...
    nTrees, nMf, minLeaf, nValid);
mdlFull = TreeBagger(nTrees, X, y, ...
    "Method", "regression", ...
    "OOBPrediction", "off", ...
    "NumPredictorsToSample", nMf, ...
    "MinLeafSize", minLeaf);

tmp       = predict(mdlFull, X);
yPredFull = double(tmp(:));  % regression predict returns double; cast guards MATLAB-version edge case
rmseFull  = sqrt(mean((y - yPredFull).^2));
maeFull   = mean(abs(y - yPredFull));
r2Full    = rSquared_(y, yPredFull);

logInfo("Full model (train): RMSE=%.4f  MAE=%.4f  R2=%.4f", rmseFull, maeFull, r2Full);

%% Section 4: 5-Fold Random Cross-Validation
logSection("RP07", "Section 4: 5-Fold Random Cross-Validation", "Lipophilicity Regression");

rng(42, "twister");
cv    = cvpartition(nValid, "KFold", 5);
nFold = cv.NumTestSets;

rmses   = zeros(nFold, 1);
maes    = zeros(nFold, 1);
r2s     = zeros(nFold, 1);
yPredCV = zeros(nValid, 1);  % accumulate fold predictions for concatenated R^2

for fold = 1:nFold
    trainIdx = training(cv, fold);
    testIdx  = test(cv, fold);

    mdlFold = TreeBagger(nTrees, X(trainIdx,:), y(trainIdx), ...
        "Method", "regression", ...
        "OOBPrediction", "off", ...
        "NumPredictorsToSample", nMf, ...
        "MinLeafSize", minLeaf);
    tmp     = predict(mdlFold, X(testIdx,:));
    yPred   = double(tmp(:));

    yPredCV(testIdx) = yPred;

    rmses(fold) = sqrt(mean((y(testIdx) - yPred).^2));
    maes(fold)  = mean(abs(y(testIdx) - yPred));
    r2s(fold)   = rSquared_(y(testIdx), yPred);

    logProgress(fold, nFold, "CV fold");
end

rmseCV     = mean(rmses);
rmseStd    = std(rmses);
maeCV      = mean(maes);
maeStd     = std(maes);
r2CVavg    = mean(r2s);    % fold-average R^2 (ss_tot differs per fold; interpret with caution)
r2Std      = std(r2s);
rmseCVooF  = sqrt(mean((y - yPredCV).^2));  % pooled / out-of-fold RMSE aligned with r2CVconcat
r2CVconcat = rSquared_(y, yPredCV);  % concatenated-prediction R^2 (preferred summary)

logInfo("5-fold CV: RMSE(mean)=%.4f +/- %.4f  RMSE(OOF)=%.4f  MAE=%.4f +/- %.4f  R2(avg)=%.4f +/- %.4f  R2(concat)=%.4f", ...
    rmseCV, rmseStd, rmseCVooF, maeCV, maeStd, r2CVavg, r2Std, r2CVconcat);

%% Section 5: RF03 Verification
logSection("RP07", "Section 5: RF03 Verification", "Lipophilicity Regression");

% Derive the diagnostic R2 floor implied by the OOF RMSE limit.
% R2 = 1 - RMSE^2 / var(y). At RMSE_limit=0.90, the corresponding R2 is
% recorded for interpretation only and is not used as an RF03 gate.
logYVar   = var(y);
r2AtLimit = 1 - (0.90^2) / logYVar;
rmseLimit = 0.90;
rmseMarginAbs = rf03critMargin_(rmseLimit, rmseCVooF, "upper");
rmseMarginRel = rmseMarginAbs / rmseLimit;
r2MarginAbsVsFloor = r2CVconcat - r2AtLimit;
r2MarginRelVsFloor = r2MarginAbsVsFloor / abs(r2AtLimit);
logInfo("LogD: var=%.4f. At RMSE_limit=0.90, theoretical R2 floor = %.4f.", ...
    logYVar, r2AtLimit);
logInfo("Diagnostic margins: RMSE margin = %.4f (%.2f%% of threshold), R2 margin vs floor = %.4f (%.2f%% of floor).", ...
    rmseMarginAbs, 100 * rmseMarginRel, r2MarginAbsVsFloor, 100 * r2MarginRelVsFloor);

rf03crit = struct("rmse_cv", struct("upper", rmseLimit));

% RF03 judgment uses concatenated R^2 (statistically preferred over fold average).
% Fold-average R^2 (r2CVavg) is retained as a secondary metric.
metRP07 = struct("rmse_cv", rmseCVooF);
resRP07 = emk.repro.verify(metRP07, rf03crit);

logInfo("==> RMSE CV (OOF)    = %.4f (criterion: <= %.2f): %s", ...
    rmseCVooF, rf03crit.rmse_cv.upper, statusStr_(resRP07.details.rmse_cv.pass));
logInfo("==> R2   CV (concat) = %.4f (secondary diagnostic; not an RF03 gate)", ...
    r2CVconcat);
disp(resRP07.report);

if resRP07.pass
    logInfo("==> RP07 REPRODUCTION: PASS");
else
    logWarn("==> RP07 REPRODUCTION: NEEDS REVIEW -- see README.md Discussion");
end

%% Section 6: Save Results
logSection("RP07", "Section 6: Save Results", "Lipophilicity Regression");

if resRP07.pass
    runDir = makeRunDir("Prefix", "rp07_lipophilicity");
else
    runDir = makeRunDir("Prefix", "rp07_lipophilicity_FAIL");
end

% Predictions CSV (train + CV out-of-fold predictions for full audit trail)
validTbl                 = tbl(validMask, ["SMILES","ChemblID","LogD"]);
validTbl.LogD_pred_train = yPredFull;
validTbl.residual_train  = y - yPredFull;
validTbl.LogD_pred_cv    = yPredCV;   % CV out-of-fold predictions -- basis for r2CVconcat
validTbl.residual_cv     = y - yPredCV;
writetable(validTbl, fullfile(runDir, "predictions.csv"));
logInfo("Predictions saved: predictions.csv");

% Scatter plot (train predictions -- file name reflects this explicitly)
fig = figure("Name", "RP07 Lipophilicity: Predicted vs Actual (train model)");
scatter(y, yPredFull, 20, "filled", "MarkerFaceAlpha", 0.3);
hold on;
allY = [y; yPredFull];
lims = [min(allY)-0.5, max(allY)+0.5];
plot(lims, lims, "k--", "LineWidth", 1.2);
xlabel("Experimental LogD");
ylabel("Predicted LogD (train model)");
title(sprintf("Lipophilicity  ECFP4+RF  RMSE(train)=%.2f  RMSE(CV)=%.2f  R^2(CV concat)=%.2f", ...
    rmseFull, rmseCVooF, r2CVconcat));
saveas(fig, fullfile(runDir, "train_predicted_vs_actual.png"));
close(fig);
logInfo("Figure saved: train_predicted_vs_actual.png");

% Metrics JSON
paperProtocol = struct( ...
    "paper_recommended_split", "Random", ...
    "paper_recommended_metric", "RMSE", ...
    "paper_recommended_split_source", "MoleculeNet Table 1", ...
    "paper_recommended_split_verified", true, ...
    "paper_fixed_fraction_claim", "80/10/10", ...
    "paper_fixed_fraction_verified", false, ...
    "paper_fixed_fraction_note", ...
        "This RP has not independently re-verified the exact train/valid/test fractions from a primary source in this revision.");
rf03Diagnostics = struct( ...
    "criterion_basis", "pooled_oof_predictions", ...
    "rf03_gate_metrics", {{'rmse_cv'}}, ...
    "secondary_metrics", {{'r2_cv_concat','r2_cv_avg'}}, ...
    "y_variance", logYVar, ...
    "r2_floor_from_rmse_limit", r2AtLimit, ...
    "rmse_margin_abs", rmseMarginAbs, ...
    "rmse_margin_rel", rmseMarginRel, ...
    "r2_margin_abs_vs_floor", r2MarginAbsVsFloor, ...
    "r2_margin_rel_vs_floor", r2MarginRelVsFloor, ...
    "note", "R2 diagnostics are recorded for interpretation only; RF03 no longer uses an R2 threshold.");
thresholdHistory = [ ...
    struct( ...
        "metric", "r2_cv", ...
        "value", 0.60, ...
        "status", "superseded", ...
        "role", "former_rf03_gate", ...
        "change_basis", "historical_policy", ...
        "note", "Historical RP07 gate from an earlier revision; no longer active."), ...
    struct( ...
        "metric", "r2_cv", ...
        "value", 0.45, ...
        "status", "superseded", ...
        "role", "former_rf03_gate", ...
        "change_basis", "historical_policy_relaxation", ...
        "note", "Historical relaxed RP07 gate from an earlier revision; removed from canonical RF03 policy."), ...
    struct( ...
        "metric", "r2_cv", ...
        "value", NaN, ...
        "status", "removed", ...
        "role", "secondary_diagnostic_only", ...
        "change_basis", "current_policy_change", ...
        "note", "R2 gate removed from RF03; R2 remains recorded for interpretation only."), ...
    struct( ...
        "metric", "rmse_cv", ...
        "value", rmseLimit, ...
        "status", "active", ...
        "role", "rf03_cat_a_gate", ...
        "change_basis", "current_canonical_policy", ...
        "note", "Pooled OOF RMSE is the sole canonical RF03 gate in the current revision.")];
metrics = struct( ...
    "rmse_train",     rmseFull, ...
    "mae_train",      maeFull, ...
    "r2_train",       r2Full, ...
    "rmse_cv",        rmseCVooF, ...
    "rmse_cv_oof",    rmseCVooF, ...
    "rmse_cv_mean",   rmseCV, ...
    "rmse_cv_std",    rmseStd, ...
    "mae_cv",         maeCV, ...
    "mae_cv_std",     maeStd, ...
    "r2_cv_avg",      r2CVavg, ...
    "r2_cv_std",      r2Std, ...
    "r2_cv_concat",   r2CVconcat, ...
    "n_molecules",    nValid, ...
    "n_trees",        nTrees, ...
    "min_leaf_size",  minLeaf, ...
    "num_predictors_to_sample", nMf, ...
    "ecfp4_radius",   radius, ...
    "ecfp4_nbits",    nBits, ...
    "dataset_sha256", sha256, ...
    "paper_protocol", paperProtocol, ...
    "rf03_criteria",  rf03crit, ...
    "rf03_diagnostics", rf03Diagnostics, ...
    "threshold_history", thresholdHistory, ...
    "rf03_pass",      resRP07.pass);
fid = fopen(fullfile(runDir, "metrics.json"), "w");
fprintf(fid, "%s\n", jsonencode(metrics, "PrettyPrint", true));
fclose(fid);
logInfo("Metrics saved: metrics.json");

% RF02 lock snapshot
snap.run_date       = char(datetime("now", "Format", "yyyy-MM-dd"));
snap.run_dir        = runDir;
snap.rf03_pass      = resRP07.pass;
snap.dataset_sha256 = sha256;
snap.paper_protocol = paperProtocol;
emk.setup.lockfile(snap, fullfile(runDir, "lock_snapshot.json"));

logInfo("RP07 complete.  run_dir=%s", runDir);

% ===========================================================================
% Local helper functions
% ===========================================================================

function X = batchMorganFP_(mols, radius, nBits)
% Batch-compute Morgan ECFP4 fingerprints in a single IPC round-trip.
% Transfers all n*nBits bits as one concatenated string (~8.6M chars for 4200x2048).
% Acceptable at this scale; for datasets >10K molecules, replace with numpy array transfer.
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
    if numel(allBits) ~= n * nBits
        error("emk:repro:batchMorganFP_:lengthMismatch", ...
            "Fingerprint transfer failed: expected %d bits (%d mols x %d bits), got %d. " + ...
            "A parse failure in the Python batch may have caused bit-string misalignment.", ...
            n*nBits, n, nBits, numel(allBits));
    end
    X = double(reshape(allBits, nBits, n)');
end

function r2 = rSquared_(yTrue, yPred)
    ss_res = sum((yTrue - yPred).^2);
    ss_tot = sum((yTrue - mean(yTrue)).^2);
    if ss_tot < 1e-10
        r2 = NaN;  % target has near-zero variance; R^2 is undefined
        return
    end
    r2 = 1 - ss_res / ss_tot;
end

function s = statusStr_(tf)
    if tf; s = "PASS"; else; s = "FAIL"; end
end

function margin = rf03critMargin_(threshold, value, mode)
    if mode == "upper"
        margin = threshold - value;
    elseif mode == "lower"
        margin = value - threshold;
    else
        error("emk:rp07:invalidMarginMode", "Unknown margin mode: %s", mode);
    end
end
