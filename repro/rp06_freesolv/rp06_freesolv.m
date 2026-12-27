% rp06_freesolv.m  RP06: FreeSolv Hydration Free Energy Regression (ECFP4 + Ridge)
%
% Builds an EasyMolKit Ridge baseline for the MoleculeNet (Wu et al. 2018)
% FreeSolv setting: hydration free energy (DeltaG_hyd) on the public
% MoleculeNet/DeepChem FreeSolv CSV using Morgan fingerprints (ECFP4).
% This is not a claim that MoleculeNet itself reported Ridge as the
% canonical FreeSolv benchmark model.
%
%   Data:   Mobley, D.L. & Guthrie, J.P. (2014). FreeSolv: a database of
%           experimental and calculated hydration free energies, with input files.
%           J. Comput.-Aided Mol. Des. 28(7):711-720.
%           DOI: 10.1007/s10822-014-9747-x
%
%   ML reference:
%           Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular
%           Machine Learning. Chem. Sci. 9:513-530.
%           DOI: 10.1039/C7SC02664A
%           Table 1: FreeSolv = 643 compounds, random split, RMSE
%                    (matches Mobley & Guthrie exactly; see Data note below
%                    for why this RP's local CSV has 642 rows).
%           Table 3: best conventional method = XGBoost (RMSE 1.74),
%                    best graph-based method = MPNN (RMSE 1.15).
%
%   Model:  Ridge Regression (fitrlinear) with Morgan ECFP4
%             Radius=2, NBits=2048
%
%   Target: DeltaG_exp -- experimental hydration free energy (kcal/mol)
%   Data note: Mobley & Guthrie (2014) and MoleculeNet Table 1 both report
%              643 molecules for FreeSolv. The publicly distributed DeepChem
%              SAMPL.csv used by this RP contains 642 data rows (one fewer
%              than 643); this RP loads that CSV as distributed, with no
%              additional filtering, so 642 is a property of the CSV
%              distribution rather than a MoleculeNet Table 1 value.
%
%   Split:  5-fold random CV (seed=42)
%
%   RF01: repro/rp06_freesolv/README.md
%   RF02: emk.setup.snapshot() + emk.setup.lockfile()
%   RF03: RMSE_CV <= 2.5 kcal/mol  AND  R2_CV >= 0.50
%
%   Prerequisites:
%     emk.setup.install() has been run once.
%     Statistics and Machine Learning Toolbox (fitrlinear, cvpartition).
%     Full-data lambda = 1/nValid; CV fold lambda = 1/nTrainFold
%       so sklearn Ridge(alpha=1.0, fit_intercept=True) is matched on
%       each training set.
%       MATLAB:  fitrlinear(..., Learner="leastsquares", Regularization="ridge")
%       is matched empirically in this RP by
%       sklearn: ||y-Xw-b||^2 + alpha*||w||^2  (b unregularized)
%       Equivalence per fold: Lambda = alpha/nTrainFold
%
%   Run: Ctrl+Enter in MATLAB with project root as CWD.

%% Section 0: Setup & Environment
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp06_freesolv.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));
addpath(thisDir);

logSection("RP06", "Section 0: Setup & Environment", "FreeSolv Regression");
emk.setup.initPython();

molWarmup = emk.mol.fromSmiles("C");
clear molWarmup;

snap = emk.setup.snapshot();
logInfo("RP06 setup complete.");

%% Section 1: Load FreeSolv Dataset
logSection("RP06", "Section 1: Load FreeSolv Dataset", "FreeSolv Regression");

tbl    = emk.dataset.freesolv();
nTotal = height(tbl);
logInfo("Loaded %d molecules (FreeSolv / Mobley & Guthrie 2014)", nTotal);
logInfo("DeltaG_exp range: [%.2f, %.2f] kcal/mol", ...
    min(tbl.DeltaG_exp), max(tbl.DeltaG_exp));

%% Section 2: Parse SMILES & Compute Morgan Fingerprints (ECFP4)
logSection("RP06", "Section 2: Parse SMILES & Compute Morgan Fingerprints", ...
    "FreeSolv Regression");

nBits  = 2048;
radius = 2;  % ECFP4 = Morgan radius 2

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
y         = tbl.DeltaG_exp(validMask);   % experimental DeltaG [kcal/mol]
logInfo("Parsed %d / %d SMILES successfully", nValid, nTotal);

% SMILES parse above: per-molecule IPC (one call per molecule).
% ECFP4 fingerprints below: batched list IPC (one round-trip for all molecules).
logInfo("Computing Morgan ECFP4 (radius=%d, nBits=%d) for %d molecules ...", ...
    radius, nBits, nValid);
X = batchMorganFPShared_(validMols, radius, nBits, "emk:rp06:batchMorganFP_");
density = 100 * sum(X(:)) / numel(X);
logInfo("Fingerprint matrix: %d x %d  (mean bit density: %.2f%%)", ...
    size(X,1), size(X,2), density);

%% Section 3: Build Full-Data Ridge Regression Model
logSection("RP06", "Section 3: Build Full-Data Ridge Regression Model", ...
    "FreeSolv Regression");

% fitrlinear: efficient linear learner for high-dimensional regression.
% Explicit Learner="leastsquares" is required here. The implicit default
% learner is svm, which is not the intended Ridge least-squares model.
%
% For unregularized intercept Ridge, the exact solution is the centered
% formulation: center X and y on the training set, solve Ridge on the centered
% data, then recover b = mean(y) - mean(X)*w. This is equivalent to
% sklearn Ridge(alpha=1.0, fit_intercept=True) when Lambda = alpha/nTrain.
lambdaFull = 1.0 / nValid;
logInfo("Full-data ridge Lambda = %.6f  (= 1/nValid = 1/%d, equiv sklearn alpha=1.0)", ...
    lambdaFull, nValid);
rng(42, "twister");
mdlFull = fitrlinear(X, y, ...
    "Learner", "leastsquares", ...
    "Regularization", "ridge", ...
    "Lambda", lambdaFull, ...
    "FitBias", true);
yPredFull   = predict(mdlFull, X);
rmseFull    = sqrt(mean((y - yPredFull).^2));
maeFull     = mean(abs(y - yPredFull));
r2Full      = rSquared_(y, yPredFull);

logInfo("Full model (train): RMSE=%.4f  MAE=%.4f  R2=%.4f  [kcal/mol]", ...
    rmseFull, maeFull, r2Full);

%% Section 4: 5-Fold Random Cross-Validation
logSection("RP06", "Section 4: 5-Fold Random Cross-Validation", "FreeSolv Regression");

rng(42, "twister");  % fix fold-assignment -- do not insert random operations between here and cvpartition
cv    = cvpartition(nValid, "KFold", 5);
nFold = cv.NumTestSets;

rmses = zeros(nFold, 1);
maes  = zeros(nFold, 1);
r2s   = zeros(nFold, 1);
lambdaCvPerFold = zeros(nFold, 1);
trainCounts     = zeros(nFold, 1);

for fold = 1:nFold
    trainIdx = training(cv, fold);
    testIdx  = test(cv, fold);
    trainCounts(fold)     = sum(trainIdx);
    lambdaCvPerFold(fold) = 1.0 / trainCounts(fold);

    rng(42 + fold, "twister");
    mdlFold  = fitrlinear(X(trainIdx,:), y(trainIdx), ...
        "Learner", "leastsquares", ...
        "Regularization", "ridge", ...
        "Lambda", lambdaCvPerFold(fold), ...
        "FitBias", true);
    yPred    = predict(mdlFold, X(testIdx,:));

    rmses(fold) = sqrt(mean((y(testIdx) - yPred).^2));
    maes(fold)  = mean(abs(y(testIdx) - yPred));
    r2s(fold)   = rSquared_(y(testIdx), yPred);
end

rmseCV    = mean(rmses);
rmseStd   = std(rmses);
maeCV     = mean(maes);
maeStd    = std(maes);
r2CV      = mean(r2s);
r2Std     = std(r2s);

logInfo("5-fold CV: RMSE=%.4f +/- %.4f  MAE=%.4f +/- %.4f  R2=%.4f +/- %.4f  [kcal/mol]", ...
    rmseCV, rmseStd, maeCV, maeStd, r2CV, r2Std);
logInfo("Per-fold Lambda values (alpha=1.0 equivalent under Learner=leastsquares): [%s]", ...
    char(join(compose("%.6f", lambdaCvPerFold'), ", ")));

%% Section 5: RF03 Verification
logSection("RP06", "Section 5: RF03 Verification", "FreeSolv Regression");

rf03crit = struct( ...
    "rmse_cv", struct("upper", 2.5), ...
    "r2_cv",   struct("lower", 0.50));

metRP06 = struct("rmse_cv", rmseCV, "r2_cv", r2CV);
resRP06 = emk.repro.verify(metRP06, rf03crit);

rmsePass = rmseCV <= rf03crit.rmse_cv.upper;
r2Pass   = r2CV   >= rf03crit.r2_cv.lower;
logInfo("==> RMSE CV = %.4f kcal/mol (criterion: <= %.2f): %s", ...
    rmseCV, rf03crit.rmse_cv.upper, statusStr_(rmsePass));
logInfo("==> R2   CV = %.4f       (criterion: >= %.2f): %s", ...
    r2CV, rf03crit.r2_cv.lower, statusStr_(r2Pass));
disp(resRP06.report);

if resRP06.pass
    logInfo("==> RP06 REPRODUCTION: PASS");
else
    logWarn("==> RP06 REPRODUCTION: NEEDS REVIEW -- see README.md Discussion");
end

%% Section 6: Save Results
logSection("RP06", "Section 6: Save Results", "FreeSolv Regression");

runDir = makeRunDir("Prefix", "rp06_freesolv");  % returns CWD-relative path

% Predictions CSV
% DeltaG_calc_qm: QM/MM calculated value from the FreeSolv database (Mobley & Guthrie 2014).
% DeltaG_pred:    Ridge regression prediction (this model). Do not confuse the two.
if ~ismember("DeltaG_calc", tbl.Properties.VariableNames)
    error("emk:rp06:renamevars:columnNotFound", ...
        "Column 'DeltaG_calc' not found; check emk.dataset.freesolv() schema.");
end
validTbl             = tbl(validMask, ["SMILES","Name","DeltaG_exp","DeltaG_calc"]);
validTbl             = renamevars(validTbl, "DeltaG_calc", "DeltaG_calc_qm");
validTbl.DeltaG_pred = yPredFull;
validTbl.residual    = y - yPredFull;
writetable(validTbl, fullfile(runDir, "predictions.csv"));
logInfo("Predictions saved: predictions.csv");

% Scatter plot: predicted vs actual
fig = figure("Name", "RP06 FreeSolv: Predicted vs Actual");
scatter(y, yPredFull, 30, "filled", "MarkerFaceAlpha", 0.5);
hold on;
lims = [min(y)-1, max(y)+1];
plot(lims, lims, "k--", "LineWidth", 1.2);
xlabel("Experimental \DeltaG_{hyd} [kcal/mol]");
ylabel("Predicted \DeltaG_{hyd} [kcal/mol]");
title(sprintf("FreeSolv  ECFP4+Ridge  RMSE(train)=%.2f  RMSE(CV)=%.2f  R^2(CV)=%.2f", ...
    rmseFull, rmseCV, r2CV));
saveas(fig, fullfile(runDir, "predicted_vs_actual.png"));
close(fig);
logInfo("Figure saved: predicted_vs_actual.png");

% Metrics JSON
metrics = struct( ...
    "rmse_train",   rmseFull, ...
    "mae_train",    maeFull, ...
    "r2_train",     r2Full, ...
    "rmse_cv",      rmseCV, ...
    "rmse_cv_std",  rmseStd, ...
    "mae_cv",       maeCV, ...
    "mae_cv_std",   maeStd, ...
    "r2_cv",        r2CV, ...
    "r2_cv_std",    r2Std, ...
    "n_molecules",  nValid, ...
    "ecfp4_radius", radius, ...
    "ecfp4_nbits",  nBits, ...
    "ridge_lambda_full", lambdaFull, ...
    "ridge_lambda_cv_per_fold", lambdaCvPerFold', ...
    "cv_train_counts", trainCounts', ...
    "ridge_alpha_equiv_target", 1.0, ...
    "rf03_criteria", rf03crit, ...
    "rf03_pass",    resRP06.pass);
fid = fopen(fullfile(runDir, "metrics.json"), "w");
cleanupFid = onCleanup(@() fclose(fid));
fprintf(fid, "%s\n", jsonencode(metrics, "PrettyPrint", true));
clear cleanupFid;
logInfo("Metrics saved: metrics.json");

% RF02 lock snapshot
snap.run_date    = char(datetime("now", "Format", "yyyy-MM-dd"));
snap.run_dir     = runDir;
snap.ridge_lambda_full = lambdaFull;
snap.ridge_lambda_cv_per_fold = lambdaCvPerFold';
snap.rf03_pass   = resRP06.pass;
emk.setup.lockfile(snap, fullfile(runDir, "lock_snapshot.json"));

logInfo("RP06 complete.  run_dir=%s", runDir);

function r2 = rSquared_(yTrue, yPred)
% Coefficient of determination R^2.
    ss_res = sum((yTrue - yPred).^2);
    ss_tot = sum((yTrue - mean(yTrue)).^2);
    r2 = 1 - ss_res / max(ss_tot, eps);
end

function s = statusStr_(tf)
    if tf; s = "PASS"; else; s = "FAIL"; end
end
