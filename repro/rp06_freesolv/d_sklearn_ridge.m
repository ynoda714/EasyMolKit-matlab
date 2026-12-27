% d_sklearn_ridge.m  D: sklearn Ridge vs MATLAB fitrlinear (RP06 FreeSolv)
%
% Objective function comparison for Ridge with unregularized intercept:
%   sklearn Ridge: ||y - Xw - b||^2 + alpha * ||w||^2
%
% Empirically validated parity for fitrlinear in this RP:
%   1) fitrlinear(X,Y,"Regularization","ridge") defaults to Learner="svm"
%      and therefore is not a direct Ridge least-squares reference.
%   2) For fitrlinear(Learner="leastsquares", FitBias=true), the centered
%      direct solution that matches MATLAB numerically in this RP uses
%      alpha = n_train * Lambda per fold.
%
% Diagnostic quantities:
%   scale_gap         = RMSE[E1 alpha=1.0] - RMSE[E2 alpha=n_train*lambda]
%                       Effect of sklearn/MATLAB normalization convention
%   sklearn_parity_gap = RMSE[E2] - RMSE[3c exact centered]
%                        Numerical parity check for sklearn vs exact centered Ridge
%   matlab_exact_gap   = RMSE[MATLAB] - RMSE[3c exact centered]
%                        Observed gap between fitrlinear and exact centered Ridge
%
% Section 3:   MATLAB fitrlinear(Lambda=1.0) implicit-default baseline (5-fold CV, seed=42)
% Section 4:   sklearn Ridge E1/E2 via d_sklearn_ridge.py
% Section 5:   Gap decomposition summary
% Section 6:   Save results
%
% Run: Ctrl+Enter in MATLAB with project root as CWD.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "d_sklearn_ridge.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));
addpath(thisDir);

logSection("D", "Section 0: Setup", "sklearn Ridge vs fitrlinear");
emk.setup.initPython();
emk.mol.fromSmiles("C");
snap = emk.setup.snapshot();

%% Section 1: Load FreeSolv + ECFP4
logSection("D", "Section 1: Load FreeSolv + ECFP4", "sklearn Ridge vs fitrlinear");

tbl     = emk.dataset.freesolv();
csvPath = fullfile(pwd(), "data", "benchmark", "freesolv.csv");
nTotal  = height(tbl);
nBits   = 2048;
radius  = 2;
lambda  = 1.0;  % MATLAB fitrlinear Lambda (explicit to avoid version-default drift)
% Equivalent sklearn alpha = n_train * lambda for Learner="leastsquares"

mols   = cell(1, nTotal);
vmask  = false(1, nTotal);
for i = 1:nTotal
    try
        mols{i}  = emk.mol.fromSmiles(tbl.SMILES(i));
        vmask(i) = true;
    catch
        logWarn("SMILES parse failed [%d]: %s", i, tbl.SMILES(i));
    end
end
y      = tbl.DeltaG_exp(vmask);
X      = batchMorganFPShared_(mols(vmask), radius, nBits, "emk:d:batchMorganFP_");
nValid = size(X, 1);
logInfo("ECFP4: %d x %d  (DeltaG_exp range: [%.2f, %.2f] kcal/mol)", ...
    nValid, nBits, min(y), max(y));

%% Section 2: 5-fold splits (same seed=42 as rp06_freesolv.m)
logSection("D", "Section 2: Generate 5-fold splits (seed=42)", "sklearn Ridge vs fitrlinear");

rng(42, "twister");
cv    = cvpartition(nValid, "KFold", 5);
nFold = cv.NumTestSets;

foldIdx = struct();
trainCounts = zeros(nFold, 1);
alphaEquivPerFold = zeros(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    foldIdx.(sprintf("fold%d_train", k)) = int32(find(trIdx) - 1);
    foldIdx.(sprintf("fold%d_test",  k)) = int32(find(test(cv, k)) - 1);
    trainCounts(k) = sum(trIdx);
    alphaEquivPerFold(k) = trainCounts(k) * lambda;
end
foldJson = jsonencode(foldIdx);
alphaEquivMean = mean(alphaEquivPerFold);
logInfo("Fold splits serialized for Python (%d folds, 0-based indices).", nFold);
logInfo("MATLAB(leastsquares, Lambda=%.1f) equiv sklearn(alpha=n_train*Lambda) per fold: [%s]", ...
    lambda, char(join(compose("%.1f", alphaEquivPerFold'), ", ")));

%% Section 3: MATLAB fitrlinear(Lambda=1.0) -- implicit defaults
logSection("D", "Section 3: MATLAB fitrlinear(Lambda=1.0) implicit defaults", ...
    "sklearn Ridge vs fitrlinear");

rmsesMatlab = zeros(nFold, 1);
betaMatlab = cell(nFold, 1);
biasMatlab = zeros(nFold, 1);
convSummaries = cell(nFold, 1);
learnerMatlab = strings(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    teIdx = test(cv, k);
    rng(42 + k, "twister");
    [mdl, fitInfo] = fitrlinear(X(trIdx,:), y(trIdx), ...
        "Regularization", "ridge", ...
        "Lambda", lambda, ...
        "FitBias", true);
    pred  = predict(mdl, X(teIdx,:));
    rmsesMatlab(k) = sqrt(mean((y(teIdx) - pred).^2));
    betaMatlab{k} = mdl.Beta;
    biasMatlab(k) = mdl.Bias;
    convSummaries{k} = convergenceSummary_(mdl, fitInfo);
    learnerMatlab(k) = string(mdl.Learner);
    logProgress(k, nFold, "fitrlinear");
end
rmseMatlab    = mean(rmsesMatlab);
rmseStdMatlab = std(rmsesMatlab);
logInfo("fitrlinear(Lambda=%.1f, implicit defaults): RMSE = %.4f +/- %.4f  [kcal/mol]", ...
    lambda, rmseMatlab, rmseStdMatlab);
logInfo("Implicit fitrlinear learner per fold: [%s]", char(join(learnerMatlab', ", ")));

%% Section 3a: fitrlinear convergence diagnostics
logSection("D", "Section 3a: fitrlinear convergence diagnostics", "sklearn Ridge vs fitrlinear");

iterVals = nan(nFold, 1);
objVals  = nan(nFold, 1);
gradVals = nan(nFold, 1);
hitLimit = false(nFold, 1);
convFlag = strings(nFold, 1);
for k = 1:nFold
    iterVals(k) = convSummaries{k}.Iterations;
    objVals(k)  = convSummaries{k}.Objective;
    gradVals(k) = convSummaries{k}.GradientMagnitude;
    hitLimit(k) = convSummaries{k}.HitIterationLimit;
    convFlag(k) = string(convSummaries{k}.ConvergedText);
    logInfo("Fold %d: status=%s  solver=%s  iter=%s  passes=%s/%s  hit_limit=%s  objective=%s  grad=%s  grad_tol=%s", ...
        k, convFlag(k), convSummaries{k}.Solver, fmtNum_(iterVals(k)), ...
        fmtNum_(convSummaries{k}.NumPasses), fmtNum_(convSummaries{k}.PassLimit), ...
        statusWord_(hitLimit(k)), fmtNum_(objVals(k)), fmtNum_(gradVals(k)), ...
        fmtNum_(convSummaries{k}.GradientTolerance));
end
logInfo("Convergence summary: hit_iteration_limit = %d/%d folds", sum(hitLimit), nFold);
if any(~isnan(gradVals))
    logInfo("GradientMagnitude: min=%s  median=%s  max=%s", ...
        fmtNum_(min(gradVals, [], "omitnan")), ...
        fmtNum_(median(gradVals, "omitnan")), ...
        fmtNum_(max(gradVals, [], "omitnan")));
end

%% Section 3b: Post-hoc intercept heuristic (reference only; not exact intercept Ridge)
logSection("D", "Section 3b: Post-hoc intercept heuristic", "sklearn Ridge vs fitrlinear");
% This solves Ridge without an intercept, then adds the residual mean afterward.
% It is retained only as a reference heuristic. It is NOT the correct analytic
% solution for Ridge with an unregularized intercept.
rmsesDirectU = zeros(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    teIdx = test(cv, k);
    Xtr = X(trIdx,:);
    ytr = y(trIdx);
    nTr  = sum(trIdx);
    alphaFold = alphaEquivPerFold(k);
    K    = Xtr * Xtr';
    z    = (K + alphaFold * eye(nTr)) \ ytr;
    w    = Xtr' * z;
    b    = mean(ytr - Xtr * w);
    pred = X(teIdx,:) * w + b;
    rmsesDirectU(k) = sqrt(mean((y(teIdx) - pred).^2));
    logProgress(k, nFold, "posthoc-intercept");
end
rmseDirectU    = mean(rmsesDirectU);
rmseStdDirectU = std(rmsesDirectU);
logInfo("Post-hoc intercept heuristic: RMSE = %.4f +/- %.4f  [reference only]", ...
    rmseDirectU, rmseStdDirectU);

%% Section 3c: Exact intercept-enabled Ridge (centered reference)
logSection("D", "Section 3c: Exact centered Ridge reference", "sklearn Ridge vs fitrlinear");
% Correct analytic solution for fit_intercept=True / FitBias=true with an
% unregularized intercept.
rmsesDirectC = zeros(nFold, 1);
relL2Err = zeros(nFold, 1);
absBiasDiff = zeros(nFold, 1);
cosSim = zeros(nFold, 1);
normRatio = zeros(nFold, 1);
bestScale = zeros(nFold, 1);
residAfterScale = zeros(nFold, 1);
wcCell = cell(nFold, 1);
bcVec = zeros(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    teIdx = test(cv, k);
    Xtr   = X(trIdx,:);
    ytr   = y(trIdx);
    nTr   = sum(trIdx);
    alphaFold = alphaEquivPerFold(k);
    Xmean = mean(Xtr);
    ymean = mean(ytr);
    Xc    = Xtr - Xmean;
    yc    = ytr - ymean;
    K     = Xc * Xc';
    z     = (K + alphaFold * eye(nTr)) \ yc;
    wc    = Xc' * z;
    bc    = ymean - Xmean * wc;
    wcCell{k} = wc;
    bcVec(k) = bc;
    pred  = X(teIdx,:) * wc + bc;
    rmsesDirectC(k) = sqrt(mean((y(teIdx) - pred).^2));
    relL2Err(k)     = relativeL2_(betaMatlab{k}, wc);
    absBiasDiff(k)  = abs(biasMatlab(k) - bc);
    cosSim(k)       = cosineSimilarity_(betaMatlab{k}, wc);
    normRatio(k)    = norm(betaMatlab{k}) / norm(wc);
    bestScale(k)    = bestScaleToReference_(betaMatlab{k}, wc);
    residAfterScale(k) = relativeL2_(betaMatlab{k}, bestScale(k) * wc);
    logInfo("Fold %d: relL2=%s  absBiasDiff=%s  cosine=%s  normRatio=%s  bestScale=%s  relL2_after_scale=%s", ...
        k, fmtNum_(relL2Err(k)), fmtNum_(absBiasDiff(k)), fmtNum_(cosSim(k)), ...
        fmtNum_(normRatio(k)), fmtNum_(bestScale(k)), fmtNum_(residAfterScale(k)));
    logProgress(k, nFold, "direct(centered)");
end
rmseDirectC    = mean(rmsesDirectC);
rmseStdDirectC = std(rmsesDirectC);
logInfo("Exact centered Ridge: RMSE = %.4f +/- %.4f  [analytic reference]", ...
    rmseDirectC, rmseStdDirectC);
logInfo("Solution comparison summary: relL2 mean=%s max=%s | absBiasDiff mean=%s max=%s | cosine min=%s mean=%s | normRatio mean=%s range=[%s,%s] | bestScale mean=%s range=[%s,%s] | relL2_after_scale mean=%s", ...
    fmtNum_(mean(relL2Err)), fmtNum_(max(relL2Err)), ...
    fmtNum_(mean(absBiasDiff)), fmtNum_(max(absBiasDiff)), ...
    fmtNum_(min(cosSim)), fmtNum_(mean(cosSim)), ...
    fmtNum_(mean(normRatio)), fmtNum_(min(normRatio)), fmtNum_(max(normRatio)), ...
    fmtNum_(mean(bestScale)), fmtNum_(min(bestScale)), fmtNum_(max(bestScale)), ...
    fmtNum_(mean(residAfterScale)));

%% Section 3d: Explicit least-squares variants
logSection("D", "Section 3d: Explicit least-squares variants", ...
    "sklearn Ridge vs fitrlinear");

variantDefs = { ...
    struct("label", "LS_defaultSolver", "args", {{"Learner","leastsquares"}}), ...
    struct("label", "LS_lbfgs", "args", {{"Learner","leastsquares","Solver","lbfgs"}}), ...
    struct("label", "LS_sgd_lbfgs", "args", {{"Learner","leastsquares","Solver",{'sgd','lbfgs'}}}) ...
    };
variantResults = cell(numel(variantDefs), 1);
for vi = 1:numel(variantDefs)
    variantResults{vi} = runVariant_(variantDefs{vi}.label, variantDefs{vi}.args, ...
        X, y, cv, lambda, wcCell, bcVec);
end
variantResultsJson = [variantResults{:}];

%% Section 3e: Lambda sweep for explicit least-squares LBFGS
logSection("D", "Section 3e: Lambda sweep (LS_lbfgs)", ...
    "sklearn Ridge vs fitrlinear");

lambdaMultipliers = [0.05 0.1 0.25 0.5 0.625 0.75 1.0 1.5 2.0 4.0];
lambdaSweep = cell(numel(lambdaMultipliers), 1);
for li = 1:numel(lambdaMultipliers)
    mult = lambdaMultipliers(li);
    label = sprintf("LS_lbfgs_x%.3g", mult);
    lambdaSweep{li} = runVariant_(label, {"Learner","leastsquares","Solver","lbfgs"}, ...
        X, y, cv, lambda * mult, wcCell, bcVec);
end
lambdaSweepJson = [lambdaSweep{:}];
[~, bestSweepIdx] = min(cellfun(@(s) s.relative_l2_mean, lambdaSweep));
bestLambdaSweep = lambdaSweep{bestSweepIdx};

%% Section 4: sklearn Ridge E1/E2 via Python
logSection("D", "Section 4: sklearn Ridge configurations", "sklearn Ridge vs fitrlinear");

coreScript = fullfile(thisDir, "d_sklearn_ridge.py");
logInfo("Running sklearn Ridge configurations (E1: alpha=1.0, E2: alpha=n_train*Lambda) ...");
resultJson = pyrun([ ...
    "exec(open(script_path).read()); " ...
    "result_json = run_d(csv_path, fold_json, n_valid, lambda_matlab)"], ...
    "result_json", ...
    script_path=coreScript, csv_path=csvPath, fold_json=foldJson, ...
    n_valid=int32(nValid), lambda_matlab=lambda);
pyRes = jsondecode(char(string(resultJson)));

if isfield(pyRes, "success") && ~pyRes.success
    error("emk:d:pythonError", "sklearn Ridge failed: %s", pyRes.error);
end

logInfo("sklearn Ridge results (n_valid=%d):", pyRes.n_valid);
sklearnResults = struct();
for ri = 1:numel(pyRes.results)
    r = pyRes.results(ri);
    logInfo("  %-30s : RMSE = %.4f +/- %.4f  (alpha=%.4g)", ...
        r.label, r.rmse_mean, r.rmse_std, r.alpha);
    sklearnResults.(r.label) = r;
end

%% Section 5: Gap decomposition summary
logSection("D", "Section 5: Gap decomposition", "sklearn Ridge vs fitrlinear");

% E1: sklearn default (alpha=1.0)
% E2: sklearn scale-corrected (alpha = n_train*Lambda for each fold)
rmseE1 = sklearnResults.E1_sklearn_alpha1p0.rmse_mean;
rmseE2 = sklearnResults.E2_sklearn_alpha_equiv.rmse_mean;

scaleGap = rmseE1 - rmseE2;
sklearnParityGap = rmseE2 - rmseDirectC;
matlabExactGap   = rmseMatlab - rmseDirectC;
totalGap         = rmseE1 - rmseMatlab;
heuristicGap     = rmseDirectU - rmseDirectC;

logInfo("=== D GAP DECOMPOSITION (FreeSolv, 5-fold CV) ===");
logInfo("  Normalization: MATLAB loss/(n) vs sklearn loss (no n-norm)");
logInfo("  Equivalence:   MATLAB(leastsquares, Lambda=L) <-> sklearn(alpha = n_train*L)");
logInfo("  Per-fold alpha equivalents for Lambda=%.1f: [%s]", ...
    lambda, char(join(compose("%.1f", alphaEquivPerFold'), ", ")));
logInfo("  [E1] sklearn   alpha=1.0   (equiv MATLAB Lambda~=%.4f)  : RMSE = %.4f +/- %.4f", ...
    1.0 / mean(trainCounts), rmseE1, sklearnResults.E1_sklearn_alpha1p0.rmse_std);
logInfo("  [E2] sklearn   alpha=n_train*Lambda                    : RMSE = %.4f +/- %.4f", ...
    rmseE2, sklearnResults.E2_sklearn_alpha_equiv.rmse_std);
logInfo("  [3c] direct exact centered Ridge                       : RMSE = %.4f +/- %.4f", ...
    rmseDirectC, rmseStdDirectC);
logInfo("  [3b] post-hoc intercept heuristic                      : RMSE = %.4f +/- %.4f", ...
    rmseDirectU, rmseStdDirectU);
logInfo("  [ML] fitrlinear Lambda=1.0                               : RMSE = %.4f +/- %.4f", ...
    rmseMatlab, rmseStdMatlab);
logInfo("");
logInfo("  --- Primary decomposition ---");
logInfo("  scale_gap         = E1(alpha=1) - E2(alpha=n_train*L)   = %+.4f", scaleGap);
logInfo("  sklearn_parity_gap = E2 - exact centered Ridge          = %+.4f", sklearnParityGap);
logInfo("  matlab_exact_gap   = MATLAB - exact centered Ridge      = %+.4f", matlabExactGap);
logInfo("  total_gap    = E1            - MATLAB          = %+.4f  (sum: %+.4f)", ...
    totalGap, scaleGap - matlabExactGap);
logInfo("  --- Reference-only heuristic comparison ---");
logInfo("  heuristic_gap = post-hoc heuristic - exact centered Ridge = %+.4f", heuristicGap);
logInfo("");

if abs(sklearnParityGap) < 0.05
    logInfo("  >> E2 and 3c are numerically aligned; the intercept-enabled analytic reference is validated.");
else
    logWarn("  >> E2 and 3c differ by %.4f; inspect implementation parity before deeper attribution.", ...
        sklearnParityGap);
end
if abs(matlabExactGap) < 0.05
    logInfo("  >> fitrlinear is close to the exact centered Ridge reference.");
else
    logWarn("  >> fitrlinear differs from the exact centered Ridge reference by %.4f.", matlabExactGap);
    logWarn("     This script does not attribute that gap to nonconvergence unless solver diagnostics are inspected separately.");
end
for vi = 1:numel(variantResults)
    vr = variantResults{vi};
    logInfo("  [VAR] %-14s learner=%s solver=%s : RMSE = %.4f +/- %.4f | gap vs 3c = %+.4f | relL2 mean = %s | normRatio mean = %s | bestScale mean = %s", ...
        vr.label, vr.learner, vr.solver_final, vr.rmse_mean, vr.rmse_std, ...
        vr.rmse_mean - rmseDirectC, fmtNum_(vr.relative_l2_mean), ...
        fmtNum_(vr.norm_ratio_mean), fmtNum_(vr.best_scale_mean));
end
logInfo("  [SWEEP] best relL2 variant: %s | lambda=%.6g | rmse=%.4f | relL2=%s | normRatio=%s | bestScale=%s", ...
    bestLambdaSweep.label, bestLambdaSweep.lambda, bestLambdaSweep.rmse_mean, ...
    fmtNum_(bestLambdaSweep.relative_l2_mean), fmtNum_(bestLambdaSweep.norm_ratio_mean), ...
    fmtNum_(bestLambdaSweep.best_scale_mean));

%% Section 6: Save results
logSection("D", "Section 6: Save results", "sklearn Ridge vs fitrlinear");

runDir = makeRunDir("Prefix", "d_sklearn_ridge");
if startsWith(runDir, '/') || startsWith(runDir, '\\') || ...
        (numel(runDir) >= 2 && runDir(2) == ':')
    absRunDir = char(runDir);
else
    absRunDir = char(fullfile(pwd(), runDir));
end

convSummariesJson = [convSummaries{:}];

output = struct( ...
    "dataset",              "FreeSolv (642 molecules)", ...
    "n_valid",              nValid, ...
    "n_fold",               nFold, ...
    "seed",                 42, ...
    "normalization_note",   "Empirical parity in this RP: fitrlinear(leastsquares, Lambda=L) <-> sklearn Ridge(alpha = n_train*L). Implicit fitrlinear defaults remain svm/dual.", ...
    "train_counts",         trainCounts', ...
    "alpha_equiv_per_fold", alphaEquivPerFold', ...
    "alpha_equiv_mean",     alphaEquivMean, ...
    "matlab_fitrlinear", struct( ...
        "lambda",           lambda, ...
        "rmse_mean",        rmseMatlab, ...
        "rmse_std",         rmseStdMatlab, ...
        "rmse_per_fold",    rmsesMatlab', ...
        "learner_per_fold", learnerMatlab', ...
        "convergence", struct( ...
            "per_fold",     convSummariesJson, ...
            "hit_iteration_limit_count", sum(hitLimit), ...
            "iterations",   iterVals', ...
            "objective",    objVals', ...
            "gradient_magnitude", gradVals')), ...
    "sklearn_results",      pyRes.results, ...
    "direct_ridge_uncentered", struct( ...
        "alpha_per_fold",   alphaEquivPerFold', ...
        "rmse_mean",        rmseDirectU, ...
        "rmse_std",         rmseStdDirectU, ...
        "rmse_per_fold",    rmsesDirectU'), ...
    "direct_ridge_centered", struct( ...
        "alpha_per_fold",   alphaEquivPerFold', ...
        "rmse_mean",        rmseDirectC, ...
        "rmse_std",         rmseStdDirectC, ...
        "rmse_per_fold",    rmsesDirectC', ...
        "solution_comparison_vs_fitrlinear", struct( ...
            "relative_l2_per_fold", relL2Err', ...
            "relative_l2_mean", mean(relL2Err), ...
            "relative_l2_max",  max(relL2Err), ...
            "abs_bias_diff_per_fold", absBiasDiff', ...
            "abs_bias_diff_mean", mean(absBiasDiff), ...
            "abs_bias_diff_max", max(absBiasDiff), ...
            "cosine_similarity_per_fold", cosSim', ...
            "cosine_similarity_mean", mean(cosSim), ...
            "cosine_similarity_min", min(cosSim), ...
            "norm_ratio_per_fold", normRatio', ...
            "norm_ratio_mean", mean(normRatio), ...
            "norm_ratio_min", min(normRatio), ...
            "norm_ratio_max", max(normRatio), ...
            "best_scale_per_fold", bestScale', ...
            "best_scale_mean", mean(bestScale), ...
            "best_scale_min", min(bestScale), ...
            "best_scale_max", max(bestScale), ...
            "relative_l2_after_scale_per_fold", residAfterScale', ...
            "relative_l2_after_scale_mean", mean(residAfterScale))), ...
    "explicit_leastsquares_variants", variantResultsJson, ...
    "lambda_sweep_lbfgs", struct( ...
        "multipliers", lambdaMultipliers, ...
        "results", lambdaSweepJson, ...
        "best_by_relative_l2", bestLambdaSweep), ...
    "decomposition", struct( ...
        "scale_gap",        scaleGap, ...
        "sklearn_parity_gap", sklearnParityGap, ...
        "matlab_exact_gap", matlabExactGap, ...
        "total_gap",        totalGap, ...
        "heuristic_gap",    heuristicGap));

fid = fopen(fullfile(absRunDir, "d_results.json"), "w");
if fid == -1
    error("emk:d:fopenFailed", "Cannot open for writing: %s", absRunDir);
end
fprintf(fid, "%s\n", jsonencode(output, "PrettyPrint", true));
fclose(fid);
logInfo("Results saved: d_results.json  (run_dir=%s)", runDir);

snap.run_date = char(datetime("now", "Format", "yyyy-MM-dd"));
snap.run_dir = runDir;
snap.diagnostic_seed = 42;
snap.lambda_matlab = lambda;
snap.alpha_equiv_per_fold = alphaEquivPerFold';
emk.setup.lockfile(snap, fullfile(absRunDir, "lock_snapshot.json"));
logInfo("Snapshot saved: lock_snapshot.json");

function out = convergenceSummary_(mdl, fitInfo)
out = struct( ...
    "ConvergedText", "n/a", ...
    "Iterations", nan, ...
    "IterationLimit", nan, ...
    "Objective", nan, ...
    "GradientMagnitude", nan, ...
    "GradientTolerance", nan, ...
    "TerminationCode", nan, ...
    "HitIterationLimit", false, ...
    "NumPasses", nan, ...
    "PassLimit", nan, ...
    "BatchLimit", nan, ...
    "Solver", "n/a", ...
    "SolverSequence", strings(0,1), ...
    "Source", "unavailable", ...
    "AvailableFields", strings(0, 1));

info = [];
if nargin >= 1 && ~isempty(mdl) && isprop(mdl, "ConvergenceInfo")
    info = mdl.ConvergenceInfo;
    out.Source = "mdl.ConvergenceInfo";
elseif nargin >= 2 && ~isempty(fitInfo)
    info = fitInfo;
    out.Source = "fitInfo";
end
if isempty(info)
    return;
end
if isobject(info)
    info = struct(info);
end
if ~isstruct(info)
    return;
end
fields = string(fieldnames(info));
out.AvailableFields = fields;
out.ConvergedText = firstPresentString_(info, ["TerminationStatus", "Converged", "ConvergenceStatus", "Status", "ReasonForConvergence"]);
out.Iterations = firstPresentNumeric_(info, ["Iterations", "NumIterations", "Iteration"]);
out.IterationLimit = firstPresentNumeric_(info, ["IterationLimit", "MaxIterations", "MaxIter"]);
out.Objective = firstPresentNumeric_(info, ["Objective", "FinalObjective", "Fval"]);
out.GradientMagnitude = firstPresentNumeric_(info, ["GradientMagnitude", "GradientNorm", "FirstOrderOpt", "GradNorm"]);
out.GradientTolerance = firstPresentNumeric_(info, ["GradientTolerance", "OptimalityTolerance"]);
out.TerminationCode = firstPresentNumeric_(info, ["TerminationCode", "ExitFlag"]);
out.NumPasses = firstPresentNumeric_(info, ["NumPasses", "Passes"]);
out.PassLimit = firstPresentNumeric_(info, ["PassLimit", "MaxPasses"]);
out.BatchLimit = firstPresentNumeric_(info, ["BatchLimit", "MaxBatches"]);
out.Solver = firstPresentString_(info, ["Solver"]);
out.SolverSequence = firstPresentStringVector_(info, ["Solver"]);
if ~isnan(out.NumPasses) && ~isnan(out.PassLimit)
    out.HitIterationLimit = out.NumPasses >= out.PassLimit;
elseif ~isnan(out.Iterations) && ~isnan(out.IterationLimit)
    out.HitIterationLimit = out.Iterations >= out.IterationLimit;
elseif contains(lower(string(out.ConvergedText)), "limit")
    out.HitIterationLimit = true;
end
end

function val = firstPresentNumeric_(s, names)
val = nan;
for i = 1:numel(names)
    name = char(names(i));
    if isfield(s, name)
        raw = unwrapScalarCell_(s.(name));
        if isnumeric(raw) || islogical(raw)
            if isempty(raw)
                val = nan;
            elseif isscalar(raw)
                val = double(raw);
            else
                val = double(raw(1));
            end
            return;
        end
    end
end
end

function txt = firstPresentString_(s, names)
txt = "n/a";
for i = 1:numel(names)
    name = char(names(i));
    if isfield(s, name)
        raw = unwrapScalarCell_(s.(name));
        if isstring(raw) || ischar(raw)
            txt = string(raw);
        elseif islogical(raw) || isnumeric(raw)
            txt = string(raw);
        else
            txt = string(class(raw));
        end
        return;
    end
end
end

function vals = firstPresentStringVector_(s, names)
vals = strings(0,1);
for i = 1:numel(names)
    name = char(names(i));
    if isfield(s, name)
        raw = s.(name);
        vals = flattenStrings_(raw);
        return;
    end
end
end

function raw = unwrapScalarCell_(raw)
while iscell(raw) && isscalar(raw)
    raw = raw{1};
end
end

function vals = flattenStrings_(raw)
if iscell(raw)
    parts = strings(0,1);
    for i = 1:numel(raw)
        parts = [parts; flattenStrings_(raw{i})]; %#ok<AGROW>
    end
    vals = parts;
elseif isstring(raw)
    vals = raw(:);
elseif ischar(raw)
    vals = string(raw);
else
    vals = string(raw);
end
end

function val = relativeL2_(a, b)
den = norm(b);
if den == 0
    val = norm(a - b);
else
    val = norm(a - b) / den;
end
end

function val = cosineSimilarity_(a, b)
na = norm(a);
nb = norm(b);
if na == 0 || nb == 0
    val = nan;
else
    val = dot(a, b) / (na * nb);
end
end

function txt = fmtNum_(x)
if isnan(x)
    txt = "n/a";
else
    txt = sprintf("%.6g", x);
end
end

function txt = statusWord_(tf)
if tf
    txt = "yes";
else
    txt = "no";
end
end

function c = bestScaleToReference_(a, b)
den = dot(b, b);
if den == 0
    c = nan;
else
    c = dot(a, b) / den;
end
end

function out = runVariant_(label, args, X, y, cv, lambda, wcCell, bcVec)
nFold = cv.NumTestSets;
rmses = zeros(nFold, 1);
relL2 = zeros(nFold, 1);
cosine = zeros(nFold, 1);
normRatio = zeros(nFold, 1);
bestScale = zeros(nFold, 1);
postScaleErr = zeros(nFold, 1);
absBiasDiff = zeros(nFold, 1);
solver = strings(nFold, 1);
solverSequence = cell(nFold, 1);
learner = strings(nFold, 1);
convergence = cell(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    teIdx = test(cv, k);
    rng(42 + k, "twister");
    [mdl, fitInfo] = fitrlinear(X(trIdx,:), y(trIdx), ...
        "Regularization", "ridge", ...
        "Lambda", lambda, ...
        "FitBias", true, ...
        args{:});
    pred = predict(mdl, X(teIdx,:));
    rmses(k) = sqrt(mean((y(teIdx) - pred).^2));
    wref = wcCell{k};
    bref = bcVec(k);
    relL2(k) = relativeL2_(mdl.Beta, wref);
    cosine(k) = cosineSimilarity_(mdl.Beta, wref);
    normRatio(k) = norm(mdl.Beta) / norm(wref);
    bestScale(k) = bestScaleToReference_(mdl.Beta, wref);
    postScaleErr(k) = relativeL2_(mdl.Beta, bestScale(k) * wref);
    absBiasDiff(k) = abs(mdl.Bias - bref);
    conv = convergenceSummary_(mdl, fitInfo);
    convergence{k} = conv;
    solver(k) = string(conv.Solver);
    solverSequence{k} = conv.SolverSequence;
    learner(k) = string(mdl.Learner);
    logInfo("Variant %s fold %d: learner=%s solver_final=%s solver_seq=[%s] iter=%s status=%s rmse=%s relL2=%s cosine=%s normRatio=%s bestScale=%s relL2_after_scale=%s", ...
        label, k, learner(k), solver(k), char(join(conv.SolverSequence', ", ")), ...
        fmtNum_(conv.Iterations), conv.ConvergedText, fmtNum_(rmses(k)), ...
        fmtNum_(relL2(k)), fmtNum_(cosine(k)), fmtNum_(normRatio(k)), ...
        fmtNum_(bestScale(k)), fmtNum_(postScaleErr(k)));
end
convJson = [convergence{:}];
out = struct( ...
    "label", label, ...
    "lambda", lambda, ...
    "learner", string(mode(categorical(learner))), ...
    "solver_final", string(mode(categorical(solver))), ...
    "rmse_mean", mean(rmses), ...
    "rmse_std", std(rmses), ...
    "rmse_per_fold", rmses', ...
    "relative_l2_mean", mean(relL2), ...
    "relative_l2_per_fold", relL2', ...
    "cosine_similarity_mean", mean(cosine), ...
    "cosine_similarity_per_fold", cosine', ...
    "norm_ratio_mean", mean(normRatio), ...
    "norm_ratio_per_fold", normRatio', ...
    "best_scale_mean", mean(bestScale), ...
    "best_scale_per_fold", bestScale', ...
    "relative_l2_after_scale_mean", mean(postScaleErr), ...
    "relative_l2_after_scale_per_fold", postScaleErr', ...
    "abs_bias_diff_mean", mean(absBiasDiff), ...
    "abs_bias_diff_per_fold", absBiasDiff', ...
    "learner_per_fold", learner', ...
    "solver_final_per_fold", solver', ...
    "solver_sequence_per_fold", {solverSequence'}, ...
    "convergence_per_fold", convJson);
end
