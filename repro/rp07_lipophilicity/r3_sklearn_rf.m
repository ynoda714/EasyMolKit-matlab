% r3_sklearn_rf.m  R3: sklearn RF vs MATLAB TreeBagger (RP07)
%
% Uses the exact MATLAB-exported feature matrix and targets for sklearn so
% cross-language comparisons isolate RF implementation and hyperparameter
% differences rather than CSV parsing or SMILES-validity drift.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "r3_sklearn_rf.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

logSection("R3", "Section 0: Setup", "TreeBagger vs sklearn RF");
emk.setup.initPython();
emk.mol.fromSmiles("C");

%% Section 1: Load Lipophilicity + ECFP4
logSection("R3", "Section 1: Load Lipophilicity + ECFP4", "TreeBagger vs sklearn RF");

tbl      = emk.dataset.lipophilicity();
nTotal   = height(tbl);
nBits    = 2048;
radius   = 2;
nTrees   = 100;
baseSeed = 42;
minLeaf  = 5;

mols      = cell(1, nTotal);
validMask = false(1, nTotal);
for i = 1:nTotal
    try
        mols{i}       = emk.mol.fromSmiles(tbl.SMILES(i));
        validMask(i)  = true;
    catch
        logWarn("SMILES parse failed [%d]: %s", i, tbl.SMILES(i));
    end
end

validRows = find(validMask);
y         = tbl.LogD(validMask);
X         = batchMorganFP_(mols(validMask), radius, nBits);
nValid    = size(X, 1);

logInfo("ECFP4: %d x %d  (LogD range: [%.2f, %.2f])", nValid, nBits, min(y), max(y));
logInfo("Valid rows are frozen from MATLAB preprocessing (%d / %d rows kept).", nValid, nTotal);

% MATLAB TreeBagger defaults for regression are made explicit for stable
% cross-language comparisons.
nMfMatlab = round(nBits / 3);  % 683
logInfo("MATLAB settings: NumPredictorsToSample=%d, MinLeafSize=%d", nMfMatlab, minLeaf);

%% Section 2: 5-fold CV splits (same seed as rp07_lipophilicity.m)
logSection("R3", "Section 2: Generate 5-fold splits (seed=42)", "TreeBagger vs sklearn RF");

rng(baseSeed, "twister");
cv    = cvpartition(nValid, "KFold", 5);
nFold = cv.NumTestSets;

foldIdx = struct();
for k = 1:nFold
    foldIdx.(sprintf("fold%d_train", k)) = int32(find(training(cv, k)) - 1);
    foldIdx.(sprintf("fold%d_test",  k)) = int32(find(test(cv, k)) - 1);
end
foldJson = jsonencode(foldIdx);
logInfo("Fold splits serialized for Python (%d folds, 0-based indices).", nFold);

%% Section 3a: MATLAB TreeBagger default-equivalent settings
logSection("R3", "Section 3a: MATLAB TreeBagger default-equivalent settings", ...
    "TreeBagger vs sklearn RF");

rmsesDefault = zeros(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    teIdx = test(cv, k);
    rng(baseSeed + k, "twister");
    mdl   = TreeBagger(nTrees, X(trIdx,:), y(trIdx), ...
        "Method", "regression", ...
        "OOBPrediction", "off", ...
        "NumPredictorsToSample", nMfMatlab, ...
        "MinLeafSize", minLeaf);
    tmp  = predict(mdl, X(teIdx,:));
    pred = double(tmp(:));
    rmsesDefault(k) = sqrt(mean((y(teIdx) - pred).^2));
    logProgress(k, nFold, "TreeBagger(default-eq)");
end
rmseDefaultMean = mean(rmsesDefault);
rmseDefaultStd  = std(rmsesDefault);
logInfo("TreeBagger default-equivalent (mf=%d, minLeaf=%d): RMSE = %.4f +/- %.4f", ...
    nMfMatlab, minLeaf, rmseDefaultMean, rmseDefaultStd);

%% Section 3b: MATLAB TreeBagger all-features with matched MinLeafSize
logSection("R3", sprintf("Section 3b: MATLAB TreeBagger all features (%d)", nBits), ...
    "TreeBagger vs sklearn RF");

rmsesAll = zeros(nFold, 1);
for k = 1:nFold
    trIdx = training(cv, k);
    teIdx = test(cv, k);
    rng(baseSeed + k, "twister");
    mdl   = TreeBagger(nTrees, X(trIdx,:), y(trIdx), ...
        "Method", "regression", ...
        "OOBPrediction", "off", ...
        "NumPredictorsToSample", nBits, ...
        "MinLeafSize", minLeaf);
    tmp  = predict(mdl, X(teIdx,:));
    pred = double(tmp(:));
    rmsesAll(k) = sqrt(mean((y(teIdx) - pred).^2));
    logProgress(k, nFold, "TreeBagger(all)");
end
rmseAllMean = mean(rmsesAll);
rmseAllStd  = std(rmsesAll);
logInfo("TreeBagger all (mf=%d, minLeaf=%d): RMSE = %.4f +/- %.4f", ...
    nBits, minLeaf, rmseAllMean, rmseAllStd);

%% Section 3c: sklearn RF configurations via Python on MATLAB-exported X/y
logSection("R3", "Section 3c: sklearn RF configurations", "TreeBagger vs sklearn RF");

coreScript = fullfile(thisDir, "r3_sklearn_rf.py");
tmpStamp   = char(datetime("now", "Format", "yyyyMMdd_HHmmss_SSS"));
tmpDir     = fullfile(tempdir, "rp07_r3_exports", tmpStamp);
if ~exist(tmpDir, "dir")
    mkdir(tmpDir);
end
xCsvPath = fullfile(tmpDir, "X_valid.csv");
yCsvPath = fullfile(tmpDir, "y_valid.csv");
writematrix(X, xCsvPath);
writematrix(y, yCsvPath);

pyMeta = struct( ...
    "n_valid", nValid, ...
    "n_bits", nBits, ...
    "n_mf_matlab_default", nMfMatlab, ...
    "min_leaf_size", minLeaf, ...
    "valid_row_indices_1based", validRows(:)');
metaJson = jsonencode(pyMeta);

logInfo("Running sklearn RF configurations on MATLAB-exported X/y ...");
resultJson = pyrun([ ...
    "exec(open(script_path).read()); " ...
    "result_json = run_r3(x_csv_path, y_csv_path, fold_json, meta_json)"], ...
    "result_json", ...
    script_path=coreScript, ...
    x_csv_path=xCsvPath, ...
    y_csv_path=yCsvPath, ...
    fold_json=foldJson, ...
    meta_json=metaJson);
pyRes = jsondecode(char(string(resultJson)));

if ~isfield(pyRes, "success")
    error("emk:r3:pythonMalformed", "sklearn returned malformed JSON: missing success field.");
end
if ~pyRes.success
    error("emk:r3:pythonError", "sklearn failed: %s", pyRes.error);
end

logInfo("sklearn results (n_valid=%d, n_mf_matlab_default=%d, min_leaf=%d):", ...
    pyRes.n_valid, pyRes.n_mf_matlab_default, pyRes.min_leaf_size);
sklearnResults = struct();
for ri = 1:numel(pyRes.results)
    r = pyRes.results(ri);
    logInfo("  %-30s : RMSE = %.4f +/- %.4f  (max_features=%s, min_leaf=%d)", ...
        r.label, r.rmse_mean, r.rmse_std, r.max_features, r.min_samples_leaf);
    sklearnResults.(r.label) = r;
end

%% Section 4: Gap decomposition + paired fold diagnostics
logSection("R3", "Section 4: Gap decomposition", "TreeBagger vs sklearn RF");

RP07_WU_REF = 0.655;  % Wu et al. 2018 Table 3 graph-based GC benchmark for Lipophilicity

skAllLeaf1     = sklearnResults.E1_sklearn_default_all_leaf1;
skOneThirdLeaf1 = sklearnResults.E2_sklearn_matched_1_3_leaf1;
skSqrtLeaf1    = sklearnResults.E3_sklearn_sqrt_leaf1;
skOneThirdLeaf5 = sklearnResults.E4_sklearn_matched_1_3_leaf5;
skAllLeaf5     = sklearnResults.E5_sklearn_all_leaf5;

featureSamplingGap = skAllLeaf5.rmse_mean - skOneThirdLeaf5.rmse_mean;
implGap            = skOneThirdLeaf5.rmse_mean - rmseDefaultMean;
legacyLeafGap      = skOneThirdLeaf1.rmse_mean - skOneThirdLeaf5.rmse_mean;
toolDefaultGap     = skAllLeaf1.rmse_mean - rmseDefaultMean;
matlabFeatureGap   = rmseAllMean - rmseDefaultMean;

featureStats = pairedStats_(skAllLeaf5.rmse_per_fold, skOneThirdLeaf5.rmse_per_fold);
implStats    = pairedStats_(skOneThirdLeaf5.rmse_per_fold, rmsesDefault);
legacyStats  = pairedStats_(skOneThirdLeaf1.rmse_per_fold, skOneThirdLeaf5.rmse_per_fold);
matlabStats  = pairedStats_(rmsesAll, rmsesDefault);

logInfo("=== R3 GAP DECOMPOSITION ===");
logInfo("  [reference]  Wu et al. 2018 Table 3 GC benchmark      : RMSE %.3f", RP07_WU_REF);
logInfo("  [sklearn E1] default-like all,  leaf=1               : RMSE = %.4f +/- %.4f", ...
    skAllLeaf1.rmse_mean, skAllLeaf1.rmse_std);
logInfo("  [sklearn E2] matched 1/3,      leaf=1               : RMSE = %.4f +/- %.4f", ...
    skOneThirdLeaf1.rmse_mean, skOneThirdLeaf1.rmse_std);
logInfo("  [sklearn E3] sqrt,             leaf=1               : RMSE = %.4f +/- %.4f", ...
    skSqrtLeaf1.rmse_mean, skSqrtLeaf1.rmse_std);
logInfo("  [sklearn E4] matched 1/3,      leaf=%d              : RMSE = %.4f +/- %.4f", ...
    minLeaf, skOneThirdLeaf5.rmse_mean, skOneThirdLeaf5.rmse_std);
logInfo("  [sklearn E5] all,              leaf=%d              : RMSE = %.4f +/- %.4f", ...
    minLeaf, skAllLeaf5.rmse_mean, skAllLeaf5.rmse_std);
logInfo("  [MATLAB 3a] default-equivalent (1/3, leaf=%d)       : RMSE = %.4f +/- %.4f", ...
    minLeaf, rmseDefaultMean, rmseDefaultStd);
logInfo("  [MATLAB 3b] all-features       (all, leaf=%d)       : RMSE = %.4f +/- %.4f", ...
    minLeaf, rmseAllMean, rmseAllStd);
logInfo("");
logInfo("  feature_sampling_gap (sk leaf=%d) = E5(all) - E4(1/3)      = %+.4f", minLeaf, featureSamplingGap);
logInfo("  impl_gap            (mf=1/3, leaf=%d) = E4 - MATLAB_3a      = %+.4f", minLeaf, implGap);
logInfo("  legacy_leaf_gap     (sk 1/3 only)      = E2(leaf1) - E4     = %+.4f", legacyLeafGap);
logInfo("  tool_default_gap    (legacy defaults)   = E1 - MATLAB_3a     = %+.4f", toolDefaultGap);
logInfo("  matlab_feature_gap  (MATLAB only)       = 3b(all) - 3a(1/3) = %+.4f", matlabFeatureGap);
logInfo("");
logInfo("  paired fold stats:");
logInfo("    feature_sampling_gap : mean=%+.4f  t(%d)=%.3f  p=%.4f", ...
    featureStats.mean_diff, featureStats.df, featureStats.t_stat, featureStats.p_two_sided);
logInfo("    impl_gap             : mean=%+.4f  t(%d)=%.3f  p=%.4f", ...
    implStats.mean_diff, implStats.df, implStats.t_stat, implStats.p_two_sided);
logInfo("    legacy_leaf_gap      : mean=%+.4f  t(%d)=%.3f  p=%.4f", ...
    legacyStats.mean_diff, legacyStats.df, legacyStats.t_stat, legacyStats.p_two_sided);
logInfo("    matlab_feature_gap   : mean=%+.4f  t(%d)=%.3f  p=%.4f", ...
    matlabStats.mean_diff, matlabStats.df, matlabStats.t_stat, matlabStats.p_two_sided);

%% Section 5: Save results
logSection("R3", "Section 5: Save results", "TreeBagger vs sklearn RF");

runDir = makeRunDir("Prefix", "r3_sklearn_rf");

output = struct( ...
    "wu_et_al_rmse_ref",       RP07_WU_REF, ...
    "n_valid",                 nValid, ...
    "n_bits",                  nBits, ...
    "n_mf_matlab_default",     nMfMatlab, ...
    "min_leaf_size",           minLeaf, ...
    "matlab_export_tmp_dir",   tmpDir, ...
    "matlab_treebagger_default", struct( ...
        "rmse_mean",     rmseDefaultMean, ...
        "rmse_std",      rmseDefaultStd, ...
        "rmse_per_fold", rmsesDefault', ...
        "max_features",  nMfMatlab, ...
        "min_leaf_size", minLeaf), ...
    "matlab_treebagger_all", struct( ...
        "rmse_mean",     rmseAllMean, ...
        "rmse_std",      rmseAllStd, ...
        "rmse_per_fold", rmsesAll', ...
        "max_features",  nBits, ...
        "min_leaf_size", minLeaf), ...
    "sklearn_results",         pyRes.results, ...
    "decomposition", struct( ...
        "feature_sampling_gap", featureSamplingGap, ...
        "impl_gap",             implGap, ...
        "legacy_leaf_gap",      legacyLeafGap, ...
        "tool_default_gap",     toolDefaultGap, ...
        "matlab_feature_gap",   matlabFeatureGap), ...
    "paired_tests", struct( ...
        "feature_sampling_gap", featureStats, ...
        "impl_gap",             implStats, ...
        "legacy_leaf_gap",      legacyStats, ...
        "matlab_feature_gap",   matlabStats));

fid = fopen(fullfile(runDir, "r3_results.json"), "w");
if fid == -1
    error("emk:r3:fopenFailed", "Cannot open for writing: %s", fullfile(runDir, "r3_results.json"));
end
fprintf(fid, "%s\n", jsonencode(output, "PrettyPrint", true));
fclose(fid);
logInfo("Results saved: r3_results.json  (run_dir=%s)", runDir);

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
    if numel(allBits) ~= n * nBits
        error("emk:r3:batchMorganFP_:lengthMismatch", ...
            "Fingerprint transfer failed: expected %d bits, got %d.", n*nBits, numel(allBits));
    end
    X = double(reshape(allBits, nBits, n)');
end

function out = pairedStats_(a, b)
    a = double(a(:));
    b = double(b(:));
    d = a - b;
    n = numel(d);
    mu = mean(d);
    sd = std(d);
    if n < 2 || sd == 0
        tStat = NaN;
        pVal  = NaN;
    else
        tStat = mu / (sd / sqrt(n));
        pVal  = 2 * (1 - tcdf(abs(tStat), n - 1));
    end
    out = struct( ...
        "mean_diff", mu, ...
        "std_diff", sd, ...
        "n_fold", n, ...
        "df", max(n - 1, 0), ...
        "t_stat", tStat, ...
        "p_two_sided", pVal);
end
