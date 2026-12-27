% rp07_multiseed_check.m  RP07 robustness check across multiple RNG seeds
%
% Re-runs the RP07 5-fold random CV pipeline for a small seed panel and
% summarizes the distribution of pooled OOF RMSE and concatenated R^2.
% RF03 now uses RMSE only; R^2 remains a secondary diagnostic here as well.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp07_multiseed_check.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

logSection("RP07-MS", "Section 0: Setup", "Lipophilicity multiseed robustness");
emk.setup.initPython();
emk.mol.fromSmiles("C");

%% Section 1: Load data and compute ECFP4 once
logSection("RP07-MS", "Section 1: Load data + ECFP4", "Lipophilicity multiseed robustness");

tbl      = emk.dataset.lipophilicity();
nTotal   = height(tbl);
nBits    = 2048;
radius   = 2;
nTrees   = 100;
nMf      = round(nBits / 3);
minLeaf  = 5;
seedList = 42:51;  % 10-seed low-cost robustness panel

mols      = cell(1, nTotal);
validMask = false(1, nTotal);
for i = 1:nTotal
    try
        mols{i} = emk.mol.fromSmiles(tbl.SMILES(i));
        validMask(i) = true;
    catch
        logWarn("SMILES parse failed [%d]: %s", i, tbl.SMILES(i));
    end
end

y = tbl.LogD(validMask);
X = batchMorganFP_(mols(validMask), radius, nBits);
nValid = size(X, 1);
logInfo("Prepared X=%d x %d for multiseed CV.", nValid, nBits);

%% Section 2: Repeat 5-fold CV across seeds
logSection("RP07-MS", "Section 2: Repeat 5-fold CV", "Lipophilicity multiseed robustness");

rmseOOF = zeros(numel(seedList), 1);
r2Concat = zeros(numel(seedList), 1);
rmseMean = zeros(numel(seedList), 1);
rmseStd = zeros(numel(seedList), 1);
r2Floor = zeros(numel(seedList), 1);

for si = 1:numel(seedList)
    seed = seedList(si);
    rng(seed, "twister");
    cv = cvpartition(nValid, "KFold", 5);
    yPredCV = zeros(nValid, 1);
    foldRmse = zeros(cv.NumTestSets, 1);

    for fold = 1:cv.NumTestSets
        trIdx = training(cv, fold);
        teIdx = test(cv, fold);
        rng(seed + fold, "twister");
        mdl = TreeBagger(nTrees, X(trIdx,:), y(trIdx), ...
            "Method", "regression", ...
            "OOBPrediction", "off", ...
            "NumPredictorsToSample", nMf, ...
            "MinLeafSize", minLeaf);
        pred = double(predict(mdl, X(teIdx,:)));
        pred = pred(:);
        yPredCV(teIdx) = pred;
        foldRmse(fold) = sqrt(mean((y(teIdx) - pred).^2));
    end

    rmseOOF(si) = sqrt(mean((y - yPredCV).^2));
    r2Concat(si) = rSquared_(y, yPredCV);
    rmseMean(si) = mean(foldRmse);
    rmseStd(si) = std(foldRmse);
    r2Floor(si) = 1 - (0.90^2) / var(y);

    logInfo("seed=%d  RMSE(OOF)=%.4f  R2(concat)=%.4f", seed, rmseOOF(si), r2Concat(si));
end

%% Section 3: Summarize and save
logSection("RP07-MS", "Section 3: Summarize + Save", "Lipophilicity multiseed robustness");

rmseThreshold = 0.90;

summary = struct( ...
    "seed_list", seedList, ...
    "n_seed", numel(seedList), ...
    "n_valid", nValid, ...
    "n_trees", nTrees, ...
    "num_predictors_to_sample", nMf, ...
    "min_leaf_size", minLeaf, ...
    "rmse_oof_per_seed", rmseOOF', ...
    "r2_concat_per_seed", r2Concat', ...
    "rmse_fold_mean_per_seed", rmseMean', ...
    "rmse_fold_std_per_seed", rmseStd', ...
    "rmse_oof_mean", mean(rmseOOF), ...
    "rmse_oof_std", std(rmseOOF), ...
    "rmse_oof_min", min(rmseOOF), ...
    "rmse_oof_max", max(rmseOOF), ...
    "r2_concat_mean", mean(r2Concat), ...
    "r2_concat_std", std(r2Concat), ...
    "r2_concat_min", min(r2Concat), ...
    "r2_concat_max", max(r2Concat), ...
    "rf03_gate_metric", "rmse_cv", ...
    "secondary_diagnostic_metrics", {{'r2_concat'}}, ...
    "rmse_threshold", rmseThreshold, ...
    "r2_floor_from_rmse_limit", r2Floor(1), ...
    "rmse_pass_rate", mean(rmseOOF <= rmseThreshold), ...
    "note", "RMSE pass rate reflects the current canonical RF03 gate. R2 values are retained as secondary diagnostics only and are not used for pass/fail judgment.");

runDir = makeRunDir("Prefix", "rp07_multiseed_check");
fid = fopen(fullfile(runDir, "multiseed_summary.json"), "w");
if fid == -1
    error("emk:rp07ms:fopenFailed", "Cannot open multiseed_summary.json for writing.");
end
fprintf(fid, "%s\n", jsonencode(summary, "PrettyPrint", true));
fclose(fid);

seedTbl = table(seedList(:), rmseOOF, r2Concat, rmseMean, rmseStd, ...
    VariableNames=["Seed","RMSE_OOF","R2_Concat","RMSE_FoldMean","RMSE_FoldStd"]);
writetable(seedTbl, fullfile(runDir, "multiseed_per_seed.csv"));

logInfo("Multiseed summary saved: %s", fullfile(runDir, "multiseed_summary.json"));
logInfo("Pass rates: RMSE=%.1f%%  (current RF03 gate only)", ...
    100 * summary.rmse_pass_rate);
logInfo("R2(concat) remains a secondary diagnostic in this multiseed check and is not used as a gate.");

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
        error("emk:rp07ms:batchMorganFP_:lengthMismatch", ...
            "Fingerprint transfer failed: expected %d bits, got %d.", n*nBits, numel(allBits));
    end
    X = double(reshape(allBits, nBits, n)');
end

function r2 = rSquared_(yTrue, yPred)
    ss_res = sum((yTrue - yPred).^2);
    ss_tot = sum((yTrue - mean(yTrue)).^2);
    if ss_tot < 1e-10
        r2 = NaN;
        return
    end
    r2 = 1 - ss_res / ss_tot;
end
