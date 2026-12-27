% rp07_split_protocol_check.m  RP07 split-protocol comparison
%
% Compares repeated random 5-fold CV against repeated random 80/10/10
% train/valid/test splits under identical featurization and RF settings.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp07_split_protocol_check.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

logSection("RP07-SP", "Section 0: Setup", "Lipophilicity split-protocol comparison");
emk.setup.initPython();
emk.mol.fromSmiles("C");

%% Section 1: Load data + compute ECFP4 once
logSection("RP07-SP", "Section 1: Load data + ECFP4", "Lipophilicity split-protocol comparison");

tbl      = emk.dataset.lipophilicity();
nTotal   = height(tbl);
nBits    = 2048;
radius   = 2;
nTrees   = 100;
nMf      = round(nBits / 3);
minLeaf  = 5;
seedList = 42:51;  % 10-seed panel to keep runtime bounded
wuRefRmse = 0.655;  % Wu et al. 2018 Table 3 graph-based GC benchmark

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
logInfo("Prepared X=%d x %d for split comparison.", nValid, nBits);

%% Section 2: Repeated protocol comparison
logSection("RP07-SP", "Section 2: Repeated protocol comparison", "Lipophilicity split-protocol comparison");

nSeed = numel(seedList);
rmseCvOof = zeros(nSeed, 1);
r2CvConcat = zeros(nSeed, 1);
rmseSplitTest = zeros(nSeed, 1);
rmseSplitValid = zeros(nSeed, 1);
rmseSplitTrain = zeros(nSeed, 1);
nTrainList = zeros(nSeed, 1);
nValidList = zeros(nSeed, 1);
nTestList = zeros(nSeed, 1);

for si = 1:nSeed
    seed = seedList(si);

    % --- 5-fold random CV ---
    rng(seed, "twister");
    cv = cvpartition(nValid, "KFold", 5);
    yPredCv = zeros(nValid, 1);
    for fold = 1:cv.NumTestSets
        trIdx = training(cv, fold);
        teIdx = test(cv, fold);
        rng(derivedModelSeed_(seed, "cv_5fold_random", fold), "twister");
        mdl = TreeBagger(nTrees, X(trIdx,:), y(trIdx), ...
            "Method", "regression", ...
            "OOBPrediction", "off", ...
            "NumPredictorsToSample", nMf, ...
            "MinLeafSize", minLeaf);
        pred = double(predict(mdl, X(teIdx,:)));
        yPredCv(teIdx) = pred(:);
    end
    rmseCvOof(si) = sqrt(mean((y - yPredCv).^2));
    r2CvConcat(si) = rSquared_(y, yPredCv);

    % --- random 80/10/10 split ---
    rng(seed, "twister");
    perm = randperm(nValid);
    nTrain = floor(0.8 * nValid);
    nVal = floor(0.1 * nValid);
    trainIdx = perm(1:nTrain);
    validIdx = perm(nTrain + 1:nTrain + nVal);
    testIdx = perm(nTrain + nVal + 1:end);

    nTrainList(si) = numel(trainIdx);
    nValidList(si) = numel(validIdx);
    nTestList(si) = numel(testIdx);

    rng(derivedSplitSeed_(seed, "random_80_10_10"), "twister");
    mdlSplit = TreeBagger(nTrees, X(trainIdx,:), y(trainIdx), ...
        "Method", "regression", ...
        "OOBPrediction", "off", ...
        "NumPredictorsToSample", nMf, ...
        "MinLeafSize", minLeaf);

    predTrain = double(predict(mdlSplit, X(trainIdx,:)));
    predValid = double(predict(mdlSplit, X(validIdx,:)));
    predTest = double(predict(mdlSplit, X(testIdx,:)));

    rmseSplitTrain(si) = sqrt(mean((y(trainIdx) - predTrain(:)).^2));
    rmseSplitValid(si) = sqrt(mean((y(validIdx) - predValid(:)).^2));
    rmseSplitTest(si) = sqrt(mean((y(testIdx) - predTest(:)).^2));

    logInfo("seed=%d  CV_RMSE_OOF=%.4f  CV_R2=%.4f  Split80/10/10: train=%.4f  valid=%.4f  test=%.4f", ...
        seed, rmseCvOof(si), r2CvConcat(si), ...
        rmseSplitTrain(si), rmseSplitValid(si), rmseSplitTest(si));
end

%% Section 3: Summarize + save
logSection("RP07-SP", "Section 3: Summarize + Save", "Lipophilicity split-protocol comparison");

diffSplitMinusCv = rmseSplitTest - rmseCvOof;
diffSplitMinusWu = rmseSplitTest - wuRefRmse;
statsSplitVsCv = pairedStats_(rmseSplitTest, rmseCvOof);
statsSplitVsWu = oneSampleStats_(diffSplitMinusWu);

summary = struct( ...
    "seed_list", seedList, ...
    "n_seed", nSeed, ...
    "random_state_policy", ...
        "partition seed = seed; model seeds are deterministic functions of seed plus protocol-label salt", ...
    "n_valid", nValid, ...
    "n_trees", nTrees, ...
    "num_predictors_to_sample", nMf, ...
    "min_leaf_size", minLeaf, ...
    "wu_reference_rmse", wuRefRmse, ...
    "protocols", struct( ...
        "cv_5fold_random", struct( ...
            "rmse_oof_per_seed", rmseCvOof', ...
            "r2_concat_per_seed", r2CvConcat', ...
            "rmse_oof_mean", mean(rmseCvOof), ...
            "rmse_oof_std", std(rmseCvOof), ...
            "rmse_oof_min", min(rmseCvOof), ...
            "rmse_oof_max", max(rmseCvOof), ...
            "r2_concat_mean", mean(r2CvConcat), ...
            "r2_concat_std", std(r2CvConcat), ...
            "r2_concat_min", min(r2CvConcat), ...
            "r2_concat_max", max(r2CvConcat)), ...
        "random_80_10_10", struct( ...
            "n_train_per_seed", nTrainList', ...
            "n_valid_per_seed", nValidList', ...
            "n_test_per_seed", nTestList', ...
            "rmse_train_per_seed", rmseSplitTrain', ...
            "rmse_valid_per_seed", rmseSplitValid', ...
            "rmse_test_per_seed", rmseSplitTest', ...
            "rmse_test_mean", mean(rmseSplitTest), ...
            "rmse_test_std", std(rmseSplitTest), ...
            "rmse_test_min", min(rmseSplitTest), ...
            "rmse_test_max", max(rmseSplitTest))), ...
    "comparisons", struct( ...
        "split_test_minus_cv_oof_per_seed", diffSplitMinusCv', ...
        "split_test_minus_cv_oof", statsSplitVsCv, ...
        "split_test_minus_wu_ref_per_seed", diffSplitMinusWu', ...
        "split_test_minus_wu_ref", statsSplitVsWu));

runDir = makeRunDir("Prefix", "rp07_split_protocol_check");
fid = fopen(fullfile(runDir, "split_protocol_summary.json"), "w");
if fid == -1
    error("emk:rp07sp:fopenFailed", "Cannot open split_protocol_summary.json for writing.");
end
fprintf(fid, "%s\n", jsonencode(summary, "PrettyPrint", true));
fclose(fid);

perSeedTbl = table(seedList(:), rmseCvOof, r2CvConcat, rmseSplitTrain, rmseSplitValid, rmseSplitTest, diffSplitMinusCv, ...
    VariableNames=["Seed","RMSE_CV_OOF","R2_CV_Concat","RMSE_Train_80","RMSE_Valid_10","RMSE_Test_10","Diff_TestMinusCV"]);
writetable(perSeedTbl, fullfile(runDir, "split_protocol_per_seed.csv"));

logInfo("Split protocol summary saved: %s", fullfile(runDir, "split_protocol_summary.json"));
logInfo("Mean RMSE: 5-fold OOF = %.4f, 80/10/10 test = %.4f, delta = %+.4f", ...
    mean(rmseCvOof), mean(rmseSplitTest), statsSplitVsCv.mean_diff);
logInfo("Paired test (split test - CV OOF): t(%d)=%.3f, p=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
    statsSplitVsCv.df, statsSplitVsCv.t_stat, statsSplitVsCv.p_two_sided, ...
    statsSplitVsCv.ci95_low, statsSplitVsCv.ci95_high);
logInfo("Compared with Wu Table 3 GC ref %.3f: mean delta(test - ref) = %+.4f, 95%% CI=[%+.4f, %+.4f]", ...
    wuRefRmse, statsSplitVsWu.mean_diff, statsSplitVsWu.ci95_low, statsSplitVsWu.ci95_high);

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
        error("emk:rp07sp:batchMorganFP_:lengthMismatch", ...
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

function out = pairedStats_(a, b)
    d = double(a(:) - b(:));
    out = oneSampleStats_(d);
end

function out = oneSampleStats_(d)
    d = double(d(:));
    n = numel(d);
    mu = mean(d);
    sd = std(d);
    se = sd / sqrt(n);
    if n < 2 || sd == 0
        tStat = NaN;
        pVal = NaN;
        tCrit = NaN;
        ciLow = NaN;
        ciHigh = NaN;
    else
        tStat = mu / se;
        pVal = 2 * (1 - tcdf(abs(tStat), n - 1));
        tCrit = tinv(0.975, n - 1);
        ciLow = mu - tCrit * se;
        ciHigh = mu + tCrit * se;
    end
    out = struct( ...
        "mean_diff", mu, ...
        "std_diff", sd, ...
        "se_diff", se, ...
        "n", n, ...
        "df", max(n - 1, 0), ...
        "t_stat", tStat, ...
        "p_two_sided", pVal, ...
        "ci95_low", ciLow, ...
        "ci95_high", ciHigh);
end

function s = derivedModelSeed_(seed, label, fold)
    s = seed * 100000 + labelSalt_(label) * 10 + fold;
end

function s = derivedSplitSeed_(seed, label)
    s = seed * 1000 + labelSalt_(label);
end

function salt = labelSalt_(label)
    chars = double(char(label));
    salt = sum((1:numel(chars)) .* chars);
end
