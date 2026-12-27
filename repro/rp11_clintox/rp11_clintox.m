% rp11_clintox.m  RP11: ClinTox Classification (ECFP4 + MATLAB LR, 2 tasks)
%
% Reproduces the MoleculeNet ClinTox benchmark with MATLAB fitclinear.
% The defining ML workflow is MATLAB-native; Python is used only for the
% baseline RDKit preprocessing common to descriptor/fingerprint RPs.
%
% Tasks:
%   1) CT_TOX       - clinical-trial toxicity
%   2) FDA_APPROVED - FDA approval status
%
% Output: result/runs/<ts>_rp11_clintox/
%   metrics.json       -- per-task CV metrics and correlation diagnostics
%   roc_curve.png      -- diagnostic pseudo-ROC for both tasks
%   lock_snapshot.json -- RF02 version lock

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp11_clintox.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

if isempty(thisDir)
    error("emk:rp11:undefinedThisDir", ...
        "Script location unknown (mfilename returned empty). Save rp11_clintox.m before running.");
end

logSection("RP11", "Section 0: Setup", "ClinTox LR Baseline");
emk.setup.initPython();
emk.mol.fromSmiles("C");
snap = emk.setup.snapshot();
lockTemplate = jsondecode(fileread(fullfile(thisDir, "lock_template.json")));

cfg = struct();
cfg.outerFolds = double(lockTemplate.model.cv.outer_folds);
cfg.innerFolds = double(lockTemplate.model.cv.inner_folds);
cfg.outerSeed = double(lockTemplate.model.cv.outer_seed);
cfg.innerSeedBase = double(lockTemplate.model.cv.inner_seed_base);
cfg.radius = double(lockTemplate.model.fingerprint.radius);
cfg.nBits = double(lockTemplate.model.fingerprint.n_bits);

%% Section 1: Ensure ClinTox CSV is cached
logSection("RP11", "Section 1: Ensure ClinTox CSV cached", "ClinTox LR Baseline");

tbl = emk.dataset.clintox();
csvPath = fullfile(pwd(), "data", "benchmark", "clintox.csv");
if ~isfile(csvPath)
    error("emk:rp11:csvNotFound", "clintox.csv not found at: %s", csvPath);
end

datasetSha256 = string(pyrun( ...
    "import hashlib; d=open(p,'rb').read(); out=hashlib.sha256(d).hexdigest()", ...
    "out", p=csvPath));
hashCheck = assertDatasetHashMatches_(datasetSha256, string(lockTemplate.dataset.sha256));
logInfo("RP11: cached ClinTox CSV rows=%d  sha256=%s", height(tbl), datasetSha256);

%% Section 2: Parse SMILES and compute ECFP4
logSection("RP11", "Section 2: Parse SMILES and compute ECFP4", "ClinTox LR Baseline");

[mols, validMask] = parseSmiles_(tbl.SMILES);
nValid = sum(validMask);
nFail = sum(~validMask);
countCheck = assertDatasetCountsMatch_(height(tbl), nValid, nFail, lockTemplate.dataset, hashCheck.verified);
logInfo("Valid SMILES=%d  parse failures=%d", nValid, nFail);

tblValid = tbl(validMask, :);
X = buildMorganMatrix_(mols(validMask), cfg.radius, cfg.nBits);
yCt = double(tblValid.CT_TOX);
yFda = double(tblValid.FDA_APPROVED);

logInfo("CT_TOX: positives=%d negatives=%d rate=%.4f", ...
    sum(yCt == 1), sum(yCt == 0), mean(yCt == 1));
logInfo("FDA_APPROVED: positives=%d negatives=%d rate=%.4f", ...
    sum(yFda == 1), sum(yFda == 0), mean(yFda == 1));

%% Section 3: Nested CV for CT_TOX
logSection("RP11", "Section 3: Nested CV for CT_TOX", "ClinTox LR Baseline");
resCt = runNestedTask_(X, yCt, "CT_TOX", cfg);

%% Section 4: Nested CV for FDA_APPROVED
logSection("RP11", "Section 4: Nested CV for FDA_APPROVED", "ClinTox LR Baseline");
resFda = runNestedTask_(X, yFda, "FDA_APPROVED", cfg);

%% Section 5: RF03 verification and cross-task diagnostics
logSection("RP11", "Section 5: RF03 verification and correlations", "ClinTox LR Baseline");

rf03crit = struct( ...
    "ct_tox_auc_cv", struct("lower", lockTemplate.rf03_criteria.ct_tox_auc_cv.lower), ...
    "fda_approved_auc_cv", struct("lower", lockTemplate.rf03_criteria.fda_approved_auc_cv.lower));
met = struct( ...
    "ct_tox_auc_cv", resCt.auc_cv, ...
    "fda_approved_auc_cv", resFda.auc_cv);
rf03 = emk.repro.verify(met, rf03crit);
disp(rf03.report);

labelCorrPearson = corr(yCt, yFda, "Type", "Pearson");
labelCorrSpearman = corr(yCt, yFda, "Type", "Spearman");
probCorrPearson = corr(resCt.y_prob, resFda.y_prob, "Type", "Pearson");
probCorrSpearman = corr(resCt.y_prob, resFda.y_prob, "Type", "Spearman");
labelAgreement = mean((yCt == 1) == (yFda == 1));

logInfo("Label correlation: Pearson=%.4f  Spearman=%.4f  agreement=%.4f", ...
    labelCorrPearson, labelCorrSpearman, labelAgreement);
logInfo("OOF probability correlation: Pearson=%.4f  Spearman=%.4f", ...
    probCorrPearson, probCorrSpearman);

%% Section 6: Save results
logSection("RP11", "Section 6: Save results", "ClinTox LR Baseline");

runDir = makeRunDir("Prefix", "rp11_clintox");
writeRocFigure_(runDir, resCt, resFda);

metrics = struct();
% dataset_hash_match and dataset_row_count_match are effectively
% success-path invariants: mismatches raise error() before metrics.json is
% written. They are recorded for explicitness, not because a false value is
% expected in a completed run artifact.
metrics.dataset = struct( ...
    "csv_rows", height(tbl), ...
    "valid_smiles_rows", nValid, ...
    "smiles_parse_failures", nFail, ...
    "dataset_sha256", datasetSha256, ...
    "dataset_lock_verified", hashCheck.verified, ...
    "dataset_hash_match", hashCheck.match, ...
    "dataset_row_count_match", countCheck.rawCountMatch, ...
    "dataset_parse_count_match", countCheck.parseCountMatch);
metrics.rf03_criteria = rf03crit;
metrics.rf03_pass = rf03.pass;
metrics.ct_tox = taskMetricsStruct_(resCt, yCt);
metrics.fda_approved = taskMetricsStruct_(resFda, yFda);
metrics.cross_task = struct( ...
    "label_corr_pearson", labelCorrPearson, ...
    "label_corr_spearman", labelCorrSpearman, ...
    "label_agreement", labelAgreement, ...
    "oof_prob_corr_pearson", probCorrPearson, ...
    "oof_prob_corr_spearman", probCorrSpearman);

writeJson_(fullfile(runDir, "metrics.json"), metrics);

snap.run_date = char(datetime("now", "Format", "yyyy-MM-dd"));
snap.run_dir = runDir;
snap.rf03_pass = rf03.pass;
snap.dataset_sha256 = datasetSha256;
emk.setup.lockfile(snap, fullfile(runDir, "lock_snapshot.json"));

if rf03.pass
    logInfo("==> RP11 REPRODUCTION: PASS  (run_dir=%s)", runDir);
else
    logWarn("==> RP11 REPRODUCTION: NEEDS REVIEW  (run_dir=%s)", runDir);
end

function res = runNestedTask_(X, y, taskName, cfg)
    n = size(X, 1);
    assertBinaryLabels_(y, taskName);

    rng(cfg.outerSeed, "twister");
    outerCV = cvpartition(y, "KFold", cfg.outerFolds, "Stratify", true);

    aucPerFold = zeros(cfg.outerFolds, 1);
    bestLambdaPerFold = zeros(cfg.outerFolds, 1);
    innerAucPerFold = zeros(cfg.outerFolds, 1);
    yProb = nan(n, 1);

    for foldIdx = 1:cfg.outerFolds
        trIdx = training(outerCV, foldIdx);
        teIdx = test(outerCV, foldIdx);

        assertHasBothClasses_(y(trIdx), taskName + "_train");
        assertHasBothClasses_(y(teIdx), taskName + "_test");

        xTr = X(trIdx, :);
        yTr = y(trIdx);
        xTe = X(teIdx, :);
        yTe = y(teIdx);

        lambdaGrid = [100, 20, 10, 2, 1, 0.5, 0.2, 1 / sum(trIdx)];
        lambdaGrid = unique(lambdaGrid, "stable");

        rng(cfg.innerSeedBase + foldIdx, "twister");
        innerCV = cvpartition(yTr, "KFold", cfg.innerFolds, "Stratify", true);
        [bestLambda, bestInnerAuc] = selectLambda_(xTr, yTr, innerCV, lambdaGrid, taskName, foldIdx);

        mdl = fitclinear(xTr, yTr, ...
            "Learner", "logistic", ...
            "Regularization", "ridge", ...
            "Solver", "lbfgs", ...
            "Lambda", bestLambda);
        [~, scores] = predict(mdl, xTe);
        posIdx = positiveClassIndex_(mdl.ClassNames, taskName + "_outer");
        yProb(teIdx) = scores(:, posIdx);
        [~, ~, ~, aucFold] = perfcurve(yTe, scores(:, posIdx), 1);

        aucPerFold(foldIdx) = aucFold;
        bestLambdaPerFold(foldIdx) = bestLambda;
        innerAucPerFold(foldIdx) = bestInnerAuc;

        logInfo("%s fold %d/%d: AUC=%.4f  bestLambda=%.6g  innerAUC=%.4f  nTrain=%d nTest=%d", ...
            taskName, foldIdx, cfg.outerFolds, aucFold, bestLambda, bestInnerAuc, sum(trIdx), sum(teIdx));
    end

    [~, ~, ~, pseudoAuc] = perfcurve(y, yProb, 1);
    res = struct();
    res.task = taskName;
    res.auc_cv = mean(aucPerFold);
    res.auc_cv_std = std(aucPerFold);
    res.auc_pseudo_roc = pseudoAuc;
    res.auc_per_fold = aucPerFold';
    res.best_lambda_per_fold = bestLambdaPerFold';
    res.inner_auc_per_fold = innerAucPerFold';
    res.y_true = y;
    res.y_prob = yProb;

    logInfo("%s summary: AUC=%.4f +/- %.4f  pseudoAUC=%.4f", ...
        taskName, res.auc_cv, res.auc_cv_std, res.auc_pseudo_roc);
end

function [bestLambda, bestInnerAuc] = selectLambda_(X, y, innerCV, lambdaGrid, taskName, foldIdx)
    lambdaScores = zeros(numel(lambdaGrid), 1);
    for li = 1:numel(lambdaGrid)
        lam = lambdaGrid(li);
        innerAucs = zeros(innerCV.NumTestSets, 1);
        for innerIdx = 1:innerCV.NumTestSets
            trI = training(innerCV, innerIdx);
            teI = test(innerCV, innerIdx);
            assertHasBothClasses_(y(trI), sprintf("%s_inner_train_f%d_i%d", taskName, foldIdx, innerIdx));
            assertHasBothClasses_(y(teI), sprintf("%s_inner_test_f%d_i%d", taskName, foldIdx, innerIdx));

            mdl = fitclinear(X(trI,:), y(trI), ...
                "Learner", "logistic", ...
                "Regularization", "ridge", ...
                "Solver", "lbfgs", ...
                "Lambda", lam);
            [~, scores] = predict(mdl, X(teI,:));
            posIdx = positiveClassIndex_(mdl.ClassNames, taskName + "_inner");
            [~, ~, ~, innerAucs(innerIdx)] = perfcurve(y(teI), scores(:, posIdx), 1);
        end
        lambdaScores(li) = mean(innerAucs);
    end

    [bestInnerAuc, bestIdx] = max(lambdaScores);
    bestLambda = lambdaGrid(bestIdx);
end

function [mols, validMask] = parseSmiles_(smilesVec)
    n = numel(smilesVec);
    mols = cell(n, 1);
    validMask = false(n, 1);
    for i = 1:n
        try
            mols{i} = emk.mol.fromSmiles(smilesVec(i));
            validMask(i) = true;
        catch ME
            logWarn("RP11: SMILES parse failed at row %d: %s", i, ME.message);
        end
    end
end

function X = buildMorganMatrix_(mols, radius, nBits)
    n = numel(mols);
    X = zeros(n, nBits);
    for i = 1:n
        fp = emk.fingerprint.morgan(mols{i}, Radius=radius, NBits=nBits);
        bits = emk.fingerprint.toArray(fp);
        if numel(bits) ~= nBits
            error("emk:rp11:bitLengthMismatch", ...
                "Fingerprint length mismatch at row %d: expected %d got %d.", i, nBits, numel(bits));
        end
        X(i, :) = double(bits);
        if mod(i, 100) == 0 || i == n
            logProgress(i, n, "RP11 Morgan fingerprints");
        end
    end
end

function writeRocFigure_(runDir, resCt, resFda)
    [xCt, yCt] = perfcurve(resCt.y_true, resCt.y_prob, 1);
    [xFda, yFda] = perfcurve(resFda.y_true, resFda.y_prob, 1);
    fig = figure("Name", "RP11 ClinTox pseudo-ROC");
    plot(xCt, yCt, "r-", "LineWidth", 1.7);
    hold on;
    plot(xFda, yFda, "b-", "LineWidth", 1.7);
    plot([0 1], [0 1], "k--", "LineWidth", 1.0);
    xlabel("False Positive Rate");
    ylabel("True Positive Rate");
    title(sprintf("ClinTox pseudo-ROC  CT_TOX=%.3f  FDA_APPROVED=%.3f", ...
        resCt.auc_pseudo_roc, resFda.auc_pseudo_roc));
    legend( ...
        sprintf("CT_TOX pseudo AUC=%.3f", resCt.auc_pseudo_roc), ...
        sprintf("FDA_APPROVED pseudo AUC=%.3f", resFda.auc_pseudo_roc), ...
        "Random chance", "Location", "SouthEast");
    saveas(fig, fullfile(runDir, "roc_curve.png"));
    close(fig);
end

function out = taskMetricsStruct_(res, y)
    out = struct( ...
        "n_samples", numel(y), ...
        "n_positive", sum(y == 1), ...
        "n_negative", sum(y == 0), ...
        "positive_rate", mean(y == 1), ...
        "auc_cv", res.auc_cv, ...
        "auc_cv_std", res.auc_cv_std, ...
        "auc_pseudo_roc", res.auc_pseudo_roc, ...
        "auc_per_fold", res.auc_per_fold, ...
        "best_lambda_per_fold", res.best_lambda_per_fold, ...
        "inner_auc_per_fold", res.inner_auc_per_fold);
end

function writeJson_(filePath, payload)
    fid = fopen(filePath, "w");
    if fid == -1
        error("emk:rp11:fopenFailed", "Cannot open for writing: %s", filePath);
    end
    cleanupObj = onCleanup(@() fclose(fid));
    fprintf(fid, "%s\n", jsonencode(payload, "PrettyPrint", true));
    clear cleanupObj;
end

function assertBinaryLabels_(y, taskName)
    if any(~ismember(unique(y), [0 1]))
        error("emk:rp11:invalidLabels", ...
            "Task %s must contain only binary 0/1 labels.", taskName);
    end
end

function assertHasBothClasses_(y, scopeName)
    if numel(unique(y)) < 2
        error("emk:rp11:singleClassFold", ...
            "Split '%s' contains a single class only.", scopeName);
    end
end

function result = assertDatasetHashMatches_(actualHash, expectedHash)
    result = struct("verified", false, "match", false);
    if strlength(expectedHash) == 0 || startsWith(expectedHash, "FILL_IN_AFTER_FIRST_RUN", "IgnoreCase", true)
        logWarn("RP11: lock_template.json does not pin dataset.sha256 yet; skipping hash verification.");
        return;
    end
    result.verified = true;
    if ~strcmpi(actualHash, expectedHash)
        error("emk:rp11:datasetHashMismatch", ...
            "ClinTox dataset SHA-256 mismatch: expected %s but got %s.", ...
            expectedHash, actualHash);
    end
    result.match = true;
    logInfo("RP11: dataset SHA-256 matches pinned lock template.");
end

function result = assertDatasetCountsMatch_(nRaw, nValid, nFail, datasetLock, hashWasVerified)
    expectedRaw = double(datasetLock.current_csv_count);
    expectedValid = double(datasetLock.valid_smiles_count);
    expectedFail = double(datasetLock.smiles_parse_failures);
    result = struct("rawCountMatch", false, "parseCountMatch", false);

    if nRaw ~= expectedRaw
        error("emk:rp11:datasetCountMismatch", ...
            "ClinTox raw row count mismatch: expected %d but got %d.", ...
            expectedRaw, nRaw);
    end
    result.rawCountMatch = true;

    if nValid == expectedValid && nFail == expectedFail
        result.parseCountMatch = true;
        logInfo("RP11: dataset row/parse counts match pinned lock template.");
        return;
    end

    if hashWasVerified
        logWarn([ ...
            "RP11: ClinTox parse-count mismatch under matching dataset SHA-256. " ...
            "Expected valid=%d fail=%d but got valid=%d fail=%d. " ...
            "This can occur across RDKit versions due to parser/sanitization differences."], ...
            expectedValid, expectedFail, nValid, nFail);
    else
        logWarn([ ...
            "RP11: ClinTox parse-count mismatch detected while dataset SHA-256 was not verified. " ...
            "Expected valid=%d fail=%d but got valid=%d fail=%d."], ...
            expectedValid, expectedFail, nValid, nFail);
    end
end

function posIdx = positiveClassIndex_(classNames, scopeName)
    posIdx = find(double(classNames) == 1, 1);
    if isempty(posIdx)
        error("emk:rp11:positiveClassMissing", ...
            "Positive class '1' not found in mdl.ClassNames for scope '%s'.", scopeName);
    end
end
