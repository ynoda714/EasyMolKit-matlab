% rp07_primary_source_check.m  Primary-source audit plus benchmark-like rerun
%
% Intended workflow: fetch DeepChem source files at fixed URLs, extract the relevant
% Lipophilicity RF wiring from those files, compares the local dataset hash
% against the latest main RP07 lock snapshot, and then runs staged sklearn
% reruns that change one source-backed factor at a time.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp07_primary_source_check.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));

logSection("RP07-PS", "Section 0: Setup", "Primary-source audit plus benchmark-like rerun");
emk.setup.initPython();
emk.mol.fromSmiles("C");

%% Section 1: Load data + compute ECFP(2048/1024)
logSection("RP07-PS", "Section 1: Load data + compute ECFP(2048/1024)", ...
    "Primary-source audit plus benchmark-like rerun");

tbl        = emk.dataset.lipophilicity();
csvPath    = fullfile("data", "benchmark", "lipophilicity.csv");
sha256     = sha256File_(csvPath);
nTotal     = height(tbl);
radius     = 2;
mainNBits  = 2048;
sourceNBits = 1024;
mainNTrees = 100;
mainMinLeaf = 5;
runMode    = getenv("RP07_PRIMARY_SOURCE_MODE");
if strlength(string(runMode)) == 0
    runMode = "smoke";
else
    runMode = string(runMode);
end
switch lower(runMode)
    case "smoke"
        seedList = 142;
    case "full"
        seedList = 142:151;
    otherwise
        error("emk:rp07ps:invalidRunMode", ...
            "Unknown RP07 primary source mode: %s (expected smoke or full).", runMode);
end
wuRefRmse  = 0.655;  % Wu et al. 2018 Table 3 graph-based GC benchmark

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
X2048 = batchMorganFP_(mols(validMask), radius, mainNBits);
X1024 = batchMorganFP_(mols(validMask), radius, sourceNBits);
X1024Subset = X2048(:, 1:sourceNBits);
nValid = size(X2048, 1);
logInfo("Prepared X2048=%d x %d, regenerated X1024=%d x %d, subset X1024=%d x %d with radius=%d.", ...
    size(X2048, 1), size(X2048, 2), size(X1024, 1), size(X1024, 2), ...
    size(X1024Subset, 1), size(X1024Subset, 2), radius);
logInfo("Dataset rows=%d, valid rows=%d, sha256=%s", nTotal, nValid, sha256);
logInfo("Primary-source check run_mode=%s uses seed panel: [%d:%d].", runMode, seedList(1), seedList(end));

%% Section 2: Fetch primary sources + compare dataset lock
logSection("RP07-PS", "Section 2: Fetch primary sources + compare dataset lock", ...
    "Primary-source audit plus benchmark-like rerun");

tmpStamp = char(datetime("now", "Format", "yyyyMMdd_HHmmss_SSS"));
tmpDir   = fullfile(tempdir, "rp07_primary_source_check", tmpStamp);
if ~exist(tmpDir, "dir")
    mkdir(tmpDir);
end

sourceSpecs = [ ...
    struct("key", "check_availability_py", ...
        "url", "https://raw.githubusercontent.com/deepchem/deepchem/master/deepchem/molnet/check_availability.py", ...
        "local_name", "check_availability.py"), ...
    struct("key", "run_benchmark_models_py", ...
        "url", "https://raw.githubusercontent.com/deepchem/deepchem/master/deepchem/molnet/run_benchmark_models.py", ...
        "local_name", "run_benchmark_models.py"), ...
    struct("key", "preset_hyper_parameters_py", ...
        "url", "https://raw.githubusercontent.com/deepchem/deepchem/master/deepchem/molnet/preset_hyper_parameters.py", ...
        "local_name", "preset_hyper_parameters.py"), ...
    struct("key", "lipo_datasets_py", ...
        "url", "https://raw.githubusercontent.com/deepchem/deepchem/master/deepchem/molnet/load_function/lipo_datasets.py", ...
        "local_name", "lipo_datasets.py"), ...
    struct("key", "circular_fingerprint_py", ...
        "url", "https://raw.githubusercontent.com/deepchem/deepchem/master/deepchem/feat/molecule_featurizers/circular_fingerprint.py", ...
        "local_name", "circular_fingerprint.py")];

sourceManifest = struct();
fetchStatus = repmat(struct("key", "", "url", "", "success", false, "local_path", "", "error", ""), 0, 1);
fetchErrors = strings(0, 1);
for i = 1:numel(sourceSpecs)
    localPath = fullfile(tmpDir, sourceSpecs(i).local_name);
    logInfo("Fetching primary source: %s", sourceSpecs(i).url);
    status = struct("key", sourceSpecs(i).key, "url", sourceSpecs(i).url, ...
        "success", false, "local_path", localPath, "error", "");
    try
        websave(localPath, sourceSpecs(i).url);
        sourceManifest.(sourceSpecs(i).key) = struct( ...
            "url", sourceSpecs(i).url, ...
            "local_path", localPath);
        status.success = true;
    catch ME
        status.error = string(ME.message);
        fetchErrors(end+1, 1) = string(sourceSpecs(i).key) + ": " + string(ME.message); %#ok<AGROW>
    end
    fetchStatus(end+1, 1) = status; %#ok<AGROW>
end
if ~isempty(fetchErrors)
    error("emk:rp07ps:websaveFailed", ...
        "Primary-source fetch failed for %d/%d files. %s", ...
        numel(fetchErrors), numel(sourceSpecs), strjoin(fetchErrors, " | "));
end

mainLockInfo = findLatestMainLock_(sha256);
if mainLockInfo.found
    logInfo("Latest rp07_lipophilicity lock snapshot: %s", mainLockInfo.lock_snapshot_path);
    logInfo("Dataset SHA match against main run: %s", string(mainLockInfo.dataset_sha256_match));
else
    logWarn("No rp07_lipophilicity lock snapshot found under result/runs.");
end

%% Section 3: Primary-source audit + staged reruns
logSection("RP07-PS", "Section 3: Primary-source audit + staged reruns", ...
    "Primary-source audit plus benchmark-like rerun");

x2048CsvPath = fullfile(tmpDir, "X_ecfp2048.csv");
x1024CsvPath = fullfile(tmpDir, "X_ecfp1024.csv");
x1024SubsetCsvPath = fullfile(tmpDir, "X_ecfp1024_subset.csv");
yCsvPath = fullfile(tmpDir, "y_valid.csv");
writematrix(X2048, x2048CsvPath);
writematrix(X1024, x1024CsvPath);
writematrix(X1024Subset, x1024SubsetCsvPath);
writematrix(y, yCsvPath);

meta = struct( ...
    "seed_list", seedList, ...
    "run_mode", runMode, ...
    "wu_reference_rmse", wuRefRmse, ...
    "n_valid", nValid, ...
    "main_n_bits", mainNBits, ...
    "source_n_bits_expected", sourceNBits, ...
    "main_n_estimators", mainNTrees, ...
    "main_min_leaf_size", mainMinLeaf);

resultJson = pyrun([ ...
    "exec(open(script_path).read()); " ...
    "result_json = run_primary_check(x2048_csv_path, x1024_csv_path, x1024_subset_csv_path, y_csv_path, meta_json, source_manifest_json)"], ...
    "result_json", ...
    script_path=fullfile(thisDir, "rp07_primary_source_check.py"), ...
    x2048_csv_path=x2048CsvPath, ...
    x1024_csv_path=x1024CsvPath, ...
    x1024_subset_csv_path=x1024SubsetCsvPath, ...
    y_csv_path=yCsvPath, ...
    meta_json=jsonencode(meta), ...
    source_manifest_json=jsonencode(sourceManifest));
pyRes = jsondecode(char(string(resultJson)));
if ~isfield(pyRes, "success")
    error("emk:rp07ps:pythonMalformed", "Primary-source audit returned malformed JSON.");
end
if ~pyRes.success
    error("emk:rp07ps:pythonError", "Primary-source audit failed: %s", pyRes.error);
end

experiments = pyRes.benchmark_rerun.experiments;
for i = 1:numel(experiments)
    expi = experiments(i);
    logInfo("%s: bits=%d, max_features=%s, trees=%d, min_leaf=%d", ...
        expi.label, expi.featurization.n_bits, string(expi.model.max_features), ...
        expi.model.n_estimators, expi.model.min_samples_leaf);
    logInfo("  CV OOF RMSE = %.4f +/- %.4f", ...
        expi.protocols.cv_5fold_random.rmse_oof_mean, expi.protocols.cv_5fold_random.rmse_oof_std);
    logInfo("  random 80/10/10 test RMSE = %.4f +/- %.4f", ...
        expi.protocols.random_80_10_10.rmse_test_mean, expi.protocols.random_80_10_10.rmse_test_std);
    logInfo("  delta(test - Wu ref %.2f) = %+.4f", ...
        wuRefRmse, expi.comparisons.split_test_minus_wu_ref.mean_diff);
end

pairedComparisons = buildPairedComparisons_(experiments);
logInfo("Sequential paired comparisons on random 80/10/10 test RMSE:");
compNames = fieldnames(pairedComparisons.random_80_10_10_test_sequential);
for i = 1:numel(compNames)
    c = pairedComparisons.random_80_10_10_test_sequential.(compNames{i});
    logInfo("  %s: mean diff = %+.4f, p=%.4f, Holm=%.4f, Bonferroni=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
        compNames{i}, c.mean_diff, c.p_two_sided, c.p_holm, c.p_bonferroni, c.ci95_low, c.ci95_high);
end
logInfo("Sequential paired comparisons on 5-fold CV OOF RMSE:");
cvCompNames = fieldnames(pairedComparisons.cv_5fold_oof_sequential);
for i = 1:numel(cvCompNames)
    c = pairedComparisons.cv_5fold_oof_sequential.(cvCompNames{i});
    logInfo("  %s: mean diff = %+.4f, p=%.4f, Holm=%.4f, Bonferroni=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
        cvCompNames{i}, c.mean_diff, c.p_two_sided, c.p_holm, c.p_bonferroni, c.ci95_low, c.ci95_high);
end
logInfo("Endpoint summary (not part of the multiple-comparison family):");
logInfo("  test A_vs_E: mean diff = %+.4f, p=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
    pairedComparisons.random_80_10_10_test_endpoint.A_vs_E.mean_diff, ...
    pairedComparisons.random_80_10_10_test_endpoint.A_vs_E.p_two_sided, ...
    pairedComparisons.random_80_10_10_test_endpoint.A_vs_E.ci95_low, ...
    pairedComparisons.random_80_10_10_test_endpoint.A_vs_E.ci95_high);
logInfo("  cv   A_vs_E: mean diff = %+.4f, p=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
    pairedComparisons.cv_5fold_oof_endpoint.A_vs_E.mean_diff, ...
    pairedComparisons.cv_5fold_oof_endpoint.A_vs_E.p_two_sided, ...
    pairedComparisons.cv_5fold_oof_endpoint.A_vs_E.ci95_low, ...
    pairedComparisons.cv_5fold_oof_endpoint.A_vs_E.ci95_high);

if isfield(pyRes, "bit_reduction_sensitivity")
    sens = pyRes.bit_reduction_sensitivity;
    regenVsSubsetTest = oneSampleStats_( ...
        double(sens.regenerated_1024.protocols.random_80_10_10.rmse_test_per_seed(:)) - ...
        double(sens.subset_projected_1024.protocols.random_80_10_10.rmse_test_per_seed(:)));
    regenVsSubsetCv = oneSampleStats_( ...
        double(sens.regenerated_1024.protocols.cv_5fold_random.rmse_oof_per_seed(:)) - ...
        double(sens.subset_projected_1024.protocols.cv_5fold_random.rmse_oof_per_seed(:)));
    logInfo("Bit-reduction sensitivity (regenerated vs subset-projected 1024-bit):");
    logInfo("  regenerated 1024: test RMSE = %.4f +/- %.4f", ...
        sens.regenerated_1024.protocols.random_80_10_10.rmse_test_mean, ...
        sens.regenerated_1024.protocols.random_80_10_10.rmse_test_std);
    logInfo("  subset 1024:      test RMSE = %.4f +/- %.4f", ...
        sens.subset_projected_1024.protocols.random_80_10_10.rmse_test_mean, ...
        sens.subset_projected_1024.protocols.random_80_10_10.rmse_test_std);
    logInfo("  regenerated - subset (test): mean diff = %+.4f, p=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
        regenVsSubsetTest.mean_diff, regenVsSubsetTest.p_two_sided, ...
        regenVsSubsetTest.ci95_low, regenVsSubsetTest.ci95_high);
    logInfo("  regenerated - subset (CV OOF): mean diff = %+.4f, p=%.4f, 95%% CI=[%+.4f, %+.4f]", ...
        regenVsSubsetCv.mean_diff, regenVsSubsetCv.p_two_sided, ...
        regenVsSubsetCv.ci95_low, regenVsSubsetCv.ci95_high);
    sens.random_80_10_10_test.regenerated_minus_subset = regenVsSubsetTest;
    sens.cv_5fold_oof.regenerated_minus_subset = regenVsSubsetCv;
    pyRes.bit_reduction_sensitivity = sens;
end

%% Section 4: Save summary
logSection("RP07-PS", "Section 4: Save summary", "Primary-source audit plus benchmark-like rerun");

summary = struct( ...
    "dataset", struct( ...
        "csv_path", csvPath, ...
        "dataset_sha256", sha256, ...
        "n_rows_total", nTotal, ...
        "n_rows_valid_smiles", nValid, ...
        "columns", {cellstr(tbl.Properties.VariableNames)}), ...
    "fetch_status", fetchStatus, ...
    "main_run_lock_comparison", mainLockInfo, ...
    "run_mode", runMode, ...
    "source_audit", pyRes.source_audit, ...
    "seed_policy", pyRes.seed_policy, ...
    "benchmark_rerun", pyRes.benchmark_rerun, ...
    "paired_comparisons", pairedComparisons, ...
    "bit_reduction_sensitivity", pyRes.bit_reduction_sensitivity, ...
    "interpretation", pyRes.interpretation);

runDir = makeRunDir("Prefix", "rp07_primary_source_check_" + lower(runMode));
fid = fopen(fullfile(runDir, "primary_source_summary.json"), "w");
if fid == -1
    error("emk:rp07ps:fopenFailed", "Cannot open primary_source_summary.json for writing.");
end
fprintf(fid, "%s\n", jsonencode(summary, "PrettyPrint", true));
fclose(fid);

expLabels = strings(numel(experiments), 1);
expBits = zeros(numel(experiments), 1);
expTrees = zeros(numel(experiments), 1);
expLeaf = zeros(numel(experiments), 1);
expCvRmse = zeros(numel(experiments), 1);
expSplitRmse = zeros(numel(experiments), 1);
expWuDelta = zeros(numel(experiments), 1);
for i = 1:numel(experiments)
    expLabels(i) = string(experiments(i).label);
    expBits(i) = experiments(i).featurization.n_bits;
    expTrees(i) = experiments(i).model.n_estimators;
    expLeaf(i) = experiments(i).model.min_samples_leaf;
    expCvRmse(i) = experiments(i).protocols.cv_5fold_random.rmse_oof_mean;
    expSplitRmse(i) = experiments(i).protocols.random_80_10_10.rmse_test_mean;
    expWuDelta(i) = experiments(i).comparisons.split_test_minus_wu_ref.mean_diff;
end
experimentTbl = table(expLabels, expBits, expTrees, expLeaf, expCvRmse, expSplitRmse, expWuDelta, ...
    VariableNames=["Label","NBits","NEstimators","MinLeaf","RMSE_CV_OOF_Mean","RMSE_Test_80_10_10_Mean","Delta_TestMinusWu"]);
writetable(experimentTbl, fullfile(runDir, "primary_source_experiments.csv"));
logInfo("Primary-source summary saved: %s", fullfile(runDir, "primary_source_summary.json"));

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
        error("emk:rp07ps:batchMorganFP_:lengthMismatch", ...
            "Fingerprint transfer failed: expected %d bits, got %d.", n*nBits, numel(allBits));
    end
    X = double(reshape(allBits, nBits, n)');
end

function out = findLatestMainLock_(currentSha256)
    listing = dir(fullfile("result", "runs", "*_rp07_lipophilicity", "lock_snapshot.json"));
    out = struct( ...
        "found", false, ...
        "lock_snapshot_path", "", ...
        "dataset_sha256", "", ...
        "dataset_sha256_match", false);
    if isempty(listing)
        return
    end
    dirNames = strings(numel(listing), 1);
    for i = 1:numel(listing)
        [~, dirNames(i)] = fileparts(listing(i).folder);
    end
    [~, order] = sort(cellstr(dirNames));
    idx = order(end);
    lockPath = fullfile(listing(idx).folder, listing(idx).name);
    lockData = jsondecode(fileread(lockPath));
    lockSha = "";
    if isfield(lockData, "dataset_sha256")
        lockSha = string(lockData.dataset_sha256);
    end
    out.found = true;
    out.lock_snapshot_path = lockPath;
    out.dataset_sha256 = lockSha;
    out.dataset_sha256_match = strcmpi(lockSha, currentSha256);
end

function hex = sha256File_(filePath)
    md = java.security.MessageDigest.getInstance("SHA-256");
    fis = java.io.FileInputStream(java.io.File(filePath));
    cleanup = onCleanup(@() fis.close());
    dis = java.security.DigestInputStream(fis, md);
    while dis.read() ~= -1
    end
    bytes = typecast(md.digest(), "uint8");
    hex = lower(reshape(dec2hex(bytes, 2).', 1, []));
end

function out = buildPairedComparisons_(experiments)
    labels = strings(numel(experiments), 1);
    testSeries = cell(numel(experiments), 1);
    cvSeries = cell(numel(experiments), 1);
    for i = 1:numel(experiments)
        labels(i) = string(experiments(i).label);
        testSeries{i} = double(experiments(i).protocols.random_80_10_10.rmse_test_per_seed(:));
        cvSeries{i} = double(experiments(i).protocols.cv_5fold_random.rmse_oof_per_seed(:));
    end

    out = struct( ...
        "random_80_10_10_test_sequential", applyMultipleComparisonCorrection_(struct( ...
            "A_vs_B", pairedStats_(testSeries{idx_("A_main_exact")}, testSeries{idx_("B_max_features_only")}), ...
            "B_vs_C", pairedStats_(testSeries{idx_("B_max_features_only")}, testSeries{idx_("C_bits_only_1024")}), ...
            "C_vs_D", pairedStats_(testSeries{idx_("C_bits_only_1024")}, testSeries{idx_("D_bits_and_trees")}), ...
            "D_vs_E", pairedStats_(testSeries{idx_("D_bits_and_trees")}, testSeries{idx_("E_full_benchmark_like")}))), ...
        "cv_5fold_oof_sequential", applyMultipleComparisonCorrection_(struct( ...
            "A_vs_B", pairedStats_(cvSeries{idx_("A_main_exact")}, cvSeries{idx_("B_max_features_only")}), ...
            "B_vs_C", pairedStats_(cvSeries{idx_("B_max_features_only")}, cvSeries{idx_("C_bits_only_1024")}), ...
            "C_vs_D", pairedStats_(cvSeries{idx_("C_bits_only_1024")}, cvSeries{idx_("D_bits_and_trees")}), ...
            "D_vs_E", pairedStats_(cvSeries{idx_("D_bits_and_trees")}, cvSeries{idx_("E_full_benchmark_like")}))), ...
        "random_80_10_10_test_endpoint", struct( ...
            "A_vs_E", pairedStats_(testSeries{idx_("A_main_exact")}, testSeries{idx_("E_full_benchmark_like")})), ...
        "cv_5fold_oof_endpoint", struct( ...
            "A_vs_E", pairedStats_(cvSeries{idx_("A_main_exact")}, cvSeries{idx_("E_full_benchmark_like")})));

    function idx = idx_(label)
        idx = find(labels == label, 1, "first");
        if isempty(idx)
            error("emk:rp07ps:missingExperiment", "Missing experiment label: %s", label);
        end
    end
end

function out = applyMultipleComparisonCorrection_(in)
    out = in;
    names = fieldnames(in);
    m = numel(names);
    p = zeros(m, 1);
    for i = 1:m
        p(i) = in.(names{i}).p_two_sided;
    end
    bonf = min(p * m, 1);

    [pSorted, sortIdx] = sort(p);
    holmSorted = zeros(m, 1);
    runningMax = 0;
    for i = 1:m
        candidate = (m - i + 1) * pSorted(i);
        runningMax = max(runningMax, candidate);
        holmSorted(i) = min(runningMax, 1);
    end
    holm = zeros(m, 1);
    holm(sortIdx) = holmSorted;

    for i = 1:m
        out.(names{i}).multiple_comparison_family = "AB_BC_CD_DE_same_seed_panel";
        out.(names{i}).multiple_comparison_method_note = ...
            "Two-sided paired t-tests across the same seed panel; Holm and Bonferroni adjusted p-values are reported for the 4 sequential stage comparisons only.";
        out.(names{i}).p_bonferroni = bonf(i);
        out.(names{i}).p_holm = holm(i);
        out.(names{i}).n_family_tests = m;
    end
end

function out = pairedStats_(a, b)
    out = oneSampleStats_(double(a(:) - b(:)));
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
