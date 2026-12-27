% rp09_qed.m  RP09: QED Descriptor Validation (ChEMBL Oral Drugs)
%
% Re-assesses the Bickerton et al. (2012) QED workflow using a frozen
% modern ChEMBL oral-drug CSV. The script now separates:
%   Tier 1: implementation sanity (PASS/FAIL)
%   Tier 2: descriptive statistics on the frozen dataset (report only)
%   Tier 3: paper-level reproduction claim (UNVERIFIED unless independently
%           reproduced)
%
%   Output: result/runs/rp09_qed_<ts>/
%     metrics.json          -- Tier 1/2/3 status plus descriptive metrics
%     qed_distribution.png  -- QED histogram of the frozen oral-drug set
%     failure_records.csv   -- all non-ok molecules from the batch path
%     lock_snapshot.json    -- RF02 version lock
%
% Run: Ctrl+Enter in MATLAB with project root as CWD.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp09_qed.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
usingWhichFallback_ = false;
if isempty(thisDir)
    thisDir = fileparts(which("rp09_qed.m"));
    usingWhichFallback_ = true;
end
if isempty(thisDir)
    error("emk:rp09:unknownPath", ...
        "Cannot resolve script location. Run from the MATLAB Editor or add repro/rp09_qed to the path.");
end
cd(fullfile(thisDir, "..", ".."));
projectRoot = pwd;
addpath(genpath("src"));
addpath(thisDir);   % sha256TextFile_ (ADR-021)

logSection("RP09", "Section 0: Setup", "QED ChEMBL Oral Drugs Baseline");
if usingWhichFallback_
    logWarn("RP09: thisDir resolved via which() fallback -- verify: %s", thisDir);
end

% Step 0 blocker: Figure 1 caption on the Nature article page states
% "771 orally absorbed small molecule drugs". RP09 uses that as the current
% paper-count reference until a fuller PDF/supplement audit is added.
lockTemplate = jsondecode(fileread(fullfile(thisDir, "lock_template.json")));

% Default is frozen-data execution. Set true only for a deliberate refresh.
RP09_REFRESH_DATASET = resolveRefreshFlag_();
FROZEN_DATASET_PATH = fullfile(projectRoot, lockTemplate.dataset.frozen_csv_path);

emk.setup.initPython();
emk.mol.fromSmiles("C");
snap = emk.setup.snapshot();

%% Section 1: Load Frozen Dataset
logSection("RP09", "Section 1: Load Frozen Dataset", "QED ChEMBL Oral Drugs Baseline");

if RP09_REFRESH_DATASET
    refreshDir = fullfile(projectRoot, "data", "benchmark", "refresh");
    datasetPath = fullfile(refreshDir, "chembl_oral_drugs.csv");
    tbl = emk.dataset.chemblOralDrugs( ...
        "CacheDir", refreshDir, ...
        "ForceDownload", true);
    datasetSource = "live_refresh";
else
    datasetPath = FROZEN_DATASET_PATH;
    if ~isfile(FROZEN_DATASET_PATH)
        error("emk:rp09:frozenDatasetMissing", ...
            "Frozen dataset not found: %s", FROZEN_DATASET_PATH);
    end
    tbl = readtable(FROZEN_DATASET_PATH, ...
        "TextType", "string", ...
        "VariableNamingRule", "preserve");
    datasetSource = "frozen_csv";
end

datasetMeta = buildDatasetMeta_(tbl, datasetPath, datasetSource, lockTemplate);
validateDatasetMeta_(datasetMeta);
logInfo("RP09: loaded %d oral drugs from %s", height(tbl), datasetSource);

%% Section 2: Batch QED Computation
logSection("RP09", "Section 2: Batch QED Computation", "QED ChEMBL Oral Drugs Baseline");

if ~exist("tbl", "var") || isempty(tbl)
    error("emk:rp09:missingVar", "Run Section 1 first (tbl is required).");
end

coreScript = fullfile(thisDir, "rp09_qed_core.py");
smilesChar = reshape(cellstr(tbl.SMILES), 1, []);
pySmiles = py.list(smilesChar);

logInfo("RP09: computing QED for %d molecules via single batch IPC call ...", numel(smilesChar));
resultJson = pyrunfile(coreScript, "result_json", smiles_list=pySmiles);
if isa(resultJson, "py.NoneType")
    error("emk:rp09:pythonNull", ...
        "rp09_qed_core.py returned None. Verify smiles_list injection and Python errors.");
end
res = jsondecode(char(py.str(resultJson)));

if isfield(res, "success") && ~res.success
    error("emk:rp09:pythonError", ...
        "rp09_qed_core.py failed:%sTraceback:%s", newline + string(res.error) + newline + newline, ...
        string(res.traceback));
end

records = normalizeRecords_(res.records);
validateBatchResult_(records, res, numel(smilesChar));

[statusSummary, qedScores, failureTbl] = summarizeBatchRecords_(records, tbl);
qedValid = qedScores(statusSummary.statuses == "ok");
if isempty(qedValid)
    error("emk:rp09:noValidQED", "No valid QED scores were produced.");
end
if any(isnan(qedValid))
    error("emk:rp09:validContainsNaN", "Tier 2 valid QED vector contains NaN.");
end

qedMean = mean(qedValid);
qedMedian = median(qedValid);
qedStd = std(qedValid);
fracDrugLike = mean(qedValid > 0.67);

statusBias = struct( ...
    "qed_nan", summarizeStatusBias_(tbl, statusSummary.statuses, "qed_nan"), ...
    "parse_fail", summarizeStatusBias_(tbl, statusSummary.statuses, "parse_fail"));

logInfo("RP09: ok=%d  empty=%d  parse_fail=%d  qed_nan=%d  exception=%d", ...
    statusSummary.counts.ok, statusSummary.counts.empty, statusSummary.counts.parse_fail, ...
    statusSummary.counts.qed_nan, statusSummary.counts.exception);
logInfo("QED stats: mean=%.4f  median=%.4f  std=%.4f  frac>0.67=%.3f", ...
    qedMean, qedMedian, qedStd, fracDrugLike);

%% Section 3: Tiered Validation
logSection("RP09", "Section 3: Tiered Validation", "QED ChEMBL Oral Drugs Baseline");

if ~exist("coreScript", "var") || ~exist("statusSummary", "var")
    error("emk:rp09:missingVar", "Run Section 2 first.");
end

tier1 = runTier1Validation_(coreScript, lockTemplate.tier1_criteria);
tier2 = struct( ...
    "status", "OBSERVED", ...
    "dataset_source", datasetMeta.source, ...
    "dataset_sha256", datasetMeta.sha256, ...
    "n_total", datasetMeta.row_count, ...
    "n_valid_qed", numel(qedValid), ...
    "qed_mean", qedMean, ...
    "qed_median", qedMedian, ...
    "qed_std", qedStd, ...
    "frac_drug_like", fracDrugLike, ...
    "qed_threshold", 0.67);
tier3 = struct( ...
    "status", "UNVERIFIED", ...
    "paper_count_reference", lockTemplate.paper_primary_source_check.figure_1_population_count, ...
    "paper_count_source", lockTemplate.paper_primary_source_check.figure_1_population_count_source, ...
    "paper_count_source_url", lockTemplate.paper_primary_source_check.figure_1_population_count_url, ...
    "random_chembl_mean_status", lockTemplate.paper_primary_source_check.random_chembl_mean_status, ...
    "distribution_shape_status", "UNVERIFIED", ...
    "note", "Random-ChEMBL comparison and full distribution-shape agreement are not independently reproduced in RP09.");

logInfo("Tier 1 implementation sanity: %s", statusStr_(tier1.pass));
logInfo("Tier 2 descriptive statistics: OBSERVED");
logWarn("Tier 3 paper-level reproduction claim: %s", tier3.status);

%% Section 4: Distribution Preparation
logSection("RP09", "Section 4: Distribution Preparation", "QED ChEMBL Oral Drugs Baseline");

if ~exist("qedValid", "var")
    error("emk:rp09:missingVar", "Run Section 2 first (qedValid required).");
end

edges = 0:0.05:1.0;
counts = histcounts(qedValid, edges);
binCenters = edges(1:end-1) + 0.025;

%% Section 5: Save Results
logSection("RP09", "Section 5: Save Results", "QED ChEMBL Oral Drugs Baseline");

if ~exist("snap", "var")
    error("emk:rp09:missingVar", "Run Section 0 first (snap required).");
end
if ~exist("counts", "var") || ~exist("tier1", "var") || ~exist("tier2", "var") || ~exist("tier3", "var")
    error("emk:rp09:missingVar", "Run Sections 2-4 first.");
end

runDir = makeRunDir("Prefix", "rp09_qed");
if isempty(runDir) || ~isfolder(runDir)
    error("emk:rp09:runDirFailed", ...
        "makeRunDir returned an invalid or non-existent path: '%s'", runDir);
end

fig = figure("Name", "RP09 QED: Frozen ChEMBL Oral Drug Distribution");
bar(binCenters, counts, 1.0, "FaceColor", [0.2, 0.45, 0.7], "EdgeColor", "none");
hold on;
xline(0.67, "r--", "LineWidth", 1.5, "DisplayName", "QED = 0.67");
xline(qedMean, "k-", "LineWidth", 1.5, "DisplayName", sprintf("mean = %.3f", qedMean));
xline(qedMedian, "k:", "LineWidth", 1.5, "DisplayName", sprintf("median = %.3f", qedMedian));
xlabel("QED Score");
ylabel("Count");
title(sprintf("QED Distribution - Frozen ChEMBL Oral Drugs (n=%d valid)", numel(qedValid)));
legend("Location", "NorthWest");
xlim([0, 1]);
saveas(fig, fullfile(runDir, "qed_distribution.png"));
close(fig);

metrics = struct( ...
    "repro_id", "rp09_qed", ...
    "run_date", char(datetime("now", "Format", "yyyy-MM-dd")), ...
    "dataset", datasetMeta, ...
    "status_counts", statusSummary.counts, ...
    "tier1", tier1, ...
    "tier2", tier2, ...
    "tier3", tier3, ...
    "status_bias", statusBias, ...
    "paper_primary_source_check", lockTemplate.paper_primary_source_check);

writeJson_(fullfile(runDir, "metrics.json"), metrics);

writetable(failureTbl, fullfile(runDir, "failure_records.csv"));

snap.run_date = metrics.run_date;
snap.run_dir = runDir;
snap.rp09_tier1_pass = tier1.pass;
snap.rp09_tier3_status = tier3.status;
snap.rp09_dataset_sha256 = datasetMeta.sha256;
emk.setup.lockfile(snap, fullfile(runDir, "lock_snapshot.json"));

if tier1.pass
    logInfo("==> RP09 IMPLEMENTATION STATUS: PASS  (run_dir=%s)", runDir);
else
    logWarn("==> RP09 IMPLEMENTATION STATUS: FAIL  (run_dir=%s)", runDir);
end
logWarn("==> RP09 PAPER-LEVEL STATUS: %s", tier3.status);

% =========================================================================
function tier1 = runTier1Validation_(coreScript, tier1Criteria)
    validCases = tier1Criteria.reference_valid_cases;
    invalidCases = tier1Criteria.reference_invalid_cases;
    validNames = string({validCases.name})';
    validSmiles = string({validCases.smiles})';
    invalidNames = string({invalidCases.name})';
    invalidSmiles = string({invalidCases.smiles})';
    expectedInvalidStatuses = string({invalidCases.expected_status})';

    if numel(validSmiles) < double(tier1Criteria.reference_valid_count_min)
        error("emk:rp09:tier1CriteriaInvalid", ...
            "Tier 1 valid reference set has %d entries, below required minimum %d.", ...
            numel(validSmiles), double(tier1Criteria.reference_valid_count_min));
    end

    allNames = [validNames; invalidNames];
    allSmiles = [validSmiles; invalidSmiles];
    pySmiles = py.list(reshape(cellstr(allSmiles), 1, []));

    resultJson = pyrunfile(coreScript, "result_json", smiles_list=pySmiles);
    res = jsondecode(char(py.str(resultJson)));
    if isfield(res, "success") && ~res.success
        error("emk:rp09:tier1PythonError", ...
            "Tier 1 batch validation failed:%sTraceback:%s", newline + string(res.error) + newline + newline, ...
            string(res.traceback));
    end

    records = normalizeRecords_(res.records);
    validateBatchResult_(records, res, numel(allSmiles));
    tol = double(tier1Criteria.batch_wrapper_abs_tol);

    batchStatus = strings(numel(records), 1);
    batchQed = nan(numel(records), 1);
    batchMsg = strings(numel(records), 1);
    for i = 1:numel(records)
        batchStatus(i) = string(records(i).status);
        batchMsg(i) = string(records(i).message);
        if ~isempty(records(i).qed)
            batchQed(i) = double(records(i).qed);
        end
    end

    qedModule = py.importlib.import_module("rdkit.Chem.QED");
    wrapperQed = nan(numel(validSmiles), 1);
    absDiff = nan(numel(validSmiles), 1);
    for i = 1:numel(validSmiles)
        mol = emk.mol.fromSmiles(validSmiles(i));
        wrapperQed(i) = double(qedModule.qed(mol));   % direct RDKit call (ADR-017)
        absDiff(i) = abs(wrapperQed(i) - batchQed(i));
    end

    validStatusPass = all(batchStatus(1:numel(validSmiles)) == "ok");
    invalidStatusPass = all(batchStatus(numel(validSmiles)+1:end) == expectedInvalidStatuses);
    parityPass = all(absDiff <= tol);
    tier1.pass = validStatusPass && invalidStatusPass && parityPass;
    tier1.abs_tol = tol;
    tier1.reference_names = cellstr(allNames(:));
    tier1.batch_status = cellstr(batchStatus);
    tier1.batch_message = cellstr(batchMsg);
    tier1.batch_qed = batchQed;
    tier1.wrapper_qed = wrapperQed;
    tier1.abs_diff = absDiff;
    tier1.valid_status_pass = validStatusPass;
    tier1.invalid_status_pass = invalidStatusPass;
    tier1.parity_pass = parityPass;
end

function datasetMeta = buildDatasetMeta_(tbl, csvPath, datasetSource, lockTemplate)
    actualHash = sha256TextFile_(csvPath);   % CRLF-normalized (ADR-021)
    expectedHash = string(lockTemplate.dataset.frozen_csv_sha256);
    datasetMeta = struct( ...
        "source", datasetSource, ...
        "csv_path", relPath_(csvPath), ...
        "sha256", actualHash, ...
        "row_count", height(tbl), ...
        "unique_smiles", numel(unique(tbl.SMILES)), ...
        "unique_chembl_id", numel(unique(tbl.ChemblID)), ...
        "duplicate_smiles", height(tbl) - numel(unique(tbl.SMILES)), ...
        "duplicate_chembl_id", height(tbl) - numel(unique(tbl.ChemblID)), ...
        "paper_count_reference", lockTemplate.paper_primary_source_check.figure_1_population_count, ...
        "paper_count_source", lockTemplate.paper_primary_source_check.figure_1_population_count_source, ...
        "frozen_csv_sha256_expected", expectedHash, ...
        "hash_match_expected", strcmpi(actualHash, expectedHash));
end

function validateDatasetMeta_(datasetMeta)
    if datasetMeta.source == "frozen_csv" && ~datasetMeta.hash_match_expected
        error("emk:rp09:datasetHashMismatch", ...
            "Frozen dataset SHA256 mismatch. Expected %s but found %s for %s.", ...
            datasetMeta.frozen_csv_sha256_expected, datasetMeta.sha256, datasetMeta.csv_path);
    end
end

function [summary, qedScores, failureTbl] = summarizeBatchRecords_(records, tbl)
    n = numel(records);
    statuses = strings(n, 1);
    qedScores = nan(n, 1);
    messages = strings(n, 1);
    rawSmiles = strings(n, 1);

    for i = 1:n
        statuses(i) = string(records(i).status);
        messages(i) = string(records(i).message);
        rawSmiles(i) = string(records(i).smiles);
        if ~isempty(records(i).qed)
            qedScores(i) = double(records(i).qed);
        end
    end

    allowed = ["ok", "empty", "parse_fail", "qed_nan", "exception"];
    counts = countStatuses_(statuses, allowed);
    summary = struct("statuses", statuses, "counts", counts);

    failureMask = statuses ~= "ok";
    failureTbl = table( ...
        tbl.ChemblID(failureMask), ...
        tbl.PrefName(failureMask), ...
        tbl.SMILES(failureMask), ...
        rawSmiles(failureMask), ...
        statuses(failureMask), ...
        messages(failureMask), ...
        'VariableNames', {'ChemblID', 'PrefName', 'TableSMILES', 'PythonSMILES', 'Status', 'Message'});
end

function validateBatchResult_(records, res, expectedTotal)
    if ~isstruct(records)
        error("emk:rp09:invalidRecords", "Python records payload is not a struct array.");
    end
    if numel(records) ~= expectedTotal
        error("emk:rp09:countMismatch", ...
            "Python returned %d records for %d requested molecules.", numel(records), expectedTotal);
    end
    if double(res.n_total) ~= expectedTotal
        error("emk:rp09:countMismatch", ...
            "Python n_total=%d but expected %d.", double(res.n_total), expectedTotal);
    end

    allowed = ["ok", "empty", "parse_fail", "qed_nan", "exception"];
    matlabCounts = countStatuses_(string({records.status})', allowed);
    pythonCounts = struct( ...
        "ok", double(res.status_counts.ok), ...
        "empty", double(res.status_counts.empty), ...
        "parse_fail", double(res.status_counts.parse_fail), ...
        "qed_nan", double(res.status_counts.qed_nan), ...
        "exception", double(res.status_counts.exception));

    fields = fieldnames(matlabCounts);
    total = 0;
    for i = 1:numel(fields)
        f = fields{i};
        total = total + matlabCounts.(f);
        if matlabCounts.(f) ~= pythonCounts.(f)
            error("emk:rp09:countMismatch", ...
                "Status count mismatch for %s: MATLAB=%d, Python=%d.", ...
                f, matlabCounts.(f), pythonCounts.(f));
        end
    end
    if total ~= expectedTotal
        error("emk:rp09:countMismatch", ...
            "Status counts sum to %d but expected %d.", total, expectedTotal);
    end
end

function counts = countStatuses_(statuses, allowed)
    counts = struct();
    for i = 1:numel(allowed)
        key = char(allowed(i));
        counts.(key) = sum(statuses == allowed(i));
    end
end

function out = normalizeRecords_(records)
    if isempty(records)
        out = struct('index', {}, 'smiles', {}, 'status', {}, 'qed', {}, 'message', {});
        return;
    end
    if isstruct(records)
        out = records(:);
        return;
    end
    error("emk:rp09:invalidRecords", "Python records payload has unsupported type.");
end

function summary = summarizeStatusBias_(tbl, statuses, targetStatus)
    targetStatus = string(targetStatus);
    mask = statuses == targetStatus;
    summary = struct( ...
        "status", targetStatus, ...
        "count", sum(mask), ...
        "mean_mol_weight", NaN, ...
        "median_mol_weight", NaN, ...
        "mean_smiles_length", NaN, ...
        "median_smiles_length", NaN, ...
        "fraction_with_fragment_separator", NaN, ...
        "fraction_with_chirality_marker", NaN);
    if ~any(mask)
        return;
    end

    smilesSubset = tbl.SMILES(mask);
    summary.mean_smiles_length = mean(strlength(smilesSubset));
    summary.median_smiles_length = median(double(strlength(smilesSubset)));
    summary.fraction_with_fragment_separator = mean(contains(smilesSubset, "."));
    summary.fraction_with_chirality_marker = mean(contains(smilesSubset, "@"));

    if targetStatus ~= "qed_nan"
        return;
    end

    mw = nan(sum(mask), 1);
    hit = find(mask);
    for i = 1:numel(hit)
        mol = emk.mol.fromSmiles(tbl.SMILES(hit(i)));
        mw(i) = emk.descriptor.calculate(mol, "MolWt").MolWt;
    end
    summary.mean_mol_weight = mean(mw, "omitnan");
    summary.median_mol_weight = median(mw, "omitnan");
end

function writeJson_(pathStr, data)
    fid = fopen(pathStr, "w", "n", "UTF-8");
    if fid == -1
        error("emk:rp09:fopenFailed", "Cannot open for writing: %s", pathStr);
    end
    cleanupObj = onCleanup(@() fclose(fid));
    fprintf(fid, "%s\n", jsonencode(data, "PrettyPrint", true));
end

function tf = parseLogicalEnv_(rawValue, defaultValue)
    if nargin < 2
        defaultValue = false;
    end
    if isempty(rawValue)
        tf = defaultValue;
        return;
    end
    normalized = lower(strtrim(string(rawValue)));
    tf = any(normalized == ["1", "true", "yes", "on"]);
end

function tf = resolveRefreshFlag_()
    rawPrimary = getenv("RP09_REFRESH_DATASET");
    rawLegacy = getenv("EMK_RP09_REFRESH_DATASET");

    hasPrimary = ~isempty(rawPrimary);
    hasLegacy = ~isempty(rawLegacy);

    if hasPrimary && hasLegacy
        tfPrimary = parseLogicalEnv_(rawPrimary, false);
        tfLegacy = parseLogicalEnv_(rawLegacy, false);
        if tfPrimary ~= tfLegacy
            error("emk:rp09:conflictingEnv", ...
                "Conflicting environment variables: RP09_REFRESH_DATASET=%s, EMK_RP09_REFRESH_DATASET=%s.", ...
                string(rawPrimary), string(rawLegacy));
        end
        tf = tfPrimary;
        return;
    end

    if hasPrimary
        tf = parseLogicalEnv_(rawPrimary, false);
        return;
    end

    if hasLegacy
        logWarn("RP09: legacy env var EMK_RP09_REFRESH_DATASET is deprecated; use RP09_REFRESH_DATASET instead.");
        tf = parseLogicalEnv_(rawLegacy, false);
        return;
    end

    tf = false;
end

function rel = relPath_(absPath)
    rel = string(absPath);
    root = string(pwd);
    if startsWith(rel, root)
        rel = extractAfter(rel, strlength(root) + 1);
        rel = strrep(rel, "\", "/");
    end
end

function s = statusStr_(tf)
    if tf
        s = "PASS";
    else
        s = "FAIL";
    end
end
