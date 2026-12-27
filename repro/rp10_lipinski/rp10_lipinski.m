% rp10_lipinski.m  RP10: Lipinski Rule of 5 Filter Validation (ChEMBL Oral Drugs)
%
% Reproduces the Lipinski et al. (2001) headline finding that the majority
% of oral drugs satisfy the Rule of Five (Ro5) under the relaxed (<=1
% violation) interpretation. Applies emk.filter.lipinski() to ChEMBL oral
% small molecules and measures pass rates under strict
% (0 violations) and relaxed (<=1 violation) interpretations.
%
%   Filter:  emk.filter.lipinski() -- pure MATLAB, no Python required for filtering
%   Descriptors: rp10_lipinski_core.py
%                (largest-fragment MW/LogP + traditional Lipinski HBD/HBA
%                 via RDKit, single IPC)
%   RF03:    n_valid >= 500, pass_rate_relaxed >= 0.80
%            (conservative proxy threshold for the Lipinski WDI headline claim)
%   Cat C:   aspirin (MW=180.16, LogP=1.31, HBD=1, HBA=4) has Violations_Ro5 = 0
%
%   Output: result/runs/rp10_lipinski_<ts>/
%     metrics.json               -- n_valid, pass rates, violation counts, RF03 pass
%     violation_distribution.png -- bar chart of 0..4 violation counts
%     lock_snapshot.json         -- RF02 version lock
%
% Run: Ctrl+Enter in MATLAB with project root as CWD.

%% Section 0: Setup
thisDir = fileparts(mfilename("fullpath"));
if ~isfile(fullfile(thisDir, "rp10_lipinski.m")) && matlab.desktop.editor.isEditorAvailable
    % Run Section: mfilename points to a temporary file; use the file in the Editor.
    thisDir = fileparts(matlab.desktop.editor.getActiveFilename);
end
if ~isempty(thisDir)
    cd(fullfile(thisDir, "..", ".."));
end
addpath(genpath("src"));
% addpath above guarantees src/util/ log helpers (logSection, logInfo, logWarn)
% are available for all subsequent sections.  This is the project-wide
% convention for repro scripts (RF01) and matches RP06-RP09.

logSection("RP10", "Section 0: Setup", "Lipinski Ro5 ChEMBL Oral Drugs");
emk.setup.initPython();
% Warmup call absorbs Python engine startup latency before batch processing.
try
    molWarmup = emk.mol.fromSmiles("C");
    clear molWarmup;
catch warmupErr
    logWarn("RP10: Python warmup failed (%s); Section 2 batch may be slower or fail", ...
        warmupErr.message);
end
snap = emk.setup.snapshot();

%% Section 1: Load ChEMBL Oral Drugs
% Requires: Section 0 (emk.setup.initPython)
logSection("RP10", "Section 1: Load ChEMBL Oral Drugs", "Lipinski Ro5 ChEMBL Oral Drugs");

drugTbl = emk.dataset.chemblOralDrugs();
logInfo("RP10: %d oral drugs loaded from ChEMBL", height(drugTbl));
datasetCsvPath = fullfile(pwd, "data", "benchmark", "chembl_oral_drugs.csv");
if ~isfile(datasetCsvPath)
    error("emk:rp10:datasetCacheMissing", ...
        "Expected cached dataset CSV not found: %s", datasetCsvPath);
end
datasetSha256 = sha256File_(datasetCsvPath);
logInfo("RP10: dataset SHA-256 = %s", datasetSha256);

%% Section 2: Batch Ro5 Descriptor Computation
% Requires: Section 0 (emk.setup.initPython), Section 1 (drugTbl)
logSection("RP10", "Section 2: Batch Ro5 Descriptor Computation", ...
    "Lipinski Ro5 ChEMBL Oral Drugs");

if ~exist("drugTbl", "var") || isempty(drugTbl)
    error("emk:rp10:missingVar", "Run Section 1 first (drugTbl is required).");
end

coreScript = fullfile(thisDir, "rp10_lipinski_core.py");
% G23: cellstr(table_col) returns N-by-1; reshape to 1-by-N for py.list().
smilesChar = reshape(cellstr(drugTbl.SMILES), 1, []);
pySmiles    = py.list(smilesChar);

logInfo("RP10: computing Ro5 descriptors for %d molecules (single IPC batch call) ...", ...
    numel(smilesChar));

resultJson = pyrunfile(coreScript, "result_json", smiles_list=pySmiles);

res = jsondecode(char(string(resultJson)));

if isfield(res, "success") && ~res.success
    error("emk:rp10:pythonError", ...
        "rp10_lipinski_core.py failed:\n%s\n\nTraceback:\n%s", ...
        res.error, res.traceback);
end
requiredFields = {"n_valid", "n_invalid", "mol_wt", "log_p", ...
    "num_h_donors", "num_h_acceptors"};
for fi = 1:numel(requiredFields)
    if ~isfield(res, requiredFields{fi})
        error("emk:rp10:missingField", ...
            "rp10_lipinski_core.py response missing required field: '%s'. " + ...
            "Possible RDKit import error or unexpected JSON format.", ...
            requiredFields{fi});
    end
end

nValid   = res.n_valid;
nInvalid = res.n_invalid;
% n_valid=0 means every SMILES failed (RDKit version mismatch or corrupted data).
% This would propagate as nValidDesc=0, passRateRelaxed=NaN, and undefined behaviour
% in emk.repro.verify(). Catch it here before the data reaches Section 3.
if nValid == 0
    error("emk:rp10:noValidMolecules", ...
        "rp10_lipinski_core.py returned n_valid=0 (n_invalid=%d out of %d total SMILES). " + ...
        "Likely cause: RDKit version mismatch or corrupted SMILES data.", ...
        nInvalid, numel(smilesChar));
end
logInfo("RP10: n_valid=%d  n_invalid=%d", nValid, nInvalid);

% Build descriptor table.
% jsondecode returns a double array when all JSON values are non-null, or a
% cell array when any value is null (Python None -> JSON null -> MATLAB []).
% parseNullable_() normalises both cases to a double column vector with NaN
% for missing entries.
molWt = parseNullable_(res.mol_wt);
logP  = parseNullable_(res.log_p);
hbd   = parseNullable_(res.num_h_donors);
hba   = parseNullable_(res.num_h_acceptors);

descTbl = table(molWt, logP, hbd, hba, ...
    VariableNames=["MolWt", "LogP", "NumHDonors", "NumHAcceptors"]);

%% Section 3: Apply Lipinski Filter
% Requires: Section 2 (descTbl, nValid)
logSection("RP10", "Section 3: Apply Lipinski Filter", "Lipinski Ro5 ChEMBL Oral Drugs");

if ~exist("descTbl", "var") || isempty(descTbl)
    error("emk:rp10:missingVar", "Run Section 2 first (descTbl is required).");
end

% Exclude rows with NaN (failed SMILES parses) before filtering.
validMask  = ~any(ismissing(descTbl), 2);
descValid  = descTbl(validMask, :);
nValidDesc = height(descValid);
logInfo("RP10: %d rows with complete Ro5 descriptors (excluded %d NaN rows)", ...
    nValidDesc, sum(~validMask));

% Consistency check: Python parse count must match MATLAB NaN-clean row count.
% nValidDesc is the canonical denominator for all subsequent rate calculations
% (passRateStrict, passRateRelaxed, violCounts).
if nValidDesc ~= nValid
    error("emk:rp10:descriptorCountMismatch", ...
        "Descriptor count mismatch: Python n_valid=%d vs MATLAB complete rows=%d. " + ...
        "Investigate parseNullable_() or rp10_lipinski_core.py for inconsistency.", ...
        nValid, nValidDesc);
end

% Apply Lipinski filter with MaxViolations=1 (our primary RF03 criterion).
% Pass_Ro5 = true means <=1 violation (relaxed Ro5).
% Violations_Ro5 counts violated criteria (0-4) regardless of MaxViolations.
filtTbl = emk.filter.lipinski(descValid, MaxViolations=1);
if height(filtTbl) ~= nValidDesc
    error("emk:rp10:filtTblHeightMismatch", ...
        "emk.filter.lipinski returned %d rows; expected nValidDesc=%d. " + ...
        "descValid rows may have been dropped internally.", ...
        height(filtTbl), nValidDesc);
end

passRateRelaxed = mean(filtTbl.Pass_Ro5);               % Pass_Ro5 reflects MaxViolations=1
passRateStrict  = mean(filtTbl.Violations_Ro5 == 0);    % strict (0 violations) derived

% Violation distribution: count of molecules with 0, 1, 2, 3, 4 violations.
violCounts = histcounts(filtTbl.Violations_Ro5, 0:5);

logInfo("RP10: Violation distribution (0..4):");
for v = 0:4
    logInfo("  %d violation(s): %5d molecules (%5.1f%%)", ...
        v, violCounts(v+1), 100 * violCounts(v+1) / nValidDesc);
end
logInfo("RP10: pass_rate_strict  (0 viol)   = %.4f  (%.1f%%)", ...
    passRateStrict,  100*passRateStrict);
logInfo("RP10: pass_rate_relaxed (<=1 viol) = %.4f  (%.1f%%)", ...
    passRateRelaxed, 100*passRateRelaxed);

%% Section 4: RF03 Verification + Cat C Sanity Check
% Requires: Section 0 (coreScript), Section 3 (nValidDesc, passRateRelaxed, filtTbl)
logSection("RP10", "Section 4: RF03 Verification + Cat C Sanity Check", ...
    "Lipinski Ro5 ChEMBL Oral Drugs");

if ~exist("passRateRelaxed","var") || ~exist("nValidDesc","var") || ~exist("coreScript","var")
    error("emk:rp10:missingVar", ...
        "Run Sections 0, 2, and 3 first (coreScript, passRateRelaxed, nValidDesc required).");
end

% Cat A -- absolute thresholds
%   n_valid >= 500: minimum reproducible dataset size
%   pass_rate_relaxed >= 0.80: conservative proxy threshold for the core
%   Lipinski headline claim that the majority of WDI oral drugs fall within
%   the relaxed (<=1 violation) criterion.
rf03crit = struct( ...
    "n_valid",           struct("lower", 500), ...
    "pass_rate_relaxed", struct("lower", 0.80));

% Cat C -- implementation sanity: aspirin descriptors computed via rp10_lipinski_core.py,
% then classified by emk.filter.lipinski().  Using Python-computed values (not hardcoded)
% validates the actual implementation round-trip, not just the reference constants.
%   Aspirin (CC(=O)Oc1ccccc1C(=O)O): expected MW<=500, LogP<=5, HBD<=5, HBA<=10 -> 0 violations.
%   MaxViolations=0 is intentional: Cat C tests strict ALL-4-criteria compliance.
aspirinJsonRaw = pyrunfile(coreScript, "result_json", ...
    smiles_list=py.list({"CC(=O)Oc1ccccc1C(=O)O"}));
aspirinDesc = jsondecode(char(string(aspirinJsonRaw)));
if ~isfield(aspirinDesc, "success") || ~aspirinDesc.success
    error("emk:rp10:catCFailed", ...
        "Cat C: aspirin descriptor computation failed: %s", aspirinDesc.error);
end
if aspirinDesc.n_valid ~= 1
    error("emk:rp10:catCFailed", ...
        "Cat C: expected n_valid=1 for aspirin SMILES, got %d", aspirinDesc.n_valid);
end
% Use parseNullable_() to handle the edge case where jsondecode returns a cell
% array (null-containing JSON array) rather than a plain double scalar, which
% would otherwise pass [] directly into table() and crash emk.filter.lipinski().
% 1-row table: emk.filter.lipinski() supports single-molecule input.
ASPIRIN_ROW = table( ...
    parseNullable_(aspirinDesc.mol_wt), ...
    parseNullable_(aspirinDesc.log_p), ...
    parseNullable_(aspirinDesc.num_h_donors), ...
    parseNullable_(aspirinDesc.num_h_acceptors), ...
    VariableNames=["MolWt", "LogP", "NumHDonors", "NumHAcceptors"]);
aspirinFilt = emk.filter.lipinski(ASPIRIN_ROW, MaxViolations=0);
catCPass    = (aspirinFilt.Violations_Ro5 == 0);

metRP10 = struct( ...
    "n_valid",           nValidDesc, ...
    "pass_rate_relaxed", passRateRelaxed);

resRP10 = emk.repro.verify(metRP10, rf03crit);

logInfo("==> Cat A:");
logInfo("    n_valid           = %d      (criterion: >= %d): %s", ...
    nValidDesc, rf03crit.n_valid.lower, ...
    statusStr_(resRP10.details.n_valid.pass));
logInfo("    pass_rate_relaxed = %.4f   (criterion: >= %.2f): %s", ...
    passRateRelaxed, rf03crit.pass_rate_relaxed.lower, ...
    statusStr_(resRP10.details.pass_rate_relaxed.pass));
logInfo("==> Cat C:");
logInfo("    aspirin Violations_Ro5=%d  (expected: 0): %s", ...
    aspirinFilt.Violations_Ro5, statusStr_(catCPass));
logInfo("==> Overall RF03: %s", statusStr_(resRP10.pass && catCPass));
disp(resRP10.report);

%% Section 5: Violation Distribution Plot
% Requires: Section 3 (violCounts, passRateStrict, passRateRelaxed, nValidDesc)
%           Section 4 (resRP10, catCPass)
logSection("RP10", "Section 5: Violation Distribution Plot", ...
    "Lipinski Ro5 ChEMBL Oral Drugs");

if ~exist("violCounts","var") || ~exist("resRP10","var") || ~exist("catCPass","var")
    error("emk:rp10:missingVar", "Run Sections 3 and 4 first.");
end

runDir = makeRunDir("Prefix", "rp10_lipinski");
if isempty(runDir)
    error("emk:rp10:makeRunDirFailed", "makeRunDir returned an empty path.");
end

fig = figure("Name", "RP10 Lipinski Ro5: Violation Distribution");
bar(0:4, violCounts, "FaceColor", [0.2, 0.45, 0.7], "EdgeColor", "none");
xlabel("Number of Ro5 Violations");
ylabel("Count");
title(sprintf("Lipinski Ro5 Violations -- ChEMBL Oral Drugs (n=%d)\nStrict 0 viol=%.1f%%   Relaxed <=1 viol=%.1f%%", ...
    nValidDesc, 100*passRateStrict, 100*passRateRelaxed));
xticks(0:4);
xticklabels({"0","1","2","3","4"});
saveas(fig, fullfile(runDir, "violation_distribution.png"));
close(fig);
logInfo("Figure saved: violation_distribution.png");

%% Section 6: Save Results
% Requires: Section 5 (runDir), Section 4 (resRP10, catCPass),
%           Section 3 (all metrics), Section 1 (drugTbl)
logSection("RP10", "Section 6: Save Results", "Lipinski Ro5 ChEMBL Oral Drugs");

if ~exist("runDir", "var") || isempty(runDir)
    error("emk:rp10:missingRunDir", "runDir is not defined. Run Section 5 first.");
end
if ~exist("resRP10","var") || ~exist("catCPass","var")
    error("emk:rp10:missingVar", "Run Section 4 first (resRP10, catCPass required).");
end
if ~exist("datasetSha256", "var") || strlength(string(datasetSha256)) == 0
    error("emk:rp10:missingVar", ...
        "Run Section 1 first (datasetSha256 from cached CSV is required).");
end

overallPass  = resRP10.pass && catCPass;
% Derive n_invalid from MATLAB count to guarantee n_valid + n_invalid == n_total in metrics.json.
% (After the Section 3 mismatch check, nInvalid from Python equals height(drugTbl)-nValidDesc,
% but we compute it explicitly here so the JSON is self-consistent without relying on that guard.)
nInvalidDesc = height(drugTbl) - nValidDesc;

metrics = struct( ...
    "n_total",              height(drugTbl), ...
    "n_valid",              nValidDesc, ...
    "n_invalid",            nInvalidDesc, ...
    "pass_rate_strict",     passRateStrict, ...
    "pass_rate_relaxed",    passRateRelaxed, ...
    "viol_count_0",         violCounts(1), ...
    "viol_count_1",         violCounts(2), ...
    "viol_count_2",         violCounts(3), ...
    "viol_count_3",         violCounts(4), ...
    "viol_count_4",         violCounts(5), ...
    "cat_c_aspirin_viol",   aspirinFilt.Violations_Ro5, ...
    "cat_c_pass",           catCPass, ...
    "paper_dataset",        "WDI oral drugs referenced by Lipinski (2001), ~2000 compounds", ...
    "our_dataset",          sprintf("ChEMBL oral small molecules (max_phase=4, oral=true), n=%d with SMILES", height(drugTbl)), ...
    "dataset_sha256",       datasetSha256, ...
    "rf03_criteria",        rf03crit, ...
    "rf03_pass",            overallPass);

metricsPath = fullfile(runDir, "metrics.json");
fid = fopen(metricsPath, "w");
if fid == -1
    error("emk:rp10:fopenFailed", "Cannot open for writing: %s", metricsPath);
end
fprintf(fid, "%s\n", jsonencode(metrics, "PrettyPrint", true));
status = fclose(fid);
if status == -1
    error("emk:rp10:fcloseFailed", "Failed to close metrics file: %s", metricsPath);
end
logInfo("Metrics saved: metrics.json");

snap.run_date  = char(datetime("now", "Format", "yyyy-MM-dd"));
snap.run_dir   = runDir;
snap.rf03_pass = overallPass;
snap.dataset_sha256 = datasetSha256;
emk.setup.lockfile(snap, fullfile(runDir, "lock_snapshot.json"));

if overallPass
    logInfo("==> RP10 REPRODUCTION: PASS  (run_dir=%s)", runDir);
else
    logWarn("==> RP10 REPRODUCTION: NEEDS REVIEW  (run_dir=%s)", runDir);
end

% ===========================================================================
function s = statusStr_(tf)
    if tf; s = "PASS"; else; s = "FAIL"; end
end

function hash = sha256File_(filePath)
    md = java.security.MessageDigest.getInstance("SHA-256");
    fis = java.io.FileInputStream(java.io.File(char(filePath)));
    dis = java.security.DigestInputStream(fis, md);
    while dis.read() ~= -1
    end
    dis.close();
    bytes = typecast(md.digest(), "uint8");
    hash = lower(reshape(dec2hex(bytes, 2).', 1, []));
end

function vals = parseNullable_(raw)
% parseNullable_  Convert jsondecode output to double column vector with NaN
%   for missing entries.
%   jsondecode returns a double array when all JSON values are non-null, or
%   a cell array when any value is null (Python None -> JSON null -> MATLAB []).
    if ~iscell(raw)
        vals = double(raw(:));
        return;
    end
    n    = numel(raw);
    vals = nan(n, 1);
    for k = 1:n
        if ~isempty(raw{k})
            vals(k) = double(raw{k});
        end
    end
end
