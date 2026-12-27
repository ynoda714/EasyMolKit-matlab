% scripts/make_forensic_challenge.m
%
% Generate data/list/forensic_challenge.csv:
%   A labeled dataset mixing FDA-approved drugs (is_drug=true) with
%   everyday household chemicals (is_drug=false). Intended for the
%   "Unknown Substance Identification Challenge" educational exercise.
%
% Input:
%   data/list/fda_drugs.csv         (200 rows, M3-9 artifact)
%   data/list/everyday_chemicals.csv (30 rows, M3-8 artifact)
%
% Output:
%   data/list/forensic_challenge.csv
%   Columns: ID, Name, SMILES, is_drug, ChEMBLID, Category, Source
%
% Method:
%   - Sample N_DRUGS random drugs from fda_drugs.csv (is_drug = 1).
%   - Use all everyday_chemicals rows as non-drug decoys (is_drug = 0).
%   - Concatenate, shuffle with a fixed seed, assign sequential ID.
%
% No network access required — entirely derived from local CSV files.
%
% Usage:
%   addpath(genpath("src"));
%   run scripts/make_forensic_challenge.m

addpath(genpath("src"));

%% Parameters
N_DRUGS    = 25;    % number of drug rows to sample
RNG_SEED   = 42;    % reproducibility
OUT_FILE   = fullfile("data", "list", "forensic_challenge.csv");

logInfo("=== make_forensic_challenge.m ===");

%% --- Load FDA drugs ---
logInfo("Loading fda_drugs.csv ...");
opts = delimitedTextImportOptions("NumVariables", 11);
opts.VariableNames = ["ChEMBLID","Name","SMILES","MolecularWeight","ALogP", ...
    "HBondDonors","HBondAcceptors","TPSA","RotatableBonds","MaxPhase","Source"];
opts.VariableTypes = repmat("string", 1, 11);
opts.DataLines     = 2;
opts.Delimiter     = ",";
drugs = readtable(fullfile("data","list","fda_drugs.csv"), opts);
logInfo("  Loaded %d drug rows.", height(drugs));

%% --- Sample N_DRUGS drugs ---
rng(RNG_SEED);
drugIdx = randperm(height(drugs), N_DRUGS);
sampledDrugs = drugs(drugIdx, :);

drugRows = table( ...
    sampledDrugs.Name, ...
    sampledDrugs.SMILES, ...
    repmat("1", N_DRUGS, 1), ...
    sampledDrugs.ChEMBLID, ...
    repmat("", N_DRUGS, 1), ...
    repmat("ChEMBL CC-BY-SA 3.0", N_DRUGS, 1), ...
    "VariableNames", ["Name","SMILES","is_drug","ChEMBLID","Category","Source"]);

%% --- Load everyday chemicals ---
logInfo("Loading everyday_chemicals.csv ...");
opts2 = delimitedTextImportOptions("NumVariables", 7);
opts2.VariableNames = ["CommonName","CID","SMILES","MolecularFormula", ...
    "MolecularWeight","Category","Source"];
opts2.VariableTypes = repmat("string", 1, 7);
opts2.DataLines     = 2;
opts2.Delimiter     = ",";
chem = readtable(fullfile("data","list","everyday_chemicals.csv"), opts2);
logInfo("  Loaded %d chemical rows.", height(chem));

nChem = height(chem);
chemRows = table( ...
    chem.CommonName, ...
    chem.SMILES, ...
    repmat("0", nChem, 1), ...
    repmat("", nChem, 1), ...
    chem.Category, ...
    repmat("PubChem CC0", nChem, 1), ...
    "VariableNames", ["Name","SMILES","is_drug","ChEMBLID","Category","Source"]);

%% --- Merge and shuffle ---
combined = [drugRows; chemRows];
shuffleIdx = randperm(height(combined));
combined = combined(shuffleIdx, :);

ids = arrayfun(@(n) sprintf("FC%03d", n), (1:height(combined)).', "UniformOutput", false);
combined.ID = string(ids);
combined = combined(:, ["ID","Name","SMILES","is_drug","ChEMBLID","Category","Source"]);

%% --- Write output ---
writetable(combined, OUT_FILE);
logInfo("Saved %d rows -> %s", height(combined), OUT_FILE);
nDrug    = sum(combined.is_drug == "1");
nNonDrug = sum(combined.is_drug == "0");
logInfo("  is_drug=1 (drugs):  %d", nDrug);
logInfo("  is_drug=0 (decoys): %d", nNonDrug);
logInfo("Done.");
