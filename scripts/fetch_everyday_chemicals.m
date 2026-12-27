% scripts/fetch_everyday_chemicals.m
%
% Fetch 30 everyday chemicals from PubChem PUG REST API and save as
% data/list/everyday_chemicals.csv.
%
% Data source: PubChem (https://pubchem.ncbi.nlm.nih.gov/)
% License:     PubChem data is in the public domain (CC0).
%
% Usage:
%   addpath(genpath("src"));
%   run scripts/fetch_everyday_chemicals.m
%
% Output:
%   data/list/everyday_chemicals.csv

addpath(genpath("src"));

COMPOUND_NAMES = [
    % Stimulants
    "caffeine"
    "nicotine"
    "theobromine"
    % Analgesics / OTC medicines
    "aspirin"
    "acetaminophen"
    "ibuprofen"
    "salicylic acid"
    % Solvents / common lab chemicals
    "ethanol"
    "methanol"
    "isopropanol"
    "acetone"
    "glycerol"
    % Sugars / carbohydrates
    "sucrose"
    "glucose"
    "fructose"
    % Food acids / additives
    "acetic acid"
    "citric acid"
    "lactic acid"
    "benzoic acid"
    "formic acid"
    % Flavor / fragrance chemicals
    "vanillin"
    "capsaicin"
    "menthol"
    "limonene"
    "eugenol"
    "benzaldehyde"
    "linalool"
    % Vitamins / nutrients
    "ascorbic acid"
    "urea"
    "carvone"
];

CATEGORIES = [
    "stimulant"
    "stimulant"
    "stimulant"
    "analgesic"
    "analgesic"
    "analgesic"
    "analgesic"
    "solvent"
    "solvent"
    "solvent"
    "solvent"
    "solvent"
    "sugar"
    "sugar"
    "sugar"
    "food_acid"
    "food_acid"
    "food_acid"
    "food_acid"
    "food_acid"
    "flavor"
    "flavor"
    "flavor"
    "flavor"
    "flavor"
    "flavor"
    "flavor"
    "vitamin"
    "other"
    "flavor"
];

n = numel(COMPOUND_NAMES);
rows = cell(n, 1);
failList = string.empty;

logInfo("Fetching %d compounds from PubChem ...", n);

for i = 1:n
    name = COMPOUND_NAMES(i);
    logProgress(i, n, "fetch");
    try
        tbl = emk.db.searchPubchem(name, Type="name");
        % Take the first hit
        rows{i} = struct( ...
            "CommonName",       name, ...
            "CID",              tbl.CID(1), ...
            "SMILES",           tbl.IsomericSMILES(1), ...
            "MolecularFormula", tbl.MolecularFormula(1), ...
            "MolecularWeight",  tbl.MolecularWeight(1), ...
            "Category",         CATEGORIES(i), ...
            "Source",           "PubChem CC0" ...
        );
    catch ME
        logWarn("SKIP %s: %s", name, ME.message);
        failList(end+1) = name; %#ok<AGROW>
        rows{i} = struct( ...
            "CommonName",       name, ...
            "CID",              NaN, ...
            "SMILES",           "", ...
            "MolecularFormula", "", ...
            "MolecularWeight",  NaN, ...
            "Category",         CATEGORIES(i), ...
            "Source",           "PubChem CC0" ...
        );
    end
    pause(0.5);   % be polite to the PubChem API (rate limit: 5 req/s)
end

% Build table
outTbl = struct2table([rows{:}]);

% Save
outDir  = fullfile(fileparts(mfilename("fullpath")), "..", "data", "list");
outFile = fullfile(outDir, "everyday_chemicals.csv");
writetable(outTbl, outFile);
logInfo("Saved %d rows -> %s", height(outTbl), outFile);

if ~isempty(failList)
    logWarn("Failed compounds (%d): %s", numel(failList), strjoin(failList, ", "));
end
