% scripts/fetch_pains.m
%
% Generate data/list/pains.csv: 480 PAINS structural alert SMARTS patterns.
%
% Method:
%   1. Download wehi_pains.csv from RDKit GitHub (SMARTS + name per line).
%   2. Run dump_pains.py via pyrunfile() to get FilterSet (PAINS_A/B/C)
%      from RDKit's FilterCatalog.
%   3. Merge and write pains.csv.
%
% Data source / License:
%   SMARTS:     RDKit Data/Pains/wehi_pains.csv (BSD-3, RDKit project)
%   FilterSet:  RDKit Chem.FilterCatalog (BSD-3, RDKit project)
%   Reference:  Baell JB, Holloway GA. New Substructure Filters for Removal
%               of Pan Assay Interference Compounds (PAINS) from Screening
%               Libraries and for Their Exclusion in Bioassays.
%               J Med Chem 53 (2010) 2719-2740. doi:10.1021/jm901137j
%
% Usage:
%   addpath(genpath("src"));
%   run scripts/fetch_pains.m
%
% Output:
%   data/list/pains.csv
%   Columns: Name, SMARTS, FilterSet, Source

addpath(genpath("src"));

logInfo("Step 1/3: Downloading PAINS SMARTS from RDKit GitHub ...");
url = "https://raw.githubusercontent.com/rdkit/rdkit/master/Data/Pains/wehi_pains.csv";
opts = weboptions("Timeout", 15);
raw = webread(url, opts);
lines = strsplit(string(raw), newline);
lines = lines(strlength(strtrim(lines)) > 0);

smartsList = strings(numel(lines), 1);
nameList   = strings(numel(lines), 1);
for i = 1:numel(lines)
    parts = strsplit(lines(i), '","');
    if numel(parts) >= 2
        smartsList(i) = strrep(parts(1), '"', '');
        nameList(i)   = regexprep(strrep(parts(2), '"', ''), '<regId=(.+)>', '$1');
    end
end
logInfo("  Parsed %d SMARTS patterns.", sum(strlength(smartsList) > 0));

logInfo("Step 2/3: Extracting FilterSet labels via RDKit FilterCatalog ...");
emk.setup.initPython();
jsonPath = fullfile("data", "list", "pains_raw.json");
pyrunfile("scripts/dump_pains.py");  % writes data/list/pains_raw.json

rawJson = jsondecode(fileread(jsonPath));
jsonNames = arrayfun(@(x) string(x.Name), rawJson);
jsonFS    = arrayfun(@(x) string(x.FilterSet), rawJson);

filterSetList = strings(numel(lines), 1);
for i = 1:numel(nameList)
    idx = find(jsonNames == nameList(i), 1);
    if ~isempty(idx)
        filterSetList(i) = jsonFS(idx);
    else
        filterSetList(i) = "unknown";
    end
end
nMatched = sum(filterSetList ~= "unknown");
logInfo("  FilterSet matched: %d / %d.", nMatched, numel(nameList));

logInfo("Step 3/3: Writing pains.csv ...");
SOURCE_STR = "RDKit PAINS (wehi_pains.csv, BSD-3) / Baell & Holloway J Med Chem 2010 53:2719";
outTbl = table(nameList, smartsList, filterSetList, ...
    repmat(SOURCE_STR, numel(lines), 1), ...
    'VariableNames', {'Name', 'SMARTS', 'FilterSet', 'Source'});

outFile = fullfile("data", "list", "pains.csv");
writetable(outTbl, outFile);
logInfo("Saved %d PAINS patterns -> %s", height(outTbl), outFile);

for fs = ["PAINS_A", "PAINS_B", "PAINS_C"]
    n = sum(outTbl.FilterSet == fs);
    logInfo("  %s: %d patterns", fs, n);
end

% Clean up intermediate JSON
if isfile(jsonPath)
    delete(jsonPath);
end
