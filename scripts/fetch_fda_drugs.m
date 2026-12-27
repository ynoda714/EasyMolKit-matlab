% scripts/fetch_fda_drugs.m
%
% Fetch 200 FDA-approved small molecule drugs from the ChEMBL REST API
% and save as data/list/fda_drugs.csv.
%
% Selection criteria:
%   - max_phase = 4  (highest clinical trial phase = approved)
%   - molecule_type  = Small molecule
%   - withdrawn_flag = 0 (not withdrawn from market)
%   - Has a canonical SMILES structure
%
% Data source: ChEMBL (https://www.ebi.ac.uk/chembl/)
% License:     ChEMBL data is released under CC-BY-SA 3.0.
%              Attribution required: ChEMBL Database (EMBL-EBI).
%
% Usage:
%   addpath(genpath("src"));
%   run scripts/fetch_fda_drugs.m
%
% Output:
%   data/list/fda_drugs.csv
%   Columns: ChEMBLID, Name, SMILES, MolecularWeight, ALogP,
%            HBondDonors, HBondAcceptors, TPSA, RotatableBonds,
%            MaxPhase, Source

addpath(genpath("src"));

TARGET_N   = 200;    % target number of compounds
PAGE_SIZE  = 100;    % ChEMBL API max recommended page size
BASE_URL   = "https://www.ebi.ac.uk/chembl/api/data/molecule.json";
FILTER     = "max_phase=4&molecule_type=Small+molecule&withdrawn_flag=0";
PAUSE_SEC  = 0.3;    % polite pause between API calls

logInfo("Fetching FDA-approved drugs from ChEMBL (target N=%d) ...", TARGET_N);

opts = weboptions("Timeout", 30, "ContentType", "json");

rows   = {};
offset = 0;

while numel(rows) < TARGET_N
    need = TARGET_N - numel(rows);
    lim  = min(PAGE_SIZE, need);
    url  = sprintf("%s?%s&limit=%d&offset=%d", BASE_URL, FILTER, lim, offset);
    logInfo("  Requesting offset=%d limit=%d ...", offset, lim);

    try
        data = webread(url, opts);
    catch ME
        error("emk:fetch:fda_drugs:networkError", ...
            "ChEMBL request failed at offset %d: %s", offset, ME.message);
    end

    mols = data.molecules;
    if isempty(mols) || (~isstruct(mols) && ~iscell(mols))
        logWarn("  No more molecules returned at offset=%d, stopping.", offset);
        break;
    end

    n = numel(mols);
    logInfo("  Got %d molecules from API.", n);

    for i = 1:n
        m = mols(i);
        % Skip if no structure
        if ~isstruct(m.molecule_structures) || isempty(m.molecule_structures)
            continue;
        end
        ms = m.molecule_structures;
        smiles = "";
        if isfield(ms, 'canonical_smiles') && ~isempty(ms.canonical_smiles)
            smiles = string(ms.canonical_smiles);
        end
        if strlength(smiles) == 0
            continue;
        end

        % Properties
        p   = m.molecule_properties;
        mw  = parseDouble(p, 'full_mwt');
        alp = parseDouble(p, 'alogp');
        hbd = parseDouble(p, 'hbd');
        hba = parseDouble(p, 'hba');
        tpsa= parseDouble(p, 'psa');
        rot = parseDouble(p, 'rtb');

        rows{end+1} = struct( ...
            "ChEMBLID",        string(m.molecule_chembl_id), ...
            "Name",            string(m.pref_name), ...
            "SMILES",          smiles, ...
            "MolecularWeight", mw, ...
            "ALogP",           alp, ...
            "HBondDonors",     hbd, ...
            "HBondAcceptors",  hba, ...
            "TPSA",            tpsa, ...
            "RotatableBonds",  rot, ...
            "MaxPhase",        double(m.max_phase), ...
            "Source",          "ChEMBL CC-BY-SA 3.0" ...
        ); %#ok<AGROW>

        if numel(rows) >= TARGET_N
            break;
        end
    end

    logProgress(min(numel(rows), TARGET_N), TARGET_N, "collected");

    if n < lim
        % No more pages
        break;
    end
    offset = offset + n;
    pause(PAUSE_SEC);
end

nFetched = numel(rows);
logInfo("Collected %d compounds with valid SMILES.", nFetched);

if nFetched == 0
    error("emk:fetch:fda_drugs:noData", "No molecules fetched — check network.");
end

% Build table
outTbl = struct2table([rows{:}]);

% Save
outDir  = fullfile(fileparts(mfilename("fullpath")), "..", "data", "list");
outFile = fullfile(outDir, "fda_drugs.csv");
writetable(outTbl, outFile);
logInfo("Saved %d rows -> %s", height(outTbl), outFile);

% -------------------------------------------------------------------------
function v = parseDouble(propStruct, fieldName)
% Parse a numeric property that may be a string or double in the JSON.
    if isfield(propStruct, fieldName) && ~isempty(propStruct.(fieldName))
        raw = propStruct.(fieldName);
        if isnumeric(raw)
            v = double(raw);
        else
            v = str2double(string(raw));
        end
    else
        v = NaN;
    end
end
