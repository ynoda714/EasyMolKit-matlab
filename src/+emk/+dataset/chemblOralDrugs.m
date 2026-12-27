function tbl = chemblOralDrugs(varargin)
% chemblOralDrugs  Load FDA-approved oral small molecule drugs from ChEMBL.
%
%   tbl = emk.dataset.chemblOralDrugs()
%   tbl = emk.dataset.chemblOralDrugs(CacheDir=path)
%   tbl = emk.dataset.chemblOralDrugs(ForceDownload=true)
%
%   Downloads from ChEMBL REST API on first call and caches locally.
%   Returns SMILES + identifiers for oral small molecules with max_phase=4
%   (FDA-approved or equivalent). Modern ChEMBL yields ~2000-4000 entries;
%   the Bickerton 2012 paper used ~670 from ChEMBL 12.
%
%   Source: ChEMBL REST API https://www.ebi.ac.uk/chembl/api/data/molecule/
%     Filters: molecule_type=Small molecule, oral=true, max_phase=4
%   License: CC BY-SA 3.0. See THIRD_PARTY_NOTICES.md.
%
%   Arguments:
%     CacheDir       - string (optional)  Default: <project_root>/data/benchmark/
%     ForceDownload  - logical (optional, default false)
%
%   Returns:
%     tbl - table with columns:
%       SMILES    (string)   canonical SMILES from ChEMBL
%       ChemblID  (string)   ChEMBL compound ID (e.g., "CHEMBL25")
%       PrefName  (string)   preferred drug name (empty string if not set)
%
%   Errors:
%     emk:dataset:chemblOralDrugs:invalidInput   - invalid option
%     emk:dataset:chemblOralDrugs:downloadFailed - network/API error
%     emk:dataset:chemblOralDrugs:parseFailed    - JSON parsing error
%
%   Example:
%     tbl = emk.dataset.chemblOralDrugs();
%     fprintf("Oral drugs with SMILES: %d\n", height(tbl));
%
%   References:
%     Bickerton GR et al. (2012). Quantifying the Chemical Beauty of
%       Drugs. Nature Chemistry 4(2):90-98. DOI: 10.1038/nchem.1243
%     ChEMBL Database: https://www.ebi.ac.uk/chembl/
%
%   See also: emk.dataset.bbbp, emk.dataset.bace

    cacheDir      = "";
    forceDownload = false;

    if nargin > 0
        if mod(numel(varargin), 2) ~= 0
            error("emk:dataset:chemblOralDrugs:invalidInput", ...
                "Optional arguments must be name-value pairs.");
        end
        for k = 1:2:numel(varargin)
            switch lower(string(varargin{k}))
                case "cachedir"
                    cacheDir = string(varargin{k+1});
                case "forcedownload"
                    forceDownload = logical(varargin{k+1});
                otherwise
                    error("emk:dataset:chemblOralDrugs:invalidInput", ...
                        "Unknown option: '%s'", varargin{k});
            end
        end
    end

    if strlength(cacheDir) == 0
        cacheDir = defaultCacheDir_();
    end
    if ~isfolder(cacheDir)
        mkdir(cacheDir);
    end

    csvFile = fullfile(cacheDir, "chembl_oral_drugs.csv");

    if ~isfile(csvFile) || forceDownload
        tbl = downloadFromChembl_(csvFile);
    else
        logDebug("dataset.chemblOralDrugs: loading from cache %s", csvFile);
        tbl = readtable(csvFile, "TextType", "string", ...
                        "VariableNamingRule", "preserve");
    end

    logInfo("dataset.chemblOralDrugs: loaded %d oral drugs with SMILES", height(tbl));
end

% =========================================================================
function tbl = downloadFromChembl_(csvFile)
    API_URL   = "https://www.ebi.ac.uk/chembl/api/data/molecule/";
    API_LIMIT = 1000;
    opts      = weboptions("ContentType", "text", "Timeout", 120);

    smilesList = {};
    chemblIds  = {};
    prefNames  = {};
    offset     = 0;
    totalCount = Inf;
    pageNum    = 0;

    logInfo("dataset.chemblOralDrugs: querying ChEMBL API (oral=true, max_phase=4)...");

    while offset < totalCount
        pageNum = pageNum + 1;
        try
            rawJson = webread(API_URL, opts, ...
                "molecule_type", "Small molecule", ...
                "oral",          "true", ...
                "max_phase",     "4", ...
                "format",        "json", ...
                "limit",         num2str(API_LIMIT), ...
                "offset",        num2str(offset));
        catch ME
            error("emk:dataset:chemblOralDrugs:downloadFailed", ...
                "ChEMBL API request failed (offset=%d): %s", offset, ME.message);
        end

        try
            page = jsondecode(rawJson);
        catch ME
            error("emk:dataset:chemblOralDrugs:parseFailed", ...
                "JSON parse failed (page %d, offset=%d): %s", pageNum, offset, ME.message);
        end

        if offset == 0
            totalCount = double(page.page_meta.total_count);
            logInfo("dataset.chemblOralDrugs: total_count=%d (%.0f pages x %d)", ...
                totalCount, ceil(totalCount / API_LIMIT), API_LIMIT);
        end

        mols = page.molecules;
        if isempty(mols)
            break;
        end

        prevCount = numel(smilesList);

        if iscell(mols)
            for k = 1:numel(mols)
                [smi, cid, pn] = extractMol_(mols{k});
                if strlength(smi) > 0
                    smilesList{end+1} = smi; %#ok<AGROW>
                    chemblIds{end+1}  = cid; %#ok<AGROW>
                    prefNames{end+1}  = pn;  %#ok<AGROW>
                end
            end
            nPage = numel(mols);
        else
            for k = 1:numel(mols)
                [smi, cid, pn] = extractMol_(mols(k));
                if strlength(smi) > 0
                    smilesList{end+1} = smi; %#ok<AGROW>
                    chemblIds{end+1}  = cid; %#ok<AGROW>
                    prefNames{end+1}  = pn;  %#ok<AGROW>
                end
            end
            nPage = numel(mols);
        end

        logInfo("  page %d: %d records, %d with SMILES (running total: %d)", ...
            pageNum, nPage, numel(smilesList) - prevCount, numel(smilesList));

        offset = offset + API_LIMIT;
    end

    if numel(smilesList) == 0
        error("emk:dataset:chemblOralDrugs:downloadFailed", ...
            "No molecules with SMILES found. Check ChEMBL API connectivity.");
    end

    tbl          = table();
    tbl.SMILES   = string(smilesList)';
    tbl.ChemblID = string(chemblIds)';
    tbl.PrefName = string(prefNames)';

    writetable(tbl, csvFile);
    logInfo("dataset.chemblOralDrugs: saved %d entries to %s", height(tbl), csvFile);
end

% =========================================================================
function [smi, cid, pn] = extractMol_(m)
    smi = "";
    cid = "";
    pn  = "";
    try
        cid = string(m.molecule_chembl_id);
    catch; end
    try
        if ~isempty(m.pref_name)
            pn = string(m.pref_name);
        end
    catch; end
    try
        ms = m.molecule_structures;
        if ~isempty(ms) && isstruct(ms) && isfield(ms, "canonical_smiles")
            rawSmi = ms.canonical_smiles;
            if ~isempty(rawSmi)
                smi = string(rawSmi);
            end
        end
    catch; end
end

% =========================================================================
function d = defaultCacheDir_()
    logPath = which("logInfo");
    if isempty(logPath)
        d = fullfile(pwd(), "data", "benchmark");
        return;
    end
    [srcUtil, ~] = fileparts(logPath);
    [src,     ~] = fileparts(srcUtil);
    [root,    ~] = fileparts(src);
    d = fullfile(root, "data", "benchmark");
end
