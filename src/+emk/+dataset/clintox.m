function tbl = clintox(varargin)
% clintox  Load the ClinTox clinical-toxicity dataset.
%
%   tbl = emk.dataset.clintox()
%   tbl = emk.dataset.clintox(CacheDir=path)
%   tbl = emk.dataset.clintox(ForceDownload=true)
%
%   Downloads the MoleculeNet ClinTox dataset on first call and caches it
%   locally. Returns a MATLAB table with SMILES and two binary labels:
%   FDA approval status and clinical-trial toxicity.
%
%   Source: MoleculeNet / DeepChem ClinTox distribution.
%   License: MIT for the MoleculeNet/DeepChem packaging (deepchem/moleculenet
%            LICENSE).  ClinTox is curated from several public sources whose
%            own terms are unverified and may still apply.
%            See THIRD_PARTY_NOTICES.md.
%
%   Arguments:
%     CacheDir      - string (optional)  Default: <project_root>/data/benchmark/
%     ForceDownload - logical (optional, default false)
%
%   Returns:
%     tbl - table(N x 3) with columns:
%       SMILES        (string)  Canonical SMILES
%       FDA_APPROVED  (logical) FDA approval status
%       CT_TOX        (logical) Clinical-trial toxicity label
%
%   Errors:
%     emk:dataset:clintox:invalidInput   - invalid option
%     emk:dataset:clintox:downloadFailed - network error
%     emk:dataset:clintox:parseFailed    - CSV parsing error
%
%   Example:
%     tbl = emk.dataset.clintox();
%     fprintf("FDA-approved rate: %.3f\n", mean(tbl.FDA_APPROVED));
%     fprintf("Clinical-toxicity rate: %.3f\n", mean(tbl.CT_TOX));
%
%   References:
%     Wu, Z. et al. (2018). MoleculeNet. Chem. Sci. 9:513-530.
%       DOI: 10.1039/C7SC02664A
%
%   See also: emk.dataset.bbbp, emk.dataset.bace, emk.dataset.tox21

    cacheDir = "";
    forceDownload = false;
    if nargin > 0
        if mod(numel(varargin), 2) ~= 0
            error("emk:dataset:clintox:invalidInput", ...
                "Optional arguments must be name-value pairs.");
        end
        for k = 1:2:numel(varargin)
            argName = string(varargin{k});
            switch lower(argName)
                case "cachedir"
                    cacheDir = string(varargin{k+1});
                case "forcedownload"
                    forceDownload = logical(varargin{k+1});
                otherwise
                    error("emk:dataset:clintox:invalidInput", ...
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

    csvFile = fullfile(cacheDir, "clintox.csv");
    if ~isfile(csvFile) || forceDownload
        url = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz";
        gzFile = fullfile(cacheDir, "clintox.csv.gz");
        logInfo("dataset.clintox: downloading ClinTox dataset from DeepChem...");
        try
            websave(gzFile, url);
            gunzip(gzFile, cacheDir);
            logInfo("dataset.clintox: saved to %s", csvFile);
        catch ME
            error("emk:dataset:clintox:downloadFailed", ...
                "Failed to download ClinTox dataset from %s: %s", url, ME.message);
        end
    else
        logDebug("dataset.clintox: loading from cache %s", csvFile);
    end

    try
        raw = readtable(csvFile, "TextType", "string", ...
            "VariableNamingRule", "preserve");
    catch ME
        error("emk:dataset:clintox:parseFailed", ...
            "Failed to parse %s: %s", csvFile, ME.message);
    end

    varNames = string(raw.Properties.VariableNames);
    smilesCol = findColName_(varNames, ["smiles", "SMILES"]);
    fdaCol = findColName_(varNames, ["FDA_APPROVED", "fda_approved"]);
    toxCol = findColName_(varNames, ["CT_TOX", "ct_tox"]);

    tbl = table();
    tbl.SMILES = string(raw.(smilesCol));
    tbl.FDA_APPROVED = parseBinaryColumn_(raw.(fdaCol), "FDA_APPROVED");
    tbl.CT_TOX = parseBinaryColumn_(raw.(toxCol), "CT_TOX");

    logInfo("dataset.clintox: loaded %d molecules (%d FDA approved, %d CT_TOX positive)", ...
        height(tbl), sum(tbl.FDA_APPROVED), sum(tbl.CT_TOX));
end

function values = parseBinaryColumn_(rawCol, colName)
    if isnumeric(rawCol) || islogical(rawCol)
        values = logical(rawCol);
        return;
    end

    txt = string(rawCol);
    txt = strip(txt);
    nums = str2double(txt);
    badMask = isnan(nums) & txt ~= "";
    if any(badMask)
        error("emk:dataset:clintox:parseFailed", ...
            "Column '%s' contains non-binary text values.", colName);
    end
    nums(txt == "") = NaN;
    if any(~isnan(nums) & ~ismember(nums, [0 1]))
        error("emk:dataset:clintox:parseFailed", ...
            "Column '%s' must contain only 0/1 values.", colName);
    end
    if any(isnan(nums))
        error("emk:dataset:clintox:parseFailed", ...
            "Column '%s' contains missing labels.", colName);
    end
    values = logical(nums);
end

function name = findColName_(varNames, candidates)
    for c = candidates
        if ismember(c, varNames)
            name = c;
            return;
        end
    end
    name = candidates(1);
end

function d = defaultCacheDir_()
    logPath = which("logInfo");
    if isempty(logPath)
        d = fullfile(pwd(), "data", "benchmark");
        return;
    end
    [srcUtil, ~] = fileparts(logPath);
    [src, ~] = fileparts(srcUtil);
    [root, ~] = fileparts(src);
    d = fullfile(root, "data", "benchmark");
end
