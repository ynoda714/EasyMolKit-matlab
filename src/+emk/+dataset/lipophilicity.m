function tbl = lipophilicity(varargin)
% lipophilicity  Load the MoleculeNet Lipophilicity (LogD) dataset.
%
%   tbl = emk.dataset.lipophilicity()
%   tbl = emk.dataset.lipophilicity(CacheDir=path)
%   tbl = emk.dataset.lipophilicity(ForceDownload=true)
%
%   Downloads the Lipophilicity dataset on first call and caches it locally.
%   Returns a MATLAB table of ~4200 compounds with experimental LogD at pH 7.4.
%
%   Source: ChEMBL experimental LogD data; MoleculeNet/DeepChem distribution.
%   License: CC-BY-SA 3.0, because the data is drawn from ChEMBL.  Note the
%            conflict: DeepChem labels its MoleculeNet packaging MIT, which
%            cannot override ChEMBL's share-alike term.  Treat the stricter
%            one (CC-BY-SA 3.0) as binding.  See THIRD_PARTY_NOTICES.md.
%
%   Arguments:
%     CacheDir       - string (optional)  Local cache directory.
%                      Default: <project_root>/data/benchmark/
%     ForceDownload  - logical (optional, default false)
%
%   Returns:
%     tbl - table with columns:
%       SMILES        (string)  SMILES string
%       ChemblID      (string)  ChEMBL compound ID
%       LogD          (double)  Experimental LogD at pH 7.4
%
%   Errors:
%     emk:dataset:lipophilicity:invalidInput   - invalid option argument
%     emk:dataset:lipophilicity:downloadFailed - network error
%     emk:dataset:lipophilicity:parseFailed    - CSV parsing error
%
%   Example:
%     tbl = emk.dataset.lipophilicity();
%     histogram(tbl.LogD, 40);
%     xlabel("LogD (pH 7.4)");
%
%   References:
%     Wu, Z. et al. (2018). MoleculeNet: A Benchmark for Molecular
%       Machine Learning. Chem. Sci. 9:513-530.
%       DOI: 10.1039/C7SC02664A
%
%   See also: emk.dataset.esol, emk.dataset.freesolv, emk.dataset.bbbp

    cacheDir      = "";
    forceDownload = false;
    if nargin > 0
        if mod(numel(varargin), 2) ~= 0
            error("emk:dataset:lipophilicity:invalidInput", ...
                "Optional arguments must be name-value pairs.");
        end
        for k = 1:2:numel(varargin)
            switch lower(string(varargin{k}))
                case "cachedir"
                    cacheDir = string(varargin{k+1});
                case "forcedownload"
                    forceDownload = logical(varargin{k+1});
                otherwise
                    error("emk:dataset:lipophilicity:invalidInput", ...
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

    csvFile = fullfile(cacheDir, "lipophilicity.csv");

    if ~isfile(csvFile) || forceDownload
        url = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv";
        logInfo("dataset.lipophilicity: downloading from DeepChem...");
        try
            websave(csvFile, url);
            logInfo("dataset.lipophilicity: saved to %s", csvFile);
        catch ME
            error("emk:dataset:lipophilicity:downloadFailed", ...
                "Failed to download from %s: %s", url, ME.message);
        end
    else
        logDebug("dataset.lipophilicity: loading from cache %s", csvFile);
    end

    try
        raw = readtable(csvFile, "TextType", "string", "VariableNamingRule", "preserve");
    catch ME
        error("emk:dataset:lipophilicity:parseFailed", ...
            "Failed to parse %s: %s", csvFile, ME.message);
    end

    tbl          = table();
    tbl.SMILES   = raw.("smiles");
    tbl.ChemblID = raw.("CMPD_CHEMBLID");
    tbl.LogD     = raw.("exp");

    logInfo("dataset.lipophilicity: loaded %d molecules", height(tbl));
end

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
