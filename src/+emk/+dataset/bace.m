function tbl = bace(varargin)
% bace  Load the BACE beta-secretase inhibitor classification dataset.
%
%   tbl = emk.dataset.bace()
%   tbl = emk.dataset.bace(CacheDir=path)
%   tbl = emk.dataset.bace(ForceDownload=true)
%
%   Downloads the BACE dataset on first call and caches it locally.
%   Returns a MATLAB table of 1,513 BACE1 inhibitor candidates.
%
%   Source: Wu et al. (2018) MoleculeNet; DeepChem distribution.
%   License: MIT for the MoleculeNet/DeepChem packaging (deepchem/moleculenet
%            LICENSE).  The terms of the original Subramanian et al. (2016)
%            data are unverified and may still apply.
%            See THIRD_PARTY_NOTICES.md.
%
%   Arguments:
%     CacheDir       - string (optional)  Default: <project_root>/data/benchmark/
%     ForceDownload  - logical (optional, default false)
%
%   Returns:
%     tbl - table with columns:
%       SMILES  (string)   SMILES string
%       Class   (logical)  true = active (BACE1 inhibitor), false = inactive
%       Model   (string)   MoleculeNet scaffold split tag ('train','valid','test')
%
%   Errors:
%     emk:dataset:bace:invalidInput   - invalid option
%     emk:dataset:bace:downloadFailed - network error
%     emk:dataset:bace:parseFailed    - CSV parsing error
%
%   Example:
%     tbl = emk.dataset.bace();
%     fprintf("Active: %d / %d\n", sum(tbl.Class), height(tbl));
%
%   References:
%     Subramanian G. et al. (2016). Computational Modeling of beta-Secretase 1
%       (BACE-1) Inhibitors Using Ligand-Based Approaches. J. Chem. Inf. Model.
%       56(10):1936-1949. DOI: 10.1021/acs.jcim.6b00290
%     Wu, Z. et al. (2018). MoleculeNet. Chem. Sci. 9:513-530.
%       DOI: 10.1039/C7SC02664A
%
%   See also: emk.dataset.bbbp, emk.dataset.esol, emk.dataset.freesolv

    cacheDir      = "";
    forceDownload = false;
    if nargin > 0
        if mod(numel(varargin), 2) ~= 0
            error("emk:dataset:bace:invalidInput", ...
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
                    error("emk:dataset:bace:invalidInput", ...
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

    csvFile = fullfile(cacheDir, "bace.csv");

    if ~isfile(csvFile) || forceDownload
        url = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/bace.csv";
        logInfo("dataset.bace: downloading BACE dataset from DeepChem...");
        try
            websave(csvFile, url);
            logInfo("dataset.bace: saved to %s", csvFile);
        catch ME
            error("emk:dataset:bace:downloadFailed", ...
                "Failed to download BACE dataset from %s: %s", url, ME.message);
        end
    else
        logDebug("dataset.bace: loading from cache %s", csvFile);
    end

    try
        raw = readtable(csvFile, "TextType", "string", ...
                        "VariableNamingRule", "preserve");
    catch ME
        error("emk:dataset:bace:parseFailed", ...
            "Failed to parse %s: %s", csvFile, ME.message);
    end

    % MoleculeNet BACE columns: mol (SMILES), Class (0/1), Model (scaffold tag), CID
    % N1: CSV has Title Case 'Train'/'Valid'/'Test'; normalize to lowercase for
    % consistent downstream usage and documented contract.
    tbl        = table();
    tbl.SMILES = raw.("mol");
    tbl.Class  = logical(raw.("Class"));
    tbl.Model  = lower(raw.("Model"));

    logInfo("dataset.bace: loaded %d molecules (%d active, %d inactive)", ...
        height(tbl), sum(tbl.Class), sum(~tbl.Class));
end

% -------------------------------------------------------------------------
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
