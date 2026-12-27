function installOnline(options)
% installOnline  Install RDKit on MATLAB Online with pip --target (Online only).
%
%   emk.setup.installOnline()
%   emk.setup.installOnline(Config=cfg)
%   emk.setup.installOnline(PreferPersistent=true)
%
%   MATLAB Online ships a system Python without pip.  This function fetches
%   a pinned pip wheel from PyPI (SHA-256 verified), runs it from PYTHONPATH,
%   and installs the pinned RDKit into a target directory with
%   "pip install --target".  The directory is then added to py.sys.path.
%   Safe to call every session: if the pinned RDKit is already in the target
%   directory, the pip step is skipped.  See ADR-001 rev.4 and ADR-009.
%
%   By default the target is a directory in the home folder, which is wiped
%   when the session ends (reinstall takes a few seconds).  With
%   PreferPersistent=true the MATLAB Drive is preferred; it persists, but
%   MATLAB Drive resyncs the files in a new session (about 2 minutes) and
%   uses Drive quota.
%
%   When Config is supplied (recommended via main_emk.m), installOnline
%   also installs optional libraries listed in cfg.optionalLibraries into
%   the same target directory.
%
%   Processing steps:
%     1. Online guard     - Online only; Desktop -> error
%     2. Plan             - emk.setup.decideInstallPlan (release, Python,
%                           pip availability, writable directories)
%     3. Skip check       - pinned RDKit already in the target directory
%     4. pip wheel        - download pinned wheel from PyPI, verify SHA-256
%     5. Install RDKit    - pip install --target <dir> rdkit==<version>
%     6. Configure pyenv  - emk.setup.initPython() and py.sys.path insert
%     7. Smoke verify     - emk.setup.verify()
%     8. Optional libs    - pip install --target for cfg.optionalLibraries
%
%   Arguments:
%     Config            struct  - pre-loaded config from emkLoadConfig().
%                                 When omitted, emkLoadConfig() is called.
%     PreferPersistent  logical - prefer MATLAB Drive for the target dir
%                                 (default false).
%
%   Error IDs:
%     emk:setup:installOnline:notOnline              - called on Desktop
%     emk:setup:installOnline:unsupported            - plan is not supported
%     emk:setup:installOnline:pipBootstrapFailed     - pip wheel fetch failed
%     emk:setup:installOnline:sha256Mismatch         - pip wheel digest differs
%     emk:setup:installOnline:rdkitInstallFailed     - pip install rdkit failed
%     emk:setup:installOnline:optionalInstallFailed  - optional library failed
%
%   See also: emk.setup.install, emk.setup.decideInstallPlan,
%             emk.setup.buildOnlineCommands, emk.setup.verifySha256

    arguments
        options.Config struct = struct()
        options.PreferPersistent (1,1) logical = false
    end

    logInfo("installOnline: Starting RDKit setup for MATLAB Online...");

    % STEP 1: Guard -- Online only
    if ~emk.util.isOnline()
        error("emk:setup:installOnline:notOnline", ...
            "installOnline() is for MATLAB Online only. " + ...
            "Use emk.setup.install() on Desktop.");
    end

    % Use supplied Config or load from file/defaults
    if isempty(fieldnames(options.Config))
        cfg = emkLoadConfig();
    else
        cfg = options.Config;
    end
    proxy = proxyFromConfig_(cfg);

    % STEP 2: Plan (pyenv must be configured to learn the Python version)
    emk.setup.initPython();
    release = "R" + string(version("-release"));
    pyVer   = string(pyenv().Version);
    dirs    = probeDirs_(options.PreferPersistent);
    plan    = emk.setup.decideInstallPlan(release, pyVer, "online", ...
        hasPip_(), dirs, PreferPersistent=options.PreferPersistent);
    if ~plan.supported
        error("emk:setup:installOnline:unsupported", ...
            "MATLAB Online setup is not supported here (%s): %s", ...
            plan.reason, plan.hint);
    end
    for k = 1:numel(plan.warnings)
        logWarn("installOnline: %s", plan.warnings(k));
    end
    logInfo("installOnline: installing %s into %s", plan.rdkitSpec, plan.installDir);

    % STEP 3: Skip check
    wheelPath = "";
    if isRdkitInstalled_(plan)
        logInfo("installOnline: %s already installed -- skipping pip.", plan.rdkitSpec);
    else
        % STEP 4: pip wheel (only when the system Python has no pip)
        if plan.pipBootstrap == "wheelOnPythonPath"
            wheelPath = fetchPipWheel_(plan, proxy);
            cleaner = onCleanup(@() deleteIfFile_(wheelPath)); %#ok<NASGU>
        end

        % STEP 5: Install RDKit
        cmds = emk.setup.buildOnlineCommands(plan, ...
            PipWheelPath=wheelPath, Proxy=proxy);
        system(cmds.mkdirTarget);
        logInfo("installOnline: Installing %s ...", plan.rdkitSpec);
        [status, output] = system(cmds.installRdkit);
        if status ~= 0
            error("emk:setup:installOnline:rdkitInstallFailed", ...
                "pip install %s failed (exit code %d):\n%s", ...
                plan.rdkitSpec, status, output);
        end
        logInfo("installOnline: %s installed.", plan.rdkitSpec);
    end

    % STEP 6: Insert the target directory into py.sys.path
    insertSysPath_(plan.installDir);

    % STEP 7: Final smoke test
    result = emk.setup.verify();
    if ~result.python || ~result.rdkit
        logWarn("installOnline: Verify failed (python=%d, rdkit=%d).", ...
            result.python, result.rdkit);
    else
        info = struct("rdkitVersion", result.rdkitVersion, "pythonVersion", plan.pythonVersion, ...
            "platform", "online", "installDir", plan.installDir, "persistent", plan.persistent);
        lines = emk.setup.formatReadyMessage(info);
        for k = 1:numel(lines)
            logInfo("%s", lines(k));
        end
    end

    % STEP 8: Expand use-case groups into individual library flags, then install
    cfg = emk.setup.expandUseCases(cfg);
    if isfield(cfg, "optionalLibraries")
        libs = fieldnames(cfg.optionalLibraries);
        for k = 1:numel(libs)
            libName = libs{k};
            if islogical(cfg.optionalLibraries.(libName)) && ...
                    cfg.optionalLibraries.(libName)
                logInfo("installOnline: Installing optional library '%s' ...", libName);
                try
                    installOptionalLib_(libName, plan, wheelPath, proxy, ...
                        pinnedVersion_(cfg, libName));
                catch ME
                    logWarn("installOnline: Optional library '%s' failed: %s", ...
                        libName, ME.message);
                end
            end
        end
    end
end

% =========================================================================
% Private helpers
% =========================================================================

function tf = hasPip_()
% True if the system Python already has pip.
    [status, ~] = system("unset LD_LIBRARY_PATH; python3 -m pip --version 2>&1");
    tf = status == 0;
end

% -------------------------------------------------------------------------
function dirs = probeDirs_(preferPersistent)
% Candidate target directories.  A directory is offered only when its parent
% is writable.  Nothing is created here, and the MATLAB Drive is probed only
% when needed (a probe file would be synced to the cloud).
    home = string(getenv("HOME"));
    if strlength(home) == 0
        home = "/home/matlab";
        logWarn("installOnline: HOME env var not set; using fallback: %s", home);
    end
    dirs = struct("home", "", "drive", "", "tmp", "");
    homeDir = fullfile(home, "emk_site");
    if canWriteIn_(home)
        dirs.home = string(homeDir);
    end
    if preferPersistent || strlength(dirs.home) == 0
        driveRoot = "/MATLAB Drive";
        if canWriteIn_(driveRoot)
            dirs.drive = string(fullfile(driveRoot, "emk_site"));
        end
    end
    tmpRoot = string(tempdir);
    if strlength(dirs.home) == 0 && canWriteIn_(tmpRoot)
        dirs.tmp = string(fullfile(tmpRoot, "emk_site"));
    end
end

% -------------------------------------------------------------------------
function tf = canWriteIn_(folder)
% Probe writability by creating and deleting a small file.
    tf = false;
    if ~isfolder(folder)
        return;
    end
    probe = fullfile(folder, sprintf(".emk_probe_%d", randi(1e9)));
    fid = fopen(probe, "w");
    if fid < 0
        return;
    end
    fclose(fid);
    delete(probe);
    tf = true;
end

% -------------------------------------------------------------------------
function tf = isRdkitInstalled_(plan)
% True if rdkit-<version>.dist-info exists in the target directory.
% pip (PEP 440) drops leading zeros (e.g. "2024.03.6" -> "2024.3.6"), so
% versions are normalized before comparison.
    tf = false;
    hits = dir(fullfile(plan.installDir, "rdkit-*.dist-info"));
    wanted = normalizeVer_(extractAfter(plan.rdkitSpec, "=="));
    for k = 1:numel(hits)
        found = extractBetween(string(hits(k).name), "rdkit-", ".dist-info");
        if normalizeVer_(found) == wanted
            tf = true;
            return;
        end
    end
end

% -------------------------------------------------------------------------
function v = normalizeVer_(raw)
% Remove leading zeros from each numeric segment ("2024.03.6" -> "2024.3.6").
    parts = strsplit(strtrim(string(raw)), ".");
    normed = arrayfun(@(p) string(str2double(p)), parts);
    v = strjoin(normed, ".");
end

% -------------------------------------------------------------------------
function wheelPath = fetchPipWheel_(plan, proxy)
% Download the pinned pip wheel from PyPI and verify its SHA-256 against
% config/compat.json (pipWheel).  Returns the local wheel path.
    root = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
    compat = jsondecode(fileread(fullfile(root, "config", "compat.json")));
    pw = compat.pipWheel;
    prefix = "";
    if plan.unsetLdLibraryPath
        prefix = "unset LD_LIBRARY_PATH; ";
    end
    proxyArg = "";
    if strlength(proxy) > 0
        proxyArg = " -x """ + proxy + """";
    end

    jsonFile  = string(tempname) + ".json";
    cleanJson = onCleanup(@() deleteIfFile_(jsonFile)); %#ok<NASGU>
    logInfo("installOnline: Fetching pip %s metadata from PyPI ...", pw.version);
    cmd = prefix + "curl -sS -f" + proxyArg + " -o """ + jsonFile + ...
        """ https://pypi.org/pypi/pip/" + string(pw.version) + "/json 2>&1";
    [status, output] = system(cmd);
    if status ~= 0
        error("emk:setup:installOnline:pipBootstrapFailed", ...
            "Failed to fetch pip metadata (exit code %d):\n%s", status, output);
    end
    meta = jsondecode(fileread(jsonFile));
    urls = meta.urls;
    if iscell(urls)
        urls = [urls{:}];
    end
    idx = find(string({urls.filename}) == string(pw.filename), 1);
    if isempty(idx)
        error("emk:setup:installOnline:pipBootstrapFailed", ...
            "PyPI metadata has no file named %s.", pw.filename);
    end

    wheelPath = fullfile(tempdir, string(pw.filename));
    logInfo("installOnline: Downloading %s ...", pw.filename);
    cmd = prefix + "curl -sS -f -L" + proxyArg + " -o """ + wheelPath + ...
        """ """ + string(urls(idx).url) + """ 2>&1";
    [status, output] = system(cmd);
    if status ~= 0
        deleteIfFile_(wheelPath);
        error("emk:setup:installOnline:pipBootstrapFailed", ...
            "Failed to download the pip wheel (exit code %d):\n%s", status, output);
    end
    if ~emk.setup.verifySha256(wheelPath, string(pw.sha256))
        deleteIfFile_(wheelPath);
        error("emk:setup:installOnline:sha256Mismatch", ...
            "SHA-256 of %s does not match the pinned value; wheel deleted.", ...
            pw.filename);
    end
    logInfo("installOnline: pip wheel SHA-256 verified.");
end

% -------------------------------------------------------------------------
function deleteIfFile_(f)
    if strlength(f) > 0 && isfile(f)
        delete(f);
    end
end

% -------------------------------------------------------------------------
function insertSysPath_(installDir)
% Insert the target directory into py.sys.path at index 0 (once).
% MATLAB's pyenv does not pick up --target directories automatically.
    existing = string(cellfun(@char, cell(py.sys.path), "UniformOutput", false));
    if any(existing == string(installDir))
        return;
    end
    logInfo("installOnline: Inserting into py.sys.path: %s", installDir);
    try
        py.sys.path().insert(int32(0), char(installDir));
    catch ME
        logWarn("installOnline: py.sys.path insert failed: %s", ME.message);
    end
end

% -------------------------------------------------------------------------
function proxy = proxyFromConfig_(cfg)
% Proxy URL from cfg.python.proxy, or "" when none is configured.
    proxy = "";
    if isfield(cfg, "python") && isfield(cfg.python, "proxy") && ...
            ~isempty(cfg.python.proxy)
        proxy = string(cfg.python.proxy);
    end
end

% -------------------------------------------------------------------------
function ver = pinnedVersion_(cfg, name)
% Pin from cfg.extraLibraries for the reproduction set only (ADR-020 rev.1-b).
% Other optional libraries stay unpinned on Online.
    ver = "";
    reproCfg = emk.setup.expandUseCases(struct("useCase", struct("repro", true)));
    if isfield(reproCfg.optionalLibraries, name) && ...
            isfield(cfg, "extraLibraries") && isfield(cfg.extraLibraries, name)
        ver = string(cfg.extraLibraries.(name));
    end
end

% -------------------------------------------------------------------------
function installOptionalLib_(name, plan, wheelPath, proxy, ver)
% Install a Track 1 optional library into the same target directory.
    pipName = resolveOnlinePipName_(name);
    if strlength(pipName) == 0
        logWarn("installOnline: Unknown optional library '%s' -- skipping.", name);
        return;
    end
    if plan.pipBootstrap == "wheelOnPythonPath" && ~isfile(wheelPath)
        wheelPath = fetchPipWheel_(plan, proxy);
        cleaner = onCleanup(@() deleteIfFile_(wheelPath)); %#ok<NASGU>
    end
    cmds = emk.setup.buildOnlineCommands(plan, PipWheelPath=wheelPath, ...
        Proxy=proxy, Packages=pipName, Version=ver);
    [status, output] = system(cmds.installPackages);
    if status ~= 0
        error("emk:setup:installOnline:optionalInstallFailed", ...
            "pip install %s failed (exit code %d):\n%s", pipName, status, output);
    end
    logInfo("installOnline: %s installed.", name);
end

% -------------------------------------------------------------------------
function pipName = resolveOnlinePipName_(name)
% Map user-facing library name to pip package specifier for MATLAB Online (Linux).
% Returns empty string for unrecognised names (caller skips gracefully).
    switch name
        case "pubchempy",       pipName = "pubchempy";
        case "mordred",         pipName = "mordredcommunity";
        case "biopython",       pipName = "biopython";
        case "gemmi",           pipName = "gemmi";
        case "scipy",           pipName = "scipy";
        case "torch",           pipName = "torch --index-url https://download.pytorch.org/whl/cpu";
        case "torch_geometric", pipName = "torch_geometric";
        case "transformers",    pipName = "transformers";
        case "datasets",        pipName = "datasets";
        case "pandas",          pipName = "pandas";
        case "scikit_learn",    pipName = "scikit-learn";
        case "shap",            pipName = "shap";
        case "onnx",            pipName = "onnx";
        case "onnxscript",      pipName = "onnxscript";
        otherwise,              pipName = "";
    end
end
