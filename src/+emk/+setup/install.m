function install(options)
% install Install embedded Python 3.14 and official RDKit on Desktop.
%   emk.setup.install() uses the pins in config/compat.json. PythonVersion
%   selects a supported major.minor version; its default is the table default.
%   Config optionally supplies settings and optional library selections.
%   The installer checks the plan and existing environment, downloads and
%   verifies Python and the pip wheel, installs RDKit, initializes Python,
%   verifies it, and installs enabled optional libraries.
%   Errors use emk:setup:install: followed by notDesktop, unsupported,
%   pathTooLong, legacyPythonEnv, downloadFailed, sha256Mismatch,
%   extractFailed, pipBootstrapFailed, or rdkitInstallFailed.
    arguments
        options.Config struct = struct()
        options.PythonVersion (1,1) string = ""
        options.Offline (1,1) string = ""
    end
    if emk.util.isOnline()
        error("emk:setup:install:notDesktop", ...
            "install() is for Desktop only. Use emk.setup.installOnline() on MATLAB Online.");
    end
    if isempty(fieldnames(options.Config))
        cfg = emkLoadConfig();
    else
        cfg = options.Config;
    end
    root = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
    compat = jsondecode(fileread(fullfile(root, "config", "compat.json")));
    embeddedDir = fullfile(pwd, cfg.python.embedded_dir);
    state = emk.setup.readDesktopState(embeddedDir);
    platform = "linux";
    if ispc
        platform = "windows";
    elseif ismac
        platform = "macos";
    end
    dirs = struct("home", "", "drive", "", "tmp", "");
    plan = emk.setup.decideInstallPlan("R" + string(version("-release")), ...
        options.PythonVersion, platform, state.hasPip, dirs);
    parts = split(string(compat.embeddable.version), ".");
    pinnedMinor = parts(1) + "." + parts(2);
    if ~plan.supported || plan.pythonVersion ~= pinnedMinor
        error("emk:setup:install:unsupported", ...
            "Python version '%s' is unsupported. %s", options.PythonVersion, plan.hint);
    end
    target = fullfile(embeddedDir, "Lib", "site-packages", "rdkit");
    n = strlength(target);
    if n > 240
        error("emk:setup:install:pathTooLong", ...
            "Install path length (%d chars) exceeds 240-char limit. Path: %s", n, target);
    elseif n > 200
        logWarn("install: Path length %d exceeds 200 chars; Windows MAX_PATH issues are possible.", n);
    end
    action = emk.setup.decideDesktopAction(state, plan);
    if action == "legacy"
        error("emk:setup:install:legacyPythonEnv", ...
            "Delete the python_env folder and rerun emk.setup.install().");
    end
    proxy = "";
    if isfield(cfg.python, "proxy") && ~isempty(cfg.python.proxy)
        proxy = string(cfg.python.proxy);
    end
    items = emk.setup.bundleItems(compat);
    offline = options.Offline ~= "";
    if offline
        if ~isfolder(options.Offline)
            error("emk:setup:install:bundleNotFound", "Bundle folder not found: %s", options.Offline);
        end
        report = emk.setup.checkBundle(options.Offline, items);
        if ~report.ok
            error("emk:setup:install:bundleIncomplete", "Bundle missing or mismatched files: %s", ...
                strjoin([report.missing; report.mismatched], ", "));
        end
    end
    if action == "install"
        if offline
            zipPath = fullfile(options.Offline, items.filename(1));
        else
            zipPath = string(tempname) + ".zip";
            cleanup = onCleanup(@() deleteIfFile_(zipPath)); %#ok<NASGU>
            download_(zipPath, items.url(1), proxy);
            checkHash_(zipPath, items.sha256(1));
        end
        try
            unzip(zipPath, embeddedDir);
        catch ME
            error("emk:setup:install:extractFailed", "Python extraction failed: %s", ME.message);
        end
    end
    if action ~= "skip" || offline
        if action ~= "skip", enableSite_(embeddedDir); end
        reqItems = items;
        if ~offline, reqItems = items(items.group == "core", :); end
        reqPath = string(tempname) + ".txt";
        cleanReq = onCleanup(@() deleteIfFile_(reqPath)); %#ok<NASGU>
        fid = fopen(reqPath, "wb");
        if fid < 0, error("emk:setup:install:rdkitInstallFailed", "Cannot create requirements file."); end
        reqCleanup = onCleanup(@() fclose(fid));
        reqText = char(emk.setup.formatRequirements(reqItems));
        if fwrite(fid, reqText, "char") ~= numel(reqText)
            error("emk:setup:install:rdkitInstallFailed", "Cannot write requirements file.");
        end
        clear reqCleanup
        links = "";
        if offline, links = options.Offline; end
        cmds = emk.setup.buildDesktopCommands(plan, ...
            PythonExe=string(fullfile(embeddedDir, "python.exe")), Proxy=proxy, ...
            RequirementsFile=reqPath, FindLinks=links);
        if ~state.hasPip || action == "install"
            bootstrapPip_(compat.pipWheel, embeddedDir, proxy, cmds, links);
        end
        [status, output] = system(cmds.installRequirements);
        if status ~= 0
            if contains(output, "403") || contains(lower(output), "forbidden")
                error("emk:setup:install:rdkitInstallFailed", ...
                    "PyPI access blocked (HTTP 403). Use MATLAB Online and emk.setup.installOnline(). Details: %s", output);
            end
            error("emk:setup:install:rdkitInstallFailed", ...
                "pip install failed (exit code %d): %s", status, output);
        end
    end
    emk.setup.initPython();
    result = emk.setup.verify();
    if ~result.python || ~result.rdkit
        lines = emk.setup.formatSacGuidance();
        for k = 1:numel(lines)
            logWarn("%s", lines(k));
        end
    else
        logInfo("install: Embedded Python and RDKit setup complete.");
    end
    % STEP 12: Expand use-case groups into individual library flags, then install
    cfg = emk.setup.expandUseCases(cfg);
    if isfield(cfg, "optionalLibraries")
        libs = fieldnames(cfg.optionalLibraries);
        for k = 1:numel(libs)
            libName = libs{k};
            if islogical(cfg.optionalLibraries.(libName)) && ...
                    cfg.optionalLibraries.(libName)
                if offline
                    if ~strcmpi(libName, "biopython")
                        logWarn("install: Optional library '%s' skipped offline.", libName);
                    end
                    continue;
                end
                logInfo("install: Installing optional library '%s' ...", libName);
                try
                    emk.setup.installExtra(libName, Config=cfg);
                catch ME
                    logWarn("install: Optional library '%s' failed: %s", ...
                        libName, ME.message);
                end
            end
        end
    end
end

function download_(path, url, proxy)
    try
        emk.setup.downloadFile(url, path, Proxy=proxy);
    catch ME
        error("emk:setup:install:downloadFailed", "Download failed: %s", ME.message);
    end
end

function checkHash_(path, expected)
    if ~emk.setup.verifySha256(path, expected)
        deleteIfFile_(path);
        error("emk:setup:install:sha256Mismatch", "SHA-256 mismatch; downloaded file deleted.");
    end
end

function enableSite_(embeddedDir)
    files = dir(fullfile(embeddedDir, "python3*._pth"));
    if isempty(files)
        error("emk:setup:install:extractFailed", "Python _pth file not found.");
    end
    path = fullfile(embeddedDir, files(1).name);
    try
        [updated, changed] = emk.setup.enableImportSiteText(fileread(path));
        if changed
            fid = fopen(path, "wb");
            if fid < 0
                error("Cannot open _pth file for writing.");
            end
            cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
            count = fwrite(fid, char(updated), "char");
            if count ~= strlength(updated)
                error("Could not write the complete _pth file.");
            end
        end
    catch ME
        error("emk:setup:install:extractFailed", "Cannot enable site: %s", ME.message);
    end
end

function bootstrapPip_(pin, embeddedDir, proxy, cmds, links)
    wheel = string(tempname) + ".zip";
    cleanWheel = onCleanup(@() deleteIfFile_(wheel)); %#ok<NASGU>
    if links ~= ""
        copyfile(fullfile(links, string(pin.filename)), wheel);
    else
        download_(wheel, string(pin.url), proxy);
        checkHash_(wheel, string(pin.sha256));
    end
    try
        unzip(wheel, fullfile(embeddedDir, "Lib", "site-packages"));
    catch ME
        error("emk:setup:install:pipBootstrapFailed", "pip extraction failed: %s", ME.message);
    end
    [status, output] = system(cmds.pipVersion);
    if status ~= 0
        error("emk:setup:install:pipBootstrapFailed", "pip verification failed: %s", output);
    end
end

function deleteIfFile_(path)
    if isfile(path)
        delete(path);
    end
end
