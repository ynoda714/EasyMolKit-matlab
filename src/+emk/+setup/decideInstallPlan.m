function plan = decideInstallPlan(matlabRelease, pythonVersion, platform, hasPip, writableDirs, options)
% decideInstallPlan Decide an RDKit installation plan from supplied facts.
%   PLAN = emk.setup.decideInstallPlan(RELEASE, PYTHON, PLATFORM, HASPIP,
%   DIRS, Compat=TABLE, PreferPersistent=TF) returns a 13-field struct.
%   DIRS contains home, drive and tmp installation paths. Empty PYTHON uses
%   the compatibility table default. Compat defaults to config/compat.json.
%   Invalid inputs raise emk:setup:decideInstallPlan:invalidRelease,
%   invalidPythonVersion, invalidPlatform, or invalidWritableDirs (with the
%   same prefix). Unsupported combinations return a reason and hint.
%   See also emk.setup.install, emk.setup.installOnline.
arguments
    matlabRelease (1,1) string
    pythonVersion (1,1) string
    platform (1,1) string
    hasPip (1,1) logical
    writableDirs
    options.Compat (1,1) struct = struct()
    options.PreferPersistent (1,1) logical = false
end
if ismissing(matlabRelease) || isempty(regexpi(matlabRelease, "^r\d{4}[ab]$", "once"))
    error("emk:setup:decideInstallPlan:invalidRelease", "Invalid MATLAB release.");
end
if ismissing(pythonVersion) || (pythonVersion ~= "" && isempty(regexp(pythonVersion, "^\d+\.\d+(\.\d+)?$", "once")))
    error("emk:setup:decideInstallPlan:invalidPythonVersion", "Invalid Python version.");
end
platform = lower(platform);
if ismissing(platform) || ~any(platform == ["windows", "online", "linux", "macos"])
    error("emk:setup:decideInstallPlan:invalidPlatform", "Invalid platform.");
end
if ~isstruct(writableDirs) || ~isscalar(writableDirs) || ~all(isfield(writableDirs, ["home","drive","tmp"]))
    error("emk:setup:decideInstallPlan:invalidWritableDirs", "Writable directories must have home, drive and tmp fields.");
end
compat = options.Compat;
if isempty(fieldnames(compat))
    root = mfilename("fullpath");
    for i = 1:4
        root = fileparts(root);
    end
    compat = jsondecode(fileread(fullfile(root, "config", "compat.json")));
end
compat.releases = string(compat.releases);
compat.pythonSupported = string(compat.pythonSupported);
compat.pythonDefault = string(compat.pythonDefault);
compat.rdkit.version = string(compat.rdkit.version);
compat.rdkit.tags = string(compat.rdkit.tags);
compat.desktopPlatforms = string(compat.desktopPlatforms);
compat.legacyTag = string(compat.legacyTag);
plan = struct("supported", false, "reason", "", "hint", "", ...
    "pythonVersion", "", "pythonTag", "", "rdkitSpec", "", ...
    "method", "", "pipBootstrap", "", "installDir", "", ...
    "persistent", false, "unsetLdLibraryPath", false, "importVia", "", ...
    "warnings", strings(0,1));
release = "R" + extractBetween(matlabRelease, 2, 5) + lower(extractAfter(matlabRelease, 5));
if ~any(compat.releases == release, "all")
    plan.reason = "unsupportedRelease";
    plan.hint = "Use the legacy release " + compat.legacyTag + ".";
    return
end
if pythonVersion == ""
    pythonVersion = compat.pythonDefault;
end
parts = split(pythonVersion, ".");
plan.pythonVersion = parts(1) + "." + parts(2);
if ~any(compat.pythonSupported == plan.pythonVersion, "all")
    plan.reason = "unsupportedPython";
    plan.hint = "Choose a supported Python version.";
    return
end
plan.pythonTag = "cp" + erase(plan.pythonVersion, ".");
if ~any(compat.rdkit.tags == plan.pythonTag, "all")
    plan.reason = "noRdkitWheel";
    plan.hint = "Choose a Python version with an RDKit wheel.";
    return
end
if platform ~= "online" && ~any(compat.desktopPlatforms == platform, "all")
    plan.reason = "unsupportedPlatform";
    plan.hint = "Choose a supported desktop platform or MATLAB Online.";
    plan.method = "none";
    return
end
if platform == "online"
    order = ["home", "drive", "tmp"];
    if options.PreferPersistent
        order = ["drive", "home", "tmp"];
    end
    selected = "";
    for name = order
        value = string(writableDirs.(name));
        if strlength(value) > 0
            selected = name;
            plan.installDir = value;
            break
        end
    end
    if selected == ""
        plan.reason = "noWritableDir";
        plan.hint = "Provide a writable installation directory.";
        return
    end
    plan.method = "target";
    plan.persistent = selected == "drive";
    plan.unsetLdLibraryPath = true;
    plan.importVia = "importlib";
    if selected == "tmp"
        plan.warnings(end+1,1) = "The temporary installation directory is not persistent.";
    end
    if options.PreferPersistent && selected ~= "drive"
        plan.warnings(end+1,1) = "A persistent drive directory was not available.";
    end
    if ~hasPip
        plan.pipBootstrap = "wheelOnPythonPath";
    end
else
    plan.method = "embedded";
    plan.installDir = "python_env";
    plan.persistent = true;
    plan.importVia = "direct";
    if ~hasPip
        plan.pipBootstrap = "extractWheel";
    end
end
if hasPip
    plan.pipBootstrap = "none";
end
plan.rdkitSpec = "rdkit==" + compat.rdkit.version;
plan.supported = true;
end
