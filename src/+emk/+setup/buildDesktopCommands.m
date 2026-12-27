function cmds = buildDesktopCommands(plan, options)
% buildDesktopCommands Construct commands for an embedded Python installation.
    arguments
        plan
        options.PythonExe (1,1) string = ""
        options.Proxy (1,1) string = ""
        options.Packages (1,:) string = strings(1,0)
        options.RequirementsFile (1,1) string = ""
        options.FindLinks (1,1) string = ""
    end
    if ~isstruct(plan) || ~isscalar(plan) || ~all(isfield(plan, ["supported", "method", "rdkitSpec"]))
        error("emk:setup:buildDesktopCommands:invalidPlan", "Invalid plan.");
    end
    if ~plan.supported
        error("emk:setup:buildDesktopCommands:unsupportedPlan", "Unsupported plan.");
    end
    if plan.method ~= "embedded"
        error("emk:setup:buildDesktopCommands:notEmbeddedMethod", "Expected embedded method.");
    end
    if strlength(options.PythonExe) == 0
        error("emk:setup:buildDesktopCommands:missingPythonExe", "Python executable required.");
    end
    py = """" + options.PythonExe + """ -m pip";
    base = py + " install --no-warn-script-location --no-input --disable-pip-version-check";
    if strlength(options.FindLinks) > 0
        % A trailing backslash would escape the closing quote on Windows.
        links = regexprep(options.FindLinks, "[\\/]+$", "");
        if endsWith(links, ":")
            links = links + "\.";
        end
        base = base + " --no-index --find-links """ + links + """";
    elseif strlength(options.Proxy) > 0
        base = base + " --proxy """ + options.Proxy + """";
    end
    cmds = struct("pipVersion", py + " --version 2>&1", ...
        "installRequirements", "", "installPackages", "");
    if options.RequirementsFile ~= ""
        cmds.installRequirements = base + " --only-binary=:all: --require-hashes -r """ + options.RequirementsFile + """ 2>&1";
    end
    if ~isempty(options.Packages)
        cmds.installPackages = base + " " + strjoin(options.Packages, " ") + " 2>&1";
    end
end
