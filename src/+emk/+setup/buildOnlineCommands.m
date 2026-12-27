function cmds = buildOnlineCommands(plan, options)
% buildOnlineCommands  Construct commands for an Online target installation.
    arguments
        plan
        options.PipWheelPath (1,1) string = ""
        options.Proxy (1,1) string = ""
        options.Packages (1,:) string = strings(1,0)
        options.Version (1,1) string = ""
    end
    % Version pins one package: "name [pip options]" -> "name==ver [pip options]".
    if strlength(options.Version) > 0
        if numel(options.Packages) ~= 1
            error("emk:setup:buildOnlineCommands:ambiguousVersion", ...
                "Version needs exactly one package.");
        end
        options.Packages = regexprep(options.Packages, "^(\S+)", "$1==" + options.Version);
    end
    if ~isstruct(plan) || ~isscalar(plan) || ~isfield(plan, "supported")
        error("emk:setup:buildOnlineCommands:invalidPlan", "Invalid plan.");
    end
    if ~plan.supported
        error("emk:setup:buildOnlineCommands:unsupportedPlan", "Unsupported plan.");
    end
    if plan.method ~= "target"
        error("emk:setup:buildOnlineCommands:notTargetMethod", "Expected target method.");
    end
    prefix = "";
    if plan.unsetLdLibraryPath
        prefix = "unset LD_LIBRARY_PATH; ";
    end
    py = "python3 -m pip";
    if plan.pipBootstrap == "wheelOnPythonPath"
        if strlength(options.PipWheelPath) == 0
            error("emk:setup:buildOnlineCommands:missingPipWheel", "Pip wheel path required.");
        end
        py = "PYTHONPATH=""" + options.PipWheelPath + """ " + py;
    end
    base = prefix + py + " install --target """ + plan.installDir + ...
        """ --no-input --disable-pip-version-check";
    if strlength(options.Proxy) > 0
        base = base + " --proxy """ + options.Proxy + """";
    end
    cmds = struct("pipCheck", prefix + "python3 -m pip --version 2>&1", ...
        "mkdirTarget", "mkdir -p """ + plan.installDir + """", ...
        "installRdkit", base + " " + plan.rdkitSpec + " 2>&1", ...
        "installPackages", "");
    if ~isempty(options.Packages)
        cmds.installPackages = base + " " + strjoin(options.Packages, " ") + " 2>&1";
    end
end
