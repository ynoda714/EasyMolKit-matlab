function result = ensure(options)
% ensure  Prepare RDKit if needed for this session.
% Arguments: Config (struct), Force (logical).
% Returns: verify result with action. Error IDs: emk:setup:ensure:notReady.
% See also: emk.setup.verify, emk.setup.smoke
    arguments
        options.Config struct = struct()
        options.Force (1,1) logical = false
    end
    s = emk.setup.verify(Quiet=true);
    online = emk.util.isOnline();
    action = emk.setup.decideEnsureAction(online, s, Force=options.Force);
    if action == "installOnline"
        if isempty(fieldnames(options.Config))
            emk.setup.installOnline();
        else
            emk.setup.installOnline(Config=options.Config);
        end
    elseif action == "install"
        if isempty(fieldnames(options.Config))
            emk.setup.install();
        else
            emk.setup.install(Config=options.Config);
        end
    end
    if action ~= "none"
        s = emk.setup.verify(Quiet=true);
        if ~s.rdkit
            error("emk:setup:ensure:notReady", ...
                "Check emk.setup.verify() and see docs/quickstart.md.");
        end
    end
    if action ~= "installOnline"
        platform = "windows";
        if online
            platform = "online";
        end
        parts = split(s.version, ".");
        pyVersion = strjoin(parts(1:min(2,numel(parts))), ".");
        info = struct("rdkitVersion", s.rdkitVersion, "pythonVersion", pyVersion, ...
            "platform", platform, "installDir", "", "persistent", false);
        lines = emk.setup.formatReadyMessage(info);
        for k = 1:numel(lines)
            logInfo("%s", lines(k));
        end
    end
    result = s;
    result.action = action;
end
