function action = decideDesktopAction(state, plan)
% decideDesktopAction Choose the required embedded installation action.
    if ~plan.supported
        error("emk:setup:decideDesktopAction:unsupportedPlan", "Unsupported plan.");
    end
    if state.pythonVersion == ""
        action = "install";
    elseif state.pythonVersion ~= plan.pythonVersion
        action = "legacy";
    elseif ~state.hasPip || normalize_(state.rdkitVersion) ~= normalize_(extractAfter(plan.rdkitSpec, "=="))
        action = "installRdkit";
    else
        action = "skip";
    end
end

function v = normalize_(raw)
    if strlength(raw) == 0
        v = "";
        return
    end
    parts = split(string(raw), ".");
    v = strjoin(arrayfun(@(x) string(str2double(x)), parts), ".");
end
