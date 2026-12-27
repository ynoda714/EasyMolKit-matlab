function lines = formatReadyMessage(info)
% formatReadyMessage  Format setup completion information.
% Arguments: info struct with versions, platform, installDir and persistent.
% Returns: string row vector. Error IDs: emk:setup:formatReadyMessage:invalidInfo.
% See also: emk.setup.ensure, emk.setup.installOnline
    arguments
        info
    end
    if ~isstruct(info) || ~isscalar(info) || ~all(isfield(info, ...
            ["rdkitVersion", "pythonVersion", "platform", "installDir", "persistent"]))
        error("emk:setup:formatReadyMessage:invalidInfo", "Invalid setup information.");
    end
    if ~islogical(info.persistent) || ~isscalar(info.persistent)
        error("emk:setup:formatReadyMessage:invalidInfo", "Invalid setup information.");
    end
    lines = "RDKit " + string(info.rdkitVersion) + " (Python " + string(info.pythonVersion) + ") is ready.";
    if string(info.platform) == "online" && strlength(string(info.installDir)) > 0
        if info.persistent
            lines(end+1) = "It is installed in MATLAB Drive and stays between sessions.";
            lines(end+1) = "MATLAB Drive resyncs these files at the start of each session, which can take a couple of minutes.";
        else
            lines(end+1) = "It is installed in a temporary folder that is deleted when this MATLAB Online session ends.";
            lines(end+1) = "In the next session, run emk.setup.ensure() again (it takes a few seconds).";
        end
    end
end
