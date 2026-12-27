function lines = formatSmokeSummary(checks)
% formatSmokeSummary  Format smoke check results.
% Arguments: checks struct array with name, passed and detail.
% Returns: string row vector. Error IDs: invalidChecks, noChecks (emk:setup:formatSmokeSummary).
% See also: emk.setup.smoke
    arguments
        checks
    end
    if ~isstruct(checks)
        error("emk:setup:formatSmokeSummary:invalidChecks", "Checks must be a struct.");
    end
    if isempty(checks)
        error("emk:setup:formatSmokeSummary:noChecks", "No checks provided.");
    end
    if ~all(isfield(checks, ["name", "passed", "detail"]))
        error("emk:setup:formatSmokeSummary:invalidChecks", "Missing check fields.");
    end
    lines = strings(1, numel(checks)+1);
    for k = 1:numel(checks)
        if ~islogical(checks(k).passed) || ~isscalar(checks(k).passed)
            error("emk:setup:formatSmokeSummary:invalidChecks", "Invalid check status.");
        end
        status = "FAIL";
        if checks(k).passed
            status = "PASS";
        end
        lines(k) = "  [" + status + "] " + string(checks(k).name) + " -- " + string(checks(k).detail);
    end
    n = sum([checks.passed]);
    lines(end) = sprintf("RESULT: %d PASS / %d FAIL / %d Total", n, numel(checks)-n, numel(checks));
end
