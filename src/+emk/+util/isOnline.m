function tf = isOnline()
% isOnline  Detect whether the current session is running in MATLAB Online.
%
%   tf = isOnline()
%
%   Returns true if running in MATLAB Online, false for Desktop.
%
%   Detection order (platform_support.md sec.3):
%     1. ismatlabonline()  - Used only when it exists (not recognized in R2026b Desktop)
%     2. Env var MATLAB_ONLINE="true"  - Set by MATLAB Online infrastructure
%     3. ispc() == false AND computer("arch") == "glnxa64"  - Heuristic fallback
%        (MATLAB Online runs on Linux x64; Desktop Windows is "pcwin64")
%
%   Note: The heuristic (step 3) cannot distinguish MATLAB Online from
%   Linux Desktop; treat its result as informational only.

    % --- Step 1: ismatlabonline(), when this release provides it ---
    if exist("ismatlabonline", "builtin") || exist("ismatlabonline", "file")
        tf = ismatlabonline();
        return;
    end

    % --- Step 2: environment variable set by MATLAB Online infrastructure ---
    envVal = getenv("MATLAB_ONLINE");
    if ~isempty(envVal)
        tf = strcmp(lower(envVal), "true") || strcmp(envVal, "1");
        return;
    end

    % --- Step 3: heuristic fallback ---
    tf = ~ispc() && isequal(computer("arch"), "glnxa64");
end
