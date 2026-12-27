function tf = isValid(smiles)
% isValid  Check whether a SMILES string represents a valid molecule.
%
%   tf = emk.mol.isValid(smiles)
%
%   Returns true if smiles can be parsed by RDKit into a valid Mol object,
%   false otherwise.  Unlike fromSmiles, this function never throws for
%   parse failures or unsupported input types; it returns false instead.
%   Unexpected Python exceptions (environment errors) are wrapped and
%   re-thrown as rdkitError to surface genuine RDKit installation issues.
%
%   Arguments:
%     smiles  - (string | char) SMILES string to validate.
%               Non-string/char inputs return false without error.
%
%   Returns:
%     tf      - logical scalar. true if parseable, false otherwise.
%
%   Errors:
%     emk:mol:isValid:rdkitError  - RDKit is unusable (import failed, or an
%                                     unexpected Python exception). This is an
%                                     environment issue, not a parse failure,
%                                     so it is raised rather than reported as
%                                     an invalid SMILES.
%
%   Example:
%     tf = emk.mol.isValid("CCO");              % true
%     tf = emk.mol.isValid("XYZ");              % false
%     tf = emk.mol.isValid("");                 % false
%     tf = emk.mol.isValid(42);                 % false (no throw)
%
%   See also: emk.mol.fromSmiles

    % --- Non-string inputs are never valid SMILES; return false, no throw ---
    if ~(ischar(smiles) || isStringScalar(smiles))
        logDebug("isValid: non-string input (%s) -> false", class(smiles));
        tf = false;
        return;
    end

    logDebug("isValid: checking '%s'", string(smiles));

    % --- Delegate to fromSmiles; treat parse errors as false ---
    %
    % fromSmiles throws:
    %   invalidInput  - cannot happen here; type check above already passed
    %   invalidSmiles - empty string, whitespace, or RDKit returns None
    %                   -> return false (expected validation failure)
    %   rdkitError    - unexpected Python exception
    %                   -> re-throw so the caller knows RDKit is broken
    %
    % Anything else is an environment failure, not a parse failure.  The most
    % common one is emk:util:rdkitModule:importFailed, raised before the call
    % to RDKit when the package cannot be imported at all.  Those must NOT be
    % reported as "this SMILES is invalid": that made isValid return false for
    % every input on a machine without RDKit, which hid the real problem.
    try
        emk.mol.fromSmiles(smiles);
        tf = true;
    catch ME
        isParseFailure = strcmp(ME.identifier, "emk:mol:fromSmiles:invalidSmiles") ...
            || strcmp(ME.identifier, "emk:mol:fromSmiles:invalidInput");
        if ~isParseFailure
            error("emk:mol:isValid:rdkitError", ...
                "RDKit is not usable while validating '%s' (%s): %s", ...
                string(smiles), ME.identifier, ME.message);
        end
        tf = false;
    end

    logDebug("isValid: '%s' -> %d", string(smiles), tf);
end
