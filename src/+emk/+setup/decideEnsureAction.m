function action = decideEnsureAction(isOnline, state, options)
% decideEnsureAction  Select the setup action from the current state.
% Arguments: isOnline, state; Force (logical, default false).
% Returns: action (string). Error IDs: emk:setup:decideEnsureAction:invalidState.
% See also: emk.setup.ensure, emk.setup.verify
    arguments
        isOnline (1,1) logical
        state
        options.Force (1,1) logical = false
    end
    if ~isstruct(state) || ~isscalar(state) || ~all(isfield(state, ["python", "rdkit"]))
        error("emk:setup:decideEnsureAction:invalidState", "Invalid setup state.");
    end
    if ~islogical(state.python) || ~isscalar(state.python) || ...
            ~islogical(state.rdkit) || ~isscalar(state.rdkit) || (state.rdkit && ~state.python)
        error("emk:setup:decideEnsureAction:invalidState", "Invalid setup state.");
    end
    if state.rdkit && ~options.Force
        action = "none";
    elseif isOnline
        action = "installOnline";
    else
        action = "install";
    end
end
