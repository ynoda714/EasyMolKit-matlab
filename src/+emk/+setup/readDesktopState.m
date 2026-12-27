function state = readDesktopState(embeddedDir)
% readDesktopState Inspect embedded Python and installed package files.
    state = struct("pythonVersion", "", "rdkitVersion", "", "hasPip", false);
    if isfile(fullfile(embeddedDir, "python.exe"))
        state.pythonVersion = "unknown";
        files = dir(fullfile(embeddedDir, "python3*._pth"));
        for k = 1:numel(files)
            tok = regexp(files(k).name, '^python(3)([0-9]+)\._pth$', 'tokens', 'once');
            if ~isempty(tok)
                state.pythonVersion = string(tok{1}) + "." + string(str2double(tok{2}));
                break
            end
        end
    end
    site = fullfile(embeddedDir, "Lib", "site-packages");
    state.hasPip = isfolder(fullfile(site, "pip"));
    files = dir(fullfile(site, "rdkit-*.dist-info"));
    for k = 1:numel(files)
        tok = regexp(files(k).name, '^rdkit-([0-9.]+)\.dist-info$', 'tokens', 'once');
        if files(k).isdir && ~isempty(tok)
            state.rdkitVersion = string(tok{1});
            break
        end
    end
end
