function report = checkBundle(folder, items)
% checkBundle Check presence and SHA-256 of each bundle file.
    missing = strings(0,1); mismatched = strings(0,1);
    for k = 1:height(items)
        path = fullfile(folder, items.filename(k));
        if ~isfile(path)
            missing(end+1,1) = items.filename(k); %#ok<AGROW>
        elseif ~emk.setup.verifySha256(path, items.sha256(k))
            mismatched(end+1,1) = items.filename(k); %#ok<AGROW>
        end
    end
    report = struct("ok", isempty(missing) && isempty(mismatched), ...
        "missing", missing, "mismatched", mismatched);
end
