function items = makeOfflineBundle(folder, options)
% makeOfflineBundle Download and verify the pinned offline bundle.
    arguments
        folder (1,1) string
        options.Items table = table()
        options.Proxy (1,1) string = ""
    end
    items = options.Items;
    if isempty(items)
        root = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
        items = emk.setup.bundleItems(jsondecode(fileread(fullfile(root, "config", "compat.json"))));
    end
    if ~isfolder(folder), mkdir(folder); end
    for k = 1:height(items)
        path = fullfile(folder, items.filename(k));
        if isfile(path) && emk.setup.verifySha256(path, items.sha256(k)), continue; end
        if isfile(path), delete(path); end
        emk.setup.downloadFile(items.url(k), path, Proxy=options.Proxy);
        if ~emk.setup.verifySha256(path, items.sha256(k))
            if isfile(path), delete(path); end
            error("emk:setup:makeOfflineBundle:sha256Mismatch", "SHA-256 mismatch: %s", items.filename(k));
        end
    end
    writetable(items, fullfile(folder, "bundle_manifest.csv"));
end
