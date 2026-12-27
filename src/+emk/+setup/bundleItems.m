function items = bundleItems(compat)
% bundleItems Return the pinned bundle inventory as a string table.
    pins = [{compat.embeddable}, {compat.pipWheel}, num2cell(compat.wheels(:)')];
    names = ["python", "pip", string({compat.wheels.name})];
    groups = ["python", "pip", string({compat.wheels.group})];
    n = numel(pins);
    name = names(:); group = groups(:);
    version = strings(n,1); filename = version; url = version; sha256 = version; license = version;
    for k = 1:n
        x = pins{k};
        version(k) = string(x.version); filename(k) = string(x.filename);
        url(k) = string(x.url); sha256(k) = string(x.sha256); license(k) = string(x.license);
    end
    items = table(name, version, filename, url, sha256, license, group);
end
