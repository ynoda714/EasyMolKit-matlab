function tf = verifySha256(file, expected)
% verifySha256  Compare a file's SHA-256 digest with an expected hex string.
    expected = strtrim(string(expected));
    if ~isscalar(expected) || isempty(regexp(expected, "^[0-9a-fA-F]{64}$", "once"))
        error("emk:setup:verifySha256:invalidHash", "Expected a 64-digit hexadecimal hash.");
    end
    if ~isfile(file)
        error("emk:setup:verifySha256:fileNotFound", "File not found: %s", file);
    end
    fid = fopen(file, "rb");
    if fid < 0
        error("emk:setup:verifySha256:fileNotFound", "Cannot open file: %s", file);
    end
    cleanup = onCleanup(@() fclose(fid));
    bytes = fread(fid, Inf, "*uint8");
    md = java.security.MessageDigest.getInstance("SHA-256");
    if ~isempty(bytes)
        md.update(typecast(bytes, "int8"));
    end
    digest = typecast(md.digest(), "uint8");
    actual = lower(string(reshape(dec2hex(digest, 2).', 1, [])));
    tf = actual == lower(expected);
end
