function hash = sha256TextFile_(filePath)
% SHA-256 of a text file after CRLF -> LF normalization (ADR-021).
% The same table gives different raw bytes on Windows (CRLF) and Linux /
% MATLAB Online (LF); hashing the normalized bytes makes the frozen-dataset
% check independent of the line ending.  Returns lowercase hex.
    fid = fopen(char(filePath), "r");
    if fid < 0
        error("emk:rp09:sha256TextFile:cannotOpen", "Cannot open: %s", filePath);
    end
    closer = onCleanup(@() fclose(fid));
    raw = fread(fid, Inf, "*uint8");
    clear closer
    raw = raw(:);
    crlf = find(raw(1:end-1) == 13 & raw(2:end) == 10);
    raw(crlf) = [];
    md = java.security.MessageDigest.getInstance("SHA-256");
    if ~isempty(raw)
        md.update(typecast(raw, "int8"));   % Java byte[] is signed
    end
    bytes = typecast(md.digest(), "uint8");
    hash = lower(reshape(dec2hex(bytes, 2).', 1, []));
end
