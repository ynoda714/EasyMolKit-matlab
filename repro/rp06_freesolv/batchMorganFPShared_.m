function X = batchMorganFPShared_(mols, radius, nBits, errTag)
% Shared Morgan fingerprint helper for RP06 scripts.
% Uses list IPC plus per-molecule length validation so both scripts stay aligned.
    if nargin < 4
        errTag = "emk:rp06:batchMorganFPShared_";
    end

    n = numel(mols);
    pyMolList = py.list();
    for i = 1:n
        pyMolList.append(mols{i});
    end

    pyBitList = pyrun([ ...
        "from rdkit.Chem import rdFingerprintGenerator as _rfg; " ...
        "gen = _rfg.GetMorganGenerator(radius=int(fp_r), fpSize=int(fp_nb)); " ...
        "bsl = [gen.GetFingerprint(m).ToBitString() for m in mols]; " ...
        "bad = [i for i,s in enumerate(bsl) if len(s) != int(fp_nb)]; " ...
        "assert not bad, f'Bit length mismatch at mol indices {bad}'"], ...
        "bsl", mols=pyMolList, fp_r=int32(radius), fp_nb=int32(nBits));

    bitList = cell(pyBitList);
    X = zeros(n, nBits);
    for i = 1:n
        bits = char(string(bitList{i})) == '1';
        if numel(bits) ~= nBits
            error(sprintf("%s:bitLengthMismatch", char(errTag)), ...
                "Molecule %d: expected %d bits, got %d", i, nBits, numel(bits));
        end
        X(i, :) = double(bits);
    end
end
