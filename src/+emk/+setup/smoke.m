function result = smoke(options)
% smoke  Check Python, RDKit and basic molecular operations.
% Arguments: Quiet (logical, default false).
% Returns: struct with passed, checks and summary. Error IDs: none.
% See also: emk.setup.verify, emk.setup.ensure
    arguments
        options.Quiet (1,1) logical = false
    end
    names = ["python", "rdkit import", "MolWt", "morgan fingerprint", "tanimoto self"];
    checks = repmat(struct("name", "", "passed", false, "detail", ""), 1, 5);
    for k = 1:5
        checks(k).name = names(k);
    end
    try
        s = emk.setup.verify(Quiet=true);
    catch
        s = struct("python", false, "rdkit", false, "version", "", "rdkitVersion", "");
    end
    checks(1).passed = s.python;
    checks(1).detail = "not configured";
    if s.python
        checks(1).detail = "Python " + s.version;
        checks(2).passed = s.rdkit;
        checks(2).detail = "import failed";
        if s.rdkit
            checks(2).detail = "RDKit " + s.rdkitVersion;
        end
    else
        checks(2).detail = "skipped: Python not available";
    end
    if ~s.rdkit
        for k = 3:5
            checks(k).detail = "skipped: RDKit not available";
        end
    else
        try
            mol = emk.mol.fromSmiles("CCO");
            mods = emk.util.rdkitModule();
            mw = double(mods.Descriptors.MolWt(mol));
            checks(3).passed = abs(mw - 46.069) < 0.01;
            checks(3).detail = sprintf("CCO = %.4f", mw);
        catch ME
            checks(3).detail = errorDetail_(ME);
        end
        try
            mol = emk.mol.fromSmiles("CCO");
            fp = emk.fingerprint.morgan(mol);
            bits = emk.fingerprint.toArray(fp);
            checks(4).passed = numel(bits) == 2048 && any(bits(:));
            checks(4).detail = sprintf("%d of 2048 bits set", nnz(bits));
        catch ME
            checks(4).detail = errorDetail_(ME);
        end
        try
            mol = emk.mol.fromSmiles("CCO");
            fp = emk.fingerprint.morgan(mol);
            score = double(emk.util.rdkitModule().DataStructs.TanimotoSimilarity(fp, fp));
            checks(5).passed = abs(score - 1) < 1e-12;
            checks(5).detail = sprintf("%.12g", score);
        catch ME
            checks(5).detail = errorDetail_(ME);
        end
    end
    summary = emk.setup.formatSmokeSummary(checks);
    result = struct("passed", all([checks.passed]), "checks", checks, "summary", summary);
    if ~options.Quiet
        disp(strjoin(summary, newline));
    end
end

function detail = errorDetail_(ME)
    parts = splitlines(string(ME.message));
    detail = extractBefore(parts(1), min(strlength(parts(1))+1, 121));
end
