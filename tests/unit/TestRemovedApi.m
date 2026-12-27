classdef TestRemovedApi < matlab.unittest.TestCase
% TestRemovedApi  Guards the removal of the thin wrappers decided in ADR-017.
%
% Twelve functions were removed because they only forwarded to RDKit (replacement
% recipes: docs/cookbook.md).  This test fails if one of them comes back, or if a
% maintained place still refers to one.  RDKit is not required.
%
% Not scanned (they describe history or a published copy of older lessons):
%   CHANGELOG.md, docs/dev/, docs/cookbook.md, tools/, backup folders.
%
% Coverage:
%   TC1 : the twelve function files do not exist
%   TC2 : the functions that stay do exist
%   TC3 : maintained files contain no call or reference to a removed function
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestRemovedApi);

    properties (Constant)
        % Built from parts so that this file does not match its own scan.
        Removed = ["similarity" + "." + "tanimoto", "similarity" + "." + "dice", ...
                   "fingerprint" + "." + "maccs", "mol" + "." + "toSmiles", ...
                   "mol" + "." + "scaffold", "mol" + "." + "randomSmiles", ...
                   "descriptor" + "." + "bcut", "descriptor" + "." + "saScore", ...
                   "descriptor" + "." + "molWeight", "descriptor" + "." + "qed", ...
                   "descriptor" + "." + "fragmentCount", "scaffold" + "." + "genericMurcko"]
        Kept = ["mol.fromSmiles", "mol.isValid", "mol.toTable", "mol.hasSubstruct", ...
                "fingerprint.morgan", "fingerprint.toArray", "similarity.rankBy", ...
                "similarity.matrix", "scaffold.brics", "scaffold.rgroup"]
        ScanFiles = ["main_emk.m", "AGENTS.md", "docs/function_reference.md", ...
                     "docs/function_catalog.md", "docs/ja/function_reference.ja.md", ...
                     "docs/ja/function_catalog.ja.md", "docs/quickstart.md", ...
                     "docs/ja/quickstart.ja.md", "README.md", "docs/ja/README.ja.md", ...
                     "docs/algorithm_guide.md", "docs/tutorials.md", "docs/ja/tutorials.ja.md"]
        ScanFolders = ["src", "tests", "scripts", "examples/dev_sandbox", ...
                       "examples/japanese", "examples/english", "repro", ...
                       "docs/algorithms", ".github"]
    end

    methods (Test)

        function test_removed_function_files_do_not_exist(tc)
            for name = tc.Removed
                tc.verifyFalse(isfile(tc.functionPath(name)), ...
                    "removed function is back: emk." + name);
            end
        end

        function test_kept_function_files_exist(tc)
            for name = tc.Kept
                tc.verifyTrue(isfile(tc.functionPath(name)), "missing: emk." + name);
            end
        end

        function test_no_references_in_maintained_files(tc)
            root = tc.repoRoot();
            files = tc.ScanFiles(:);
            for folder = tc.ScanFolders
                for ext = ["*.m", "*.md", "*.py"]
                    found = dir(fullfile(root, folder, "**", ext));
                    files = [files; reshape(string(fullfile({found.folder}, {found.name})), [], 1)]; %#ok<AGROW>
                end
            end
            self = string(mfilename("fullpath")) + ".m";
            hits = strings(0, 1);
            for f = files'
                path = f;
                if ~isfile(path)
                    path = fullfile(root, f);
                end
                if ~isfile(path) || path == self
                    continue
                end
                txt = fileread(path);
                for name = tc.Removed
                    if contains(txt, "emk." + name)
                        hits(end+1, 1) = erase(path, root) + "  emk." + name; %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(hits, "references to removed functions:" + newline + strjoin(hits, newline));
        end

    end

    methods (Access = private)

        function root = repoRoot(~)
            root = string(fullfile(fileparts(mfilename("fullpath")), "..", ".."));
            root = string(char(java.io.File(char(root)).getCanonicalPath()));
        end

        function p = functionPath(tc, name)
            parts = split(name, ".");
            p = fullfile(tc.repoRoot(), "src", "+emk", "+" + parts(1), parts(2) + ".m");
        end

    end
end
