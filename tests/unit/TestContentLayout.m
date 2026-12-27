classdef TestContentLayout < matlab.unittest.TestCase
% TestContentLayout  Guard for removed tutorial content (ADR-015).
%
% r09_gnn_property and r10_chemberta were removed (PyG does not import on
% Python 3.14, and r10 was built on r09 results). r08, r09 and r10 are
% intentionally vacant. The install paths for PyG / torch / transformers
% stay (repro/rp03_gnn and repro/rp04_chemberta use them); only the
% tutorial content goes.
% These tests read files as text; nothing is executed.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestContentLayout);

    properties (Constant)
        Langs = ["english", "japanese", "dev_sandbox"]
        % Removed tutorial ids as they appear in the file names.
        Removed = ["r09_gnn_property.m", "r10_chemberta.m"]
        % Matches R09 / R10 as a word (MATLAB regexp uses \< \> as word edges).
        RefPattern = "(?i)\<r(09|10)\>|gnn_property|chemberta\.py"
    end

    methods (Static, Access = private)
        function root = repoRoot()
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
        end

        function txt = readUtf8(rel)
            root = TestContentLayout.repoRoot();
            txt = string(fileread(fullfile(root, rel), Encoding="UTF-8"));
        end

        function tf = hasRef(txt)
        % True if any line (without embedded image data) refers to a removed item.
            lines = splitlines(txt);
            lines = lines(~contains(lines, "dataUri"));
            tf = any(~cellfun(@isempty, regexp(cellstr(lines), TestContentLayout.RefPattern, "once")));
        end
    end

    methods (Test)
        % ---- RDKit not required ----

        function test_removedContent_isGone(tc)
            root = tc.repoRoot();
            for lang = tc.Langs
                for nm = tc.Removed
                    rel = fullfile("examples", lang, "research", nm);
                    tc.verifyFalse(isfile(fullfile(root, rel)), rel + " must be removed (ADR-015)");
                end
            end
            for nm = ["r09_answers.m", "r10_answers.m"]
                rel = fullfile("examples", "dev_sandbox", "research", "answers", nm);
                tc.verifyFalse(isfile(fullfile(root, rel)), rel + " must be removed (ADR-015)");
            end
            for nm = ["gnn_property.py", "chemberta.py"]
                rel = fullfile("src", "+emk", "+util", "python", nm);
                tc.verifyFalse(isfile(fullfile(root, rel)), rel + " must be removed (ADR-015)");
            end
        end

        function test_researchLayer_hasOnlyR01toR07(tc)
            root = tc.repoRoot();
            for lang = tc.Langs
                if ~isfolder(fullfile(root, "examples", lang)), continue, end   % dev_sandbox is not published
                d = dir(fullfile(root, "examples", lang, "research", "r*.m"));
                ids = string(extractBefore({d.name}, "_"));
                tc.verifyEqual(sort(ids(:)), ("r0" + (1:7)'), ...
                    "examples/" + lang + "/research must hold r01..r07 only");
            end
        end

        function test_tutorialTables_haveNoRemovedRows(tc)
            for rel = ["docs/tutorials.md", "docs/ja/tutorials.ja.md"]
                txt = tc.readUtf8(rel);
                tc.verifyEmpty(regexp(txt, "(?m)^\|\s*R(09|10)\>", "once"), ...
                    rel + " must not list R09 or R10 in the table");
                tc.verifyEmpty(regexp(txt, "(?m)^\|\s*R08\>", "once"), ...
                    rel + " must not list R08 in the table");
                tc.verifyFalse(contains(txt, "F01–R10") || contains(txt, "F01-R10"), ...
                    rel + " must not claim a range up to R10");
            end
        end

        function test_readmesAndNotices_doNotMentionRemovedContent(tc)
            for rel = ["README.md", "docs/ja/README.ja.md", "THIRD_PARTY_NOTICES.md"]
                tc.verifyFalse(tc.hasRef(tc.readUtf8(rel)), ...
                    rel + " must not mention R09, R10 or their helpers");
            end
        end

        function test_algorithmGuide_hasNoRemovedSections(tc)
            txt = tc.readUtf8("docs/algorithm_guide.md");
            tc.verifyEmpty(regexp(txt, "(?m)^#+\s*R(09|10)\>", "once"), ...
                "docs/algorithm_guide.md must not have R09 or R10 sections");
            tc.verifyFalse(tc.hasRef(txt), ...
                "docs/algorithm_guide.md must not refer to R09, R10 or their helpers");
        end

        function test_sources_doNotMentionRemovedContent(tc)
            root = tc.repoRoot();
            files = [dir(fullfile(root, "src", "**", "*.m")); dir(fullfile(root, "src", "**", "*.py"))];
            files = [files; dir(fullfile(root, "main_emk.m")); dir(fullfile(root, "main_setup_extra.m"))];
            tc.assertNotEmpty(files);
            for k = 1:numel(files)
                f = fullfile(files(k).folder, files(k).name);
                tc.verifyFalse(tc.hasRef(string(fileread(f))), ...
                    files(k).name + " must not mention R09, R10 or their helpers (ADR-015)");
            end
        end
    end
end
