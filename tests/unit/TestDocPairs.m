classdef TestDocPairs < matlab.unittest.TestCase
% TestDocPairs  Compares each English document with its Japanese counterpart.
%
% Release plan docs/dev/tasks/2026-12-22_v2_release_plan.md, phase P4-0.  The list of
% pairs and the judgement on each difference are in docs/dev/doc_pairs.md.  The files
% are read as text; nothing is executed and RDKit is not required.
%
% Coverage:
%   TC1 : every paired document exists in both languages
%   TC2 : the heading levels appear in the same order
%   TC3 : the number of table lines is the same
%   TC4 : both sides mention the same set of numbers
%   TC5 : code blocks with a language tag are the same apart from comments and blank lines
%
% TC4 compares sets, so a value that moved to the wrong place is not detected.
% A difference that is intended goes into Allowed, with its reason.
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestDocPairs);

    properties (Constant)
        % Documents that exist in Japanese only (AGENTS.md "Docs Layout").
        JapaneseOnly = ["cookbook", "algorithm_guide", "compliance", "platform_support", ...
                        "python_integration", "log_format"]
        % [English path, check ("headings"|"rows"|"numbers"|"code"), reason]
        Allowed = strings(0, 3)
    end

    methods (Test)

        function test_both_languages_exist(tc)
            pairs = tc.pairs();
            missing = pairs(~isfile(fullfile(tc.repoRoot(), pairs)));
            tc.verifyEmpty(missing, "no counterpart:" + newline + strjoin(missing, newline));
        end

        function test_heading_levels_match(tc)
            tc.compare("headings", @(t) TestDocPairs.headingLevels(t));
        end

        function test_table_lines_match(tc)
            tc.compare("rows", @(t) string(numel(regexp(TestDocPairs.prose(t), "^\|", "match", "lineanchors"))));
        end

        function test_numbers_match(tc)
            tc.compare("numbers", @(t) unique(string(regexp(t, "\d+(?:[.,]\d+)*", "match")))');
        end

        function test_code_blocks_match(tc)
            tc.compare("code", @(t) TestDocPairs.codeLines(t));
        end

    end

    methods (Access = private)

        function root = repoRoot(~)
            root = string(fileparts(fileparts(fileparts(mfilename("fullpath")))));
        end

        function p = pairs(tc)
            % N-by-2 repository-relative paths: [English, Japanese].
            root = tc.repoRoot();
            en = dir(fullfile(root, "docs", "*.md"));
            ja = dir(fullfile(root, "docs", "ja", "*.ja.md"));
            names = union(erase(string({en.name}), ".md"), erase(string({ja.name}), ".ja.md"));
            names = setdiff(names(:), [tc.JapaneseOnly(:); "README"]);
            p = ["README.md", "docs/ja/README.ja.md"
                 "docs/" + names + ".md", "docs/ja/" + names + ".ja.md"
                 "repro/Template.md", "repro/Template.jp.md"];
            rp = dir(fullfile(root, "repro", "rp*"));
            rp = string({rp([rp.isdir]).name})';
            p = [p; "repro/" + rp + "/README.md", "repro/" + rp + "/README.jp.md"];
        end

        function compare(tc, check, extract)
            % Reports every pair whose extracted items differ.
            root = tc.repoRoot();
            pairs = tc.pairs();
            hits = strings(0, 1);
            for k = 1:size(pairs, 1)
                files = fullfile(root, pairs(k, :));
                if ~all(isfile(files)) || any(tc.Allowed(:, 1) == pairs(k, 1) & tc.Allowed(:, 2) == check)
                    continue
                end
                en = extract(tc.readText(files(1)));
                ja = extract(tc.readText(files(2)));
                if isequal(en, ja)
                    continue
                end
                onlyEn = setdiff(en, ja);
                onlyJa = setdiff(ja, en);
                hits(end+1, 1) = pairs(k, 1) + "  en only: " + strjoin(onlyEn(:), " | ") + ...
                    "  ja only: " + strjoin(onlyJa(:), " | "); %#ok<AGROW>
            end
            tc.verifyEmpty(hits, check + " differ:" + newline + strjoin(hits, newline));
        end

        function txt = readText(~, path)
            txt = string(fileread(path, Encoding="UTF-8"));
            txt = erase(txt, [string(char(65279)), string(char(13))]);
        end

    end

    methods (Static, Access = private)

        function txt = prose(txt)
            % The text without fenced code blocks.
            txt = regexprep(txt, "^\s*```.*?^\s*```", "", "lineanchors");
        end

        function levels = headingLevels(txt)
            marks = regexp(TestDocPairs.prose(txt), "^#+(?= )", "match", "lineanchors");
            levels = strjoin(string(strlength(string(marks))), "");
        end

        function lines = codeLines(txt)
            % Only blocks tagged with a language: untagged blocks hold sample output
            % and prose, which are translated.
            blocks = regexp(txt, "^\s*```.*?^\s*```", "match", "lineanchors");
            blocks = blocks(~cellfun(@isempty, regexp(cellstr(blocks), "^\s*```\w", "once")));
            lines = strings(0, 1);
            for b = string(blocks)
                lines = [lines; splitlines(b)]; %#ok<AGROW>
            end
            % Comments are translated; "%" (MATLAB) and "#" (shell, Python) start them.
            lines = strip(regexprep(lines, "(^|\s)[%#].*$", ""));
            lines = lines(lines ~= "");
        end

    end
end
