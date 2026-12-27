classdef TestReproRatings < matlab.unittest.TestCase
% TestReproRatings  Keeps the reproduction ratings of ADR-023 consistent.
%
% Coverage:
%   TR1 : public docs no longer carry the retired Zone A-D ratings
%   TR2 : docs/repro.md and docs/ja/repro.ja.md rate RP00-RP11 with an effort code
%         (E1-E3) and a comparison code (C1-C3), and the two languages agree
%   TR3 : the codes match the assignment recorded in ADR-023
%
% RDKit is not required.
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestReproRatings);

    properties (Constant)
        PublicDocs = ["README.md", "docs/ja/README.ja.md", "docs/repro.md", "docs/ja/repro.ja.md"]
        ReproDocs  = ["docs/repro.md", "docs/ja/repro.ja.md"]
        % ADR-023 decision 4: id => [effort, comparison]
        Expected = dictionary( ...
            ["RP00","RP01","RP02","RP03","RP04","RP05","RP06","RP07","RP08","RP09","RP10","RP11"], ...
            ["E1 C2","E1 C2","E2 C1","E3 C2","E3 C2","E2 C3","E1 C2","E2 C2","E3 C1","E1 C3","E1 C3","E1 C2"])
    end

    methods (Test)

        function test_no_zone_ratings_in_public_docs(tc)
            for f = tc.PublicDocs
                txt = tc.readDoc(f);
                tc.verifyEmpty(regexp(txt, "Zone\s+[A-D]\b", "match"), ...
                    f + " still carries a retired Zone A-D rating");
                tc.verifyFalse(contains(txt, "Zone Legend") || contains(txt, "Zone 凡例"), ...
                    f + " still has the Zone legend");
            end
        end

        function test_every_rp_has_rating_codes_and_languages_agree(tc)
            ids = keys(tc.Expected);
            ratings = cell(1, numel(tc.ReproDocs));
            for d = 1:numel(tc.ReproDocs)
                ratings{d} = tc.ratingsOf(tc.readDoc(tc.ReproDocs(d)));
                for id = ids(:)'
                    tc.verifyTrue(isKey(ratings{d}, id), ...
                        tc.ReproDocs(d) + " has no rating for " + id);
                end
            end
            for id = ids(:)'
                if isKey(ratings{1}, id) && isKey(ratings{2}, id)
                    tc.verifyEqual(ratings{1}(id), ratings{2}(id), ...
                        "en and ja ratings differ for " + id);
                end
            end
        end

        function test_ratings_match_adr023(tc)
            ids = keys(tc.Expected);
            for d = 1:numel(tc.ReproDocs)
                r = tc.ratingsOf(tc.readDoc(tc.ReproDocs(d)));
                for id = ids(:)'
                    if isKey(r, id)
                        tc.verifyEqual(r(id), tc.Expected(id), ...
                            tc.ReproDocs(d) + ": " + id + " differs from ADR-023");
                    end
                end
            end
        end

    end

    methods (Access = private)

        function txt = readDoc(tc, rel)
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            p = fullfile(root, rel);
            tc.assertTrue(isfile(p), "missing doc: " + rel);
            txt = string(fileread(p, Encoding="UTF-8"));
        end

        function r = ratingsOf(~, txt)
            % Reads the index table: the first cell holds the RP id and the last two
            % cells hold the effort code (E1-E3) and the comparison code (C1-C3).
            % RP03 and RP04 have two rows; they must carry the same codes.
            r = dictionary(string.empty, string.empty);
            lines = splitlines(txt);
            for k = 1:numel(lines)
                ln = strtrim(lines(k));
                if ~startsWith(ln, "|") || ~endsWith(ln, "|"), continue; end
                cells = strtrim(split(extractBetween(ln, 2, strlength(ln) - 1), "|"));
                if numel(cells) < 9, continue; end
                id = regexp(cells(1), "RP\d\d", "match", "once");
                e  = regexp(cells(end-1), "^E[123]", "match", "once");
                c  = regexp(cells(end),   "^C[123]", "match", "once");
                if strlength(id) == 0 || strlength(e) == 0 || strlength(c) == 0, continue; end
                code = e + " " + c;
                if isKey(r, id)
                    if r(id) ~= code
                        r(id) = r(id) + " / " + code;   % rows disagree: the test will fail
                    end
                else
                    r(id) = code;
                end
            end
        end

    end
end
