classdef TestSimilaritySearch < matlab.unittest.TestCase
% TestSimilaritySearch  Checks the F04 similarity search lesson (Japanese and English).
%
% The two scripts under examples/japanese/foundation/ and examples/english/foundation/ must have identical code and
% differ only in comments and message text (ADR-016 section 6).  Both are executed
% and their results are checked.
%
% Coverage:
%   TC1 : both scripts exist
%   TC2 : the English script is ASCII-only
%   TC3 : code lines are identical after removing comments and message text
%   TC4+: both scripts run (RDKit required); results are checked and equal
%
% "Message text" is a double-quoted literal that contains a space, a percent sign or a
% non-ASCII character, or any literal on an xlabel/ylabel line.  Other literals (SMILES, file names, field names) must match.
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestSimilaritySearch);

    properties (Constant)
        JaName = "f04_similarity_search.m"
        EnName = "f04_similarity_search_en.m"
    end

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    methods (Test)

        function test_scripts_exist(tc)
            tc.verifyTrue(isfile(tc.scriptPath(tc.JaName)), "Japanese script must exist");
            tc.verifyTrue(isfile(tc.scriptPath(tc.EnName)), "English script must exist");
        end

        function test_english_is_ascii(tc)
            tc.assumeTrue(isfile(tc.scriptPath(tc.EnName)), "Skipped: script missing");
            txt = fileread(tc.scriptPath(tc.EnName));
            tc.verifyTrue(all(double(txt) < 128), "English script must be ASCII-only");
        end

        function test_code_lines_identical(tc)
            tc.assumeTrue(isfile(tc.scriptPath(tc.JaName)) && ...
                isfile(tc.scriptPath(tc.EnName)), "Skipped: script missing");
            ja = TestSimilaritySearch.codeLines(fileread(tc.scriptPath(tc.JaName)));
            en = TestSimilaritySearch.codeLines(fileread(tc.scriptPath(tc.EnName)));
            tc.verifyNotEmpty(ja, "no code lines found");
            tc.verifyEqual(numel(en), numel(ja), "number of code lines must match");
            n = min(numel(ja), numel(en));
            for k = 1:n
                tc.verifyEqual(en(k), ja(k), "code line " + k + " differs");
            end
        end

        function test_japanese_script_results(tc)
            ws = tc.runScript(tc.JaName);
            tc.checkResults(ws);
        end

        function test_english_script_results(tc)
            ws = tc.runScript(tc.EnName);
            tc.checkResults(ws);
        end

        function test_japanese_and_english_agree(tc)
            ja = tc.runScript(tc.JaName);
            en = tc.runScript(tc.EnName);
            tc.verifyEqual(en.hitIdx, ja.hitIdx, "ECFP4 hit order differs");
            tc.verifyEqual(en.hitScore, ja.hitScore, "AbsTol", 1e-12, "ECFP4 hit scores differ");
            tc.verifyEqual(en.hitIdxMaccs, ja.hitIdxMaccs, "MACCS hit order differs");
        end

    end

    % ======================================================================
    methods (Access = private)

        function p = scriptPath(~, name)
            here = fileparts(mfilename("fullpath"));
            % the published lessons; "_en" selects the English one
            lang = "japanese";
            if endsWith(name, "_en.m")
                lang = "english";
                name = extractBefore(name, "_en.m") + ".m";
            end
            p = fullfile(here, "..", "..", "examples", lang, "foundation", name);
        end

        function checkResults(tc, ws)
            % Data
            tc.verifyEqual(ws.nDb, 30, "everyday_chemicals.csv has 30 entries");
            tc.verifyTrue(all(ws.valid), "all SMILES in the DB must be valid");
            tc.verifyEqual(ws.db.CommonName(ws.queryIdx), "caffeine");

            % Hand calculation (section 1) is checked inside the script; here the numbers
            tc.verifyEqual(ws.tHand, ws.tanimoto(ws.fpEthanol, ws.fpPropanol), "AbsTol", 1e-12);
            tc.verifyEqual(ws.dHand, ws.dice(ws.fpEthanol, ws.fpPropanol), "AbsTol", 1e-12);
            tc.verifyGreaterThanOrEqual(ws.dHand, ws.tHand, "Dice >= Tanimoto");

            % Ranking: the query itself is first with 1, the rest descend and exclude the query
            tc.verifyEqual(ws.ranked.Scores(1), 1);
            tc.verifyEqual(ws.ranked.Indices(1), ws.queryIdx);
            tc.verifyTrue(issorted(ws.hitScore, "descend"), "hit scores must descend");
            tc.verifyFalse(any(ws.hitIdx == ws.queryIdx), "the query must not be a hit");
            tc.verifyEqual(numel(ws.hitIdx), 29);

            % Chemistry: the closest cousin of caffeine is theobromine (a methylxanthine),
            % with both fingerprints
            tc.verifyEqual(ws.db.CommonName(ws.hitIdx(1)), "theobromine");
            tc.verifyEqual(ws.db.CommonName(ws.hitIdxMaccs(1)), "theobromine");

            % Matrix of the query and the top 4
            tc.verifyEqual(size(ws.S), [5 5]);
            tc.verifyLessThan(max(abs(ws.S - ws.S.'), [], "all"), 1e-12);

            % Dice and Tanimoto agree on the top hit; Dice >= Tanimoto for all entries
            tc.verifyEqual(ws.hitIdxDice(1), ws.hitIdx(1));
            tc.verifyTrue(all(ws.diceAll >= ws.tanAll - 1e-12));

            % The scale of the two fingerprints differs (the lesson of section 5)
            tc.verifyGreaterThan(ws.hitScoreMaccs(1), ws.hitScore(1) + 0.1, ...
                "MACCS top-hit similarity should be clearly higher than ECFP4");
        end

        function ws = runScript(tc, name)
            tc.assumeTrue(isfile(tc.scriptPath(name)), "Skipped: script missing");
            tc.assumeTrue(TestSimilaritySearch.rdkitAvailable(), "Skipped: RDKit not available");
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            oldDir = cd(root);
            tc.addTeardown(@() cd(oldDir));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@() TestSimilaritySearch.closeNewFigures(figsBefore));
            [~, ws] = TestSimilaritySearch.evalScript(fileread(tc.scriptPath(name)));
        end

    end

    % ======================================================================
    methods (Static, Access = private)

        function tf = rdkitAvailable()
            tf = false;
            try
                pe = pyenv();
                if strcmp(string(pe.Status), "NotLoaded")
                    emk.setup.initPython();
                end
                py.importlib.import_module("rdkit.Chem");
                tf = true;
            catch
                tf = false;
            end
        end

        function closeNewFigures(before)
            now = findall(groot, "Type", "figure");
            fresh = setdiff(now, before);
            close(fresh);
        end

        function [log__, ws] = evalScript(scriptCode__)
        % Evaluate a script in an isolated workspace and return its variables.
            log__ = evalc("eval(scriptCode__);"); %#ok<EVLCS>
            names__ = who;
            ws = struct();
            for i__ = 1:numel(names__)
                n__ = names__{i__};
                if endsWith(n__, "__")
                    continue
                end
                ws.(n__) = eval(n__);
            end
        end

        function lines = codeLines(txt)
        % Code lines of a script: no comments, message text replaced by "T".
            raw = splitlines(string(txt));
            lines = strings(0, 1);
            for k = 1:numel(raw)
                s = TestSimilaritySearch.stripLine(raw(k));
                if strlength(s) > 0
                    lines(end+1, 1) = s; %#ok<AGROW>
                end
            end
        end

        function out = stripLine(line)
            chars = char(line);
            % axis labels are message text even when they are one plain word
            allText = startsWith(strtrim(line), ["xlabel(", "ylabel("]);
            outChars = "";
            inStr = false;
            lit = "";
            for i = 1:numel(chars)
                c = chars(i);
                if inStr
                    if c == '"'
                        inStr = false;
                        if allText || contains(lit, " ") || contains(lit, "%") || any(double(char(lit)) > 127)
                            outChars = outChars + """T""";
                        else
                            outChars = outChars + """" + lit + """";
                        end
                        lit = "";
                    else
                        lit = lit + c;
                    end
                else
                    if c == '"'
                        inStr = true;
                    elseif c == '%'
                        break
                    else
                        outChars = outChars + c;
                    end
                end
            end
            out = strtrim(regexprep(outChars, "\s+", " "));
        end

    end
end
