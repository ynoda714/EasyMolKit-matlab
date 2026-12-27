classdef TestC01 < matlab.unittest.TestCase
% TestC01  Checks the C01 forensic screening prototype (Japanese and English).
%
% The two scripts under examples/japanese/stories/ and examples/english/stories/ must have identical code and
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
%   results = run(TestC01);

    properties (Constant)
        JaName = "c01_forensic_screening.m"
        EnName = "c01_forensic_screening_en.m"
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
            ja = TestC01.codeLines(fileread(tc.scriptPath(tc.JaName)));
            en = TestC01.codeLines(fileread(tc.scriptPath(tc.EnName)));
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
            for name = ["ECFP4", "MACCS"]
                tc.verifyEqual(en.topT.(name), ja.topT.(name), "AbsTol", 1e-12, ...
                    "top-hit T differs for " + name);
                tc.verifyEqual(en.agree.(name), ja.agree.(name), ...
                    "agreement differs for " + name);
            end
            tc.verifyEqual(en.canon, ja.canon, "canonical SMILES differ");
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
            p = fullfile(here, "..", "..", "examples", lang, "stories", name);
        end

        function checkResults(tc, ws)
            % Data checks
            tc.verifyEqual(ws.nDb, 55, "the reference DB has 55 entries");
            tc.verifyTrue(all(ws.valid), "all SMILES in the DB must be valid");
            tc.verifyEqual(size(ws.S.ECFP4), [55 55]);
            tc.verifyEqual(size(ws.S.MACCS), [55 55]);

            % Duplicate detection: exactly one group (caffeine), two entries
            tc.verifyEqual(numel(ws.dupGroups), 1, "exactly one duplicate group");
            members = ws.db.Name(ws.g == ws.dupGroups(1));
            tc.verifyEqual(numel(members), 2);
            tc.verifyEqual(lower(members(1)), lower(members(2)), ...
                "the duplicate is the same substance written twice");

            % Leave-one-out: a duplicate is never its own top hit,
            % and both fingerprints beat the chance level
            for name = ["ECFP4", "MACCS"]
                tc.verifyEqual(size(ws.topT.(name)), [55 1]);
                tc.verifyLessThan(max(ws.topT.(name)), 1, ...
                    name + ": the top hit must not be the entry itself or its duplicate");
                tc.verifyGreaterThan(mean(ws.agree.(name)), ws.base, ...
                    name + ": agreement must beat the majority-class rate");
            end

            % The two fingerprints give different T distributions (the lesson of section 5)
            tc.verifyGreaterThan(median(ws.topT.MACCS), median(ws.topT.ECFP4) + 0.1, ...
                "MACCS top-hit T should be clearly higher than ECFP4");

            % Threshold table: ECFP4 never answers at 0.85
            r = ws.rows(ws.rows.Fingerprint == "ECFP4" & ws.rows.Threshold == 0.85, :);
            tc.verifyEqual(r.Answered, 0, "ECFP4 has no query above T=0.85 in this DB");
            tc.verifyEqual(height(ws.rows), 8);

            % The out-of-DB query must have been absent from the DB
            tc.verifyFalse(any(ws.canon == ws.qCanon), "the query must not be in the DB");
        end

        function ws = runScript(tc, name)
            tc.assumeTrue(isfile(tc.scriptPath(name)), "Skipped: script missing");
            tc.assumeTrue(TestC01.rdkitAvailable(), "Skipped: RDKit not available");
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            oldDir = cd(root);
            tc.addTeardown(@() cd(oldDir));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@() TestC01.closeNewFigures(figsBefore));
            [~, ws] = TestC01.evalScript(fileread(tc.scriptPath(name)));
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
                s = TestC01.stripLine(raw(k));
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
