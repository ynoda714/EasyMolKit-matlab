classdef TestSubstructureSearch < matlab.unittest.TestCase
% TestSubstructureSearch  Checks the F05 substructure-search lesson (Japanese and English).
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
%   results = run(TestSubstructureSearch);

    properties (Constant)
        JaName = "f05_substructure_search.m"
        EnName = "f05_substructure_search_en.m"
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
            ja = TestSubstructureSearch.codeLines(fileread(tc.scriptPath(tc.JaName)));
            en = TestSubstructureSearch.codeLines(fileread(tc.scriptPath(tc.EnName)));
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
            tc.verifyEqual(en.hit, ja.hit, "hit tables differ");
            tc.verifyEqual(en.nDisagree, ja.nDisagree, "disagreements with Fragments differ");
            tc.verifyEqual(en.nAcid, ja.nAcid);
            tc.verifyEqual(en.nPains, ja.nPains);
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
            % Section 1: the hand-written table
            tc.verifyEqual(ws.hit, ws.expected);
            tc.verifyEqual(size(ws.hit), [6 5]);

            % Section 2: the short patterns over-match
            tc.verifyTrue(ws.naiveHit(1, 3), "[OH] matches the acid OH of aspirin");
            tc.verifyTrue(ws.naiveHit(2, 5), "[NH,NH2] matches the amide of acetaminophen");
            tc.verifyFalse(ws.hit(2, 3) || ws.hit(3, 3), "aspirin has no alcohol or phenol");
            tc.verifyFalse(ws.hit(6, 5), "acetaminophen has no amine");

            % Section 3: agreement with the RDKit definition
            tc.verifyEqual(ws.nAll, 230);
            tc.verifyTrue(all(ws.nDisagree <= 0.02 * ws.nAll));
            tc.verifyLessThanOrEqual(sum(ws.refinedOh), sum(ws.naiveOh));

            % Section 4: batch search
            tc.verifyEqual(numel(ws.isAcid), 200);
            tc.verifyEqual(ws.nAcid, sum(ws.isAcid));

            % Section 5: PAINS
            tc.verifyEqual(ws.painsTbl.HasPains', ws.painsExpected);
            tc.verifyEqual(height(ws.fdaPains), 200);
            tc.verifyEqual(ws.fdaPains.HasPains, ws.fdaPains.NumPainsAlerts > 0);
            tc.verifyEqual(ws.nPains, sum(ws.fdaPains.HasPains));
        end

        function ws = runScript(tc, name)
            tc.assumeTrue(isfile(tc.scriptPath(name)), "Skipped: script missing");
            tc.assumeTrue(TestSubstructureSearch.rdkitAvailable(), "Skipped: RDKit not available");
            info = dir(tc.scriptPath(name));
            key = matlab.lang.makeValidName(char(name + "_" + string(info.datenum)));
            [found, ws] = TestSubstructureSearch.cacheGet(key);
            if found
                return
            end
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            oldDir = cd(root);
            tc.addTeardown(@() cd(oldDir));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@() TestSubstructureSearch.closeNewFigures(figsBefore));
            [~, ws] = TestSubstructureSearch.evalScript(fileread(tc.scriptPath(name)));
            TestSubstructureSearch.cachePut(key, ws);
            if isfield(ws, "runDir") && isfolder(fullfile(root, ws.runDir))
                % the lesson writes files under result/runs/; remove them after the test
                tc.addTeardown(@() rmdir(fullfile(root, ws.runDir), "s"));
            end
        end

    end

    % ======================================================================
    methods (Static, Access = private)

        function [found, ws] = cacheGet(key)
        % Running a lesson takes about two minutes, so results are kept per file version.
            c = TestSubstructureSearch.cacheStore();
            found = isfield(c, key);
            ws = struct();
            if found
                ws = c.(key);
            end
        end

        function cachePut(key, ws)
            TestSubstructureSearch.cacheStore(key, ws);
        end

        function c = cacheStore(key, ws)
            persistent store
            if isempty(store)
                store = struct();
            end
            if nargin == 2
                store.(key) = ws;
            end
            c = store;
        end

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
                s = TestSubstructureSearch.stripLine(raw(k));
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
