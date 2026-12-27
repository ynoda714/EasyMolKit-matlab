classdef TestScaffoldAnalysis < matlab.unittest.TestCase
% TestScaffoldAnalysis  Checks the A07 scaffold-analysis lesson (Japanese and English).
%
% The two scripts under examples/japanese/analytics/ and examples/english/analytics/ must have identical code and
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
%   results = run(TestScaffoldAnalysis);

    properties (Constant)
        JaName = "a07_scaffold_analysis.m"
        EnName = "a07_scaffold_analysis_en.m"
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
            ja = TestScaffoldAnalysis.codeLines(fileread(tc.scriptPath(tc.JaName)));
            en = TestScaffoldAnalysis.codeLines(fileread(tc.scriptPath(tc.EnName)));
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
            tc.verifyEqual(en.scafHand, ja.scafHand, "hand-table scaffolds differ");
            tc.verifyEqual(en.freq, ja.freq, "scaffold frequencies differ");
            tc.verifyEqual(en.SDI, ja.SDI);
            tc.verifyEqual(en.nUniqueGeneric, ja.nUniqueGeneric);
            tc.verifyEqual(en.famTbl, ja.famTbl, "family tables differ");
            tc.verifyEqual(en.richA, ja.richA, "richness curves differ");
            tc.verifyEqual(en.rgTbl, ja.rgTbl, "R-group tables differ");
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
            p = fullfile(here, "..", "..", "examples", lang, "analytics", name);
        end

        function checkResults(tc, ws)
            % Section 1: hand-written scaffolds and invariants
            tc.verifyEqual(size(ws.scafHand), [1 6]);
            tc.verifyEqual(ws.scafHand, ws.scafExpected);
            tc.verifyEqual(ws.nSubOk, ws.nRing, "the scaffold must be a substructure of the molecule");
            tc.verifyEqual(ws.nIdemOk, ws.nRing, "the scaffold of a scaffold must be itself");

            % Section 2: edge cases
            tc.verifyEqual(ws.nAcyclic + ws.nRing, 200);
            tc.verifyEqual(ws.nAcyclic, ws.nAcyclicByRings);
            tc.verifyGreaterThan(ws.nSalt, 0);
            tc.verifyEqual(ws.nSaltDiff, 0);

            % Section 3: frequency and diversity
            tc.verifyEqual(sum(ws.freq), ws.nRing);
            tc.verifyTrue(issorted(ws.freq, "descend"));
            tc.verifyEqual(ws.nUnique, numel(ws.freq));
            tc.verifyEqual(ws.SDI, ws.nUnique / ws.nRing, AbsTol=1e-12);
            tc.verifyLessThanOrEqual(ws.nUniqueGeneric, ws.nUnique);
            tc.verifyEqual(ws.nGenericPerMurcko, 1);

            % Section 4: property table
            tc.verifyGreaterThanOrEqual(height(ws.famTbl), 1);
            tc.verifyTrue(all(ws.famTbl.N >= ws.MIN_FAMILY_SIZE));
            tc.verifyFalse(any(ws.famTbl.Scaffold == ""), "the acyclic group must not be a family");

            % Section 6: sample-size dependence
            tc.verifyEqual(ws.richA(end), ws.nUnique);
            tc.verifyEqual(ws.richB(end), ws.nUnique);
            tc.verifyTrue(issorted(ws.richA));
            tc.verifyNotEqual(ws.richA, ws.richB, "different seeds must give different curves");

            % Section 7: R-group decomposition
            tc.verifyEqual(height(ws.rgTbl), numel(ws.rgIdx));
            tc.verifyEqual(ws.rgHeavySum, ws.rgHeavyMol, "heavy atoms must be conserved");
        end

        function ws = runScript(tc, name)
            tc.assumeTrue(isfile(tc.scriptPath(name)), "Skipped: script missing");
            tc.assumeTrue(TestScaffoldAnalysis.rdkitAvailable(), "Skipped: RDKit not available");
            info = dir(tc.scriptPath(name));
            key = matlab.lang.makeValidName(char(name + "_" + string(info.datenum)));
            [found, ws] = TestScaffoldAnalysis.cacheGet(key);
            if found
                return
            end
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            oldDir = cd(root);
            tc.addTeardown(@() cd(oldDir));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@() TestScaffoldAnalysis.closeNewFigures(figsBefore));
            [~, ws] = TestScaffoldAnalysis.evalScript(fileread(tc.scriptPath(name)));
            TestScaffoldAnalysis.cachePut(key, ws);
            if isfield(ws, "runDir") && isfolder(fullfile(root, ws.runDir))
                % the lesson writes files under result/runs/; remove them after the test
                tc.addTeardown(@() rmdir(fullfile(root, ws.runDir), "s"));
            end
        end

    end

    % ======================================================================
    methods (Static, Access = private)

        function [found, ws] = cacheGet(key)
        % Running a lesson takes a while, so results are kept per file version.
            c = TestScaffoldAnalysis.cacheStore();
            found = isfield(c, key);
            ws = struct();
            if found
                ws = c.(key);
            end
        end

        function cachePut(key, ws)
            TestScaffoldAnalysis.cacheStore(key, ws);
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
                s = TestScaffoldAnalysis.stripLine(raw(k));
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
