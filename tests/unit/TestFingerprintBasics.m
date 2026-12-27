classdef TestFingerprintBasics < matlab.unittest.TestCase
% TestFingerprintBasics  Checks the F03 fingerprints lesson (Japanese and English).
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
%   results = run(TestFingerprintBasics);

    properties (Constant)
        JaName = "f03_fingerprints.m"
        EnName = "f03_fingerprints_en.m"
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
            ja = TestFingerprintBasics.codeLines(fileread(tc.scriptPath(tc.JaName)));
            en = TestFingerprintBasics.codeLines(fileread(tc.scriptPath(tc.EnName)));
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
            tc.verifyEqual(en.nUnfolded, ja.nUnfolded, "unfolded counts differ");
            tc.verifyEqual(en.nFolded, ja.nFolded, "ON bit counts differ");
            tc.verifyEqual(en.collisions, ja.collisions, "collisions differ");
            tc.verifyEqual(en.maccsOn, ja.maccsOn, "MACCS counts differ");
            tc.verifyEqual(en.onBits, ja.onBits, "ON bit positions differ");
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
            % Section 1: identity properties
            tc.verifyTrue(ws.sameFp, "another writing of ethanol gives the same fingerprint");
            tc.verifyEqual(ws.selfSim, 1);
            tc.verifyTrue(ws.diffFp);

            % Section 2: radius, folding and collisions
            tc.verifyEqual(size(ws.nUnfolded), [3 4]);
            tc.verifyTrue(all(diff(ws.nUnfolded, 1, 2) >= 0, "all"), "features never decrease with radius");
            tc.verifyTrue(all(ws.nFolded <= ws.nUnfolded, "all"));
            tc.verifyEqual(ws.nFolded, ws.nRaw, "emk fingerprint equals the raw RDKit fingerprint");
            tc.verifyTrue(all(diff(ws.collisions) >= 0), "collisions grow as the string gets shorter");
            % an independent value: ethanol (CCO) has 3 heavy atoms and 6 radius-2 environments
            tc.verifyEqual(ws.nUnfolded(1, 3), 6);

            % Section 3: MACCS
            tc.verifyTrue(all(ws.maccsLen == 167));
            tc.verifyFalse(any(ws.maccsBit0), "MACCS bit 0 is never used");
            tc.verifyTrue(all(ws.maccsOn <= 166));

            % Section 4: toArray
            tc.verifyClass(ws.arrAsp, "logical");
            tc.verifyEqual(size(ws.arrAsp), [1 2048]);
            tc.verifyEqual(find(ws.arrAsp) - 1, ws.onBits);
        end

        function ws = runScript(tc, name)
            tc.assumeTrue(isfile(tc.scriptPath(name)), "Skipped: script missing");
            tc.assumeTrue(TestFingerprintBasics.rdkitAvailable(), "Skipped: RDKit not available");
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            oldDir = cd(root);
            tc.addTeardown(@() cd(oldDir));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@() TestFingerprintBasics.closeNewFigures(figsBefore));
            [~, ws] = TestFingerprintBasics.evalScript(fileread(tc.scriptPath(name)));
            if isfield(ws, "runDir") && isfolder(fullfile(root, ws.runDir))
                % the lesson writes files under result/runs/; remove them after the test
                tc.addTeardown(@() rmdir(fullfile(root, ws.runDir), "s"));
            end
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
                s = TestFingerprintBasics.stripLine(raw(k));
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
