classdef TestDescriptorsRo5 < matlab.unittest.TestCase
% TestDescriptorsRo5  Checks the F02 descriptors-and-Ro5 lesson (Japanese and English).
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
%   results = run(TestDescriptorsRo5);

    properties (Constant)
        JaName = "f02_descriptors_and_ro5.m"
        EnName = "f02_descriptors_and_ro5_en.m"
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
            ja = TestDescriptorsRo5.codeLines(fileread(tc.scriptPath(tc.JaName)));
            en = TestDescriptorsRo5.codeLines(fileread(tc.scriptPath(tc.EnName)));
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
            tc.verifyEqual(en.formulaRdkit, ja.formulaRdkit, "formulas differ");
            tc.verifyEqual(en.massRdkit, ja.massRdkit, "AbsTol", 1e-12, "masses differ");
            tc.verifyEqual(en.violFda, ja.violFda, "Ro5 violations differ");
            tc.verifyEqual(en.violCounts, ja.violCounts, "violation distribution differs");
            tc.verifyEqual(en.nPass, ja.nPass);
            tc.verifyEqual(en.nPassRelaxed, ja.nPassRelaxed);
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
            % Section 1: hand check of formula, mass and donors
            tc.verifyEqual(ws.formulaRdkit, ws.formulaHand);
            tc.verifyLessThan(max(abs(ws.massRdkit - ws.massHand)), 0.01);
            tc.verifyEqual(ws.hbdRdkit, ws.hbdHand);
            % an independent value: aspirin is 180.16 g/mol (C9H8O4)
            tc.verifyEqual(ws.massRdkit(2), 180.16, "AbsTol", 0.01);
            tc.verifyEqual(ws.hbaRdkit(3), 1, "ibuprofen has one acceptor in RDKit");

            % Section 2: bulk calculation has the right type, shape and values
            tc.verifyClass(ws.batchTbl, "table");
            tc.verifyEqual(height(ws.batchTbl), 5);
            tc.verifyEqual(ws.batchTbl.MolWt', ws.massRdkit, "AbsTol", 1e-9);

            % Section 4: Ro5 violations equal the hand-written expression
            tc.verifyEqual(ws.ro5Small.Violations_Ro5, double(ws.violHand));
            tc.verifyTrue(all(ws.ro5Small.Pass_Ro5), "the five small molecules satisfy Ro5");

            % Section 5: the FDA set
            tc.verifyEqual(ws.nFda, 200);
            tc.verifyTrue(all(ws.validFda));
            tc.verifyEqual(ws.nMassAgree, 200);
            tc.verifyTrue(all(ws.hasCounterion(~ws.logpAgree)), "LogP differences are salts only");
            tc.verifyEqual(ws.ro5Fda.Violations_Ro5, double(ws.violFda));
            tc.verifyEqual(ws.nPass, sum(ws.violFda == 0));
            tc.verifyEqual(ws.nPassRelaxed, sum(ws.violFda <= 1));
            tc.verifyEqual(sum(ws.violCounts), 200);
            tc.verifyGreaterThan(ws.nPassRelaxed, ws.nPass);
            tc.verifyTrue(all(ismember(["MolWt","LogP","TPSA","NumHDonors","NumHAcceptors"], ...
                string(ws.fdaD.Properties.VariableNames))));
        end

        function ws = runScript(tc, name)
            tc.assumeTrue(isfile(tc.scriptPath(name)), "Skipped: script missing");
            tc.assumeTrue(TestDescriptorsRo5.rdkitAvailable(), "Skipped: RDKit not available");
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..");
            oldDir = cd(root);
            tc.addTeardown(@() cd(oldDir));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@() TestDescriptorsRo5.closeNewFigures(figsBefore));
            [~, ws] = TestDescriptorsRo5.evalScript(fileread(tc.scriptPath(name)));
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
                s = TestDescriptorsRo5.stripLine(raw(k));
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
