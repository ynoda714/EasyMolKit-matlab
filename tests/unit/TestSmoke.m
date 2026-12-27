classdef TestSmoke < matlab.unittest.TestCase
% TestSmoke  Unit tests for emk.setup.smoke and emk.setup.formatSmokeSummary
%            (ADR-010).
%
% formatSmokeSummary is a pure function.  smoke() is non-throwing and always
% reports the same five checks; the all-PASS case needs RDKit.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestSmoke);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Static, Access = private)
        function c = sampleChecks()
            c = struct("name", {"alpha", "beta", "gamma"}, ...
                "passed", {true, false, true}, ...
                "detail", {"fine", "boom", "also fine"});
        end
    end

    methods (Test)
        % ----- formatSmokeSummary (pure) ---------------------------------

        function test_summary_lastLineIsResult(tc)
            lines = emk.setup.formatSmokeSummary(tc.sampleChecks());
            tc.verifyClass(lines, "string");
            tc.verifyTrue(isrow(lines));
            tc.verifyEqual(lines(end), "RESULT: 2 PASS / 1 FAIL / 3 Total");
        end

        function test_summary_oneLinePerCheckPlusResult(tc)
            lines = emk.setup.formatSmokeSummary(tc.sampleChecks());
            tc.verifyEqual(numel(lines), 4);
        end

        function test_summary_lineShowsStatusNameAndDetail(tc)
            lines = emk.setup.formatSmokeSummary(tc.sampleChecks());
            tc.verifySubstring(lines(1), "PASS");
            tc.verifySubstring(lines(1), "alpha");
            tc.verifySubstring(lines(2), "FAIL");
            tc.verifySubstring(lines(2), "beta");
            tc.verifySubstring(lines(2), "boom");
        end

        function test_summary_allPass(tc)
            c = tc.sampleChecks();
            c(2).passed = true;
            lines = emk.setup.formatSmokeSummary(c);
            tc.verifyEqual(lines(end), "RESULT: 3 PASS / 0 FAIL / 3 Total");
        end

        function test_summary_allAscii(tc)
            lines = emk.setup.formatSmokeSummary(tc.sampleChecks());
            tc.verifyTrue(all(char(strjoin(lines, newline)) < 128));
        end

        function test_summary_empty_isNoChecks(tc)
            tc.verifyError(@() emk.setup.formatSmokeSummary(struct("name", {}, ...
                "passed", {}, "detail", {})), "emk:setup:formatSmokeSummary:noChecks");
        end

        function test_summary_missingField_isInvalidChecks(tc)
            c = rmfield(tc.sampleChecks(), "detail");
            tc.verifyError(@() emk.setup.formatSmokeSummary(c), ...
                "emk:setup:formatSmokeSummary:invalidChecks");
        end

        function test_summary_numericPassed_isInvalidChecks(tc)
            c = struct("name", "a", "passed", 1, "detail", "x");
            tc.verifyError(@() emk.setup.formatSmokeSummary(c), ...
                "emk:setup:formatSmokeSummary:invalidChecks");
        end

        % ----- smoke (any state) -----------------------------------------

        function test_smoke_neverThrows(tc)
            ME = [];
            try
                emk.setup.smoke(Quiet=true);
            catch e
                ME = e;
            end
            tc.verifyEmpty(ME, "smoke() must never throw");
        end

        function test_smoke_returnsFixedFiveChecks(tc)
            r = emk.setup.smoke(Quiet=true);
            tc.verifyClass(r.passed, "logical");
            tc.verifySize(r.passed, [1 1]);
            tc.verifyEqual(string({r.checks.name}), ...
                ["python" "rdkit import" "MolWt" "morgan fingerprint" "tanimoto self"]);
            tc.verifyTrue(startsWith(r.summary(end), "RESULT: "));
            tc.verifyEqual(r.passed, all([r.checks.passed]));
        end

        function test_smoke_printsResultBlockUnlessQuiet(tc)
            out = evalc("emk.setup.smoke();");
            tc.verifySubstring(out, "RESULT: ");
            outQuiet = evalc("emk.setup.smoke(Quiet=true);");
            tc.verifyFalse(contains(outQuiet, "RESULT: "));
        end

        % ----- smoke when Python is unavailable --------------------------

        function test_smoke_pythonUnavailable_failsAndSkipsRest(tc)
            tc.assumeTrue(strcmp(string(pyenv().Status), "NotLoaded"), ...
                "Skipped: Python already loaded; initPython() will not be invoked");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            setenv("EMK_PYTHON_EMBEDDED_DIR", "nonexistent_python_env_for_test");
            tc.addTeardown(@() setenv("EMK_PYTHON_EMBEDDED_DIR", ""));

            r = emk.setup.smoke(Quiet=true);

            tc.verifyFalse(r.passed);
            tc.verifyFalse(any([r.checks.passed]));
            for k = 2:5
                tc.verifyTrue(startsWith(r.checks(k).detail, "skipped"));
            end
            tc.verifyEqual(r.summary(end), "RESULT: 0 PASS / 5 FAIL / 5 Total");
        end

        % ----- smoke when RDKit is available -----------------------------

        function test_smoke_rdkitAvailable_allPass(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "RDKit not available");
            r = emk.setup.smoke(Quiet=true);
            tc.verifyTrue(r.passed);
            tc.verifyEqual(r.summary(end), "RESULT: 5 PASS / 0 FAIL / 5 Total");
        end

        function test_smoke_printsNoVerifyInfoLines(tc)
        % The report block must not be preceded by verify() INFO noise.
            tc.assumeTrue(tc.rdkitAvailable(), "RDKit not available");
            out = evalc("emk.setup.smoke();");
            tc.verifyFalse(contains(out, "[INFO]"));
            tc.verifySubstring(out, "RESULT: ");
        end

    end

    methods (Access = private)
        function tf = rdkitAvailable(~)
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
    end
end
