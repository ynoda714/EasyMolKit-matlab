classdef TestEnsure < matlab.unittest.TestCase
% TestEnsure  Unit tests for emk.setup.decideEnsureAction, emk.setup.ensure
%             and the main_emk.m entry point (ADR-010).
%
% decideEnsureAction is a pure function (no Python, no network).
% ensure() is only exercised when RDKit is already importable, so no
% installation is ever triggered by these tests.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestEnsure);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Static, Access = private)
        function s = state(python, rdkit)
            s = struct("python", python, "rdkit", rdkit, "version", "3.14", ...
                "rdkitVersion", "");
        end

        function txt = readMainEmk()
            root = fileparts(fileparts(fileparts(fileparts( ...
                which("emk.setup.verify")))));
            txt = string(fileread(fullfile(root, "main_emk.m")));
        end
    end

    methods (Test)
        % ----- decideEnsureAction (pure) ---------------------------------

        function test_decide_ready_returnsNone(tc)
            for isOnline = [true false]
                a = emk.setup.decideEnsureAction(isOnline, tc.state(true, true));
                tc.verifyEqual(a, "none");
            end
        end

        function test_decide_notReady_online_returnsInstallOnline(tc)
            tc.verifyEqual(emk.setup.decideEnsureAction(true, tc.state(true, false)), ...
                "installOnline");
            tc.verifyEqual(emk.setup.decideEnsureAction(true, tc.state(false, false)), ...
                "installOnline");
        end

        function test_decide_notReady_desktop_returnsInstall(tc)
            tc.verifyEqual(emk.setup.decideEnsureAction(false, tc.state(true, false)), ...
                "install");
            tc.verifyEqual(emk.setup.decideEnsureAction(false, tc.state(false, false)), ...
                "install");
        end

        function test_decide_force_installsEvenWhenReady(tc)
            tc.verifyEqual(emk.setup.decideEnsureAction(true, tc.state(true, true), Force=true), ...
                "installOnline");
            tc.verifyEqual(emk.setup.decideEnsureAction(false, tc.state(true, true), Force=true), ...
                "install");
        end

        function test_decide_returnsStringScalar(tc)
            a = emk.setup.decideEnsureAction(true, tc.state(true, true));
            tc.verifyClass(a, "string");
            tc.verifySize(a, [1 1]);
        end

        function test_decide_rdkitWithoutPython_isInvalidState(tc)
            tc.verifyError(@() emk.setup.decideEnsureAction(true, tc.state(false, true)), ...
                "emk:setup:decideEnsureAction:invalidState");
        end

        function test_decide_missingField_isInvalidState(tc)
            tc.verifyError(@() emk.setup.decideEnsureAction(true, struct("python", true)), ...
                "emk:setup:decideEnsureAction:invalidState");
            tc.verifyError(@() emk.setup.decideEnsureAction(true, "ready"), ...
                "emk:setup:decideEnsureAction:invalidState");
        end

        % ----- ensure (RDKit required) -----------------------------------

        function test_ensure_whenReady_doesNothingAndReportsVersion(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "RDKit not available");
            r = emk.setup.ensure();
            tc.verifyEqual(r.action, "none");
            tc.verifyTrue(r.python);
            tc.verifyTrue(r.rdkit);
            tc.verifyClass(r.rdkitVersion, "string");
            tc.verifyGreaterThan(strlength(r.rdkitVersion), 0);
        end

        function test_ensure_whenReady_printsOnlyReadyMessage(tc)
        % ensure() must not print verify() INFO lines (ADR-010 rev.2).
            tc.assumeTrue(tc.rdkitAvailable(), "RDKit not available");
            out = evalc("emk.setup.ensure();");
            tc.verifySubstring(out, "is ready.");
            tc.verifyFalse(contains(out, "verify:"));
        end

        % ----- main_emk.m entry point ------------------------------------

        function test_mainEmk_defaultsToMinimalInstall(tc)
            txt = tc.readMainEmk();
            hits = regexp(txt, "(?m)^\s*cfg\.useCase\.\w+\s*=\s*true", "match");
            tc.verifyEmpty(hits, ...
                "main_emk.m must not enable any useCase by default (3 GB download)");
        end

        function test_mainEmk_usesEnsure(tc)
            txt = tc.readMainEmk();
            tc.verifySubstring(txt, "emk.setup.ensure(");
            tc.verifyFalse(contains(txt, "emk.setup.installOnline(Config"));
            tc.verifyFalse(contains(txt, "emk.setup.install(Config"));
        end

        function test_mainEmk_hasNoStaleSetupText(tc)
            txt = tc.readMainEmk();
            tc.verifyFalse(contains(txt, "rdkit-pypi"));
            tc.verifyFalse(contains(txt, "Python 3.10"));
            tc.verifyFalse(contains(txt, "2024.03.6"));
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
