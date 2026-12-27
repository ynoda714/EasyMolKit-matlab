classdef TestDesktopInstall < matlab.unittest.TestCase
% TestDesktopInstall  Unit tests for the Desktop install state logic (ADR-012):
% readDesktopState, decideDesktopAction, and the config/compat.json
% "embeddable" pin.  Filesystem only; no Python, no RDKit, no network.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestDesktopInstall);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Static, Access = private)
        function c = compat()
            c = struct( ...
                "releases", "R2026b", ...
                "pythonSupported", ["3.10" "3.11" "3.12" "3.13" "3.14"], ...
                "pythonDefault", "3.14", ...
                "rdkit", struct("version", "2026.09.3", ...
                    "tags", ["cp311" "cp312" "cp313" "cp314"]), ...
                "desktopPlatforms", "windows", ...
                "legacyTag", "v1.4.4");
        end

        function plan = desktopPlan()
            d = struct("home", "", "drive", "", "tmp", "");
            plan = emk.setup.decideInstallPlan("R2026b", "", "windows", false, d, ...
                Compat=TestDesktopInstall.compat());
        end

        function s = state(py, rdk, pip)
            s = struct("pythonVersion", string(py), "rdkitVersion", string(rdk), ...
                "hasPip", pip);
        end
    end

    methods (Test)
        % ---------------- compat.json embeddable pin ------------------------

        function test_compat_hasEmbeddablePin(tc)
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            c = jsondecode(fileread(fullfile(root, "config", "compat.json")));
            tc.assertTrue(isfield(c, "embeddable"), "compat.json needs 'embeddable'");
            e = c.embeddable;
            tc.verifyTrue(all(isfield(e, ["version" "filename" "url" "sha256"])));
            tc.verifyNotEmpty(regexp(e.sha256, '^[0-9a-f]{64}$', 'once'));
            tc.verifyNotEmpty(regexp(e.version, '^\d+\.\d+\.\d+$', 'once'));
            parts = split(string(e.version), ".");
            tc.verifyEqual(parts(1) + "." + parts(2), string(c.pythonDefault), ...
                "embeddable major.minor must equal pythonDefault");
            tc.verifySubstring(e.filename, e.version);
            tc.verifyTrue(endsWith(e.url, e.filename));
            tc.verifyTrue(startsWith(e.url, "https://www.python.org/"));
        end

        % ---------------- readDesktopState ----------------------------------

        function test_state_missingDir_isEmpty(tc)
            s = emk.setup.readDesktopState(fullfile(tempname, "nope"));
            tc.verifyEqual(s.pythonVersion, "");
            tc.verifyEqual(s.rdkitVersion, "");
            tc.verifyFalse(s.hasPip);
        end

        function test_state_fieldsAndTypes(tc)
            s = emk.setup.readDesktopState(fullfile(tempname, "nope"));
            tc.verifyEqual(sort(string(fieldnames(s))), ...
                sort(["pythonVersion"; "rdkitVersion"; "hasPip"]));
            tc.verifyClass(s.pythonVersion, "string");
            tc.verifyClass(s.rdkitVersion, "string");
            tc.verifyClass(s.hasPip, "logical");
        end

        function test_state_readsPythonFromPthName(tc)
            d = tc.makeEnv("python314._pth", "", false);
            s = emk.setup.readDesktopState(d);
            tc.verifyEqual(s.pythonVersion, "3.14");
            tc.verifyEqual(s.rdkitVersion, "");
            tc.verifyFalse(s.hasPip);
        end

        function test_state_readsLegacy310(tc)
            d = tc.makeEnv("python310._pth", "", false);
            tc.verifyEqual(emk.setup.readDesktopState(d).pythonVersion, "3.10");
        end

        function test_state_readsRdkitFromDistInfo(tc)
            d = tc.makeEnv("python314._pth", "rdkit-2026.9.3.dist-info", true);
            s = emk.setup.readDesktopState(d);
            tc.verifyEqual(s.rdkitVersion, "2026.9.3");
            tc.verifyTrue(s.hasPip);
        end

        function test_state_rdkitPypiIsNotRdkit(tc)
            d = tc.makeEnv("python310._pth", "rdkit_pypi-2022.9.5.dist-info", true);
            tc.verifyEqual(emk.setup.readDesktopState(d).rdkitVersion, "");
        end

        function test_state_pythonExeWithoutPth_isUnknown(tc)
            d = tc.makeEnv("", "", false);
            tc.verifyEqual(emk.setup.readDesktopState(d).pythonVersion, "unknown");
        end

        function test_state_noPythonExe_isEmptyEvenWithPth(tc)
            d = tc.makeEnv("python314._pth", "", false);
            delete(fullfile(d, "python.exe"));
            tc.verifyEqual(emk.setup.readDesktopState(d).pythonVersion, "");
        end

        % ---------------- decideDesktopAction -------------------------------

        function test_action_noPython_install(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("", "", false), tc.desktopPlan()), "install");
        end

        function test_action_sameMinorSameRdkit_skip(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("3.14", "2026.9.3", true), tc.desktopPlan()), "skip");
        end

        function test_action_rdkitLeadingZeroIsEqual(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("3.14", "2026.09.3", true), tc.desktopPlan()), "skip");
        end

        function test_action_sameMinorNoRdkit_installRdkit(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("3.14", "", true), tc.desktopPlan()), "installRdkit");
        end

        function test_action_sameMinorOldRdkit_installRdkit(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("3.14", "2025.9.3", true), tc.desktopPlan()), "installRdkit");
        end

        function test_action_otherMinor_legacy(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("3.10", "", true), tc.desktopPlan()), "legacy");
        end

        function test_action_unknownPython_legacy(tc)
            tc.verifyEqual(emk.setup.decideDesktopAction( ...
                tc.state("unknown", "", false), tc.desktopPlan()), "legacy");
        end

        function test_action_returnsStringScalar(tc)
            a = emk.setup.decideDesktopAction(tc.state("", "", false), tc.desktopPlan());
            tc.verifyClass(a, "string");
            tc.verifyTrue(isscalar(a));
        end

        function test_action_unsupportedPlan_throws(tc)
            d = struct("home", "", "drive", "", "tmp", "");
            plan = emk.setup.decideInstallPlan("R2025b", "", "windows", false, d, ...
                Compat=tc.compat());
            tc.verifyError(@() emk.setup.decideDesktopAction(tc.state("", "", false), plan), ...
                "emk:setup:decideDesktopAction:unsupportedPlan");
        end
    end

    methods (Access = private)
        function d = makeEnv(tc, pthName, distInfo, withPip)
        % Build a fake python_env: python.exe (empty), optional _pth,
        % optional rdkit dist-info, optional pip folder.
            d = fullfile(tempname, "python_env");
            mkdir(d);
            tc.addTeardown(@() tc.safeRmdir(fileparts(d)));
            fclose(fopen(fullfile(d, "python.exe"), "w"));
            if strlength(pthName) > 0
                fclose(fopen(fullfile(d, pthName), "w"));
            end
            sp = fullfile(d, "Lib", "site-packages");
            mkdir(sp);
            if strlength(distInfo) > 0
                mkdir(fullfile(sp, distInfo));
            end
            if withPip
                mkdir(fullfile(sp, "pip"));
            end
        end

        function safeRmdir(~, d)
            if isfolder(d)
                rmdir(d, "s");
            end
        end
    end
end
