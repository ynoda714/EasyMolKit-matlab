classdef TestDecideInstallPlan < matlab.unittest.TestCase
% TestDecideInstallPlan  Unit tests for src/+emk/+setup/decideInstallPlan.m
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestDecideInstallPlan);
%
% decideInstallPlan is a pure function (ADR-009): no Python, no RDKit, no
% file or network access.  These tests run on any MATLAB (Desktop or Online).
% Compat tables are injected so that tests do not depend on config/compat.json,
% except for the tests marked "default table".

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Static, Access = private)
        function c = compat()
        % Injected compat table (same schema as config/compat.json)
            c = struct( ...
                "releases", "R2026b", ...
                "pythonSupported", ["3.10" "3.11" "3.12" "3.13" "3.14"], ...
                "pythonDefault", "3.14", ...
                "rdkit", struct("version", "2026.9.3", ...
                    "tags", ["cp311" "cp312" "cp313" "cp314"]), ...
                "desktopPlatforms", "windows", ...
                "legacyTag", "v1.4.4");
        end

        function d = dirs(home, drive, tmp)
        % writableDirs struct; "" means not writable / not available
            d = struct("home", home, "drive", drive, "tmp", tmp);
        end

        function d = onlineDirs()
            d = TestDecideInstallPlan.dirs( ...
                "/home/matlab/emk_site", "/MATLAB Drive/emk_site", "/tmp/emk_site");
        end

        function d = noDirs()
            d = TestDecideInstallPlan.dirs("", "", "");
        end
    end

    methods (Test)
        % ---- RDKit not required: shape and types ------------------------
        function test_returnsStructWithAllFields(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            expected = ["supported" "reason" "hint" "pythonVersion" "pythonTag" ...
                "rdkitSpec" "method" "pipBootstrap" "installDir" "persistent" ...
                "unsetLdLibraryPath" "importVia" "warnings"];
            tc.verifyTrue(isstruct(plan) && isscalar(plan));
            tc.verifyEqual(sort(string(fieldnames(plan))'), sort(expected));
        end

        function test_fieldTypes(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyClass(plan.supported, "logical");
            tc.verifyClass(plan.persistent, "logical");
            tc.verifyClass(plan.unsetLdLibraryPath, "logical");
            tc.verifyClass(plan.reason, "string");
            tc.verifyClass(plan.hint, "string");
            tc.verifyClass(plan.rdkitSpec, "string");
            tc.verifyClass(plan.installDir, "string");
            tc.verifyClass(plan.warnings, "string");
            tc.verifySize(plan.supported, [1 1]);
            tc.verifySize(plan.reason, [1 1]);
        end

        % ---- Online: the verified path (E5-E10) -------------------------
        function test_online_noPip_usesTargetInstall(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.reason, "");
            tc.verifyEqual(plan.method, "target");
            tc.verifyEqual(plan.pipBootstrap, "wheelOnPythonPath");
            tc.verifyEqual(plan.installDir, "/home/matlab/emk_site");
            tc.verifyFalse(plan.persistent);
            tc.verifyTrue(plan.unsetLdLibraryPath);
            tc.verifyEqual(plan.importVia, "importlib");
            tc.verifyEqual(plan.pythonVersion, "3.14");
            tc.verifyEqual(plan.pythonTag, "cp314");
        end

        function test_online_withPip_skipsBootstrap(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", true, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.pipBootstrap, "none");
            tc.verifyEqual(plan.method, "target");
        end

        function test_online_rdkitSpec_isOfficialPackage(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyEqual(plan.rdkitSpec, "rdkit==2026.9.3");
            tc.verifyFalse(contains(plan.rdkitSpec, "pypi"));
        end

        function test_online_preferPersistent_usesDrive(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat(), PreferPersistent=true);
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.installDir, "/MATLAB Drive/emk_site");
            tc.verifyTrue(plan.persistent);
        end

        function test_online_preferPersistent_withoutDrive_fallsBackToHome(tc)
            d = tc.dirs("/home/matlab/emk_site", "", "/tmp/emk_site");
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                d, Compat=tc.compat(), PreferPersistent=true);
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.installDir, "/home/matlab/emk_site");
            tc.verifyFalse(plan.persistent);
            tc.verifyNotEmpty(plan.warnings, ...
                "falling back from the requested persistent dir must warn");
        end

        function test_online_noHome_usesDrive(tc)
            d = tc.dirs("", "/MATLAB Drive/emk_site", "/tmp/emk_site");
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                d, Compat=tc.compat());
            tc.verifyEqual(plan.installDir, "/MATLAB Drive/emk_site");
            tc.verifyTrue(plan.persistent);
        end

        function test_online_onlyTmp_usesTmpWithWarning(tc)
            d = tc.dirs("", "", "/tmp/emk_site");
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                d, Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.installDir, "/tmp/emk_site");
            tc.verifyFalse(plan.persistent);
            tc.verifyNotEmpty(plan.warnings);
        end

        function test_online_noWritableDir_notSupported(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.noDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "noWritableDir");
            tc.verifyNotEqual(plan.hint, "");
        end

        function test_online_normalPlan_hasNoWarnings(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyEmpty(plan.warnings);
        end

        % ---- Release / Python / platform rules --------------------------
        function test_oldRelease_notSupported_pointsToLegacyTag(tc)
            plan = emk.setup.decideInstallPlan("R2025b", "3.10.0", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedRelease");
            tc.verifyTrue(contains(plan.hint, "v1.4.4"));
        end

        function test_futureRelease_notSupported(tc)
            plan = emk.setup.decideInstallPlan("R2027a", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedRelease");
        end

        function test_releaseIsCaseInsensitive(tc)
            plan = emk.setup.decideInstallPlan("r2026B", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
        end

        function test_python310_hasNoRdkitWheel(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.10.12", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "noRdkitWheel");
        end

        function test_python39_unsupportedByMatlab(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.9.1", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedPython");
        end

        function test_python315_unsupportedByMatlab(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.15.0", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedPython");
        end

        function test_python313_keepsGivenVersionAndTag(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.13.1", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.pythonVersion, "3.13");
            tc.verifyEqual(plan.pythonTag, "cp313");
        end

        function test_pythonVersion_majorMinorOnly_accepted(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.pythonVersion, "3.14");
        end

        function test_emptyPythonVersion_usesDefaultFromTable(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "", "windows", false, ...
                tc.noDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.pythonVersion, "3.14");
            tc.verifyEqual(plan.pythonTag, "cp314");
        end

        function test_linuxDesktop_notSupported(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "linux", true, ...
                tc.noDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedPlatform");
            tc.verifyEqual(plan.method, "none");
        end

        function test_macDesktop_notSupported(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "macos", true, ...
                tc.noDirs(), Compat=tc.compat());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedPlatform");
        end

        % ---- Windows Desktop (embedded Python) --------------------------
        function test_windows_noPip_extractsWheel(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "", "windows", false, ...
                tc.noDirs(), Compat=tc.compat());
            tc.verifyTrue(plan.supported);
            tc.verifyEqual(plan.method, "embedded");
            tc.verifyEqual(plan.pipBootstrap, "extractWheel");
            tc.verifyEqual(plan.installDir, "python_env");
            tc.verifyTrue(plan.persistent);
            tc.verifyFalse(plan.unsetLdLibraryPath);
            tc.verifyEqual(plan.importVia, "direct");
        end

        function test_windows_withPip_skipsBootstrap(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.11", "windows", true, ...
                tc.noDirs(), Compat=tc.compat());
            tc.verifyEqual(plan.pipBootstrap, "none");
            tc.verifyEqual(plan.method, "embedded");
        end

        function test_windows_ignoresWritableDirs(tc)
            a = emk.setup.decideInstallPlan("R2026b", "", "windows", true, ...
                tc.noDirs(), Compat=tc.compat());
            b = emk.setup.decideInstallPlan("R2026b", "", "windows", true, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyEqual(a, b);
        end

        % ---- Input validation -------------------------------------------
        function test_invalidRelease_errors(tc)
            tc.verifyError(@() emk.setup.decideInstallPlan("2026b", "3.14", ...
                "online", false, tc.onlineDirs(), Compat=tc.compat()), ...
                "emk:setup:decideInstallPlan:invalidRelease");
        end

        function test_invalidPythonVersion_errors(tc)
            tc.verifyError(@() emk.setup.decideInstallPlan("R2026b", "abc", ...
                "online", false, tc.onlineDirs(), Compat=tc.compat()), ...
                "emk:setup:decideInstallPlan:invalidPythonVersion");
        end

        function test_invalidPlatform_errors(tc)
            tc.verifyError(@() emk.setup.decideInstallPlan("R2026b", "3.14", ...
                "dos", false, tc.onlineDirs(), Compat=tc.compat()), ...
                "emk:setup:decideInstallPlan:invalidPlatform");
        end

        function test_invalidWritableDirs_errors(tc)
            tc.verifyError(@() emk.setup.decideInstallPlan("R2026b", "3.14", ...
                "online", false, "not a struct", Compat=tc.compat()), ...
                "emk:setup:decideInstallPlan:invalidWritableDirs");
        end

        function test_writableDirs_missingField_errors(tc)
            tc.verifyError(@() emk.setup.decideInstallPlan("R2026b", "3.14", ...
                "online", false, struct("home", "/x"), Compat=tc.compat()), ...
                "emk:setup:decideInstallPlan:invalidWritableDirs");
        end

        % ---- Table-driven and pure --------------------------------------
        function test_customCompat_changesResult(tc)
            c = tc.compat();
            c.releases = "R2027a";
            c.rdkit.version = "2027.3.1";
            p1 = emk.setup.decideInstallPlan("R2027a", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=c);
            p2 = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=c);
            tc.verifyTrue(p1.supported);
            tc.verifyEqual(p1.rdkitSpec, "rdkit==2027.3.1");
            tc.verifyFalse(p2.supported);
            tc.verifyEqual(p2.reason, "unsupportedRelease");
        end

        function test_deterministic_andDoesNotTouchEnvironment(tc)
            before = getenv("LD_LIBRARY_PATH");
            a = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            b = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs(), Compat=tc.compat());
            tc.verifyEqual(a, b);
            tc.verifyEqual(getenv("LD_LIBRARY_PATH"), before);
        end

        % ---- default table (reads config/compat.json) -------------------
        function test_defaultTable_r2026b_online_supported(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", false, ...
                tc.onlineDirs());
            tc.verifyTrue(plan.supported);
            tc.verifyTrue(startsWith(plan.rdkitSpec, "rdkit=="));
            tc.verifyFalse(contains(plan.rdkitSpec, "rdkit-pypi"));
            tc.verifyEqual(plan.pythonTag, "cp314");
        end

        function test_defaultTable_r2025b_notSupported(tc)
            plan = emk.setup.decideInstallPlan("R2025b", "3.10.0", "online", false, ...
                tc.onlineDirs());
            tc.verifyFalse(plan.supported);
            tc.verifyEqual(plan.reason, "unsupportedRelease");
        end

        function test_realCompat_rdkitVersion_usesUpstreamNotation(tc)
        % config/compat.json must use RDKit's own notation (zero-padded month,
        % as in rdkit.__version__), so that messages match what users see.
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            compat = jsondecode(fileread(fullfile(root, "config", "compat.json")));
            tc.verifyEqual(string(compat.rdkit.version), "2026.09.3");
            tc.verifyTrue(~isempty(regexp(string(compat.rdkit.version), ...
                "^\d{4}\.\d{2}\.\d+$", "once")));
        end
    end
end
