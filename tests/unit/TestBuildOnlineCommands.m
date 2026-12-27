classdef TestBuildOnlineCommands < matlab.unittest.TestCase
% TestBuildOnlineCommands  Unit tests for src/+emk/+setup/buildOnlineCommands.m
%
% buildOnlineCommands(plan, ...) turns an install plan (decideInstallPlan)
% into shell command strings.  It is a pure function: it runs nothing.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestBuildOnlineCommands);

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
                "rdkit", struct("version", "2026.9.3", ...
                    "tags", ["cp311" "cp312" "cp313" "cp314"]), ...
                "desktopPlatforms", "windows", ...
                "legacyTag", "v1.4.4");
        end

        function plan = onlinePlan(hasPip, home, prefer)
            d = struct("home", home, "drive", "/MATLAB Drive/emk_site", ...
                "tmp", "/tmp/emk_site");
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", ...
                hasPip, d, Compat=TestBuildOnlineCommands.compat(), ...
                PreferPersistent=prefer);
        end
    end

    methods (Test)
        function test_returnsStructWithExpectedFields(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            cmds = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl");
            tc.verifyTrue(isstruct(cmds) && isscalar(cmds));
            expected = ["pipCheck" "mkdirTarget" "installRdkit" "installPackages"];
            tc.verifyEqual(sort(string(fieldnames(cmds))'), sort(expected));
            for f = expected
                tc.verifyClass(cmds.(f), "string");
                tc.verifySize(cmds.(f), [1 1]);
            end
        end

        function test_installRdkit_noPip_usesWheelOnPythonPath(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/emk/pip.whl");
            s = c.installRdkit;
            tc.verifySubstring(s, "unset LD_LIBRARY_PATH;");
            tc.verifySubstring(s, 'PYTHONPATH="/tmp/emk/pip.whl"');
            tc.verifySubstring(s, "python3 -m pip install");
            tc.verifySubstring(s, '--target "/home/matlab/emk_site"');
            tc.verifySubstring(s, "rdkit==2026.9.3");
            tc.verifySubstring(s, "--no-input");
            tc.verifySubstring(s, "--disable-pip-version-check");
            tc.verifyFalse(contains(s, "--user"));
            tc.verifyFalse(contains(s, "rdkit-pypi"));
        end

        function test_installRdkit_unsetComesBeforePython(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl");
            tc.verifyLessThan(strfind(c.installRdkit, "unset LD_LIBRARY_PATH"), ...
                strfind(c.installRdkit, "python3"));
        end

        function test_installRdkit_withPip_hasNoPythonPath(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan);
            tc.verifyFalse(contains(c.installRdkit, "PYTHONPATH"));
            tc.verifySubstring(c.installRdkit, "python3 -m pip install");
        end

        function test_pathWithSpaces_isQuoted(tc)
            plan = tc.onlinePlan(false, "", true);   % PreferPersistent -> drive
            c = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl");
            tc.verifySubstring(c.installRdkit, '--target "/MATLAB Drive/emk_site"');
            tc.verifyEqual(c.mkdirTarget, string('mkdir -p "/MATLAB Drive/emk_site"'));
        end

        function test_mkdirTarget(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl");
            tc.verifyEqual(c.mkdirTarget, string('mkdir -p "/home/matlab/emk_site"'));
        end

        function test_pipCheck_usesSystemPython(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan);
            tc.verifySubstring(c.pipCheck, "python3 -m pip --version");
            tc.verifySubstring(c.pipCheck, "unset LD_LIBRARY_PATH;");
        end

        function test_proxy_addedToPipCommand(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, Proxy="http://proxy.example:8080");
            tc.verifySubstring(c.installRdkit, '--proxy "http://proxy.example:8080"');
        end

        function test_noProxy_noProxyFlag(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan);
            tc.verifyFalse(contains(c.installRdkit, "--proxy"));
        end

        function test_packages_emptyByDefault(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan);
            tc.verifyEqual(c.installPackages, "");
        end

        function test_packages_installedIntoSameTarget(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, ...
                Packages=["scikit-learn" "onnxruntime"]);
            s = c.installPackages;
            tc.verifySubstring(s, "unset LD_LIBRARY_PATH;");
            tc.verifySubstring(s, "python3 -m pip install");
            tc.verifySubstring(s, '--target "/home/matlab/emk_site"');
            tc.verifySubstring(s, "scikit-learn");
            tc.verifySubstring(s, "onnxruntime");
            tc.verifyFalse(contains(s, "rdkit"));
        end

        function test_packages_withWheelBootstrap_usesPythonPath(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl", ...
                Packages="shap");
            tc.verifySubstring(c.installPackages, 'PYTHONPATH="/tmp/pip.whl"');
        end

        function test_packages_specWithOptions_passedThrough(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            spec = "torch --index-url https://download.pytorch.org/whl/cpu";
            c = emk.setup.buildOnlineCommands(plan, Packages=spec);
            tc.verifySubstring(c.installPackages, spec);
        end

        function test_version_pinsPackage(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, Packages="scikit-learn", ...
                Version="1.10.0");
            tc.verifySubstring(c.installPackages, "scikit-learn==1.10.0 ");
        end

        function test_version_goesBeforePipOptions(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            spec = "torch --index-url https://download.pytorch.org/whl/cpu";
            c = emk.setup.buildOnlineCommands(plan, Packages=spec, ...
                Version="2.15.0");
            tc.verifySubstring(c.installPackages, ...
                "torch==2.15.0 --index-url https://download.pytorch.org/whl/cpu");
        end

        function test_version_empty_leavesPackageUnpinned(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, Packages="shap", Version="");
            tc.verifyFalse(contains(c.installPackages, "shap=="));
        end

        function test_version_withSeveralPackages_errors(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            tc.verifyError(@() emk.setup.buildOnlineCommands(plan, ...
                Packages=["shap" "onnx"], Version="1.0"), ...
                "emk:setup:buildOnlineCommands:ambiguousVersion");
        end

        function test_stderrMerged_forErrorReporting(tc)
            plan = tc.onlinePlan(true, "/home/matlab/emk_site", false);
            c = emk.setup.buildOnlineCommands(plan, Packages="shap");
            tc.verifyTrue(endsWith(strtrim(c.installRdkit), "2>&1"));
            tc.verifyTrue(endsWith(strtrim(c.installPackages), "2>&1"));
        end

        % ---- error handling --------------------------------------------
        function test_unsupportedPlan_errors(tc)
            plan = emk.setup.decideInstallPlan("R2025b", "3.10.0", "online", ...
                false, struct("home", "/h", "drive", "", "tmp", ""), ...
                Compat=tc.compat());
            tc.verifyError(@() emk.setup.buildOnlineCommands(plan), ...
                "emk:setup:buildOnlineCommands:unsupportedPlan");
        end

        function test_desktopPlan_errors(tc)
            plan = emk.setup.decideInstallPlan("R2026b", "", "windows", true, ...
                struct("home", "", "drive", "", "tmp", ""), Compat=tc.compat());
            tc.verifyError(@() emk.setup.buildOnlineCommands(plan), ...
                "emk:setup:buildOnlineCommands:notTargetMethod");
        end

        function test_wheelBootstrap_withoutWheelPath_errors(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            tc.verifyError(@() emk.setup.buildOnlineCommands(plan), ...
                "emk:setup:buildOnlineCommands:missingPipWheel");
        end

        function test_notAPlanStruct_errors(tc)
            tc.verifyError(@() emk.setup.buildOnlineCommands(struct("x", 1)), ...
                "emk:setup:buildOnlineCommands:invalidPlan");
        end

        % ---- purity ----------------------------------------------------
        function test_deterministic(tc)
            plan = tc.onlinePlan(false, "/home/matlab/emk_site", false);
            a = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl");
            b = emk.setup.buildOnlineCommands(plan, PipWheelPath="/tmp/pip.whl");
            tc.verifyEqual(a, b);
        end
    end
end
