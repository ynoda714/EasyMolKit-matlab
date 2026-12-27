classdef TestDesktopCommands < matlab.unittest.TestCase
% TestDesktopCommands  Unit tests for the pure helpers of the Desktop install
% (ADR-012): buildDesktopCommands, enableImportSiteText, formatSacGuidance.
%
% All three are pure functions: no Python, no RDKit, no network.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestDesktopCommands);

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

        function plan = desktopPlan(hasPip)
            d = struct("home", "", "drive", "", "tmp", "");
            plan = emk.setup.decideInstallPlan("R2026b", "", "windows", ...
                hasPip, d, Compat=TestDesktopCommands.compat());
        end

        function plan = onlinePlan()
            d = struct("home", "/home/matlab/emk_site", "drive", "", "tmp", "");
            plan = emk.setup.decideInstallPlan("R2026b", "3.14.4", "online", ...
                false, d, Compat=TestDesktopCommands.compat());
        end
    end

    methods (Test)
        % ---------------- RDKit not required: buildDesktopCommands ----------

        function test_build_returnsExpectedFields(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(false), ...
                PythonExe="C:\p\python_env\python.exe");
            tc.verifyTrue(isstruct(cmds) && isscalar(cmds));
            tc.verifyEqual(sort(string(fieldnames(cmds))), ...
                sort(["pipVersion"; "installRequirements"; "installPackages"]));
            tc.verifyClass(cmds.installRequirements, "string");
        end

        function test_build_installRequirements_emptyWithoutFile(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(false), ...
                PythonExe="C:\p\python_env\python.exe");
            tc.verifyEqual(cmds.installRequirements, "");
        end

        function test_build_installRequirements_usesGivenPython(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(false), ...
                PythonExe="C:\p\python_env\python.exe", RequirementsFile="C:\t\r.txt");
            tc.verifySubstring(cmds.installRequirements, '"C:\p\python_env\python.exe" -m pip install');
            tc.verifySubstring(cmds.installRequirements, "--no-warn-script-location");
            tc.verifySubstring(cmds.installRequirements, "--no-input");
            tc.verifySubstring(cmds.installRequirements, "--disable-pip-version-check");
            tc.verifySubstring(cmds.installRequirements, "2>&1");
            tc.verifyFalse(contains(cmds.installRequirements, "rdkit-pypi"));
            tc.verifyFalse(contains(cmds.installRequirements, "--proxy"));
        end

        function test_build_pipVersion_usesGivenPython(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(true), ...
                PythonExe="C:\p\python_env\python.exe");
            tc.verifySubstring(cmds.pipVersion, '"C:\p\python_env\python.exe" -m pip --version');
        end

        function test_build_proxy_isAppendedToInstall(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(false), ...
                PythonExe="C:\p\python.exe", Proxy="http://proxy.example:8080", ...
                Packages="pillow");
            tc.verifySubstring(cmds.installPackages, '--proxy "http://proxy.example:8080"');
        end

        function test_build_packages_emptyByDefault(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(false), ...
                PythonExe="C:\p\python.exe");
            tc.verifyEqual(cmds.installPackages, "");
        end

        function test_build_packages_joinedWhenGiven(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(false), ...
                PythonExe="C:\p\python.exe", Packages=["numpy==2.5.5" "pillow"]);
            tc.verifySubstring(cmds.installPackages, "numpy==2.5.5 pillow");
            tc.verifySubstring(cmds.installPackages, "-m pip install");
        end

        function test_build_invalidPlan_throws(tc)
            tc.verifyError(@() emk.setup.buildDesktopCommands(42, PythonExe="x"), ...
                "emk:setup:buildDesktopCommands:invalidPlan");
        end

        function test_build_unsupportedPlan_throws(tc)
            d = struct("home", "", "drive", "", "tmp", "");
            plan = emk.setup.decideInstallPlan("R2025b", "", "windows", false, d, ...
                Compat=tc.compat());
            tc.verifyError(@() emk.setup.buildDesktopCommands(plan, PythonExe="x"), ...
                "emk:setup:buildDesktopCommands:unsupportedPlan");
        end

        function test_build_onlinePlan_throwsNotEmbedded(tc)
            tc.verifyError(@() emk.setup.buildDesktopCommands(tc.onlinePlan(), PythonExe="x"), ...
                "emk:setup:buildDesktopCommands:notEmbeddedMethod");
        end

        function test_build_missingPythonExe_throws(tc)
            tc.verifyError(@() emk.setup.buildDesktopCommands(tc.desktopPlan(false)), ...
                "emk:setup:buildDesktopCommands:missingPythonExe");
        end

        % ---------------- enableImportSiteText ------------------------------

        function test_site_uncommentsImportSite(tc)
            raw = sprintf("python314.zip\r\n.\r\n\r\n# Uncomment to run site.main() automatically\r\n#import site\r\n");
            [txt, changed] = emk.setup.enableImportSiteText(raw);
            tc.verifyTrue(changed);
            tc.verifySubstring(txt, sprintf("\r\nimport site"));
            tc.verifyFalse(contains(txt, "#import site"));
        end

        function test_site_preservesLineEndingsAndOtherLines(tc)
            raw = sprintf("python314.zip\r\n.\r\n#import site\r\n");
            txt = emk.setup.enableImportSiteText(raw);
            tc.verifyEqual(txt, string(sprintf("python314.zip\r\n.\r\nimport site\r\n")));
        end

        function test_site_lfInput_staysLf(tc)
            raw = sprintf("python314.zip\n.\n#import site\n");
            txt = emk.setup.enableImportSiteText(raw);
            tc.verifyFalse(contains(txt, sprintf("\r")));
            tc.verifyEqual(txt, string(sprintf("python314.zip\n.\nimport site\n")));
        end

        function test_site_alreadyEnabled_notChanged(tc)
            raw = sprintf("python314.zip\r\n.\r\nimport site\r\n");
            [txt, changed] = emk.setup.enableImportSiteText(raw);
            tc.verifyFalse(changed);
            tc.verifyEqual(txt, string(raw));
        end

        function test_site_missingLine_throws(tc)
            tc.verifyError(@() emk.setup.enableImportSiteText(sprintf("python314.zip\r\n.\r\n")), ...
                "emk:setup:enableImportSiteText:noImportSite");
        end

        function test_site_acceptsCharAndString(tc)
            txt1 = emk.setup.enableImportSiteText(sprintf('x\n#import site'));
            txt2 = emk.setup.enableImportSiteText(char(sprintf("x\n#import site")));
            tc.verifyClass(txt1, "string");
            tc.verifyClass(txt2, "string");
        end

        % ---------------- formatSacGuidance ---------------------------------

        function test_sac_returnsStringColumn(tc)
            lines = emk.setup.formatSacGuidance();
            tc.verifyClass(lines, "string");
            tc.verifyTrue(iscolumn(lines));
            tc.verifyGreaterThanOrEqual(numel(lines), 2);
        end

        function test_sac_mentionsSacAndOnline(tc)
            joined = strjoin(emk.setup.formatSacGuidance(), " ");
            tc.verifySubstring(joined, "Smart App Control");
            tc.verifySubstring(joined, "MATLAB Online");
            tc.verifySubstring(joined, "emk.setup.installOnline");
        end

        function test_sac_offersBothChoicesAndLeavesDecisionToUser(tc)
            joined = strjoin(emk.setup.formatSacGuidance(), " ");
            tc.verifySubstring(joined, "App & browser control");
            tc.verifySubstring(joined, "your decision");
            tc.verifyFalse(contains(lower(joined), "cannot revert"));
        end

        function test_sac_installExtraUsesSharedGuidance(tc)
            src = string(fileread(which("emk.setup.installExtra")));
            tc.verifySubstring(src, "emk.setup.formatSacGuidance");
            tc.verifyFalse(contains(src, "cannot revert"));
            tc.verifyFalse(contains(src, "Smart App Control > Off"));
        end

        function test_sac_isAscii(tc)
            joined = char(strjoin(emk.setup.formatSacGuidance(), " "));
            tc.verifyTrue(all(joined < 128));
        end
    end
end
