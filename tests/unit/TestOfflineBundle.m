classdef TestOfflineBundle < matlab.unittest.TestCase
% TestOfflineBundle  Unit tests for the offline install (ADR-018).
%
% No Python, no RDKit, no external network.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestOfflineBundle);

    properties (Constant, Access = private)
        % SHA-256 of the three bytes "abc" (FIPS 180-2 test vector)
        AbcHash = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    end

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Access = private)
        function d = tempFolder(tc)
            f = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            d = string(f.Folder);
        end

        function items = abcItems(tc)
            name = ["python"; "pip"; "rdkit"; "biopython"];
            version = ["3.14.11"; "26.3.1"; "2026.9.3"; "1.89"];
            filename = ["py.zip"; "pip.whl"; "rdkit.whl"; "bio.whl"];
            url = "https://example.invalid/" + filename;
            sha256 = repmat(tc.AbcHash, 4, 1);
            license = ["PSF-2.0"; "MIT"; "BSD-3-Clause"; "Biopython"];
            group = ["python"; "pip"; "core"; "biopython"];
            items = table(name, version, filename, url, sha256, license, group);
        end
    end

    methods (Static, Access = private)
        function writeText(path, text)
            fid = fopen(path, "w");
            cleaner = onCleanup(@() fclose(fid));
            fwrite(fid, char(text), "char");
        end

        function c = repoCompat()
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            c = jsondecode(fileread(fullfile(root, "config", "compat.json")));
        end
    end

    methods (Test)
        % ---------------- bundleItems ---------------------------------------

        function test_items_columnsAndGroups(tc)
            items = emk.setup.bundleItems(tc.repoCompat());
            tc.verifyClass(items, "table");
            tc.verifyEqual(string(items.Properties.VariableNames), ...
                ["name" "version" "filename" "url" "sha256" "license" "group"]);
            for v = string(items.Properties.VariableNames)
                tc.verifyClass(items.(v), "string");
            end
            tc.verifyEqual(items.name(1:2), ["python"; "pip"]);
            tc.verifyEqual(sort(items.name(items.group == "core")), ...
                ["numpy"; "pillow"; "rdkit"]);
            tc.verifyEqual(items.name(items.group == "biopython"), "biopython");
        end

        function test_items_allPinned(tc)
            items = emk.setup.bundleItems(tc.repoCompat());
            tc.verifyTrue(all(startsWith(items.url, "https://")));
            tc.verifyTrue(all(endsWith(items.url, "/" + items.filename)));
            tc.verifyTrue(all(strlength(items.sha256) == 64));
            tc.verifyTrue(all(strlength(items.license) > 0));
        end

        function test_items_rdkitMatchesCompatVersion(tc)
            c = tc.repoCompat();
            items = emk.setup.bundleItems(c);
            wheel = split(items.version(items.name == "rdkit"), ".");
            pin = split(string(c.rdkit.version), ".");
            tc.verifyEqual(str2double(wheel), str2double(pin));
        end

        % ---------------- formatRequirements --------------------------------

        function test_requirements_linesAreHashPinned(tc)
            text = emk.setup.formatRequirements(tc.abcItems());
            expected = "rdkit==2026.9.3 --hash=sha256:" + tc.AbcHash + newline + ...
                "biopython==1.89 --hash=sha256:" + tc.AbcHash + newline;
            tc.verifyEqual(text, expected);
        end

        function test_requirements_noWheels_throws(tc)
            items = tc.abcItems();
            tc.verifyError(@() emk.setup.formatRequirements(items(1:2, :)), ...
                "emk:setup:formatRequirements:invalidItems");
        end

        % ---------------- checkBundle ---------------------------------------

        function test_check_emptyFolder_reportsAllMissing(tc)
            items = tc.abcItems();
            report = emk.setup.checkBundle(tc.tempFolder(), items);
            tc.verifyFalse(report.ok);
            tc.verifyEqual(report.missing, items.filename);
            tc.verifySize(report.mismatched, [0 1]);
        end

        function test_check_completeFolder_ok(tc)
            items = tc.abcItems();
            d = tc.tempFolder();
            for f = items.filename'
                tc.writeText(fullfile(d, f), "abc");
            end
            report = emk.setup.checkBundle(d, items);
            tc.verifyTrue(report.ok);
            tc.verifySize(report.missing, [0 1]);
            tc.verifySize(report.mismatched, [0 1]);
        end

        function test_check_alteredFile_reportsMismatch(tc)
            items = tc.abcItems();
            d = tc.tempFolder();
            for f = items.filename'
                tc.writeText(fullfile(d, f), "abc");
            end
            tc.writeText(fullfile(d, "rdkit.whl"), "abd");
            report = emk.setup.checkBundle(d, items);
            tc.verifyFalse(report.ok);
            tc.verifyEqual(report.mismatched, "rdkit.whl");
        end

        % ---------------- makeOfflineBundle ---------------------------------

        function test_make_existingFiles_notDownloaded_manifestWritten(tc)
        % The URLs are not resolvable, so success proves nothing was fetched.
            items = tc.abcItems();
            d = tc.tempFolder();
            for f = items.filename'
                tc.writeText(fullfile(d, f), "abc");
            end
            out = emk.setup.makeOfflineBundle(d, Items=items);
            tc.verifyEqual(out, items);
            csv = fullfile(d, "bundle_manifest.csv");
            header = readlines(csv);
            tc.verifyEqual(header(1), strjoin(string(items.Properties.VariableNames), ","));
            % Explicit options: auto-detection can take the first row for a header.
            opts = delimitedTextImportOptions(NumVariables=width(items), Delimiter=",", ...
                DataLines=[2 Inf]);
            opts.VariableNames = items.Properties.VariableNames;
            opts = setvartype(opts, "string");
            manifest = readtable(csv, opts);
            tc.verifyEqual(manifest.filename, items.filename);
            tc.verifyEqual(manifest.sha256, items.sha256);
            tc.verifyEqual(manifest.license, items.license);
        end

        % ---------------- downloadFile --------------------------------------

        function test_download_deadProxy_throwsDownloadFailed(tc)
        % Local port 1 refuses the connection; no external host is contacted.
            target = fullfile(tc.tempFolder(), "x.bin");
            tc.verifyError(@() emk.setup.downloadFile( ...
                "https://example.invalid/x.bin", target, Proxy="http://127.0.0.1:1"), ...
                "emk:setup:downloadFile:failed");
        end

        % ---------------- buildDesktopCommands ------------------------------

        function test_commands_offline_usesBundleOnly(tc)
            plan = tc.desktopPlan();
            cmds = emk.setup.buildDesktopCommands(plan, PythonExe="C:\p\python.exe", ...
                Proxy="http://proxy.example:8080", ...
                RequirementsFile="C:\t\req.txt", FindLinks="D:\bundle");
            tc.verifySubstring(cmds.installRequirements, "--no-index");
            tc.verifySubstring(cmds.installRequirements, '--find-links "D:\bundle"');
            tc.verifySubstring(cmds.installRequirements, "--require-hashes");
            tc.verifySubstring(cmds.installRequirements, "--only-binary=:all:");
            tc.verifySubstring(cmds.installRequirements, '-r "C:\t\req.txt"');
            tc.verifyFalse(contains(cmds.installRequirements, "--proxy"));
        end

        function test_commands_trailingSeparator_keepsQuoting(tc)
        % A backslash before the closing quote would escape it on Windows.
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(), PythonExe="C:\p\python.exe", ...
                RequirementsFile="C:\t\req.txt", FindLinks="D:\bundle\");
            tc.verifySubstring(cmds.installRequirements, '--find-links "D:\bundle" ');
        end

        function test_commands_driveRoot_keepsQuoting(tc)
            cmds = emk.setup.buildDesktopCommands(tc.desktopPlan(), PythonExe="C:\p\python.exe", ...
                RequirementsFile="C:\t\req.txt", FindLinks="D:\");
            tc.verifySubstring(cmds.installRequirements, '--find-links "D:\." ');
        end

        function test_commands_online_keepsIndexAndProxy(tc)
            plan = tc.desktopPlan();
            cmds = emk.setup.buildDesktopCommands(plan, PythonExe="C:\p\python.exe", ...
                Proxy="http://proxy.example:8080", RequirementsFile="C:\t\req.txt");
            tc.verifySubstring(cmds.installRequirements, "--require-hashes");
            tc.verifySubstring(cmds.installRequirements, '--proxy "http://proxy.example:8080"');
            tc.verifyFalse(contains(cmds.installRequirements, "--no-index"));
        end

        % ---------------- install(Offline=) ---------------------------------

        function test_install_missingFolder_throwsBundleNotFound(tc)
            tc.assumeFalse(emk.util.isOnline(), "Desktop only");
            d = tc.tempFolder();
            tc.enterFolder(d);
            tc.verifyError(@() emk.setup.install(Offline=fullfile(d, "nope")), ...
                "emk:setup:install:bundleNotFound");
            tc.verifyFalse(isfolder(fullfile(d, "python_env")));
        end

        function test_install_incompleteFolder_throwsBundleIncomplete(tc)
            tc.assumeFalse(emk.util.isOnline(), "Desktop only");
            d = tc.tempFolder();
            tc.enterFolder(d);
            mkdir(fullfile(d, "bundle"));
            tc.verifyError(@() emk.setup.install(Offline=fullfile(d, "bundle")), ...
                "emk:setup:install:bundleIncomplete");
            tc.verifyFalse(isfolder(fullfile(d, "python_env")));
        end
    end

    methods (Access = private)
        function enterFolder(tc, d)
            % Put src on the path by absolute name before leaving the repo root.
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, "src"), IncludingSubfolders=true));
            tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(d));
        end

        function plan = desktopPlan(tc)
            d = struct("home", "", "drive", "", "tmp", "");
            plan = emk.setup.decideInstallPlan("R2026b", "", "windows", false, d, ...
                Compat=tc.repoCompat());
        end
    end
end
