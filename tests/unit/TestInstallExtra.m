classdef TestInstallExtra < matlab.unittest.TestCase
% TestInstallExtra  Unit tests for src/+emk/+setup/installExtra.m
%
% These tests cover only logic paths that do NOT require network access
% or an actual pip install.  Integration tests (real pip install + import)
% belong in the smoke test suite.
%
% Coverage:
%   TC1 : (removed, ADR-020) Online no longer throws notDesktop; it delegates to
%         installOnline.  Verified manually on MATLAB Online, not in unit tests.
%   TC2 : Unknown library name -> unknownLibrary error
%   TC2b: unknownLibrary message contains the bad library name
%   TC2c: unknownLibrary message mentions supported Track 1 names
%   TC2d: unknownLibrary message mentions recipe() for Track 2 guidance
%   TC3 : Desktop + python_env absent -> installFailed error
%   TC3b: installFailed message contains a path (python.exe location hint)
%   TC3c: installFailed message mentions emk.setup.install() to fix it
%   TC4 : char input is accepted (arguments coercion) and reaches unknownLibrary
%   TC5 : settings.example.json mordred version uses 2.x.x (not date-based)
%   TC6 : New A-1 names (torch, torch_geometric, transformers) are
%         recognized -- throw installFailed not unknownLibrary
%   TC7 : (removed, ADR-020; see TC1)
%   TC11: ADR-020 -- pandas, scikit_learn, shap, onnx and the group name repro
%         are recognized; scikit-learn is accepted as an alias
%   TC12: ADR-020 -- settings.example.json pins the new libraries; torch is a
%         version that has a Python 3.14 wheel (>= 2.9)
%   TC8 : settings.example.json torch version field exists and is semver
%   TC9 : unknownLibrary message mentions at least one torch-family name
%   TC10: ADR-014 -- meeko/vina/pdbfixer are removed (unknownLibrary on Desktop;
%         the message does not list them)
% Notes:
%   python_env absence is simulated via EMK_PYTHON_EMBEDDED_DIR env var override,
%   consistent with TestVerify and TestInitPython (ADR-005).
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestInstallExtra);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    methods (Test)

        % ------------------------------------------------------------------
        % TC2: Unknown library name
        % ------------------------------------------------------------------

        function test_unknownLibrary_throwsUnknownLibrary(tc)
        % An unrecognized library name must throw unknownLibrary before
        % any system() call or file check.
            tc.verifyError(@() emk.setup.installExtra("nosuchlibrary"), ...
                "emk:setup:installExtra:unknownLibrary", ...
                "Unrecognized library must throw unknownLibrary");
        end

        function test_unknownLibrary_errorMessage_containsName(tc)
        % Error message must echo the invalid name so the user knows what
        % was rejected.
            badName = "nosuchlibrary";
            ME = tc.captureError(@() emk.setup.installExtra(badName));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            tc.verifySubstring(ME.message, char(badName), ...
                "Error message must contain the rejected library name");
        end

        function test_unknownLibrary_errorMessage_mentionesSupportedNames(tc)
        % Error message must list at least one Track 1 supported name to
        % guide the user toward the correct spelling.
            ME = tc.captureError(@() emk.setup.installExtra("bad_lib"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            hasPub = contains(ME.message, "pubchempy");
            hasMor = contains(ME.message, "mordred");
            hasBio = contains(ME.message, "biopython");
            tc.verifyTrue(hasPub || hasMor || hasBio, ...
                "Error message must list at least one supported library name");
        end

        function test_unknownLibrary_errorMessage_mentionsRecipe(tc)
        % Error message must mention recipe() to guide users who want
        % Track 2 libraries (openbabel, mdanalysis, pymol).
            ME = tc.captureError(@() emk.setup.installExtra("openbabel"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            tc.verifySubstring(lower(ME.message), "recipe", ...
                "Error must mention recipe() for Track 2 guidance");
        end

        % ------------------------------------------------------------------
        % TC3: Desktop + python_env absent -> installFailed
        % ------------------------------------------------------------------

        function test_noPythonEnv_throwsInstallFailed(tc)
        % When python_env/ is absent (simulated via env var), installExtra
        % must throw installFailed with a valid library name.
        % python_env absence is simulated via EMK_PYTHON_EMBEDDED_DIR (ADR-005).
            tc.assumeFalse(emk.util.isOnline(), ...
                "Skipped: Desktop-only python_env check (cannot mock isOnline on real Online)");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            setenv("EMK_PYTHON_EMBEDDED_DIR", "nonexistent_python_env_for_test");
            tc.addTeardown(@() setenv("EMK_PYTHON_EMBEDDED_DIR", ""));

            tc.verifyError(@() emk.setup.installExtra("pubchempy"), ...
                "emk:setup:installExtra:installFailed", ...
                "Must throw installFailed when python_env/python.exe is absent");
        end

        function test_noPythonEnv_errorMessage_containsPath(tc)
        % Error message must include the python.exe path to aid debugging.
            tc.assumeFalse(emk.util.isOnline(), ...
                "Skipped: Desktop-only python_env check");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            setenv("EMK_PYTHON_EMBEDDED_DIR", "nonexistent_python_env_for_test");
            tc.addTeardown(@() setenv("EMK_PYTHON_EMBEDDED_DIR", ""));

            ME = tc.captureError(@() emk.setup.installExtra("pubchempy"));
            tc.assertNotEmpty(ME, "Expected installFailed error");
            tc.verifyClass(ME, "MException", "Error must be MException");
            tc.verifySubstring(ME.message, "nonexistent_python_env_for_test", ...
                "Error message must contain the missing python_env path");
        end

        function test_noPythonEnv_errorMessage_mentionsInstall(tc)
        % Error message must suggest emk.setup.install() as the fix.
            tc.assumeFalse(emk.util.isOnline(), ...
                "Skipped: Desktop-only python_env check");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            setenv("EMK_PYTHON_EMBEDDED_DIR", "nonexistent_python_env_for_test");
            tc.addTeardown(@() setenv("EMK_PYTHON_EMBEDDED_DIR", ""));

            ME = tc.captureError(@() emk.setup.installExtra("pubchempy"));
            tc.assertNotEmpty(ME, "Expected installFailed error");
            tc.verifySubstring(lower(ME.message), "install", ...
                "Error must mention emk.setup.install() to guide the user");
        end

        % ------------------------------------------------------------------
        % TC4: char input coercion
        % ------------------------------------------------------------------

        function test_charInput_acceptedByArguments(tc)
        % installExtra() must accept char input (arguments block coerces to
        % string).  An unknown library name is used to get a deterministic
        % early failure without any network or system() access.
            tc.verifyError(@() emk.setup.installExtra('nosuchlibrary'), ...
                "emk:setup:installExtra:unknownLibrary", ...
                "char input must be coerced to string by the arguments block");
        end

        % ------------------------------------------------------------------
        % TC5: settings.example.json pinned version format
        % ------------------------------------------------------------------

        function test_settingsExample_exists(tc)
        % TC5 and TC8 skip silently (assumeTrue) when the file is absent, so a
        % deleted settings.example.json would go unnoticed without this check.
            projectRoot = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            tc.verifyTrue(isfile(fullfile(projectRoot, "config", "settings.example.json")), ...
                "config/settings.example.json must exist");
        end

        function test_settingsExample_mordred_notDateBased(tc)
        % mordredcommunity uses 2.x.x versioning, NOT date-based (2024.x.x).
        % This is a static test that reads settings.example.json without
        % any network access.  It guards against accidental use of a
        % non-existent version on PyPI (e.g. 2024.1.1 does not exist).
            projectRoot = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            examplePath = fullfile(projectRoot, "config", "settings.example.json");
            tc.assumeTrue(isfile(examplePath), "settings.example.json not found");
            raw = jsondecode(fileread(examplePath));
            tc.assertTrue(isfield(raw, "extraLibraries") && ...
                isfield(raw.extraLibraries, "mordred"), ...
                "settings.example.json must have extraLibraries.mordred");
            ver = string(raw.extraLibraries.mordred);
            parts = strsplit(ver, ".");
            major = str2double(parts{1});
            tc.verifyLessThan(major, 100, ...
                "settings.example.json mordred version must not use a 4-digit year " + ...
                "prefix. mordredcommunity uses 2.x.x series (e.g. 2.0.7).");
        end

        % ------------------------------------------------------------------
        % TC6: New A-1 library names are recognized by resolveLibInfo_
        % ------------------------------------------------------------------

        function test_newLibNames_areKnown_notUnknownLibraryError(tc)
        % torch, torch_geometric, transformers added in A-1 must be
        % accepted by resolveLibInfo_().  Verified on Desktop by confirming
        % the error is installFailed (python_env absent) NOT unknownLibrary.
        % A regression in resolveLibInfo_() for any new name would produce
        % unknownLibrary, which this test would catch immediately.
            tc.assumeFalse(emk.util.isOnline(), ...
                "Skipped: Desktop-only python_env simulation");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            setenv("EMK_PYTHON_EMBEDDED_DIR", "nonexistent_for_a1_test");
            tc.addTeardown(@() setenv("EMK_PYTHON_EMBEDDED_DIR", ""));

            newNames = ["torch", "torch_geometric", "transformers"];
            for k = 1:numel(newNames)
                nm = newNames(k);
                ME = tc.captureError(@() emk.setup.installExtra(nm));
                tc.assertNotEmpty(ME, nm + ": expected an error");
                tc.verifyNotEqual(ME.identifier, ...
                    "emk:setup:installExtra:unknownLibrary", ...
                    nm + ": must NOT throw unknownLibrary (name should be recognized)");
            end
        end

        % ------------------------------------------------------------------
        % TC8: settings.example.json torch version field
        % ------------------------------------------------------------------

        function test_settingsExample_torch_versionFieldExists(tc)
        % settings.example.json must declare extraLibraries.torch so that
        % torch is installed at a pinned version, making the PyG wheel URL
        % deterministic: https://data.pyg.org/whl/torch-<X.Y.Z>+cpu.html
            projectRoot = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            examplePath = fullfile(projectRoot, "config", "settings.example.json");
            tc.assumeTrue(isfile(examplePath), "settings.example.json not found");
            raw = jsondecode(fileread(examplePath));
            tc.verifyTrue(isfield(raw, "extraLibraries") && ...
                isfield(raw.extraLibraries, "torch"), ...
                "settings.example.json must have extraLibraries.torch " + ...
                "to enable deterministic PyG wheel URL construction");
        end

        function test_settingsExample_torch_notDateBased(tc)
        % The torch version must be a regular X.Y.Z semver (not a date-based
        % version such as 2024.x.x).  PyTorch uses standard semver.
            projectRoot = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            examplePath = fullfile(projectRoot, "config", "settings.example.json");
            tc.assumeTrue(isfile(examplePath), "settings.example.json not found");
            raw = jsondecode(fileread(examplePath));
            tc.assumeTrue(isfield(raw, "extraLibraries") && ...
                isfield(raw.extraLibraries, "torch"), ...
                "Skipped: torch field absent (covered by test_settingsExample_torch_versionFieldExists)");
            ver   = string(raw.extraLibraries.torch);
            parts = strsplit(ver, ".");
            major = str2double(parts{1});
            tc.verifyLessThan(major, 100, ...
                "settings.example.json torch version must use X.Y.Z semver, " + ...
                "not a 4-digit year prefix (e.g. correct: 2.5.0).");
        end

        % ------------------------------------------------------------------
        % TC11: ADR-020 new names and the repro group
        % ------------------------------------------------------------------

        function test_adr020Names_areKnown_notUnknownLibraryError(tc)
        % pandas, scikit_learn, shap, onnx and repro must be recognized.
        % On Desktop with python_env absent they reach installFailed.
            tc.assumeFalse(emk.util.isOnline(), ...
                "Skipped: Desktop-only python_env simulation");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            setenv("EMK_PYTHON_EMBEDDED_DIR", "nonexistent_for_adr020_test");
            tc.addTeardown(@() setenv("EMK_PYTHON_EMBEDDED_DIR", ""));

            names = ["pandas", "scikit_learn", "scikit-learn", "shap", "onnx", ...
                "onnxscript", "repro"];
            for k = 1:numel(names)
                nm = names(k);
                ME = tc.captureError(@() emk.setup.installExtra(nm));
                tc.assertNotEmpty(ME, nm + ": expected an error");
                tc.verifyEqual(string(ME.identifier), ...
                    "emk:setup:installExtra:installFailed", ...
                    nm + ": must be recognized and reach installFailed");
            end
        end

        function test_unknownLibrary_errorMessage_mentionsReproGroup(tc)
            ME = tc.captureError(@() emk.setup.installExtra("bad_lib"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            tc.verifySubstring(ME.message, "repro", ...
                "Error message must list the repro group name");
            tc.verifySubstring(ME.message, "scikit_learn", ...
                "Error message must list scikit_learn");
        end

        % ------------------------------------------------------------------
        % TC12: ADR-020 pins in settings.example.json
        % ------------------------------------------------------------------

        function test_settingsExample_adr020Pins(tc)
            projectRoot = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            examplePath = fullfile(projectRoot, "config", "settings.example.json");
            tc.assumeTrue(isfile(examplePath), "settings.example.json not found");
            raw = jsondecode(fileread(examplePath));
            for nm = ["scipy", "pandas", "scikit_learn", "shap", "onnx", ...
                    "onnxscript", "torch"]
                tc.verifyTrue(isfield(raw.extraLibraries, nm), ...
                    "settings.example.json must pin extraLibraries." + nm);
            end
            v = str2double(strsplit(string(raw.extraLibraries.torch), "."));
            tc.verifyEqual(v(1), 2, "torch major must be 2");
            tc.verifyGreaterThanOrEqual(v(2), 9, ...
                "torch must be a version with a Python 3.14 wheel (>= 2.9)");
        end

        % ------------------------------------------------------------------
        % TC9: unknownLibrary message mentions torch-family names
        % ------------------------------------------------------------------

        function test_unknownLibrary_errorMessage_mentionsTorchName(tc)
        % After A-1, the unknownLibrary error message must list at least one
        % torch-family name so users can find the correct spelling for the
        % new libraries added in this milestone.
            ME = tc.captureError(@() emk.setup.installExtra("bad_lib"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            tc.verifyTrue(contains(ME.message, "torch"), ...
                "unknownLibrary message must mention 'torch' after A-1 changes");
        end

        % ------------------------------------------------------------------
        % ADR-014: docking libraries were removed
        % ------------------------------------------------------------------

        function test_removedDockingNames_throwUnknownLibrary(tc)
        % meeko / vina / pdbfixer were removed in ADR-014 and must now be
        % rejected as unknown libraries on Desktop.
            tc.assumeFalse(emk.util.isOnline(), "Skipped: Desktop-only check");
            setenv("MATLAB_ONLINE", "");
            tc.addTeardown(@() setenv("MATLAB_ONLINE", ""));
            removed = ["meeko", "vina", "pdbfixer"];
            for k = 1:numel(removed)
                tc.verifyError(@() emk.setup.installExtra(removed(k)), ...
                    "emk:setup:installExtra:unknownLibrary", ...
                    removed(k) + ": must throw unknownLibrary after ADR-014");
            end
        end

        function test_unknownLibrary_errorMessage_doesNotListRemovedNames(tc)
        % The unknownLibrary message must not advertise removed libraries.
            ME = tc.captureError(@() emk.setup.installExtra("bad_lib"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            removed = ["meeko", "vina", "pdbfixer"];
            for k = 1:numel(removed)
                tc.verifyFalse(contains(ME.message, removed(k)), ...
                    "unknownLibrary message must not list removed name: " + removed(k));
            end
        end

    end

    % ======================================================================
    methods (Access = private)

        function ME = captureError(~, fcn)
        % Call fcn and return the MException if thrown, or [] if no error.
            ME = [];
            try
                fcn();
            catch e
                ME = e;
            end
        end

    end
end
