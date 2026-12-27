classdef TestRecipe < matlab.unittest.TestCase
% TestRecipe  Unit tests for src/+emk/+setup/recipe.m
%
% recipe() displays installation instructions in the Command Window and
% returns no value.  Tests verify error handling for unknown names and
% confirm that all supported library names produce no exception.
%
% Coverage:
%   TC1 : Unknown library name -> unknownLibrary error
%   TC1b: unknownLibrary message contains the bad library name
%   TC1c: unknownLibrary message lists at least one supported name
%   TC2 : 'pubchempy' -> no exception (Track 1 recipe)
%   TC3 : 'mordred'   -> no exception (Track 1 recipe)
%   TC4 : 'biopython' -> no exception (Track 1 recipe)
%   TC5 : 'openbabel' -> no exception (Track 2 recipe + GPL note)
%   TC6 : 'mdanalysis'-> no exception (Track 2 recipe + GPL note)
%   TC7 : 'pymol'     -> no exception (Track 2 recipe)
%   TC8 : Canonical name list is complete (all known names are covered)
%   TC9 : char input accepted
%   TC10: ADR-014 -- meeko/vina/pdbfixer/docking are removed (unknownLibrary)
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestRecipe);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    methods (Test)

        % ------------------------------------------------------------------
        % TC1: Unknown library name
        % ------------------------------------------------------------------

        function test_unknownLibrary_throwsUnknownLibrary(tc)
        % An unrecognized name must throw unknownLibrary immediately.
        % recipe() must not call any external process or file access.
            tc.verifyError(@() emk.setup.recipe("nosuchlibrary"), ...
                "emk:setup:recipe:unknownLibrary", ...
                "Unknown library name must throw unknownLibrary");
        end

        function test_unknownLibrary_errorMessage_containsName(tc)
        % Error message must echo the rejected name for debugging.
            badName = "nosuchlibrary";
            ME = tc.captureError(@() emk.setup.recipe(badName));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            tc.verifyClass(ME, "MException", "Error must be MException");
            tc.verifySubstring(ME.message, char(badName), ...
                "Error message must contain the rejected library name");
        end

        function test_unknownLibrary_errorMessage_listsSupportedNames(tc)
        % Error message must list supported names so the user can correct
        % the spelling.  At least 'pubchempy' must appear.
            ME = tc.captureError(@() emk.setup.recipe("bad_name"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary error");
            hasPub = contains(ME.message, "pubchempy");
            hasMor = contains(ME.message, "mordred");
            hasBio = contains(ME.message, "biopython");
            tc.verifyTrue(hasPub || hasMor || hasBio, ...
                "Error message must list at least one supported Track 1 name");
        end

        % ------------------------------------------------------------------
        % TC2-TC4: Track 1 recipes (no exception)
        % ------------------------------------------------------------------

        function test_pubchempy_noThrow(tc)
        % recipe("pubchempy") must display a Track 1 recipe without throwing.
            ME = tc.captureError(@() emk.setup.recipe("pubchempy"));
            tc.verifyEmpty(ME, ...
                "recipe(""pubchempy"") must not throw any exception");
        end

        function test_mordred_noThrow(tc)
        % recipe("mordred") must display a Track 1 recipe without throwing.
            ME = tc.captureError(@() emk.setup.recipe("mordred"));
            tc.verifyEmpty(ME, ...
                "recipe(""mordred"") must not throw any exception");
        end

        function test_biopython_noThrow(tc)
        % recipe("biopython") must display a Track 1 recipe without throwing.
            ME = tc.captureError(@() emk.setup.recipe("biopython"));
            tc.verifyEmpty(ME, ...
                "recipe(""biopython"") must not throw any exception");
        end

        % ------------------------------------------------------------------
        % TC5-TC7: Track 2 recipes (no exception)
        % ------------------------------------------------------------------

        function test_openbabel_noThrow(tc)
        % recipe("openbabel") must display a Track 2 recipe (including GPL
        % warning) without throwing.
            ME = tc.captureError(@() emk.setup.recipe("openbabel"));
            tc.verifyEmpty(ME, ...
                "recipe(""openbabel"") must not throw any exception");
        end

        function test_mdanalysis_noThrow(tc)
        % recipe("mdanalysis") must display a Track 2 recipe without throwing.
            ME = tc.captureError(@() emk.setup.recipe("mdanalysis"));
            tc.verifyEmpty(ME, ...
                "recipe(""mdanalysis"") must not throw any exception");
        end

        function test_pymol_noThrow(tc)
        % recipe("pymol") must display a Track 2 recipe without throwing.
            ME = tc.captureError(@() emk.setup.recipe("pymol"));
            tc.verifyEmpty(ME, ...
                "recipe(""pymol"") must not throw any exception");
        end

        function test_mdanalysis_statesLgpl(tc)
        % MDAnalysis is distributed under LGPLv3+, not GPLv2+.
            for fn = ["emk.setup.recipe", "emk.setup.installTrack2"]
                src = string(fileread(which(fn)));
                tc.verifySubstring(src, "LGPLv3+", fn);
                tc.verifyFalse(contains(src, "GPLv2+"), fn);
            end
        end

        % ------------------------------------------------------------------
        % TC8: All canonical names are covered (regression guard)
        % ------------------------------------------------------------------

        function test_allCanonicalNames_listedInErrorMessage(tc)
        % The unknownLibrary error message must list every canonical name.
        % This is a regression guard: if a new library is added to recipe()
        % but its name is omitted from the error message, this test fails.
        % Individual recipe output is already tested in TC2-TC7, TC10-TC13,
        % so this test avoids calling recipe() again (Command Window output).
            ME = tc.captureError(@() emk.setup.recipe("__invalid__"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary for unknown name");
            allNames = ["pubchempy", "mordred", "biopython", ...
                        "openbabel", "mdanalysis", "pymol"];
            for i = 1:numel(allNames)
                tc.verifyTrue(contains(ME.message, allNames(i)), ...
                    "Error message must list canonical name: " + allNames(i));
            end
        end

        % ------------------------------------------------------------------
        % TC9: char input coercion
        % ------------------------------------------------------------------

        function test_charInput_unknownLibrary_throwsUnknownLibrary(tc)
        % recipe() must accept char input (arguments block coerces char to
        % string).  Use an unknown name for a deterministic early failure.
            tc.verifyError(@() emk.setup.recipe('nosuchlibrary'), ...
                "emk:setup:recipe:unknownLibrary", ...
                "char input must be coerced to string and throw unknownLibrary");
        end

        % ------------------------------------------------------------------
        % ADR-014: docking recipes were removed
        % ------------------------------------------------------------------

        function test_removedDockingNames_throwUnknownLibrary(tc)
        % meeko / vina / pdbfixer / docking were removed in ADR-014 and must
        % now be rejected like any other unknown name.
            removed = ["meeko", "vina", "pdbfixer", "docking"];
            for k = 1:numel(removed)
                tc.verifyError(@() emk.setup.recipe(removed(k)), ...
                    "emk:setup:recipe:unknownLibrary", ...
                    removed(k) + ": must throw unknownLibrary after ADR-014");
            end
        end

        function test_unknownLibraryMessage_doesNotListRemovedNames(tc)
        % The unknownLibrary message must not advertise removed libraries.
            ME = tc.captureError(@() emk.setup.recipe("__invalid__"));
            tc.assertNotEmpty(ME, "Expected unknownLibrary for unknown name");
            removed = ["meeko", "vina", "pdbfixer", "docking"];
            for k = 1:numel(removed)
                tc.verifyFalse(contains(ME.message, removed(k)), ...
                    "Error message must not list removed name: " + removed(k));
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
