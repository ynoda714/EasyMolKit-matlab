classdef TestEntryFiles < matlab.unittest.TestCase
% TestEntryFiles  Guard for the entry scripts (ADR-013).
%
% main_emk.m is the only setup entry (useCase flags + emk.setup.ensure).
% main_setup_extra.m is advanced-only: Track 2 and install recipes.
% These tests read the scripts as text; nothing is executed.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestEntryFiles);

    methods (Static, Access = private)
        function txt = codeOf(name)
        % Return the file text with comment lines removed.
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            lines = splitlines(string(fileread(fullfile(root, name))));
            lines = lines(~startsWith(strtrim(lines), "%"));
            txt = strjoin(lines, newline);
        end
    end

    methods (Test)
        function test_mainEmk_usesEnsure(tc)
            tc.verifySubstring(tc.codeOf("main_emk.m"), "emk.setup.ensure");
        end

        function test_setupExtra_doesNotInstallTrack1(tc)
            tc.verifyFalse(contains(tc.codeOf("main_setup_extra.m"), "installExtra("), ...
                "Track 1 libraries are installed via useCase in main_emk.m");
        end

        function test_setupExtra_doesNotInitPython(tc)
            tc.verifyFalse(contains(tc.codeOf("main_setup_extra.m"), "initPython"), ...
                "main_setup_extra.m must not touch pyenv (it also runs on Online)");
        end

        function test_setupExtra_showsOneRecipeFromVariable(tc)
            code = tc.codeOf("main_setup_extra.m");
            tc.verifySubstring(code, "recipeName");
            tc.verifySubstring(code, "emk.setup.recipe(recipeName)");
            tc.verifyEqual(numel(regexp(code, "emk\.setup\.recipe\(", "match")), 1, ...
                "Exactly one recipe call (no all-at-once output)");
        end

        function test_setupExtra_pointsToMainEmk(tc)
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            txt = string(fileread(fullfile(root, "main_setup_extra.m")));
            tc.verifySubstring(txt, "main_emk.m");
            tc.verifySubstring(txt, "useCase");
        end

        function test_setupExtra_isAscii(tc)
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            fid = fopen(fullfile(root, "main_setup_extra.m"), "r");
            tc.assertGreaterThan(fid, 0);
            bytes = fread(fid, Inf, "*uint8");
            fclose(fid);
            % allow a UTF-8 BOM (EF BB BF) at the start
            if numel(bytes) >= 3 && isequal(bytes(1:3), uint8([239; 187; 191]))
                bytes = bytes(4:end);
            end
            tc.verifyTrue(all(bytes < 128), "main_setup_extra.m must be ASCII");
        end
    end
end
