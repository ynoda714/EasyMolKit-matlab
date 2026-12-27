classdef TestDevSandboxSyntax < matlab.unittest.TestCase
% TestDevSandboxSyntax  Every lesson under examples/ (all three trees) parses.
%
% Most lessons are not executed by any test (they need long runs, GPUs, the network or
% large data).  When a lesson is edited by search and replace (for example when a
% function is removed, ADR-017), a parse check is the minimum guarantee that the edit
% did not break the file.  This does not run the lessons and does not check names.
% RDKit is not required.
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestDevSandboxSyntax);

    methods (Test)

        function test_all_lessons_parse(tc)
            root = fullfile(fileparts(mfilename("fullpath")), "..", "..", "examples");
            found = [dir(fullfile(root, "japanese", "**", "*.m")); ...
                     dir(fullfile(root, "english", "**", "*.m")); ...
                     dir(fullfile(root, "dev_sandbox", "**", "*.m"))];   % last one is not published
            found = found(~startsWith({found.name}, "_"));
            tc.assertNotEmpty(found, "no lessons found under examples/");
            bad = strings(0, 1);
            for k = 1:numel(found)
                path = fullfile(found(k).folder, found(k).name);
                tree = mtree(erase(fileread(path, Encoding="UTF-8"), char(65279)));   % drop a UTF-8 BOM
                errNodes = tree.mtfind("Kind", "ERR");
                if errNodes.count > 0
                    bad(end+1, 1) = string(found(k).name); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, "files with syntax errors: " + strjoin(bad, ", "));
        end

    end
end
