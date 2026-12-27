classdef TestSectionRunPaths < matlab.unittest.TestCase
% TestSectionRunPaths  Scripts must find their folder under Run Section.
%
% With Run Section (Ctrl+Enter), mfilename("fullpath") points to a temporary
% helper file, so a sectioned script that locates files through mfilename
% also needs the Editor's active file name as a fallback.
% These tests read the scripts as text; nothing is executed.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestSectionRunPaths);

    methods (Test)
        function test_sectionedScripts_haveEditorFallback(tc)
            root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
            files = [dir(fullfile(root, "*.m")); dir(fullfile(root, "repro", "**", "*.m"))];
            checked = 0;
            missing = strings(0, 1);
            for k = 1:numel(files)
                txt = string(fileread(fullfile(files(k).folder, files(k).name)));
                lines = splitlines(txt);
                lines = lines(~startsWith(strtrim(lines), "%"));
                code = strjoin(lines, newline);
                isSectioned = ~isempty(regexp(txt, "(?m)^\xFEFF?%%", "once"));
                if ~isSectioned || ~contains(code, "mfilename")
                    continue
                end
                checked = checked + 1;
                if ~contains(code, "matlab.desktop.editor.getActiveFilename")
                    missing(end+1) = string(files(k).name); %#ok<AGROW>
                end
            end
            tc.assertGreaterThan(checked, 0, "No sectioned script was found");
            tc.verifyEmpty(missing, ...
                "No Run Section fallback: " + strjoin(missing, ", "));
        end
    end
end
