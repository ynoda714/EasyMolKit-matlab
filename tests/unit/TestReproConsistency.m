classdef TestReproConsistency < matlab.unittest.TestCase
% TestReproConsistency  Cross-checks inside repro/ found by the RP script audit (2026-12-26).
%
% Coverage:
%   TP1 : repro .m and .py files are ASCII only (the .py cores are read with
%         exec(open(path).read()), which uses the platform default encoding)
%   TP2 : RF03 thresholds written in a script equal lock_template.json (single source of truth)
%
% RDKit is not required.
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestReproConsistency);

    methods (Test)

        function test_repro_sources_are_ascii(tc)
            root = TestReproConsistency.repoRoot();
            files = [dir(fullfile(root, "repro", "**", "*.m")); dir(fullfile(root, "repro", "**", "*.py"))];
            bad = strings(0, 1);
            for k = 1:numel(files)
                p = fullfile(files(k).folder, files(k).name);
                fid = fopen(p, "r");
                bytes = fread(fid, Inf, "uint8");
                fclose(fid);
                if any(bytes > 127)
                    bad(end+1, 1) = string(extractAfter(string(p), string(root) + filesep)); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, "non-ASCII sources:" + newline + strjoin(bad, newline));
        end

        function test_script_thresholds_match_lock_template(tc)
            root = TestReproConsistency.repoRoot();
            tmpls = dir(fullfile(root, "repro", "rp*", "lock_template.json"));
            nChecked = 0;
            for k = 1:numel(tmpls)
                rpDir = string(tmpls(k).folder);
                [~, rpName] = fileparts(rpDir);
                if startsWith(rpName, "rp12"), continue; end      % unpublished; thresholds read at run time
                crit = jsondecode(fileread(fullfile(rpDir, "lock_template.json")));
                if ~isfield(crit, "rf03_criteria"), continue; end
                crit = crit.rf03_criteria;
                scripts = dir(fullfile(rpDir, extractBefore(rpName, 5) + "*.m"));
                for s = 1:numel(scripts)
                    txt = char(fileread(fullfile(scripts(s).folder, scripts(s).name)));
                    found = [regexp(txt, '"(\w+)",\s*struct\("(lower|upper)",\s*([0-9.]+)\)', "tokens"), ...
                             regexp(txt, 'rf03crit\.(\w+)\s*=\s*struct\("(lower|upper)",\s*([0-9.]+)\)', "tokens")];
                    for j = 1:numel(found)
                        key = string(found{j}{1}); bound = string(found{j}{2}); val = str2double(found{j}{3});
                        if isfield(crit, key) && isfield(crit.(key), bound)
                            tc.verifyEqual(val, crit.(key).(bound), "AbsTol", 1e-12, ...
                                sprintf("%s/%s: %s.%s = %g but lock_template.json has %g", ...
                                rpName, scripts(s).name, key, bound, val, crit.(key).(bound)));
                            nChecked = nChecked + 1;
                        end
                    end
                end
                % RP07 keeps its limit in a variable
                if rpName == "rp07_lipophilicity"
                    txt = char(fileread(fullfile(rpDir, "rp07_lipophilicity.m")));
                    tok = regexp(txt, 'rmseLimit\s*=\s*([0-9.]+);', "tokens", "once");
                    tc.verifyNotEmpty(tok, "rmseLimit not found in rp07_lipophilicity.m");
                    if ~isempty(tok)
                        tc.verifyEqual(str2double(tok{1}), crit.rmse_cv.upper, "AbsTol", 1e-12);
                        nChecked = nChecked + 1;
                    end
                end
            end
            tc.verifyGreaterThan(nChecked, 8, "too few thresholds were cross-checked; the patterns may be stale");
        end

    end

    methods (Static, Access = private)
        function r = repoRoot()
            r = fileparts(fileparts(fileparts(mfilename("fullpath"))));
        end
    end
end
