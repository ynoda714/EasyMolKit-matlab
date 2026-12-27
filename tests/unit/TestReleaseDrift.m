classdef TestReleaseDrift < matlab.unittest.TestCase
% TestReleaseDrift  Finds statements and content that lag behind before v2.0.0.
%
% Release plan docs/dev/tasks/2026-12-22_v2_release_plan.md, phase P1.  Each test is a
% mechanical check of one item of section 1.2.  These tests read files as text; nothing
% is executed and RDKit is not required.  They are expected to fail until P2-P5 are done.
%
% Checks that other classes already own are not repeated here:
%   removed functions (ADR-017)         -> TestRemovedApi
%   catalog / reference against src     -> TestDocConsistency
%   syntax of the lessons               -> TestDevSandboxSyntax
%
% Coverage:
%   TC1  : every mention of R2025b says that the old release is v1.4.4
%   TC2  : CITATION.cff carries the version of the latest CHANGELOG release
%   TC3  : the function and module counts in the READMEs match src/+emk
%   TC4  : the git clone lines point at the public repository
%   TC5  : both test catalogs list exactly the test classes, with the right count
%   TC6  : lessons carry no rdkit-pypi and no captured output of Python 3.10
%   TC7  : the public lessons (japanese, english) are the dev_sandbox lessons
%   TC8  : the English lessons are ASCII
%   TC9  : the release process uses tools/publish.py, not the retired docs/en copy
%   TC10 : repro/ requires no MATLAB release older than R2026b (records of past
%          runs, such as "| MATLAB | R2026a |", are not requirements and stay)
%   TC11 : published documents do not link to a reproduction that is not published
%   TC12 : the publish manifest does not keep private the files that published code
%          reads or calls (ADR-024)
%
% TC7, TC9 and TC11 are skipped where their source is not published (public repository).
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestReleaseDrift);

    properties (Constant)
        PublicDocs = ["README.md", "docs/*.md", "docs/ja/*.md"]
        PublicLangs = ["japanese", "english"]
        CloneUrl = "https://github.com/ynoda714/EasyMolKit-matlab.git"
        % Public functions only; see TestDocConsistency.Internal.
        Internal = ["util.rdkitModule", "setup.expandUseCases"]
    end

    methods (Test)

        function test_old_release_mentions_name_the_old_tag(tc)
            files = [tc.expand(tc.PublicDocs); tc.lessons(tc.PublicLangs); ...
                     tc.expand("src/**/*.m")];
            hits = strings(0, 1);
            for f = files'
                lines = splitlines(tc.readText(f));
                bad = find(contains(lines, "R2025b") & ~contains(lines, "v1.4.4") ...
                           & ~contains(lines, "dataUri"));
                hits = [hits; f + ":" + bad(:)]; %#ok<AGROW>
            end
            tc.verifyEmpty(hits, "R2025b presented without v1.4.4:" + newline + strjoin(hits, newline));
        end

        function test_citation_version_matches_changelog(tc)
            released = regexp(tc.readText("CHANGELOG.md"), "^## \[(\d+\.\d+\.\d+)\]", ...
                "tokens", "once", "lineanchors");
            cited = regexp(tc.readText("CITATION.cff"), "^version:\s*(\d+\.\d+\.\d+)", ...
                "tokens", "once", "lineanchors");
            tc.verifyEqual(string(cited), string(released), "CITATION.cff version");
        end

        function test_readme_counts_match_src(tc)
            found = dir(fullfile(tc.repoRoot(), "src", "+emk", "+*", "*.m"));
            [~, mods] = fileparts(string({found.folder}));
            names = extractAfter(mods, "+") + "." + erase(string({found.name}), ".m");
            nFunctions = sum(~ismember(names, tc.Internal));
            nModules = numel(unique(mods));
            kansu = string(char([38306 25968]));                    % "functions" in Japanese
            mojuru = string(char([12514 12472 12517 12540 12523])); % "module" in Japanese
            for rel = ["README.md", "docs/ja/README.ja.md"]
                txt = tc.readText(rel);
                tc.verifyCounts(txt, "(\d+)\s*(?:functions|" + kansu + ")", nFunctions, rel + " functions");
                % Module counts only on the lines that also count functions: the
                % tutorial table counts "modules" too, meaning lessons.
                lines = splitlines(txt);
                sized = lines(~cellfun(@isempty, regexp(cellstr(lines), ...
                    "\d+\s*(?:functions|" + kansu + ")", "once")));
                tc.verifyCounts(strjoin(sized, newline), "(\d+)\s*(?:modules|" + mojuru + ")", ...
                    nModules, rel + " modules");
            end
        end

        function test_clone_lines_point_at_public_repository(tc)
            for rel = ["README.md", "docs/ja/README.ja.md", "docs/quickstart.md", "docs/ja/quickstart.ja.md"]
                urls = regexp(tc.readText(rel), "git clone\s+(\S+)", "tokens");
                tc.verifyNotEmpty(urls, rel + " has no git clone line");
                for k = 1:numel(urls)
                    tc.verifyEqual(string(urls{k}{1}), tc.CloneUrl, rel + " clone URL");
                end
            end
        end

        function test_test_catalogs_list_the_test_classes(tc)
            found = dir(fullfile(tc.repoRoot(), "tests", "unit", "Test*.m"));
            classes = sort(erase(string({found.name})', ".m"));
            kurasu = string(char([12463 12521 12473]));             % "class" in Japanese
            for rel = ["docs/test_catalog.md", "docs/ja/test_catalog.ja.md"]
                txt = tc.readText(rel);
                rows = regexp(txt, "^\|\s*`(Test\w+)`", "tokens", "lineanchors");
                listed = sort(string(cellfun(@(c) c{1}, rows, UniformOutput=false))');
                missing = setdiff(classes, listed);
                stale = setdiff(listed, classes);
                tc.verifyEmpty(missing, rel + " lacks:" + newline + strjoin(missing, newline));
                tc.verifyEmpty(stale, rel + " lists classes without a file:" + newline + strjoin(stale, newline));
                tc.verifyCounts(txt, "(\d+)\s*(?:unit test classes|" + kurasu + ")", ...
                    numel(classes), rel + " class count");
            end
        end

        function test_lessons_carry_no_old_python(tc)
            old = ["rdkit-pypi", "Python 3.10 already active"];
            hits = strings(0, 1);
            for f = tc.lessons([tc.PublicLangs, "dev_sandbox"])'
                if contains(tc.readText(f), old)
                    hits(end+1, 1) = f; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(hits, "old Python in:" + newline + strjoin(hits, newline));
        end

        function test_public_lessons_match_dev_sandbox(tc)
            tc.assumeTrue(isfolder(fullfile(tc.repoRoot(), "examples", "dev_sandbox")), ...
                "examples/dev_sandbox is not published");
            expected = tc.lessonIds("dev_sandbox");
            for lang = tc.PublicLangs
                actual = tc.lessonIds(lang);
                missing = setdiff(expected, actual);
                extra = setdiff(actual, expected);
                tc.verifyEmpty(missing, lang + " lacks:" + newline + strjoin(missing, newline));
                tc.verifyEmpty(extra, lang + " still has:" + newline + strjoin(extra, newline));
            end
        end

        function test_english_lessons_are_ascii(tc)
            hits = strings(0, 1);
            for f = tc.lessons("english")'
                if any(char(tc.readText(f)) > 127)
                    hits(end+1, 1) = f; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(hits, "non-ASCII characters in:" + newline + strjoin(hits, newline));
        end

        function test_public_text_does_not_describe_license_plans(tc)
            % ADR-019 item 7: say which toolboxes are needed, not which plans include them.
            banned = ["online basic", "free tier", "free version", "basic tier", "base matlab", ...
                "campus", "student suite", "student license", ...
                string(char([28961 26009 26528])), string(char([28961 26009 29256])), ...
                string(char([12461 12515 12531 12497 12473])), string(char([23398 29983 12521 12452 12475 12531 12473]))];
            files = tc.expand(["README.md", "docs/*.md", "docs/ja/*.md", ...
                "examples/japanese/*/*.m", "examples/english/*/*.m"]);
            hits = strings(0, 1);
            for f = files'
                lines = splitlines(tc.readText(f));
                lines = lines(~startsWith(lines, "%   data:"));
                bad = lines(contains(lines, banned, IgnoreCase=true));
                hits = [hits; f + ": " + extractBefore(bad + repmat(" ", size(bad)) , min(strlength(bad) + 1, 80))]; %#ok<AGROW>
            end
            tc.verifyEmpty(hits, strjoin(hits, newline));
        end

        function test_manifest_publishes_files_read_by_src(tc)
            m = tc.manifest();
            used = strings(0, 1);
            for f = dir(fullfile(tc.repoRoot(), "src", "**", "*.m"))'
                txt = fileread(fullfile(f.folder, f.name));
                hit = regexp(txt, 'fullfile\(\w+,\s*"config",\s*"([\w.]+)"\)', "tokens");
                used = [used; string(cellfun(@(c) c{1}, hit, "UniformOutput", false))']; %#ok<AGROW>
            end
            used = setdiff(unique(used), "settings.json");   % user file, never published
            tc.verifyNotEmpty(used);
            paths = "config/" + used;
            tc.verifyEmpty(paths(tc.isPrivate(paths, m)), "config files read by src but kept private");
            tc.verifyTrue(all(isfile(fullfile(tc.repoRoot(), paths))), "config files read by src are missing");
        end

        function test_manifest_publishes_helpers_called_by_repro(tc)
            m = tc.manifest();
            missing = strings(0, 1);
            for rp = string(fieldnames(m.repro))'
                if ~m.repro.(rp), continue, end
                found = dir(fullfile(tc.repoRoot(), "repro", rp, "*.m"));
                names = string({found.name})';
                private = tc.isPrivate("repro/" + rp + "/" + names, m);
                code = "";
                for f = names(~private)'
                    code = code + newline + regexprep(string(fileread( ...
                        fullfile(tc.repoRoot(), "repro", rp, f))), "%[^\n]*", "");   % drop comments
                end
                for f = names(private)'
                    [~, name] = fileparts(f);
                    if ~isempty(regexp(code, "\<" + name + "\s*\(", "once"))
                        missing(end+1, 1) = rp + "/" + f; %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(missing, "called by published scripts but kept private");
        end

        function test_release_process_uses_publish_tool(tc)
            rel = "docs/dev/release_process.md";
            tc.assumeTrue(isfile(fullfile(tc.repoRoot(), rel)), "docs/dev is not published");
            txt = tc.readText(rel);
            tc.verifySubstring(txt, "tools/publish.py");
            tc.verifyFalse(contains(txt, "docs/en/"), rel + " refers to the retired docs/en/");
        end

        function test_repro_requires_no_old_matlab(tc)
            files = [tc.expand("repro/**/*.md"); tc.expand("repro/**/*.json")];
            onwards = string(char([20197 38477]));                  % "or later" in Japanese
            patterns = ["R(20\d\d[ab])\s*(?:or later|" + onwards + ")", ...
                        """matlab_minimum""\s*:\s*""R(20\d\d[ab])"""];
            hits = strings(0, 1);
            for f = files'
                lines = splitlines(tc.readText(f));
                for n = find(contains(lines, "R20"))'
                    for p = patterns
                        tok = regexp(lines(n), p, "tokens");
                        % "2025a" < "2025b" < "2026a" < "2026b" as strings.
                        if any(cellfun(@(c) string(c{1}) < "2026b", tok))
                            hits(end+1, 1) = f + ":" + n; %#ok<AGROW>
                        end
                    end
                end
            end
            hits = unique(hits, "stable");
            tc.verifyEmpty(hits, "MATLAB older than R2026b required in:" + newline + strjoin(hits, newline));
        end

        function test_no_links_to_unpublished_reproductions(tc)
            rel = "config/publish_manifest.json";
            tc.assumeTrue(isfile(fullfile(tc.repoRoot(), rel)), "the manifest is not published");
            repro = jsondecode(tc.readText(rel)).repro;
            names = string(fieldnames(repro));
            names = names(arrayfun(@(n) ~repro.(n), names));
            hits = strings(0, 1);
            for f = tc.expand([tc.PublicDocs, "docs/algorithms/*.md"])'
                lines = splitlines(tc.readText(f));
                for name = names'
                    bad = find(contains(lines, "](") & contains(lines, "repro/" + name));
                    hits = [hits; f + ":" + bad(:) + "  " + name]; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(hits, "links to unpublished reproductions:" + newline + strjoin(hits, newline));
        end

    end

    methods (Access = private)

        function m = manifest(tc)
            path = fullfile(tc.repoRoot(), "config", "publish_manifest.json");
            tc.assumeTrue(isfile(path), "the publish manifest is not published");
            m = jsondecode(fileread(path));
        end

        function tf = isPrivate(~, paths, m)
            % Same pattern rules as match() in tools/publish.py.
            patterns = string(m.private);
            expr = regexptranslate("escape", patterns);
            expr = replace(expr, "\*\*/", "(?:.*/)?");
            expr = replace(expr, "\*\*", ".*");
            expr = replace(expr, "\*", "[^/]*");
            tf = false(size(paths));
            for e = expr(:)'
                tf = tf | ~cellfun(@isempty, regexp(cellstr(paths), "^" + e + "$", "once"));
            end
        end

        function root = repoRoot(~)
            root = string(fileparts(fileparts(fileparts(mfilename("fullpath")))));
        end

        function txt = readText(tc, rel)
            txt = string(fileread(fullfile(tc.repoRoot(), rel), Encoding="UTF-8"));
            txt = erase(txt, string(char(65279)));
        end

        function files = expand(tc, patterns)
            % Repository-relative paths ("/" separated) of the files matching the patterns.
            root = tc.repoRoot();
            files = strings(0, 1);
            for p = patterns
                found = dir(fullfile(root, p));
                for k = 1:numel(found)
                    full = string(fullfile(found(k).folder, found(k).name));
                    files(end+1, 1) = replace(extractAfter(full, strlength(root) + 1), "\", "/"); %#ok<AGROW>
                end
            end
        end

        function files = lessons(tc, langs)
            % All .m files of the lessons, without scratch files ("_" prefix).
            files = tc.expand("examples/" + langs + "/**/*.m");
            files = files(~contains(files, "/_"));
        end

        function ids = lessonIds(tc, lang)
            % "layer/name" of the lessons directly under a layer folder; the "_en" twins
            % of dev_sandbox are the same lesson.
            tok = regexp(tc.lessons(lang), "^examples/\w+/(\w+/\w+?)(?:_en)?\.m$", "tokens", "once");
            tok = tok(~cellfun(@isempty, tok));
            ids = unique(string(cellfun(@(c) c{1}, tok, UniformOutput=false)));
        end

        function verifyCounts(tc, txt, pattern, expected, label)
            tok = regexp(txt, pattern, "tokens");
            tc.verifyNotEmpty(tok, label + ": no count found");
            actual = cellfun(@(c) str2double(c{1}), tok);
            tc.verifyEqual(unique(actual(:)), expected, label);
        end

    end
end
