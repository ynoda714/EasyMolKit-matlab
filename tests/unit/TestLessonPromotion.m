classdef TestLessonPromotion < matlab.unittest.TestCase
% TestLessonPromotion  Keeps the public lessons tied to their source (release plan P2).
%
% The Japanese lessons are converted from examples/dev_sandbox and the English lessons
% are made from the Japanese ones (ADR-016).  These tests compare the parsed code, so
% comments and line layout may differ.  Lessons are read, not executed; RDKit is not
% required.  Lessons missing on either side are reported by TestReleaseDrift.
%
% Coverage:
%   TC1 : public lessons are plain-text live code (title line and appendix)
%   TC2 : a Japanese lesson has the same code as its dev_sandbox source
%   TC3 : an English lesson has the same code as the Japanese one, string contents aside
%   TC4 : the setup of a lesson works from the lesson's own folder with src off the path
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestLessonPromotion);

    methods (Test)

        function test_public_lessons_are_live_code(tc)
            bad = strings(0, 1);
            for lang = ["japanese", "english"]
                for id = tc.commonIds(lang, "dev_sandbox")'
                    txt = tc.readLesson(lang, id);
                    if ~startsWith(txt, "%[text] # ") || ~contains(txt, "%[appendix]")
                        bad(end+1, 1) = lang + "/" + id; %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, "not plain-text live code:" + newline + strjoin(bad, newline));
        end

        function test_japanese_code_matches_dev_sandbox(tc)
            tc.assumeTrue(isfolder(fullfile(tc.repoRoot(), "examples", "dev_sandbox")), ...
                "examples/dev_sandbox is not published");
            ids = tc.commonIds("japanese", "dev_sandbox");
            tc.assumeNotEmpty(ids, "no lesson has been promoted yet");
            for id = ids'
                tc.verifyEqual(tc.code("japanese", id), tc.code("dev_sandbox", id), ...
                    "japanese/" + id);
            end
        end

        function test_english_code_matches_japanese(tc)
            ids = tc.commonIds("english", "japanese");
            tc.assumeNotEmpty(ids, "no lesson is shared");
            for id = ids'
                tc.verifyEqual(tc.blankStrings(tc.code("english", id)), ...
                    tc.blankStrings(tc.code("japanese", id)), "english/" + id);
            end
        end


        function test_setup_runs_from_the_lesson_folder(tc)
            root = tc.repoRoot();
            lessons = strings(0, 1);
            if isfolder(fullfile(root, "examples", "dev_sandbox"))
                found = dir(fullfile(root, "examples", "dev_sandbox", "*", "*.m"));
                lessons = string(fullfile({found.folder}, {found.name}))';
            end
            promoted = tc.commonIds("japanese", "dev_sandbox");
            lessons = [lessons; fullfile(root, "examples", "japanese", promoted + ".m")];
            tc.assumeNotEmpty(lessons, "no lesson to check");

            oldPath = path;
            oldFolder = pwd;
            tc.addTeardown(@() path(oldPath));
            tc.addTeardown(@() cd(oldFolder));
            bad = strings(0, 1);
            for f = lessons'
                src = string(fileread(f, Encoding="UTF-8"));
                last = "addpath(genpath(""src""));";
                prefix = erase(extractBefore(src, last), string(char(65279))) + last;
                path(oldPath);
                onPath = split(string(oldPath), pathsep);
                rmpath(strjoin(onPath(startsWith(onPath, fullfile(root, "src"))), pathsep));
                cd(fileparts(f));
                try
                    TestLessonPromotion.runPrefix(prefix);
                    if ~strcmpi(pwd, root) || isempty(which("logSection"))
                        bad(end+1, 1) = f + " (did not reach the root)"; %#ok<AGROW>
                    end
                catch e
                    bad(end+1, 1) = f + " (" + e.message + ")"; %#ok<AGROW>
                end
            end
            path(oldPath);
            cd(oldFolder);
            tc.verifyEmpty(bad, "setup fails:" + newline + strjoin(bad, newline));
        end

    end

    methods (Static, Access = private)

        function runPrefix(code__)
            eval(code__);
        end

    end

    methods (Access = private)

        function root = repoRoot(~)
            root = string(fileparts(fileparts(fileparts(mfilename("fullpath")))));
        end

        function ids = lessonIds(tc, lang)
            found = dir(fullfile(tc.repoRoot(), "examples", lang, "*", "*.m"));
            [~, layers] = fileparts(string({found.folder}));
            ids = layers(:) + "/" + erase(string({found.name})', ".m");
            ids = ids(~startsWith(string({found.name})', "_") & ~endsWith(ids, "_en"));
        end

        function ids = commonIds(tc, a, b)
            ids = intersect(tc.lessonIds(a), tc.lessonIds(b));
            ids = ids(:);
        end

        function txt = readLesson(tc, lang, id)
            path = fullfile(tc.repoRoot(), "examples", lang, id + ".m");
            txt = erase(string(fileread(path, Encoding="UTF-8")), string(char(65279)));
        end

        function c = code(tc, lang, id)
            % Source regenerated from the parse tree: comments and layout are dropped.
            tree = mtree(char(tc.readLesson(lang, id)));
            tc.assertEqual(tree.mtfind("Kind", "ERR").count, 0, "syntax error: " + lang + "/" + id);
            c = string(tree.tree2str);
        end

        function c = blankStrings(~, c)
            c = regexprep(c, '"([^"\n]|"")*"', '""');
            c = regexprep(c, '(?<![\w\)\]\}''\.])''([^''\n]|'''')*''', '''''');
        end

    end
end
