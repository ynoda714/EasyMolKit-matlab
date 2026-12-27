classdef TestDocConsistency < matlab.unittest.TestCase
% TestDocConsistency  Keeps the function catalog / reference in step with src/+emk.
%
% Born from audit round 1 (docs/dev/audit/round1.md #2, #3): the catalog listed two
% functions that did not exist and omitted three that did.  RDKit is not required.
%
% Coverage:
%   TC1 : every public function in src/+emk is in the catalog (en, ja)
%   TC2 : every catalog row of an emk.* module has an implementation (en, ja)
%   TC3 : every reference section has an implementation (en, ja)
%   TC4 : the "(N functions)" counts in the catalog headings match the files
%   TC5 : maintained files do not use the old tutorial folders examples/<layer>/
%   TC6 : ADR-004 functions (toStruct / fromStruct) are not documented as available
%   TC7 : every "emk.<module>.<name>" written in docs, src or repro exists in src/+emk
%
% Internal functions are not public API.  They are listed in the catalog only in the
% "Internal functions" table and are allowed to be missing from the reference.
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestDocConsistency);

    properties (Constant)
        % module.function => reason.  Keep this list short; every entry needs a reason.
        Internal = dictionary( ...
            ["util.rdkitModule", "setup.expandUseCases"], ...
            ["cache helper called by every RDKit-backed function", ...
             "called automatically by install / installOnline"])
        Catalogs = ["docs/function_catalog.md", "docs/ja/function_catalog.ja.md"]
        References = ["docs/function_reference.md", "docs/ja/function_reference.ja.md"]
        % Folders of maintained files that must not point at the retired examples/<layer>/ paths.
        OldPathPattern = "examples/(foundation|analytics|research|stories)/"
        OldPathFolders = ["docs", "examples/dev_sandbox", "tests", "scripts"]
        OldPathFiles = ["README.md", "AGENTS.md", "main_emk.m"]
        OldPathSkip = ["docs/dev", "docs/cookbook.md"]
        % Places scanned for names of emk functions.  CHANGELOG.md and docs/dev
        % describe history and are not scanned.
        NameFolders = ["docs", "src", "repro", ".github"]
        NameFiles = ["README.md", "AGENTS.md", "CONTRIBUTING.md", "THIRD_PARTY_NOTICES.md", ...
                     "main_emk.m", "main_setup_extra.m"]
        NameSkip = "docs/dev/"
    end

    methods (Test)

        function test_public_functions_are_in_catalog(tc)
            pub = tc.publicFunctions();
            for cat = tc.Catalogs
                txt = tc.readDoc(cat);
                missing = strings(0, 1);
                for k = 1:numel(pub)
                    name = extractAfter(pub(k), ".");
                    if ~contains(txt, "`" + name + "(")
                        missing(end+1, 1) = pub(k); %#ok<AGROW>
                    end
                end
                tc.verifyEmpty(missing, cat + " lacks public functions:" + newline + strjoin(missing, newline));
            end
        end

        function test_catalog_rows_have_implementation(tc)
            known = tc.allFunctions();
            for cat = tc.Catalogs
                rows = tc.catalogRows(tc.readDoc(cat));
                bad = strings(0, 1);
                for k = 1:size(rows, 1)
                    if ~ismember(rows(k, 1) + "." + rows(k, 2), known)
                        bad(end+1, 1) = rows(k, 1) + "." + rows(k, 2); %#ok<AGROW>
                    end
                end
                tc.verifyEmpty(bad, cat + " lists functions without a file:" + newline + strjoin(bad, newline));
            end
        end

        function test_reference_sections_have_implementation(tc)
            known = tc.allFunctions();
            for ref = tc.References
                documented = tc.referenceNames(tc.readDoc(ref));
                bad = documented(~ismember(documented, known));
                tc.verifyEmpty(bad, ref + " documents functions without a file:" + newline + strjoin(bad, newline));
            end
        end

        function test_public_functions_are_in_reference(tc)
            pub = tc.publicFunctions();
            for ref = tc.References
                documented = tc.referenceNames(tc.readDoc(ref));
                missing = pub(~ismember(pub, documented));
                tc.verifyEmpty(missing, ref + " lacks public functions:" + newline + strjoin(missing, newline));
            end
        end

        function test_heading_counts_match_files(tc)
            root = tc.repoRoot();
            for cat = tc.Catalogs
                txt = tc.readDoc(cat);
                tok = regexp(txt, "^##\s+emk\.(\w+)\s*[\(" + char(65288) + "]\s*(\d+)", "tokens", "lineanchors");
                tc.verifyNotEmpty(tok, cat + " has no module headings");
                for k = 1:numel(tok)
                    mod = string(tok{k}{1});
                    n = str2double(tok{k}{2});
                    files = dir(fullfile(root, "src", "+emk", "+" + mod, "*.m"));
                    names = mod + "." + string(erase({files.name}, ".m"));
                    nPublic = sum(~isKey(tc.Internal, names));
                    tc.verifyEqual(n, nPublic, cat + ": heading count of emk." + mod);
                end
            end
        end

        function test_no_old_tutorial_paths(tc)
            root = tc.repoRoot();
            files = tc.OldPathFiles(:);
            for folder = tc.OldPathFolders
                for ext = ["*.m", "*.md"]
                    found = dir(fullfile(root, folder, "**", ext));
                    files = [files; string(fullfile({found.folder}, {found.name}))']; %#ok<AGROW>
                end
            end
            self = string(mfilename("fullpath")) + ".m";
            hits = strings(0, 1);
            for f = files'
                path = f;
                if ~isfile(path)
                    path = fullfile(root, f);
                end
                rel = strrep(erase(path, root + filesep), "\", "/");
                if ~isfile(path) || path == self || startsWith(rel, tc.OldPathSkip)
                    continue
                end
                if ~isempty(regexp(fileread(path), tc.OldPathPattern, "once"))
                    hits(end+1, 1) = rel; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(hits, "old tutorial paths in:" + newline + strjoin(hits, newline));
        end

        function test_named_emk_functions_exist(tc)
            root = tc.repoRoot();
            known = tc.emkFunctions();
            files = fullfile(root, tc.NameFiles(:));
            for folder = tc.NameFolders
                for ext = ["*.m", "*.md", "*.py"]
                    found = dir(fullfile(root, folder, "**", ext));
                    files = [files; reshape(string(fullfile({found.folder}, {found.name})), [], 1)]; %#ok<AGROW>
                end
            end
            hits = strings(0, 1);
            for f = files'
                rel = replace(extractAfter(f, strlength(root) + 1), "\", "/");
                if ~isfile(f) || startsWith(rel, tc.NameSkip)
                    continue
                end
                lines = splitlines(string(fileread(f, Encoding="UTF-8")));
                for n = find(contains(lines, "emk."))'
                    tok = regexp(lines(n), "(?<![\w.])emk\.(\w+)\.(\w+)", "tokens");
                    for k = 1:numel(tok)
                        name = string(tok{k}{1}) + "." + string(tok{k}{2});
                        if ~ismember(name, known)
                            hits(end+1, 1) = rel + ":" + n + "  emk." + name; %#ok<AGROW>
                        end
                    end
                end
            end
            tc.verifyEmpty(hits, "names without a file in src/+emk:" + newline + strjoin(hits, newline));
        end

        function test_unimplemented_persistence_not_documented(tc)
            % ADR-004 is on hold: toStruct / fromStruct do not exist.
            names = ["to" + "Struct", "from" + "Struct"];
            for doc = [tc.Catalogs, tc.References, "docs/algorithm_guide.md"]
                txt = tc.readDoc(doc);
                for nm = names
                    tc.verifyFalse(contains(txt, "`" + nm + "("), doc + " documents " + nm);
                    tc.verifyFalse(contains(txt, "emk.mol." + nm), doc + " documents " + nm);
                end
            end
        end

    end

    methods (Access = private)

        function root = repoRoot(~)
            root = string(fileparts(fileparts(fileparts(mfilename("fullpath")))));
        end

        function txt = readDoc(tc, rel)
            txt = string(fileread(fullfile(tc.repoRoot(), rel)));
        end

        function names = emkFunctions(tc)
            % "module.function" for every file in src/+emk/+module.
            root = tc.repoRoot();
            names = strings(0, 1);
            mods = dir(fullfile(root, "src", "+emk", "+*"));
            for m = mods'
                files = dir(fullfile(m.folder, m.name, "*.m"));
                names = [names; extractAfter(string(m.name), "+") + "." + string(erase({files.name}, ".m"))']; %#ok<AGROW>
            end
        end

        function names = allFunctions(tc)
            % emk functions plus the helpers of src/util and src/config.
            root = tc.repoRoot();
            names = tc.emkFunctions();
            for d = ["util", "config"]
                files = dir(fullfile(root, "src", d, "*.m"));
                names = [names; d + "." + string(erase({files.name}, ".m"))']; %#ok<AGROW>
            end
        end

        function names = publicFunctions(tc)
            all = tc.emkFunctions();
            names = all(~isKey(tc.Internal, all));
        end

        function names = referenceNames(~, txt)
            % "module.function" of every "### `[lhs = ]emk.module.function(" heading.
            tok = regexp(txt, "^###\s+`(?:[^`=]*=\s*)?emk\.(\w+)\.(\w+)\(", "tokens", "lineanchors");
            names = strings(numel(tok), 1);
            for k = 1:numel(tok)
                names(k) = string(tok{k}{1}) + "." + string(tok{k}{2});
            end
        end

        function rows = catalogRows(~, txt)
            % [module, function] for table rows under "## emk.<module>" headings.
            lines = splitlines(txt);
            rows = strings(0, 2);
            mod = "";
            for ln = lines'
                t = regexp(ln, "^##\s+(emk\.(\w+)|.*)", "tokens", "once");
                if ~isempty(t)
                    mod = "";
                    h = regexp(ln, "^##\s+emk\.(\w+)", "tokens", "once");
                    if ~isempty(h)
                        mod = string(h{1});
                    end
                    continue
                end
                r = regexp(ln, "^\|\s*`(\w+)\(", "tokens", "once");
                if mod ~= "" && ~isempty(r)
                    rows(end+1, :) = [mod, string(r{1})]; %#ok<AGROW>
                end
            end
        end

    end
end
