classdef TestCookbook < matlab.unittest.TestCase
% TestCookbook  Executes the MATLAB code blocks of docs/cookbook.md (ADR-017).
%
% The cookbook documents how to call RDKit from MATLAB without the thin emk
% wrappers that ADR-017 removes.  Every ```matlab block in the document is
% tagged with "% recipe: <id>", is evaluated here, and its result variables
% are checked.  A recipe that stops working breaks this test.
%
% This is the one place in tests/ that runs raw py.rdkit.* calls on purpose:
% the calls come from the document, so the document is what is under test.
%
% Coverage:
%   TC1 : cookbook.md exists
%   TC2 : every block is tagged, unique, ASCII-only
%   TC3 : the set of recipe ids matches the checks in this file
%   TC4+: one test per recipe (RDKit required)
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestCookbook);

    properties (Constant)
        ExpectedIds = ["mol_from_smiles", "mol_to_smiles", "morgan", ...
            "maccs", "similarity", "descriptors", "scaffold", "brics", ...
            "fragments", "bcut", "sascore", "importlib_fallback"]
    end

    properties (Dependent)
        DocPath   % absolute path; independent of the current folder
    end

    methods
        function p = get.DocPath(~)
            here = fileparts(mfilename("fullpath"));
            p = fullfile(here, "..", "..", "docs", "cookbook.md");
        end
    end

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    methods (Test)

        function test_doc_exists(tc)
            tc.verifyTrue(isfile(tc.DocPath), "docs/cookbook.md must exist");
        end

        function test_blocks_tagged_unique_ascii(tc)
            tc.assumeTrue(isfile(tc.DocPath), "Skipped: cookbook.md missing");
            [ids, codes] = tc.readBlocks();
            tc.verifyNotEmpty(ids, "cookbook.md must contain matlab blocks");
            tc.verifyEqual(numel(unique(ids)), numel(ids), ...
                "recipe ids must be unique");
            for k = 1:numel(codes)
                tc.verifyTrue(all(double(char(codes(k))) < 128), ...
                    "block " + ids(k) + " must be ASCII-only (copy-paste into examples)");
            end
        end

        function test_ids_match_expected(tc)
            tc.assumeTrue(isfile(tc.DocPath), "Skipped: cookbook.md missing");
            ids = tc.readBlocks();
            tc.verifyEqual(sort(ids), sort(tc.ExpectedIds), ...
                "recipe ids in cookbook.md must match ExpectedIds");
        end

        % ------------------------------------------------------------------
        % Recipes (RDKit required)
        % ------------------------------------------------------------------

        function test_mol_from_smiles(tc)
            ws = tc.runRecipe("mol_from_smiles");
            tc.verifyTrue(contains(class(ws.mol), "Mol"));
            tc.verifyTrue(ws.isNone, "invalid SMILES returns py.NoneType, not an error");
            tc.verifyEqual(ws.nEmpty, 0, "empty string gives a valid 0-atom Mol");
            tc.verifyClass(ws.nAtoms, "double");
            tc.verifyEqual(ws.nAtoms, 3);
        end

        function test_mol_to_smiles(tc)
            ws = tc.runRecipe("mol_to_smiles");
            tc.verifyClass(ws.smiles, "string");
            tc.verifyEqual(ws.smiles, "CCOc1ccccc1");
            tc.verifyClass(ws.randomSmiles, "string");
            tc.verifyTrue(emk.mol.isValid(ws.randomSmiles), ...
                "a random SMILES must parse back to a molecule");
        end

        function test_morgan(tc)
            ws = tc.runRecipe("morgan");
            tc.verifyTrue(ws.failedWithDouble, "double radius/fpSize must raise");
            tc.verifyClass(ws.nOn, "double");
            tc.verifyGreaterThan(ws.nOn, 0);
            tc.verifyEqual(ws.nBits, 2048);
            fpEmk = emk.fingerprint.morgan(ws.mol);
            tc.verifyEqual(ws.nOn, double(fpEmk.GetNumOnBits()), ...
                "recipe must agree with emk.fingerprint.morgan");
        end

        function test_maccs(tc)
            ws = tc.runRecipe("maccs");
            tc.verifyEqual(ws.nBits, 167, "RDKit MACCS keys have 167 bits (bit 0 unused)");
            tc.verifyGreaterThan(ws.nOn, 0);
        end

        function test_similarity(tc)
            ws = tc.runRecipe("similarity");
            tc.verifyClass(ws.tanimoto, "double");
            tc.verifyEqual(ws.tanimotoSelf, 1, "AbsTol", 1e-12);
            tc.verifyGreaterThan(ws.tanimoto, 0);
            tc.verifyLessThan(ws.tanimoto, 1);
            tc.verifyGreaterThanOrEqual(ws.dice, ws.tanimoto, ...
                "Dice >= Tanimoto for any pair");
        end

        function test_descriptors(tc)
            ws = tc.runRecipe("descriptors");
            tc.verifyClass(ws.mw, "double");
            tc.verifyEqual(ws.mw, 46.069, "AbsTol", 0.01);
            tc.verifyClass(ws.qed, "double");
            tc.verifyGreaterThan(ws.qed, 0);
            tc.verifyLessThan(ws.qed, 1);
        end

        function test_scaffold(tc)
            ws = tc.runRecipe("scaffold");
            tc.verifyEqual(ws.scafSmiles, "c1ccccc1");
            tc.verifyEqual(ws.genericSmiles, "C1CCCCC1");
            tc.verifyEqual(ws.genericAtoms, 6);
        end

        function test_brics(tc)
            ws = tc.runRecipe("brics");
            tc.verifyTrue(ws.stringOfSetFailed, "string(py.set) must not convert");
            tc.verifyClass(ws.frags, "string");
            tc.verifyGreaterThanOrEqual(numel(ws.frags), 2);
        end

        function test_fragments(tc)
            ws = tc.runRecipe("fragments");
            tc.verifyClass(ws.nCarbonyl, "double");
            tc.verifyEqual(ws.nCarbonyl, 1);
            tc.verifyEqual(ws.nRings, 1);
        end

        function test_bcut(tc)
            ws = tc.runRecipe("bcut");
            tc.verifyClass(ws.bcut, "double");
            tc.verifySize(ws.bcut, [1 8]);
        end

        function test_sascore(tc)
            ws = tc.runRecipe("sascore");
            tc.verifyClass(ws.sa, "double");
            tc.verifyGreaterThanOrEqual(ws.sa, 1);
            tc.verifyLessThanOrEqual(ws.sa, 10);
        end

        function test_importlib_fallback(tc)
            ws = tc.runRecipe("importlib_fallback");
            tc.verifyTrue(contains(class(ws.mol), "Mol"));
        end

    end

    % ======================================================================
    methods (Access = private)

        function [ids, codes] = readBlocks(tc)
            txt = fileread(tc.DocPath, Encoding="UTF-8");
            tok = regexp(txt, '```matlab\r?\n(.*?)```', 'tokens');
            ids = strings(1, numel(tok));
            codes = strings(1, numel(tok));
            for k = 1:numel(tok)
                body = string(tok{k}{1});
                m = regexp(body, '^\s*%\s*recipe:\s*([A-Za-z0-9_]+)', 'tokens', 'once');
                if ~isempty(m)
                    ids(k) = string(m{1});
                else
                    ids(k) = "<untagged-" + k + ">";
                end
                codes(k) = body;
            end
        end

        function ws = runRecipe(tc, id)
            tc.assumeTrue(isfile(tc.DocPath), "Skipped: cookbook.md missing");
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            [ids, codes] = tc.readBlocks();
            idx = find(ids == id, 1);
            tc.assertNotEmpty(idx, "recipe " + id + " not found in cookbook.md");
            ws = TestCookbook.evalBlock(codes(idx));
        end

        function tf = rdkitAvailable(~)
            tf = false;
            try
                pe = pyenv();
                if strcmp(string(pe.Status), "NotLoaded")
                    emk.setup.initPython();
                end
                py.importlib.import_module("rdkit.Chem");
                tf = true;
            catch
                tf = false;
            end
        end

    end

    methods (Static, Access = private)

        function ws = evalBlock(cookbookCode__)
        % Evaluate a recipe in an isolated workspace and return its variables.
            eval(cookbookCode__); %#ok<EVLCS>
            names__ = who;
            ws = struct();
            for i__ = 1:numel(names__)
                n__ = names__{i__};
                if endsWith(n__, "__")
                    continue
                end
                ws.(n__) = eval(n__);
            end
        end

    end
end
