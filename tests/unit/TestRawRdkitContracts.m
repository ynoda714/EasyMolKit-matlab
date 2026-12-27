classdef TestRawRdkitContracts < matlab.unittest.TestCase
% TestRawRdkitContracts  Behaviour of the raw RDKit calls that replace removed wrappers (ADR-017).
%
% The wrappers for Tanimoto and Dice similarity, MACCS keys, MolToSmiles and the
% Murcko scaffold were thin forwards to RDKit and were removed.  Lessons and users now call RDKit directly
% (docs/cookbook.md).  This file keeps the contracts those wrappers used to guard:
% what the raw call returns, and what it does on bad input.
%
% These tests call py.rdkit.* on purpose (AGENTS.md, Testing: raw calls are allowed
% where the raw call is the thing under test or an independent oracle).
% Similarity values are cross-checked with bit arithmetic done in MATLAB on
% emk.fingerprint.toArray, which does not use RDKit's similarity code.
%
% Coverage:
%   TC1 : Tanimoto  -- self = 1, symmetric, range, equals |A&B| / |A|B|
%   TC2 : Dice      -- self = 1, equals 2|A&B| / (|A|+|B|), Dice >= Tanimoto
%   TC3 : MACCS     -- length 167, bit 0 off, toArray shape and type
%   TC4 : length mismatch (Morgan 2048 vs MACCS 167) raises an error
%   TC5 : MolToSmiles -- canonical form, round trip, string conversion
%   TC6 : Murcko scaffold -- acyclic is empty, aspirin is benzene, substructure,
%         linker, fused rings, heteroatoms, idempotence
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestRawRdkitContracts);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    methods (Test)

        function test_tanimoto_self_is_one_symmetric_in_range(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            [fpA, fpB] = tc.morganPair("CCO", "CC(=O)Oc1ccccc1C(=O)O");
            tAA = double(py.rdkit.DataStructs.TanimotoSimilarity(fpA, fpA));
            tAB = double(py.rdkit.DataStructs.TanimotoSimilarity(fpA, fpB));
            tBA = double(py.rdkit.DataStructs.TanimotoSimilarity(fpB, fpA));
            tc.verifyClass(tAB, "double");
            tc.verifyEqual(tAA, 1, AbsTol=1e-12);
            tc.verifyEqual(tAB, tBA, AbsTol=1e-12);
            tc.verifyGreaterThanOrEqual(tAB, 0);
            tc.verifyLessThan(tAB, 1);
        end

        function test_tanimoto_equals_bit_arithmetic(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            [fpA, fpB] = tc.morganPair("c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O");
            a = emk.fingerprint.toArray(fpA);
            b = emk.fingerprint.toArray(fpB);
            expected = sum(a & b) / sum(a | b);
            actual = double(py.rdkit.DataStructs.TanimotoSimilarity(fpA, fpB));
            tc.verifyEqual(actual, expected, AbsTol=1e-12);
        end

        function test_dice_equals_bit_arithmetic_and_bounds_tanimoto(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            [fpA, fpB] = tc.morganPair("c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O");
            a = emk.fingerprint.toArray(fpA);
            b = emk.fingerprint.toArray(fpB);
            expected = 2 * sum(a & b) / (sum(a) + sum(b));
            dice = double(py.rdkit.DataStructs.DiceSimilarity(fpA, fpB));
            tani = double(py.rdkit.DataStructs.TanimotoSimilarity(fpA, fpB));
            dAA = double(py.rdkit.DataStructs.DiceSimilarity(fpA, fpA));
            tc.verifyEqual(dice, expected, AbsTol=1e-12);
            tc.verifyEqual(dAA, 1, AbsTol=1e-12);
            tc.verifyGreaterThanOrEqual(dice, tani);
        end

        function test_maccs_length_bit0_and_toArray(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            fp = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol);
            bits = emk.fingerprint.toArray(fp);
            tc.verifyEqual(double(fp.GetNumBits()), 167);
            tc.verifyClass(bits, "logical");
            tc.verifyEqual(size(bits), [1 167]);
            tc.verifyFalse(bits(1), "MACCS bit 0 is never set");
            tc.verifyGreaterThan(sum(bits), 0);
        end

        function test_similarity_of_different_lengths_raises_error(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol = emk.mol.fromSmiles("CCO");
            morgan = emk.fingerprint.morgan(mol);
            maccs = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol);
            raised = false;
            try
                py.rdkit.DataStructs.TanimotoSimilarity(morgan, maccs);
            catch
                raised = true;
            end
            tc.verifyTrue(raised, "Morgan (2048) vs MACCS (167) must not be compared");
        end

        function test_molToSmiles_is_canonical_and_round_trips(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smiA = string(py.rdkit.Chem.MolToSmiles(emk.mol.fromSmiles("OCC")));
            smiB = string(py.rdkit.Chem.MolToSmiles(emk.mol.fromSmiles("CCO")));
            tc.verifyClass(smiA, "string");
            tc.verifyEqual(smiA, smiB, "different spellings give one canonical SMILES");
            asp = emk.mol.fromSmiles("C(=O)(O)c1ccccc1OC(C)=O");
            canon = string(py.rdkit.Chem.MolToSmiles(asp));
            again = string(py.rdkit.Chem.MolToSmiles(emk.mol.fromSmiles(canon)));
            tc.verifyEqual(again, canon, "canonical SMILES is a fixed point");
            tc.verifyEqual(double(emk.mol.fromSmiles(canon).GetNumAtoms()), double(asp.GetNumAtoms()));
        end

        function test_murcko_scaffold_contracts(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            murcko = @(smi) py.rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol(emk.mol.fromSmiles(smi));
            tc.verifyEqual(double(murcko("CCO").GetNumAtoms()), 0, "an acyclic molecule has an empty scaffold");
            aspirin = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            scaf = py.rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol(aspirin);
            tc.verifyEqual(string(py.rdkit.Chem.MolToSmiles(scaf)), "c1ccccc1");
            tc.verifyTrue(logical(aspirin.HasSubstructMatch(scaf)), "the scaffold is a substructure");
            generic = py.rdkit.Chem.Scaffolds.MurckoScaffold.MakeScaffoldGeneric(scaf);
            tc.verifyEqual(string(py.rdkit.Chem.MolToSmiles(generic)), "C1CCCCC1");
        end

        function test_murcko_scaffold_keeps_linker_fused_rings_and_heteroatoms(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            scafSmi = @(smi) string(py.rdkit.Chem.MolToSmiles( ...
                py.rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol(emk.mol.fromSmiles(smi))));
            % linker atoms between two rings stay; the methyl side chain goes (Bemis and Murcko 1996)
            linker = py.rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol( ...
                emk.mol.fromSmiles("Cc1ccc(CCc2ccccc2)cc1"));
            tc.verifyEqual(double(linker.GetNumAtoms()), 14);
            tc.verifyEqual(scafSmi("Cc1ccc(CCc2ccccc2)cc1"), "c1ccc(CCc2ccccc2)cc1");
            % fused rings are kept whole
            naph = py.rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol(emk.mol.fromSmiles("Cc1cccc2ccccc12"));
            tc.verifyEqual(double(naph.GetNumAtoms()), 10);
            tc.verifyEqual(double(naph.GetRingInfo().NumRings()), 2);
            % ring heteroatoms are kept
            tc.verifyTrue(contains(scafSmi("Cc1ccncc1"), "n"), "the ring nitrogen stays in the scaffold");
            % the scaffold of a scaffold is itself
            asp = scafSmi("CC(=O)Oc1ccccc1C(=O)O");
            tc.verifyEqual(scafSmi(asp), asp);
        end

    end

    % ======================================================================
    methods (Access = private)

        function [fpA, fpB] = morganPair(~, smilesA, smilesB)
            fpA = emk.fingerprint.morgan(emk.mol.fromSmiles(smilesA));
            fpB = emk.fingerprint.morgan(emk.mol.fromSmiles(smilesB));
        end

    end

    % ======================================================================
    methods (Static, Access = private)

        function tf = rdkitAvailable()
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
end
