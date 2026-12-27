classdef TestSimilarity < matlab.unittest.TestCase
% TestSimilarity  Unit tests for emk.similarity.rankBy and emk.similarity.matrix.
%
% Run with:
%   addpath(genpath("src"));
%   suite = testsuite("tests/unit");
%   runner = matlab.unittest.TestRunner.withNoPlugins;
%   results = runner.run(suite);
%
% ======================================================================
% The pairwise wrappers for Tanimoto and Dice were removed (ADR-017).  Their RDKit
% contracts (self similarity 1, symmetry, equality with bit arithmetic, Dice >= Tanimoto,
% length mismatch) are kept in TestRawRdkitContracts.  The bulk functions below use
% the raw RDKit similarity calls as an independent oracle (AGENTS.md, Testing).
%
% Tests requiring RDKit use assumeTrue(tc.rdkitAvailable()) to skip
% gracefully when Python/RDKit is not configured.

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    % rankBy tests
    %
    % Coverage:
    %   RB1:  Non-Python queryFp => invalidQueryFp (no RDKit)
    %   RB2:  Non-cell dbFps => invalidDbFps (no RDKit, queryFp validated first)
    %         NOTE: queryFp must be Python for dbFps check to fire.
    %   RB3:  Empty cell dbFps => invalidDbFps (no RDKit)
    %   RB4:  Cell with non-Python element => invalidDbFps (no RDKit)
    %   RB5:  N = 0 => invalidN (no RDKit)
    %   RB6:  N = -1 => invalidN (no RDKit)
    %   RB7:  N = 1.5 (non-integer) => invalidN (no RDKit)
    %   RB8:  Invalid Metric => invalidMetric (no RDKit, checked first in arguments)
    %   RB9:  Returns struct with Indices, Scores, Metric fields (requires RDKit)
    %   RB10: Indices are double, Scores are double (requires RDKit)
    %   RB11: Scores are sorted descending (requires RDKit)
    %   RB12: Self-similarity: queryFp in dbFps => score=1.0 at top (requires RDKit)
    %   RB13: N=1 returns single result (requires RDKit)
    %   RB14: N > M returns all M results (requires RDKit)
    %   RB15: Default N (omitted) returns all M results (requires RDKit)
    %   RB16: Metric="dice" works and returns results in [0, 1] (requires RDKit)
    %   RB17: Bit-length mismatch => rdkitError (requires RDKit)
    %   RB18: result.Metric field matches requested Metric (requires RDKit)
    %   RB19: Cross-validation (tanimoto): top score matches tanimoto(queryFp, dbFps{idx}) (requires RDKit)
    %   RB20: N=matrix (non-scalar) => invalidN (requires RDKit to reach N check)
    %   RB21: Explicit N=Inf accepted, returns all M results (requires RDKit)
    %   RB22: MACCS fingerprints accepted (requires RDKit)
    %   RB23: All Scores[k] == tanimoto(query, db{Indices[k]}) for every k (requires RDKit)
    %   RB24: Cross-validation (dice): top score matches dice(queryFp, dbFps{idx}) (requires RDKit)
    % ======================================================================
    methods (Test)

        % ------------------------------------------------------------------
        % RB1: queryFp validation -- no RDKit required
        % ------------------------------------------------------------------

        function test_rankBy_numericQueryFp_throwsInvalidQueryFp(tc)
        % Non-Python queryFp must throw invalidQueryFp before any RDKit call.
            tc.verifyError(@() emk.similarity.rankBy(42, {42}), ...
                "emk:similarity:rankBy:invalidQueryFp", ...
                "Numeric queryFp must throw invalidQueryFp");
        end

        function test_rankBy_stringQueryFp_throwsInvalidQueryFp(tc)
        % String queryFp must throw invalidQueryFp.
            tc.verifyError(@() emk.similarity.rankBy("CCO", {"CCO"}), ...
                "emk:similarity:rankBy:invalidQueryFp", ...
                "String queryFp must throw invalidQueryFp");
        end

        function test_rankBy_emptyQueryFp_throwsInvalidQueryFp(tc)
        % Empty matrix queryFp must throw invalidQueryFp.
            tc.verifyError(@() emk.similarity.rankBy([], {[]}), ...
                "emk:similarity:rankBy:invalidQueryFp", ...
                "Empty queryFp must throw invalidQueryFp");
        end

        % ------------------------------------------------------------------
        % RB2-RB4: dbFps validation -- requires Python queryFp
        % ------------------------------------------------------------------

        function test_rankBy_nonCellDbFps_throwsInvalidDbFps(tc)
        % When queryFp is valid Python but dbFps is not a cell, must throw.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, 42), ...
                "emk:similarity:rankBy:invalidDbFps", ...
                "Non-cell dbFps must throw invalidDbFps");
        end

        function test_rankBy_emptyCellDbFps_throwsInvalidDbFps(tc)
        % Empty cell dbFps must throw invalidDbFps.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, {}), ...
                "emk:similarity:rankBy:invalidDbFps", ...
                "Empty cell dbFps must throw invalidDbFps");
        end

        function test_rankBy_cellWithNonPythonElement_throwsInvalidDbFps(tc)
        % Cell containing a non-Python element must throw invalidDbFps.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, {fp, 42}), ...
                "emk:similarity:rankBy:invalidDbFps", ...
                "Cell with non-Python element must throw invalidDbFps");
        end

        % ------------------------------------------------------------------
        % RB5-RB7: N validation -- no RDKit required (queryFp/dbFps validated first)
        % Use double as proxy inputs to trigger N check (cannot reach N check
        % with non-Python queryFp; must have valid inputs up to N).
        % NOTE: Since arguments block parses N before code runs, test with
        % valid Python objects to reach the N validation path.
        % ------------------------------------------------------------------

        function test_rankBy_nZero_throwsInvalidN(tc)
        % N = 0 must throw invalidN.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, {fp}, 0), ...
                "emk:similarity:rankBy:invalidN", ...
                "N=0 must throw invalidN");
        end

        function test_rankBy_nNegative_throwsInvalidN(tc)
        % N = -1 must throw invalidN.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, {fp}, -1), ...
                "emk:similarity:rankBy:invalidN", ...
                "Negative N must throw invalidN");
        end

        function test_rankBy_nNonInteger_throwsInvalidN(tc)
        % N = 1.5 (non-integer) must throw invalidN.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, {fp}, 1.5), ...
                "emk:similarity:rankBy:invalidN", ...
                "Non-integer N must throw invalidN");
        end

        % ------------------------------------------------------------------
        % RB8: Metric validation -- fires before Python validation in arguments block
        % ------------------------------------------------------------------

        function test_rankBy_invalidMetric_throwsInvalidMetric(tc)
        % Unknown metric string must throw invalidMetric.
        % This fires at the start of the function before input validation.
            tc.verifyError(@() emk.similarity.rankBy(42, {42}, Inf, Metric="cosine"), ...
                "emk:similarity:rankBy:invalidMetric", ...
                "Unknown Metric must throw invalidMetric");
        end

        % ------------------------------------------------------------------
        % RB9-RB10: Return type and structure (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_returnsStruct(tc)
        % rankBy must return a struct.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp  = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            res = emk.similarity.rankBy(fp, {fp});
            tc.verifyClass(res, "struct", ...
                "rankBy must return a struct");
        end

        function test_rankBy_structHasRequiredFields(tc)
        % Result struct must contain Indices, Scores, and Metric.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp  = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            res = emk.similarity.rankBy(fp, {fp});
            tc.verifyTrue(isfield(res, "Indices"), "Missing field: Indices");
            tc.verifyTrue(isfield(res, "Scores"),  "Missing field: Scores");
            tc.verifyTrue(isfield(res, "Metric"),  "Missing field: Metric");
        end

        function test_rankBy_indicesAreDouble(tc)
        % Indices field must be a double array.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp  = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            res = emk.similarity.rankBy(fp, {fp});
            tc.verifyClass(res.Indices, "double", ...
                "Indices must be double");
        end

        function test_rankBy_scoresAreDouble(tc)
        % Scores field must be a double array.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp  = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            res = emk.similarity.rankBy(fp, {fp});
            tc.verifyClass(res.Scores, "double", ...
                "Scores must be double");
        end

        % ------------------------------------------------------------------
        % RB11: Scores are sorted descending (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_scoresAreSortedDescending(tc)
        % Scores in the result must be sorted in non-increasing order.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("c1ccccc1");
            mol4 = emk.mol.fromSmiles("CCCO");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2), ...
                     emk.fingerprint.morgan(mol3), ...
                     emk.fingerprint.morgan(mol4) };
            res  = emk.similarity.rankBy(fp1, db);
            tc.verifyTrue(all(diff(res.Scores) <= 0), ...
                "Scores must be sorted in non-increasing (descending) order");
        end

        % ------------------------------------------------------------------
        % RB12: Self-similarity -- queryFp in dbFps gives score=1.0 at top
        % ------------------------------------------------------------------

        function test_rankBy_selfInDb_scoreIsOneAtTop(tc)
        % When queryFp is included in dbFps, the self-similarity score
        % must be 1.0 and appear as the first (highest-ranked) result.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            fp1  = emk.fingerprint.morgan(mol1);
            fp2  = emk.fingerprint.morgan(mol2);
            % queryFp is fp1; dbFps = {fp2, fp1} -- fp1 is at index 2
            res = emk.similarity.rankBy(fp1, {fp2, fp1});
            tc.verifyEqual(res.Scores(1), 1.0, ...
                "Self-similarity must be 1.0 and ranked first");
            tc.verifyEqual(res.Indices(1), 2, ...
                "Self-similarity must be at the position of queryFp in dbFps");
        end

        % ------------------------------------------------------------------
        % RB13: N=1 returns single result (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_n1_returnsSingleResult(tc)
        % N=1 must return exactly one element in Indices and Scores.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("c1ccccc1");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2), ...
                     emk.fingerprint.morgan(mol3) };
            res  = emk.similarity.rankBy(fp1, db, 1);
            tc.verifySize(res.Indices, [1, 1], "N=1 Indices must have size [1,1]");
            tc.verifySize(res.Scores,  [1, 1], "N=1 Scores must have size [1,1]");
        end

        % ------------------------------------------------------------------
        % RB14: N > M returns all M results (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_nGreaterThanM_returnsAllM(tc)
        % When N > M, all M results must be returned (no error).
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2) };  % M = 1
            res  = emk.similarity.rankBy(fp1, db, 100);  % N=100 > M=1
            tc.verifySize(res.Indices, [1, 1], "N>M must return M=1 results");
            tc.verifySize(res.Scores,  [1, 1], "N>M must return M=1 scores");
        end

        % ------------------------------------------------------------------
        % RB15: Default N (omitted) returns all M results (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_defaultN_returnsAllM(tc)
        % When N is omitted, all M fingerprints must be returned.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("c1ccccc1");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2), emk.fingerprint.morgan(mol3) };
            res  = emk.similarity.rankBy(fp1, db);  % N omitted
            tc.verifySize(res.Indices, [1, 2], "Default N must return all M=2 results");
            tc.verifySize(res.Scores,  [1, 2], "Default N must return all M=2 scores");
        end

        % ------------------------------------------------------------------
        % RB16: Metric="dice" works and scores are in [0, 1] (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_metricDice_scoresInRange(tc)
        % Metric="dice" must return scores in [0, 1].
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2) };
            res  = emk.similarity.rankBy(fp1, db, Inf, Metric="dice");
            tc.verifyGreaterThanOrEqual(res.Scores(1), 0.0, ...
                "Dice score must be >= 0");
            tc.verifyLessThanOrEqual(res.Scores(1), 1.0, ...
                "Dice score must be <= 1");
        end

        % ------------------------------------------------------------------
        % RB17: Bit-length mismatch => rdkitError (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_bitLengthMismatch_throwsRdkitError(tc)
        % Mixing Morgan (2048-bit) query with MACCS (167-bit) db must throw.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol   = emk.mol.fromSmiles("CCO");
            fpM   = emk.fingerprint.morgan(mol);  % 2048-bit
            fpMAC = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol);   % 167-bit
            tc.verifyError(@() emk.similarity.rankBy(fpM, {fpMAC}), ...
                "emk:similarity:rankBy:rdkitError", ...
                "Bit-length mismatch must throw rdkitError");
        end

        % ------------------------------------------------------------------
        % RB18: result.Metric field matches requested Metric (requires RDKit)
        % ------------------------------------------------------------------

        function test_rankBy_metricField_tanimoto(tc)
        % result.Metric must equal "tanimoto" when Metric="tanimoto".
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp  = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            res = emk.similarity.rankBy(fp, {fp}, Inf, Metric="tanimoto");
            tc.verifyEqual(res.Metric, "tanimoto", ...
                "result.Metric must be ""tanimoto""");
        end

        function test_rankBy_metricField_dice(tc)
        % result.Metric must equal "dice" when Metric="dice".
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp  = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            res = emk.similarity.rankBy(fp, {fp}, Inf, Metric="dice");
            tc.verifyEqual(res.Metric, "dice", ...
                "result.Metric must be ""dice""");
        end

        % ------------------------------------------------------------------
        % RB19: Cross-validation vs tanimoto() (requires RDKit)
        %
        % The top score from rankBy(Metric="tanimoto") must exactly match
        % double(py.rdkit.DataStructs.TanimotoSimilarity(queryFp, dbFps{topIdx})).
        % This ensures the Bulk API and the single-pair API agree.
        % ------------------------------------------------------------------

        function test_rankBy_crossValidation_topScoreMatchesTanimoto(tc)
        % Top score from rankBy must match the raw TanimotoSimilarity pairwise call.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("CCCO");  % n-propanol, structurally close to ethanol
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2), emk.fingerprint.morgan(mol3) };
            res  = emk.similarity.rankBy(fp1, db);
            topIdx   = res.Indices(1);
            topScore = res.Scores(1);
            pairScore = double(py.rdkit.DataStructs.TanimotoSimilarity(fp1, db{topIdx}));
            tc.verifyEqual(topScore, pairScore, "AbsTol", 1e-10, ...
                "Top score from rankBy must match tanimoto() pairwise call");
        end

        % ------------------------------------------------------------------
        % RB20: N=matrix (non-scalar) => invalidN (requires RDKit to reach N)
        % N validation fires after queryFp and dbFps checks (both require Python).
        % ------------------------------------------------------------------

        function test_rankBy_nMatrix_throwsInvalidN(tc)
        % Non-scalar N=[1,2] must throw invalidN (fails ~isscalar check).
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.rankBy(fp, {fp}, [1, 2]), ...
                "emk:similarity:rankBy:invalidN", ...
                "Non-scalar N=[1,2] must throw invalidN");
        end

        % ------------------------------------------------------------------
        % RB21: Explicit N=Inf accepted, returns all M (requires RDKit)
        %
        % Documents that Inf is the canonical "return everything" sentinel
        % and must not be rejected by the N validator.
        % ------------------------------------------------------------------

        function test_rankBy_nInfExplicit_returnsAllM(tc)
        % Passing N=Inf explicitly must not throw and must return all M results.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2) };   % M = 1
            res  = emk.similarity.rankBy(fp1, db, Inf);
            tc.verifySize(res.Indices, [1, 1], ...
                "Explicit N=Inf must return all M=1 results");
        end

        % ------------------------------------------------------------------
        % RB22: MACCS fingerprints accepted (requires RDKit)
        %
        % The function spec accepts any ExplicitBitVect; MACCS (167-bit)
        % must work without error as long as all FPs share the same bit length.
        % ------------------------------------------------------------------

        function test_rankBy_maccs_returnsCorrectSize(tc)
        % rankBy with MACCS (167-bit) FPs must return struct of correct size.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("CCCO");
            fp1  = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol1);
            db   = { py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol2), ...
                     py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol3) };
            res  = emk.similarity.rankBy(fp1, db);
            tc.verifyClass(res, "struct", ...
                "rankBy with MACCS FPs must return struct");
            tc.verifySize(res.Indices, [1, 2], ...
                "rankBy with MACCS FPs must return M=2 results");
            tc.verifyClass(res.Scores, "double", ...
                "rankBy with MACCS FPs must return double Scores");
        end

        % ------------------------------------------------------------------
        % RB23: Full index-score correspondence for ALL results (requires RDKit)
        %
        % RB19 only verifies the top-1 result.  This test verifies that
        % for every k, Scores(k) == tanimoto(queryFp, dbFps{Indices(k)}).
        % Any off-by-one in the sort or index mapping will be caught here.
        % ------------------------------------------------------------------

        function test_rankBy_allIndices_correspondToCorrectScores(tc)
        % Every Scores(k) must equal tanimoto(queryFp, dbFps{Indices(k)}).
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("CCCO");
            mol4 = emk.mol.fromSmiles("c1ccccc1");
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2), ...
                     emk.fingerprint.morgan(mol3), ...
                     emk.fingerprint.morgan(mol4) };
            res  = emk.similarity.rankBy(fp1, db);
            for k = 1:numel(res.Indices)
                expected = double(py.rdkit.DataStructs.TanimotoSimilarity(fp1, db{res.Indices(k)}));
                tc.verifyEqual(res.Scores(k), expected, "AbsTol", 1e-10, ...
                    sprintf("Scores(%d) must equal tanimoto(query, db{Indices(%d)})", k, k));
            end
        end

        % ------------------------------------------------------------------
        % RB24: Dice cross-validation (requires RDKit)
        %
        % Analogous to RB19 but for Metric="dice".
        % Top dice score from rankBy must match double(py.rdkit.DataStructs.DiceSimilarity()) pairwise.
        % Ensures BulkDiceSimilarity agrees with DiceSimilarity.
        % ------------------------------------------------------------------

        function test_rankBy_diceMetric_crossValidation_topScoreMatchesDice(tc)
        % Top dice score from rankBy must match double(py.rdkit.DataStructs.DiceSimilarity()) pairwise call.
        % AbsTol=1e-10: only floating-point rounding expected between BulkDice and Dice.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            mol3 = emk.mol.fromSmiles("CCCO");   % closest to ethanol
            fp1  = emk.fingerprint.morgan(mol1);
            db   = { emk.fingerprint.morgan(mol2), emk.fingerprint.morgan(mol3) };
            res  = emk.similarity.rankBy(fp1, db, Inf, Metric="dice");
            topIdx    = res.Indices(1);
            topScore  = res.Scores(1);
            pairScore = double(py.rdkit.DataStructs.DiceSimilarity(fp1, db{topIdx}));
            tc.verifyEqual(topScore, pairScore, "AbsTol", 1e-10, ...
                "Top dice score from rankBy must match dice() pairwise call");
        end

    end

    % ======================================================================
    % matrix tests
    %
    % Coverage:
    %   M1:  Non-cell fps => invalidInput (no RDKit required)
    %   M2:  Empty cell fps => invalidInput (no RDKit required)
    %   M3:  Cell with non-Python element => invalidInput (requires RDKit
    %         for fps{1}; fps{2}=42 triggers the check)
    %   M4:  Invalid Metric => invalidMetric (no RDKit, checked first)
    %   M5:  Returns NxN double matrix (requires RDKit)
    %   M6:  Returns symmetric matrix S == S' (requires RDKit)
    %   M7:  Diagonal entries == 1.0 (requires RDKit)
    %   M8:  Off-diagonal scores in [0, 1] (requires RDKit)
    %   M9:  Cross-validation: S(i,j) == tanimoto(fps{i}, fps{j}) (requires RDKit)
    %        Primary correctness test -- guards against Bulk API regression.
    %   M10: Metric="dice" produces valid NxN result (requires RDKit)
    %   M11: N=3 cell of Python objects does not throw (requires RDKit)
    %        Regression test for G13: py.list(cell) with Python objects
    %        must use the element-wise append loop, not py.list(cell) directly.
    % ======================================================================
    methods (Test)

        % ------------------------------------------------------------------
        % M1: Non-cell fps => invalidInput (no RDKit required)
        % ------------------------------------------------------------------

        function test_matrix_numericInput_throwsInvalidInput(tc)
        % Numeric fps must throw invalidInput before any RDKit call.
            tc.verifyError(@() emk.similarity.matrix(42), ...
                "emk:similarity:matrix:invalidInput", ...
                "Numeric fps must throw invalidInput");
        end

        function test_matrix_stringInput_throwsInvalidInput(tc)
        % String fps must throw invalidInput.
            tc.verifyError(@() emk.similarity.matrix("CCO"), ...
                "emk:similarity:matrix:invalidInput", ...
                "String fps must throw invalidInput");
        end

        % ------------------------------------------------------------------
        % M2: Empty cell fps => invalidInput (no RDKit required)
        % ------------------------------------------------------------------

        function test_matrix_emptyCellInput_throwsInvalidInput(tc)
        % Empty cell array must throw invalidInput.
            tc.verifyError(@() emk.similarity.matrix({}), ...
                "emk:similarity:matrix:invalidInput", ...
                "Empty cell must throw invalidInput");
        end

        % ------------------------------------------------------------------
        % M3: Cell with non-Python element => invalidInput (requires RDKit)
        % ------------------------------------------------------------------

        function test_matrix_cellWithNonPythonElement_throwsInvalidInput(tc)
        % A cell containing a non-Python element must throw invalidInput.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            fp = emk.fingerprint.morgan(emk.mol.fromSmiles("CCO"));
            tc.verifyError(@() emk.similarity.matrix({fp, 42}), ...
                "emk:similarity:matrix:invalidInput", ...
                "Cell with non-Python element must throw invalidInput");
        end

        % ------------------------------------------------------------------
        % M4: Invalid Metric => invalidMetric (no RDKit required)
        % ------------------------------------------------------------------

        function test_matrix_invalidMetric_throwsInvalidMetric(tc)
        % Unknown Metric string must throw invalidMetric.
            tc.verifyError(@() emk.similarity.matrix({42}, Metric="cosine"), ...
                "emk:similarity:matrix:invalidMetric", ...
                "Unknown Metric must throw invalidMetric");
        end

        % ------------------------------------------------------------------
        % M5: Returns NxN double matrix (requires RDKit)
        % ------------------------------------------------------------------

        function test_matrix_returnsSizeNxN(tc)
        % matrix() must return an N x N double matrix for N fingerprints.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = emk.similarity.matrix(fps);
            tc.verifyClass(S, "double", "matrix must return double");
            tc.verifySize(S, [3, 3], "3-fp set must produce 3x3 matrix");
        end

        % ------------------------------------------------------------------
        % M6: Symmetric matrix S == S' (requires RDKit)
        % ------------------------------------------------------------------

        function test_matrix_isSymmetric(tc)
        % S must equal its transpose (symmetric within floating-point tolerance).
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = emk.similarity.matrix(fps);
            tc.verifyEqual(S, S', "AbsTol", 1e-12, ...
                "Similarity matrix must be symmetric (S == S')");
        end

        % ------------------------------------------------------------------
        % M7: Diagonal == 1.0 (requires RDKit)
        % ------------------------------------------------------------------

        function test_matrix_diagonalIsOne(tc)
        % All diagonal entries must equal exactly 1.0 (self-similarity).
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = emk.similarity.matrix(fps);
            tc.verifyEqual(diag(S), ones(3, 1), ...
                "Diagonal entries must all be 1.0 (self-similarity)");
        end

        % ------------------------------------------------------------------
        % M8: Off-diagonal scores in [0, 1] (requires RDKit)
        % ------------------------------------------------------------------

        function test_matrix_offDiagonalInRange(tc)
        % All off-diagonal entries must be in [0, 1].
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = emk.similarity.matrix(fps);
            offDiag = S(~eye(size(S), "logical"));
            tc.verifyGreaterThanOrEqual(min(offDiag), 0.0, ...
                "Off-diagonal entries must be >= 0");
            tc.verifyLessThanOrEqual(max(offDiag), 1.0, ...
                "Off-diagonal entries must be <= 1");
        end

        % ------------------------------------------------------------------
        % M9: Cross-validation S(i,j) == tanimoto(fps{i}, fps{j}) (requires RDKit)
        % Primary correctness test: each matrix entry must match the pairwise API.
        % ------------------------------------------------------------------

        function test_matrix_crossValidation_matchesPairwiseTanimoto(tc)
        % Every S(i,j) must exactly equal tanimoto(fps{i}, fps{j}).
        % Guards against BulkTanimotoSimilarity vs TanimotoSimilarity divergence.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = emk.similarity.matrix(fps);
            for i = 1:numel(fps)
                for j = 1:numel(fps)
                    expected = double(py.rdkit.DataStructs.TanimotoSimilarity(fps{i}, fps{j}));
                    tc.verifyEqual(S(i,j), expected, "AbsTol", 1e-10, ...
                        sprintf("S(%d,%d) must match pairwise tanimoto", i, j));
                end
            end
        end

        % ------------------------------------------------------------------
        % M10: Metric="dice" produces valid NxN result (requires RDKit)
        % ------------------------------------------------------------------

        function test_matrix_metricDice_returnsValidMatrix(tc)
        % Metric="dice" must produce an NxN symmetric matrix with diagonal=1.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = emk.similarity.matrix(fps, Metric="dice");
            tc.verifyClass(S, "double", "Dice matrix must be double");
            tc.verifySize(S, [2, 2], "2-fp dice matrix must be 2x2");
            tc.verifyEqual(diag(S), ones(2, 1), ...
                "Dice diagonal must be 1.0");
            tc.verifyEqual(S, S', "AbsTol", 1e-12, ...
                "Dice matrix must be symmetric");
        end

        % ------------------------------------------------------------------
        % M11: N=3 cell of Python objects does not throw (requires RDKit)
        % Regression test for G13: py.list(cell) fails when the cell contains
        % Python objects (ExplicitBitVect).  The fix uses element-wise append.
        % ------------------------------------------------------------------

        function test_matrix_threeFps_noError(tc)
        % A 3-element cell of Python fps must complete without error.
        % Regression: was crashing with "MATLAB cell conversion to Python
        % only supported for 1-N vectors" before G13 fix.
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smis = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            fps  = cellfun(@(s) emk.fingerprint.morgan(emk.mol.fromSmiles(s)), ...
                smis, "UniformOutput", false);
            S = [];
            tc.verifyWarningFree(@() assignin("caller", "S", ...
                emk.similarity.matrix(fps)), ...
                "3-fp matrix must complete without warning or error");
            S = emk.similarity.matrix(fps);
            tc.verifySize(S, [3, 3], "Result must be 3x3");
        end

    end

    % ======================================================================
    methods (Access = private)

        function tf = rdkitAvailable(~)
        % Return true if Python is configured and RDKit can be imported.
            tf = false;
            try
                pe = pyenv();
                if strcmp(string(pe.Status), "NotLoaded")
                    emk.setup.initPython();
                end
                py.importlib.import_module("rdkit.Chem");
                tf = true;
            catch
                % Python not configured or RDKit not installed
            end
        end

        function ME = captureError(~, fcn)
        % Call fcn and return the MException if thrown, or [] on success.
            ME = [];
            try
                fcn();
            catch e
                ME = e;
            end
        end

    end
end
