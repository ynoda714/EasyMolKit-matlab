classdef TestDataset < matlab.unittest.TestCase
% TestDataset  Unit tests for emk.dataset.* (L07).
%
%   Covers: esol, freesolv, bbbp, bace, tox21, clintox, chemblOralDrugs
%   These tests verify argument validation (RDKit-free) and, where
%   network access is available, the schema of downloaded tables.
%
%   Network tests carry TestTags "Network" (ADR-011) and are excluded from
%   the default run:
%     s = testsuite("tests/unit/TestDataset");
%     s = s.selectIf(~matlab.unittest.selectors.HasTag("Network"));

    properties (Access = private)
        % Temporary cache directory for isolated test downloads
        tmpCacheDir (1,1) string = ""
    end

    methods (TestMethodSetup)
        function setupTmpCache(tc)
            tc.tmpCacheDir = fullfile(tempdir(), ...
                sprintf("emk_test_dataset_%s", char(java.util.UUID.randomUUID())));
            mkdir(tc.tmpCacheDir);
        end
    end

    methods (TestMethodTeardown)
        function cleanupTmpCache(tc)
            if isfolder(tc.tmpCacheDir)
                rmdir(tc.tmpCacheDir, "s");
            end
        end
    end

    % ======================================================================
    % TC-1: Input validation -- emk.dataset.esol (RDKit NOT required)
    % ======================================================================
    methods (Test)
        function test_esol_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.esol("Bogus", 1), ...
                "emk:dataset:esol:invalidInput");
        end

        function test_esol_oddArgs_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.esol("CacheDir"), ...
                "emk:dataset:esol:invalidInput");
        end

        function test_freesolv_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.freesolv("Bogus", 1), ...
                "emk:dataset:freesolv:invalidInput");
        end

        function test_bbbp_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.bbbp("Bogus", 1), ...
                "emk:dataset:bbbp:invalidInput");
        end

        function test_tox21_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.tox21("Bogus", 1), ...
                "emk:dataset:tox21:invalidInput");
        end

        function test_bace_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.bace("Bogus", 1), ...
                "emk:dataset:bace:invalidInput");
        end

        function test_clintox_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.clintox("Bogus", 1), ...
                "emk:dataset:clintox:invalidInput");
        end

        function test_bace_oddArgs_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.bace("CacheDir"), ...
                "emk:dataset:bace:invalidInput");
        end

        function test_chemblOralDrugs_unknownOption_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.chemblOralDrugs("Bogus", 1), ...
                "emk:dataset:chemblOralDrugs:invalidInput");
        end

        function test_chemblOralDrugs_oddArgs_throwsInvalidInput(tc)
            tc.verifyError( ...
                @() emk.dataset.chemblOralDrugs("CacheDir"), ...
                "emk:dataset:chemblOralDrugs:invalidInput");
        end
    end

    % ======================================================================
    % TC-2: Network tests -- ESOL download and schema
    % These tests require internet access; skip gracefully if unavailable.
    % ======================================================================
    methods (Test, TestTags = {'Network'})
        function test_esol_returnsTable(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.esol("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl, "table", "esol must return a table");
        end

        function test_esol_hasRequiredColumns(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.esol("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            required = ["SMILES", "Name", "logS", "logS_Delaney", "MolWt"];
            for col = required
                tc.verifyTrue(ismember(col, tbl.Properties.VariableNames), ...
                    sprintf("esol table must have column '%s'", col));
            end
        end

        function test_esol_smilesIsString(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.esol("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.SMILES, "string");
        end

        function test_esol_logSIsDouble(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.esol("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.logS, "double");
        end

        function test_esol_rowCount_around1128(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.esol("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            % Dataset has 1128 molecules; allow small variation across versions
            tc.verifyGreaterThan(height(tbl), 1000, ...
                "ESOL should have > 1000 molecules");
            tc.verifyLessThan(height(tbl), 1300, ...
                "ESOL should have < 1300 molecules");
        end

        function test_esol_cache_prevents_redownload(tc)
            % Call twice; second call should use cache (no error)
            tbl1 = tc.downloadWithFallback( ...
                @() emk.dataset.esol("CacheDir", tc.tmpCacheDir));
            if isempty(tbl1), return; end
            tbl2 = emk.dataset.esol("CacheDir", tc.tmpCacheDir);
            tc.verifyEqual(height(tbl1), height(tbl2), ...
                "Cached and fresh tables must have same row count");
        end

        % --- BBBP schema ---
        function test_bbbp_hasRequiredColumns(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bbbp("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            required = ["SMILES", "Name", "BBB"];
            for col = required
                tc.verifyTrue(ismember(col, tbl.Properties.VariableNames), ...
                    sprintf("bbbp table must have column '%s'", col));
            end
        end

        function test_bbbp_BBBIsLogical(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bbbp("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.BBB, "logical");
        end

        function test_bbbp_rowCount_around2039(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bbbp("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyGreaterThan(height(tbl), 1800);
            tc.verifyLessThan(height(tbl), 2500);
        end

        % --- Tox21 schema ---
        function test_tox21_hasRequiredColumns(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.tox21("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            required = ["SMILES", "MolID", "NR_AR", "SR_ARE", "SR_p53"];
            for col = required
                tc.verifyTrue(ismember(col, tbl.Properties.VariableNames), ...
                    sprintf("tox21 table must have column '%s'", col));
            end
        end

        function test_tox21_rowCount_around7831(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.tox21("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyGreaterThan(height(tbl), 7000);
            tc.verifyLessThan(height(tbl), 9000);
        end

        function test_tox21_endpointValues_inRange(tc)
            % All endpoint values must be 0, 1, or NaN
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.tox21("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            endpoints = ["NR_AR", "SR_ARE", "SR_p53"];
            for col = endpoints
                vals = tbl.(col);
                validMask = ~isnan(vals);
                uniqueVals = unique(vals(validMask));
                tc.verifyTrue(all(ismember(uniqueVals, [0, 1])), ...
                    sprintf("Endpoint %s must contain only 0, 1, or NaN", col));
            end
        end

        % --- ClinTox schema ---
        function test_clintox_hasRequiredColumns(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.clintox("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            required = ["SMILES", "FDA_APPROVED", "CT_TOX"];
            for col = required
                tc.verifyTrue(ismember(col, tbl.Properties.VariableNames), ...
                    sprintf("clintox table must have column '%s'", col));
            end
        end

        function test_clintox_labelColumns_areLogical(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.clintox("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.FDA_APPROVED, "logical");
            tc.verifyClass(tbl.CT_TOX, "logical");
        end

        function test_clintox_rowCount_around1484(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.clintox("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyGreaterThan(height(tbl), 1400);
            tc.verifyLessThan(height(tbl), 1600);
        end

        function test_clintox_cache_prevents_redownload(tc)
            tbl1 = tc.downloadWithFallback( ...
                @() emk.dataset.clintox("CacheDir", tc.tmpCacheDir));
            if isempty(tbl1), return; end
            tbl2 = emk.dataset.clintox("CacheDir", tc.tmpCacheDir);
            tc.verifyEqual(height(tbl1), height(tbl2), ...
                "Cached and fresh tables must have same row count");
        end

        % --- BACE schema and content ---
        function test_bace_returnsTable(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl, "table", "bace must return a table");
        end

        function test_bace_hasRequiredColumns(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            required = ["SMILES", "Class", "Model"];
            for col = required
                tc.verifyTrue(ismember(col, tbl.Properties.VariableNames), ...
                    sprintf("bace table must have column '%s'", col));
            end
        end

        function test_bace_classIsLogical(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.Class, "logical", "Class column must be logical");
        end

        function test_bace_smilesIsString(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.SMILES, "string", "SMILES column must be string");
        end

        function test_bace_modelIsString(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.Model, "string", "Model column must be string");
        end

        function test_bace_rowCount_1513(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyGreaterThan(height(tbl), 1400, ...
                "BACE should have > 1400 molecules");
            tc.verifyLessThan(height(tbl), 1600, ...
                "BACE should have < 1600 molecules");
        end

        function test_bace_modelValues_inSet(tc)
            % Model column must contain only MoleculeNet scaffold split tags
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            validModels = ["train", "valid", "test"];
            uniqueModels = unique(tbl.Model);
            for k = 1:numel(uniqueModels)
                tc.verifyTrue(ismember(uniqueModels(k), validModels), ...
                    sprintf("Model column has unexpected value: '%s'", uniqueModels(k)));
            end
        end

        function test_bace_classBalance_activeMinority(tc)
            % RP08 confirmed: active=691 (45.7%), inactive=822 (54.3%)
            % Verify inactive > active and both counts are in plausible range
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            nActive   = sum(tbl.Class);
            nInactive = sum(~tbl.Class);
            tc.verifyGreaterThan(nActive,   600, "Active count should be > 600");
            tc.verifyLessThan(nActive,      800, "Active count should be < 800");
            tc.verifyGreaterThan(nInactive, 700, "Inactive count should be > 700");
            tc.verifyGreaterThan(nInactive, nActive, ...
                "BACE dataset is inactive-majority (54.3%); inactive must exceed active");
        end

        function test_bace_cache_prevents_redownload(tc)
            tbl1 = tc.downloadWithFallback( ...
                @() emk.dataset.bace("CacheDir", tc.tmpCacheDir));
            if isempty(tbl1), return; end
            tbl2 = emk.dataset.bace("CacheDir", tc.tmpCacheDir);
            tc.verifyEqual(height(tbl1), height(tbl2), ...
                "Cached and fresh tables must have same row count");
        end

        % --- chemblOralDrugs schema ---
        function test_chemblOralDrugs_returnsTable(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl, "table", "chemblOralDrugs must return a table");
        end

        function test_chemblOralDrugs_hasRequiredColumns(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            required = ["SMILES", "ChemblID", "PrefName"];
            for col = required
                tc.verifyTrue(ismember(col, tbl.Properties.VariableNames), ...
                    sprintf("chemblOralDrugs table must have column '%s'", col));
            end
        end

        function test_chemblOralDrugs_smilesIsString(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyClass(tbl.SMILES,   "string", "SMILES column must be string");
            tc.verifyClass(tbl.ChemblID, "string", "ChemblID column must be string");
            tc.verifyClass(tbl.PrefName, "string", "PrefName column must be string");
        end

        function test_chemblOralDrugs_rowCount_atLeast500(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyGreaterThan(height(tbl), 500, ...
                "chemblOralDrugs should return > 500 molecules with SMILES");
        end

        function test_chemblOralDrugs_smiles_nonEmpty(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            tc.verifyTrue(all(strlength(tbl.SMILES) > 0), ...
                "All returned SMILES must be non-empty (empty SMILES are filtered)");
        end

        function test_chemblOralDrugs_chemblId_format(tc)
            tbl = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl), return; end
            % ChEMBL IDs start with "CHEMBL"
            tc.verifyTrue(all(startsWith(tbl.ChemblID, "CHEMBL")), ...
                "All ChemblID values must start with 'CHEMBL'");
        end

        function test_chemblOralDrugs_cache_prevents_redownload(tc)
            tbl1 = tc.downloadWithFallback( ...
                @() emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir));
            if isempty(tbl1), return; end
            tbl2 = emk.dataset.chemblOralDrugs("CacheDir", tc.tmpCacheDir);
            tc.verifyEqual(height(tbl1), height(tbl2), ...
                "Cached and fresh tables must have same row count");
        end
    end

    % ======================================================================
    % Helper: attempt download, skip test on network error
    % ======================================================================
    methods (Access = private)
        function tbl = downloadWithFallback(tc, fnHandle)
            try
                tbl = fnHandle();
            catch ME
                if contains(ME.identifier, "downloadFailed") || ...
                   contains(ME.message, "network") || ...
                   contains(ME.message, "Unable to")
                    tc.assumeFail("Network unavailable; skipping download test");
                end
                tbl = [];
                rethrow(ME);
            end
        end
    end
end
