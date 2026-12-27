classdef TestDescriptorValidation < matlab.unittest.TestCase
% TestDescriptorValidation  RF03 cross-validation of emk.descriptor.* against
%                           known RDKit reference values.
%
% Validates that the emk wrapper layer faithfully reproduces RDKit output for
% three benchmark molecules at fixed tolerance thresholds.
%
% Reference values were computed with RDKit 2024.03.6 / Python 3.10:
%   Ethanol (CCO):               MolWt=46.069  LogP=-0.0014  TPSA=20.23
%   Benzene (c1ccccc1):          MolWt=78.113  LogP= 1.6866  TPSA= 0.00
%   Aspirin (CC(=O)Oc1ccccc1...): MolWt=180.159 LogP= 1.3101  TPSA=63.60
%
% Tolerances:
%   MolWt : AbsTol = 0.01 g/mol  (see docs/algorithm_guide.md, Appendix 12)
%   LogP  : AbsTol = 0.01         (Crippen-Wildman, stable across RDKit versions)
%   TPSA  : AbsTol = 0.10 Ang^2   (slightly larger due to rounding in SMARTS)
%
% Coverage:
%   TV1  : MolWt matches reference for Ethanol / Benzene / Aspirin [RDKit]
%   TV2  : LogP matches reference for Ethanol / Benzene / Aspirin [RDKit]
%   TV3  : TPSA matches reference for Ethanol / Benzene / Aspirin [RDKit]
%   TV4  : batchCalculate returns table with correct size and double columns [RDKit]
%   TV5  : MolWt increases monotonically Ethanol < Benzene < Aspirin [RDKit]
%   TV6  : Morgan self-Tanimoto == 1.0 [RDKit]
%   TV7  : Morgan cross-Tanimoto(Ethanol, Benzene) < 0.5 [RDKit]
%   TV8  : emk.repro.verify() PASS case (regression) [no RDKit]
%   TV9  : emk.repro.verify() FAIL case (upper bound exceeded) [no RDKit]
%   TV10 : emk.repro.verify() FAIL case (lower bound not met) [no RDKit]
%   TV11 : emk.repro.verify() missing metric -> missingMetric error [no RDKit]
%   TV12 : emk.setup.snapshot() returns struct with expected fields [no RDKit]
%   TV13 : emk.setup.lockfile() round-trip save->load preserves values [no RDKit]
%   TV14 : emk.setup.snapshot() timestamp is ISO-8601 formatted [no RDKit]
%          matlab release string matches YYYY[ab] pattern (no "R" prefix)
%   TV15 : emk.setup.verifyLock() invalidInput error for numeric/logical [no RDKit]
%   TV16 : emk.setup.verifyLock() returns struct with .pass/.details/.warnings [no RDKit]
%   TV17 : emk.setup.verifyLock() self-verify yields pass=true [no RDKit]
%   TV18 : emk.setup.verifyLock() .details has .matlab/.python/.rdkit sub-structs [no RDKit]
%          each detail has .expected .actual .match sub-fields
%   TV19 : emk.setup.verifyLock() forged matlab mismatch => pass=false [no RDKit]
%          .details.matlab.match=false; .expected reflects forged value
%   TV20 : emk.setup.verifyLock() non-critical commit mismatch => pass=true [no RDKit]
%          .warnings contains "commit"
%   TV21 : emk.setup.verifyLock() .pass is logical scalar [no RDKit]
%
% Tests requiring RDKit use assumeTrue(tc.rdkitAvailable()) to skip gracefully.

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    % ======================================================================
    % TV1-TV7: Descriptor cross-validation (requires RDKit)
    % ======================================================================
    methods (Test)

        function testMolWt_ethanol(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol = emk.mol.fromSmiles("CCO");
            w   = emk.descriptor.calculate(mol, "MolWt").MolWt;
            tc.verifyClass(w, "double", "MolWt must be double");
            tc.verifyEqual(w, 46.069, "AbsTol", 0.01, ...
                "MolWt(ethanol) should be ~46.069 g/mol");
        end

        function testMolWt_benzene(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol = emk.mol.fromSmiles("c1ccccc1");
            w   = emk.descriptor.calculate(mol, "MolWt").MolWt;
            tc.verifyEqual(w, 78.113, "AbsTol", 0.01, ...
                "MolWt(benzene) should be ~78.113 g/mol");
        end

        function testMolWt_aspirin(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            w   = emk.descriptor.calculate(mol, "MolWt").MolWt;
            tc.verifyEqual(w, 180.159, "AbsTol", 0.01, ...
                "MolWt(aspirin) should be ~180.159 g/mol");
        end

        function testLogP_ethanol(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol  = emk.mol.fromSmiles("CCO");
            desc = emk.descriptor.calculate(mol, "LogP");
            tc.verifyClass(desc.LogP, "double");
            tc.verifyEqual(desc.LogP, -0.0014, "AbsTol", 0.01, ...
                "LogP(ethanol) should be ~-0.001 (hydrophilic)");
        end

        function testLogP_benzene(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol  = emk.mol.fromSmiles("c1ccccc1");
            desc = emk.descriptor.calculate(mol, "LogP");
            tc.verifyEqual(desc.LogP, 1.6866, "AbsTol", 0.01, ...
                "LogP(benzene) should be ~1.69 (lipophilic)");
        end

        function testLogP_aspirin(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol  = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            desc = emk.descriptor.calculate(mol, "LogP");
            tc.verifyEqual(desc.LogP, 1.3101, "AbsTol", 0.01, ...
                "LogP(aspirin) should be ~1.31");
        end

        function testTPSA_ethanol(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol  = emk.mol.fromSmiles("CCO");
            desc = emk.descriptor.calculate(mol, "TPSA");
            tc.verifyEqual(desc.TPSA, 20.23, "AbsTol", 0.10, ...
                "TPSA(ethanol) should be ~20.23 Ang^2");
        end

        function testTPSA_benzene(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol  = emk.mol.fromSmiles("c1ccccc1");
            desc = emk.descriptor.calculate(mol, "TPSA");
            tc.verifyEqual(desc.TPSA, 0.0, "AbsTol", 0.10, ...
                "TPSA(benzene) should be 0.0 Ang^2 (no polar groups)");
        end

        function testTPSA_aspirin(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol  = emk.mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
            desc = emk.descriptor.calculate(mol, "TPSA");
            tc.verifyEqual(desc.TPSA, 63.60, "AbsTol", 0.10, ...
                "TPSA(aspirin) should be ~63.60 Ang^2");
        end

        function testBatchCalculate_size(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smiles = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            mols   = cellfun(@emk.mol.fromSmiles, smiles, "UniformOutput", false);
            tbl    = emk.descriptor.batchCalculate(mols, ["MolWt", "LogP", "TPSA"]);
            tc.verifySize(tbl, [3, 3], "batchCalculate must return 3x3 table");
            tc.verifyClass(tbl.MolWt, "double");
            tc.verifyClass(tbl.LogP,  "double");
            tc.verifyClass(tbl.TPSA,  "double");
        end

        function testMolWt_monotonic(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            smiles = {"CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"};
            mols   = cellfun(@emk.mol.fromSmiles, smiles, "UniformOutput", false);
            tbl    = emk.descriptor.batchCalculate(mols, "MolWt");
            tc.verifyTrue(tbl.MolWt(1) < tbl.MolWt(2) && tbl.MolWt(2) < tbl.MolWt(3), ...
                "MolWt must increase: Ethanol < Benzene < Aspirin");
        end

        function testMorganSelfTanimoto(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol = emk.mol.fromSmiles("CCO");
            fp  = emk.fingerprint.morgan(mol);
            t   = double(py.rdkit.DataStructs.TanimotoSimilarity(fp, fp));
            tc.verifyEqual(t, 1.0, "AbsTol", 0.001, "Self-Tanimoto must be 1.0");
        end

        function testMorganCrossTanimoto_distinctMols(tc)
            tc.assumeTrue(tc.rdkitAvailable(), "Skipped: RDKit not available");
            mol1 = emk.mol.fromSmiles("CCO");
            mol2 = emk.mol.fromSmiles("c1ccccc1");
            fp1  = emk.fingerprint.morgan(mol1);
            fp2  = emk.fingerprint.morgan(mol2);
            t    = double(py.rdkit.DataStructs.TanimotoSimilarity(fp1, fp2));
            tc.verifyLessThan(t, 0.5, ...
                "Ethanol vs Benzene Tanimoto must be < 0.5 (structurally dissimilar)");
        end

    end

    % ======================================================================
    % TV8-TV13: emk.repro.verify and emk.setup.snapshot/lockfile (no RDKit)
    % ======================================================================
    methods (Test)

        function testReproVerify_passCase(tc)
            crit.rmse_cv = struct("upper", 1.20);
            crit.r2_cv   = struct("lower", 0.75);
            met.rmse_cv  = 1.017;
            met.r2_cv    = 0.762;
            r = emk.repro.verify(met, crit);
            tc.verifyTrue(r.pass, "Expected PASS when metrics meet all criteria");
            tc.verifyTrue(r.details.rmse_cv.pass);
            tc.verifyTrue(r.details.r2_cv.pass);
        end

        function testReproVerify_failCase_upper(tc)
            crit.rmse_cv = struct("upper", 1.20);
            met.rmse_cv  = 1.50;
            r = emk.repro.verify(met, crit);
            tc.verifyFalse(r.pass, "Expected FAIL when metric exceeds upper bound");
            tc.verifyFalse(r.details.rmse_cv.pass);
        end

        function testReproVerify_failCase_lower(tc)
            crit.r2_cv = struct("lower", 0.75);
            met.r2_cv  = 0.60;
            r = emk.repro.verify(met, crit);
            tc.verifyFalse(r.pass, "Expected FAIL when metric is below lower bound");
            tc.verifyFalse(r.details.r2_cv.pass);
        end

        function testReproVerify_missingMetric(tc)
            crit.rmse_cv = struct("upper", 1.20);
            met.r2_cv    = 0.80;
            tc.verifyError(@() emk.repro.verify(met, crit), ...
                "emk:repro:verify:missingMetric", ...
                "Missing metric should throw missingMetric error");
        end

        function testReproVerify_reportIsString(tc)
            crit.rmse_cv = struct("upper", 1.20);
            met.rmse_cv  = 1.017;
            r = emk.repro.verify(met, crit);
            tc.verifyClass(r.report, "char", "report must be char (string)");
            tc.verifyNotEmpty(r.report, "report must not be empty");
        end

        function testReproVerify_invalidInput(tc)
            tc.verifyError(@() emk.repro.verify("not a struct", struct()), ...
                "emk:repro:verify:invalidInput");
            tc.verifyError(@() emk.repro.verify(struct(), 42), ...
                "emk:repro:verify:invalidInput");
        end

        function testSnapshot_fields(tc)
            snap = emk.setup.snapshot();
            tc.verifyTrue(isfield(snap, "matlab"),    "snap must have .matlab");
            tc.verifyTrue(isfield(snap, "python"),    "snap must have .python");
            tc.verifyTrue(isfield(snap, "rdkit"),     "snap must have .rdkit");
            tc.verifyTrue(isfield(snap, "commit"),    "snap must have .commit");
            tc.verifyTrue(isfield(snap, "toolboxes"), "snap must have .toolboxes");
            tc.verifyTrue(isfield(snap, "timestamp"), "snap must have .timestamp");
        end

        function testSnapshot_matlabIsNonEmpty(tc)
            snap = emk.setup.snapshot();
            tc.verifyNotEmpty(char(snap.matlab), "matlab release must be non-empty");
        end

        function testLockfile_roundTrip(tc)
            snap          = emk.setup.snapshot();
            tmpFile       = [tempname, '.json'];
            cleanupObj    = onCleanup(@() deleteIfExists_(tmpFile)); %#ok<NASGU>
            emk.setup.lockfile(snap, tmpFile);
            tc.verifyTrue(isfile(tmpFile), "Lock file must be created");
            loaded = emk.setup.lockfile(tmpFile);
            tc.verifyEqual(string(loaded.matlab), string(snap.matlab), ...
                "matlab field must survive round-trip");
            tc.verifyEqual(string(loaded.python), string(snap.python), ...
                "python field must survive round-trip");
        end

        function testLockfile_invalidSavePath(tc)
            snap = emk.setup.snapshot();
            tc.verifyError(@() emk.setup.lockfile(snap, "/nonexistent_dir/x.json"), ...
                "emk:setup:lockfile:writeError");
        end

        function testLockfile_missingFile(tc)
            tc.verifyError(@() emk.setup.lockfile("/nonexistent/lock.json"), ...
                "emk:setup:lockfile:fileNotFound");
        end

    end

    % ======================================================================
    % TV14: snapshot value validation -- no RDKit required
    % ======================================================================
    methods (Test)

        function test_snapshot_timestamp_isISO8601(tc)
            % snap.timestamp is char of format yyyy-MM-dd'T'HH:mm:ss (19 chars).
            % Defined in snapshot.m: datetime("now","Format","yyyy-MM-dd'T'HH:mm:ss")
            snap = emk.setup.snapshot();
            ts   = snap.timestamp;
            tc.verifyNotEmpty(ts, "timestamp must not be empty");
            tc.verifyGreaterThanOrEqual(numel(ts), 19, ...
                "timestamp must be at least 19 characters (ISO-8601)");
            tc.verifyEqual(ts(5),  '-', "position 5 must be '-' (year-month sep)");
            tc.verifyEqual(ts(8),  '-', "position 8 must be '-' (month-day sep)");
            tc.verifyEqual(ts(11), 'T', "position 11 must be 'T' (date-time sep)");
            tc.verifyEqual(ts(14), ':', "position 14 must be ':' (hour-minute sep)");
            tc.verifyEqual(ts(17), ':', "position 17 must be ':' (minute-second sep)");
        end

        function test_snapshot_matlabRelease_matchesYearPattern(tc)
            % version("-release") returns "2026a" without an "R" prefix.
            % Must be >= 4 chars and start with a year digit.
            snap = emk.setup.snapshot();
            rel  = char(snap.matlab);
            tc.verifyGreaterThanOrEqual(numel(rel), 4, ...
                "matlab release must be at least 4 characters (e.g., 2026a)");
            tc.verifyTrue(isstrprop(rel(1), 'digit'), ...
                "matlab release must start with a year digit (e.g., 2026a)");
        end

    end

    % ======================================================================
    % TV15-TV21: emk.setup.verifyLock -- no RDKit required
    % ======================================================================
    methods (Test)

        function test_verifyLock_numericInput_throwsInvalidInput(tc)
            % Numeric input must throw invalidInput.
            tc.verifyError(@() emk.setup.verifyLock(42), ...
                "emk:setup:verifyLock:invalidInput");
        end

        function test_verifyLock_logicalInput_throwsInvalidInput(tc)
            % logical input must throw invalidInput (mirrors numeric check).
            tc.verifyError(@() emk.setup.verifyLock(true), ...
                "emk:setup:verifyLock:invalidInput");
        end

        function test_verifyLock_passIsLogicalScalar(tc)
            % result.pass must be a logical scalar (not string, not array).
            snap   = emk.setup.snapshot();
            result = emk.setup.verifyLock(snap);
            tc.verifyClass(result.pass, "logical", ".pass must be logical");
            tc.verifySize(result.pass,  [1 1],     ".pass must be scalar");
        end

        function test_verifyLock_returnsStruct_withRequiredFields(tc)
            % result struct must have .pass, .details, .warnings fields.
            snap   = emk.setup.snapshot();
            result = emk.setup.verifyLock(snap);
            tc.verifyTrue(isfield(result, "pass"),     "result must have .pass");
            tc.verifyTrue(isfield(result, "details"),  "result must have .details");
            tc.verifyTrue(isfield(result, "warnings"), "result must have .warnings");
        end

        function test_verifyLock_selfMatch_passTrue(tc)
            % Passing the current snapshot to verifyLock must yield pass=true.
            % Critical fields (matlab, python, rdkit) match the current environment.
            snap   = emk.setup.snapshot();
            result = emk.setup.verifyLock(snap);
            tc.verifyTrue(result.pass, ...
                "Self-verify must yield pass=true (current env matches itself)");
        end

        function test_verifyLock_details_hasCriticalSubstructs(tc)
            % result.details must have .matlab, .python, .rdkit sub-structs.
            snap   = emk.setup.snapshot();
            result = emk.setup.verifyLock(snap);
            tc.verifyTrue(isfield(result.details, "matlab"), "details must have .matlab");
            tc.verifyTrue(isfield(result.details, "python"), "details must have .python");
            tc.verifyTrue(isfield(result.details, "rdkit"),  "details must have .rdkit");
        end

        function test_verifyLock_detailSubfields_haveExpectedActualMatch(tc)
            % Each critical field's detail must have .expected, .actual, .match.
            snap   = emk.setup.snapshot();
            result = emk.setup.verifyLock(snap);
            for k = ["matlab", "python", "rdkit"]
                d = result.details.(char(k));
                tc.verifyTrue(isfield(d, "expected"), k + " detail must have .expected");
                tc.verifyTrue(isfield(d, "actual"),   k + " detail must have .actual");
                tc.verifyTrue(isfield(d, "match"),    k + " detail must have .match");
            end
        end

        function test_verifyLock_mismatchedMATLAB_failsCritical(tc)
            % Forging a lock with an impossible matlab version must set pass=false.
            % Critical field mismatch is the only way to set result.pass = false.
            snap        = emk.setup.snapshot();
            snap.matlab = "RNeverExist";
            result      = emk.setup.verifyLock(snap);
            tc.verifyFalse(result.pass, ...
                "Mismatched matlab must yield pass=false");
            tc.verifyFalse(result.details.matlab.match, ...
                ".details.matlab.match must be false for mismatched version");
            tc.verifyEqual(string(result.details.matlab.expected), "RNeverExist", ...
                ".expected must reflect the forged lock value");
        end

        function test_verifyLock_mismatchedCommit_warnsButPasses(tc)
            % commit is a non-critical field: mismatch adds a warning but
            % does NOT set pass=false (only matlab/python/rdkit are critical).
            snap        = emk.setup.snapshot();
            snap.commit = "FAKE_COMMIT";  % Deliberately invalid -- never a real hash
            result      = emk.setup.verifyLock(snap);
            tc.verifyTrue(result.pass, ...
                "Non-critical commit mismatch must not fail critical validation");
            tc.verifySubstring(char(result.warnings), "commit", ...
                ".warnings must name the non-critical field 'commit'");
        end

    end

    % ======================================================================
    methods (Access = private)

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
            end
        end

    end

end

function deleteIfExists_(path)
    if isfile(path); delete(path); end
end
