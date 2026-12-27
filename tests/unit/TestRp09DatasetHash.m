classdef TestRp09DatasetHash < matlab.unittest.TestCase
% TestRp09DatasetHash  Frozen ChEMBL dataset of RP09 and RP10 (ADR-021, ADR-025)
%
% The frozen-dataset SHA-256 must not depend on the line ending, and the
% bundled file must be used without the network.
%
% Run with:
%   results = run(TestRp09DatasetHash);

    properties
        Dir
        Root
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.Root = string(fileparts(fileparts(fileparts(mfilename("fullpath")))));
            addpath(fullfile(tc.Root, "repro", "rp09_qed"));
            tc.Dir = string(tempname);
            mkdir(tc.Dir);
            tc.addTeardown(@() rmdir(tc.Dir, "s"));
        end
    end

    methods (Static, Access = private)
        function p = writeBytes(dirPath, name, bytes)
            p = fullfile(dirPath, name);
            fid = fopen(p, "w");
            fwrite(fid, uint8(bytes), "uint8");
            fclose(fid);
        end

        function h = ref(bytes)
            md = java.security.MessageDigest.getInstance("SHA-256");
            bytes = uint8(bytes(:));
            if ~isempty(bytes)
                md.update(typecast(bytes, "int8"));
            end
            h = lower(reshape(dec2hex(typecast(md.digest(), "uint8"), 2).', 1, []));
        end
    end

    methods (Test)
        function test_crlfAndLf_giveSameHash(tc)
            lf   = double(char(sprintf("SMILES,ChemblID\nCCO,CHEMBL1\nC,CHEMBL2\n")));
            crlf = double(char(sprintf("SMILES,ChemblID\r\nCCO,CHEMBL1\r\nC,CHEMBL2\r\n")));
            a = sha256TextFile_(tc.writeBytes(tc.Dir, "lf.csv", lf));
            b = sha256TextFile_(tc.writeBytes(tc.Dir, "crlf.csv", crlf));
            tc.verifyEqual(a, b);
        end

        function test_equalsHashOfLfBytes(tc)
            lf = double(char(sprintf("a,b\n1,2\n")));
            crlf = double(char(sprintf("a,b\r\n1,2\r\n")));
            tc.verifyEqual(sha256TextFile_(tc.writeBytes(tc.Dir, "x.csv", crlf)), ...
                tc.ref(lf));
        end

        function test_contentChange_changesHash(tc)
            a = sha256TextFile_(tc.writeBytes(tc.Dir, "a.csv", double(char(sprintf("a,b\n1,2\n")))));
            b = sha256TextFile_(tc.writeBytes(tc.Dir, "b.csv", double(char(sprintf("a,b\n1,3\n")))));
            tc.verifyNotEqual(a, b);
        end

        function test_loneCarriageReturn_isKept(tc)
            % Only CRLF pairs are normalized; a lone CR is data.
            a = sha256TextFile_(tc.writeBytes(tc.Dir, "a.csv", [97 13 98]));
            tc.verifyEqual(a, tc.ref([97 13 98]));
        end

        function test_emptyFile(tc)
            tc.verifyEqual(sha256TextFile_(tc.writeBytes(tc.Dir, "e.csv", [])), ...
                tc.ref(uint8([])));
        end

        function test_missingFile_errors(tc)
            tc.verifyError(@() sha256TextFile_(fullfile(tc.Dir, "nope.csv")), ...
                "emk:rp09:sha256TextFile:cannotOpen");
        end

        function test_lockTemplate_pinsNormalizedHashOfFrozenFile(tc)
            lock = jsondecode(fileread(fullfile(tc.Root, "repro", "rp09_qed", "lock_template.json")));
            frozen = fullfile(tc.Root, "data", "benchmark", "chembl_oral_drugs.csv");
            tc.assertTrue(isfile(frozen), "the frozen dataset is bundled (ADR-025)");
            tc.verifyEqual(upper(string(sha256TextFile_(frozen))), ...
                upper(string(lock.dataset.frozen_csv_sha256)));
        end

        function test_bundledDataset_hasLfLineEndings(tc)
            % RP10 hashes the raw bytes, so they must be the same everywhere.
            frozen = fullfile(tc.Root, "data", "benchmark", "chembl_oral_drugs.csv");
            tc.assertTrue(isfile(frozen));
            fid = fopen(frozen, "r");
            bytes = fread(fid, inf, "*uint8");
            fclose(fid);
            tc.verifyFalse(any(bytes == 13), "CR found in the bundled dataset");
        end

        function test_loader_readsTheBundledFile(tc)
            addpath(genpath(fullfile(tc.Root, "src")));
            tc.assertTrue(isfile(fullfile(tc.Root, "data", "benchmark", "chembl_oral_drugs.csv")));
            tbl = emk.dataset.chemblOralDrugs();
            tc.verifySize(tbl, [1893 3]);
        end

        function test_refresh_doesNotOverwriteTheBundledFile(tc)
            code = string(fileread(fullfile(tc.Root, "repro", "rp09_qed", "rp09_qed.m")));
            tc.verifyFalse(contains(code, "fileparts(FROZEN_DATASET_PATH)"), ...
                "a refresh must not write next to the bundled file");
            tc.verifySubstring(code, """refresh""");
        end

        function test_notices_stateTheDataLicense(tc)
            txt = string(fileread(fullfile(tc.Root, "THIRD_PARTY_NOTICES.md"), Encoding="UTF-8"));
            for s = ["data/benchmark/chembl_oral_drugs.csv", "CC BY-SA 3.0", ...
                    "ChEMBL_37", "10.1093/nar/gky1075"]
                tc.verifySubstring(txt, s);
            end
        end
    end
end
