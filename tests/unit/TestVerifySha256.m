classdef TestVerifySha256 < matlab.unittest.TestCase
% TestVerifySha256  Unit tests for src/+emk/+setup/verifySha256.m
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestVerifySha256);
%
% No Python, RDKit or network access is needed.

    properties (Constant)
        % SHA-256 of the three bytes "abc"
        AbcHash = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    end

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Access = private)
        function f = writeTemp(tc, bytes)
            f = string(tempname) + ".bin";
            fid = fopen(f, "w");
            fwrite(fid, bytes, "uint8");
            fclose(fid);
            tc.addTeardown(@() delete(f));
        end
    end

    methods (Test)
        function test_match_returnsTrue(tc)
            f = tc.writeTemp(uint8('abc'));
            tf = emk.setup.verifySha256(f, tc.AbcHash);
            tc.verifyClass(tf, "logical");
            tc.verifySize(tf, [1 1]);
            tc.verifyTrue(tf);
        end

        function test_match_isCaseInsensitive(tc)
            f = tc.writeTemp(uint8('abc'));
            tc.verifyTrue(emk.setup.verifySha256(f, upper(tc.AbcHash)));
        end

        function test_mismatch_returnsFalse(tc)
            f = tc.writeTemp(uint8('abd'));
            tc.verifyFalse(emk.setup.verifySha256(f, tc.AbcHash));
        end

        function test_emptyFile_knownHash(tc)
            f = tc.writeTemp(uint8([]));
            empty = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";
            tc.verifyTrue(emk.setup.verifySha256(f, empty));
        end

        function test_binaryFile_allByteValues(tc)
            % 256 bytes 0..255; hash computed independently with Python hashlib
            f = tc.writeTemp(uint8(0:255));
            expected = "40aff2e9d2d8922e47afd4648e6967497158785fbd1da870e7110266bf944880";
            tc.verifyTrue(emk.setup.verifySha256(f, expected));
        end

        function test_missingFile_errors(tc)
            tc.verifyError(@() emk.setup.verifySha256( ...
                string(tempname) + "_nofile.bin", tc.AbcHash), ...
                "emk:setup:verifySha256:fileNotFound");
        end

        function test_badExpectedFormat_errors(tc)
            f = tc.writeTemp(uint8('abc'));
            tc.verifyError(@() emk.setup.verifySha256(f, "not-a-hash"), ...
                "emk:setup:verifySha256:invalidHash");
        end

        function test_expectedWithWhitespace_isTrimmed(tc)
            f = tc.writeTemp(uint8('abc'));
            tc.verifyTrue(emk.setup.verifySha256(f, "  " + tc.AbcHash + newline));
        end
    end
end
