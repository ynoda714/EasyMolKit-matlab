classdef TestExpandUseCases < matlab.unittest.TestCase
% TestExpandUseCases  Unit tests for src/+emk/+setup/expandUseCases.m
%
% Coverage:
%   TC1: no cfg.useCase -> cfg unchanged
%   TC2: existing groups (qsar, bio, ml, nlp) expand as documented
%   TC3: ADR-020 -- useCase.repro expands to the RP library set, in install order
%   TC4: all groups false -> no optionalLibraries are enabled
%
% Run with:
%   addpath(genpath("src")); addpath(genpath("tests"));
%   results = run(TestExpandUseCases);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Test)

        function test_noUseCase_returnsUnchanged(tc)
            cfg = struct("a", 1);
            tc.verifyEqual(emk.setup.expandUseCases(cfg), cfg);
        end

        function test_existingGroups_expand(tc)
            cfg.useCase = struct("qsar", true, "bio", true, "ml", true, "nlp", true);
            out = emk.setup.expandUseCases(cfg);
            for nm = ["pubchempy", "mordred", "biopython", "torch", ...
                    "torch_geometric", "transformers", "datasets"]
                tc.verifyTrue(out.optionalLibraries.(nm), nm + " must be enabled");
            end
        end

        function test_repro_expandsToReproSet(tc)
            cfg.useCase = struct("repro", true);
            out = emk.setup.expandUseCases(cfg);
            names = string(fieldnames(out.optionalLibraries))';
            expected = ["scipy", "pandas", "scikit_learn", "shap", "onnx", ...
                "onnxscript", "torch", "torch_geometric", "transformers", ...
                "datasets"];
            tc.verifyEqual(names, expected, ...
                "repro must enable exactly the RP set, in install order " + ...
                "(torch before torch_geometric)");
            for nm = expected
                tc.verifyTrue(out.optionalLibraries.(nm), nm + " must be true");
            end
        end

        function test_allFalse_enablesNothing(tc)
            cfg.useCase = struct("qsar", false, "bio", false, "ml", false, ...
                "nlp", false, "repro", false);
            out = emk.setup.expandUseCases(cfg);
            tc.verifyFalse(isfield(out, "optionalLibraries") && ...
                any(structfun(@(x) islogical(x) && x, out.optionalLibraries)));
        end

    end
end
