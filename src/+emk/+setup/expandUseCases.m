function cfg = expandUseCases(cfg)
% expandUseCases  Expand cfg.useCase.* group flags into cfg.optionalLibraries.*.
%
%   cfg = emk.setup.expandUseCases(cfg)
%
%   Translates high-level use-case toggles set in main_emk.m into the
%   individual cfg.optionalLibraries.* flags consumed by install() and
%   installOnline().  Called automatically by both install functions before
%   the optional library install loop.
%
%   Use-case groups and the libraries they activate:
%
%     useCase.qsar    -> pubchempy, mordred
%     useCase.bio     -> biopython
%     useCase.ml      -> torch (CPU-only), torch_geometric
%     useCase.nlp     -> transformers, datasets
%     useCase.repro   -> scipy, pandas, scikit_learn, shap, onnx, onnxscript,
%                        torch, torch_geometric, transformers, datasets (ADR-020;
%                        everything RP02-RP08 need; torch comes before
%                        torch_geometric)
%
%   Arguments:
%     cfg (struct) - config struct from emkLoadConfig(). Must contain cfg.useCase.
%                   When cfg.useCase is absent the struct is returned unchanged.
%
%   Returns:
%     cfg (struct) - same struct with cfg.optionalLibraries.* merged in.
%
%   See also: emk.setup.install, emk.setup.installOnline

    if ~isfield(cfg, "useCase")
        return;
    end

    uc = cfg.useCase;

    if isfield(uc, "qsar") && uc.qsar
        cfg.optionalLibraries.pubchempy = true;
        cfg.optionalLibraries.mordred   = true;
    end

    if isfield(uc, "repro") && uc.repro
        for lib = ["scipy", "pandas", "scikit_learn", "shap", "onnx", ...
                "onnxscript", "torch", "torch_geometric", "transformers", ...
                "datasets"]
            cfg.optionalLibraries.(lib) = true;
        end
    end

    if isfield(uc, "bio") && uc.bio
        cfg.optionalLibraries.biopython = true;
    end

    if isfield(uc, "ml") && uc.ml
        cfg.optionalLibraries.torch           = true;
        cfg.optionalLibraries.torch_geometric = true;
    end

    if isfield(uc, "nlp") && uc.nlp
        cfg.optionalLibraries.transformers = true;
        cfg.optionalLibraries.datasets     = true;
    end

end
