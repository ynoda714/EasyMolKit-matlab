% diag1_matlab_forward.m  -- Section 9 Step 1: layer-wise forward output export
%
% Initialises GCN with seed=42 (no BN, no GPU), runs a single forward pass on
% molecules(1), and writes per-layer summary statistics + weights to JSON.
% Python counterpart: diag1_python_forward.py loads the JSON and compares outputs.
%
% Output: <latest_rp03_gnn_matlab_run>/diag1_forward.json
%
% Run: Ctrl+Enter from project root in MATLAB.

thisDir = fileparts(mfilename("fullpath"));
if ~isempty(thisDir); cd(fullfile(thisDir, "..", "..")); end
addpath(genpath("src"));

% --- Find latest rp03_gnn_matlab run that has featurized.json ---
rp03Runs = dir(fullfile("result", "runs", "*rp03_gnn_matlab*"));
if isempty(rp03Runs)
    error("emk:diag1:noRun", ...
        "No rp03_gnn_matlab run found. Run rp03_gnn_matlab.m Sections 0-2 first.");
end
[~, si]  = sort([rp03Runs.datenum], "descend");
runDir   = fullfile(pwd(), "result", "runs", rp03Runs(si(1)).name);
featPath = fullfile(runDir, "featurized.json");
if ~isfile(featPath)
    error("emk:diag1:noFeat", "featurized.json not found in %s", runDir);
end
data      = jsondecode(fileread(featPath));
molecules = data.molecules;
logInfo("Loaded %d molecules from: %s", numel(molecules), featPath);

% --- Init model: Kaiming normal, seed=42, CPU, no BN ---
IN_CH  = 25;
HIDDEN = 128;
SEED   = 42;
model  = d1_initModel(IN_CH, HIDDEN, SEED);

% --- Prepare single-molecule tensors (B=1, exact atom count, no padding) ---
mol = molecules(1);
N   = size(mol.x, 1);
x_s = single(mol.x);                      % N x 25
a_s = d1_normalizeAdj(single(mol.adj));   % N x N

X_b = dlarray(reshape(x_s, N, IN_CH, 1));  % N x 25 x 1
A_b = dlarray(reshape(a_s, N, N,    1));    % N x N  x 1
m_b = ones(N, 1, 1, 'single');             % N x 1  x 1 (all valid, no padding)

% --- Step-by-step forward (no BN, dropout=0) ---
H1c = d1_gcnConv(A_b, X_b, model.W1, model.b1);  % N x 128 x 1, pre-ReLU
H1  = relu(H1c);                                   % post-ReLU

H2c = d1_gcnConv(A_b, H1, model.W2, model.b2);
H2  = relu(H2c);

H3c = d1_gcnConv(A_b, H2, model.W3, model.b3);
H3  = relu(H3c);

pool    = d1_globalMeanPool(H3, m_b);              % 1 x 128
fc1_pre = pool * model.Wfc1 + model.bfc1;          % 1 x 64
fc1     = relu(fc1_pre);
logit   = fc1 * model.Wfc2 + model.bfc2;           % 1 x 1

% --- Per-layer summary statistics ---
stats_matlab = struct();
stats_matlab.H1_conv  = d1_stats(H1c);
stats_matlab.H1_relu  = d1_stats(H1);
stats_matlab.H2_conv  = d1_stats(H2c);
stats_matlab.H2_relu  = d1_stats(H2);
stats_matlab.H3_conv  = d1_stats(H3c);
stats_matlab.H3_relu  = d1_stats(H3);
stats_matlab.pool     = d1_stats(pool);
stats_matlab.fc1_pre  = d1_stats(fc1_pre);
stats_matlab.fc1_relu = d1_stats(fc1);
stats_matlab.logit    = double(extractdata(logit));

% --- Export weights in MATLAB shape [in x out] (no transpose needed for H @ W) ---
weights = struct(...
    "W1",   double(extractdata(model.W1)),   "b1",   double(extractdata(model.b1)),   ...
    "W2",   double(extractdata(model.W2)),   "b2",   double(extractdata(model.b2)),   ...
    "W3",   double(extractdata(model.W3)),   "b3",   double(extractdata(model.b3)),   ...
    "Wfc1", double(extractdata(model.Wfc1)), "bfc1", double(extractdata(model.bfc1)), ...
    "Wfc2", double(extractdata(model.Wfc2)), "bfc2", double(extractdata(model.bfc2)));

mol_out  = struct("x", double(mol.x), "adj", double(mol.adj), ...
                  "n_atoms", N, "smiles", mol.smiles);

out      = struct("weights", weights, "stats_matlab", stats_matlab, "mol", mol_out);
outPath  = fullfile(runDir, "diag1_forward.json");
fid = fopen(outPath, "w", "n", "UTF-8");
fprintf(fid, "%s\n", jsonencode(out));
fclose(fid);

logInfo("Saved: %s", outPath);
logInfo("Molecule: %s  (N=%d atoms)", mol.smiles, N);
logInfo("H1_conv  max_abs=%.4f  mean_abs=%.4f  std=%.4f", ...
    stats_matlab.H1_conv.max_abs, stats_matlab.H1_conv.mean_abs, stats_matlab.H1_conv.std_val);
logInfo("H2_conv  max_abs=%.4f  mean_abs=%.4f  std=%.4f", ...
    stats_matlab.H2_conv.max_abs, stats_matlab.H2_conv.mean_abs, stats_matlab.H2_conv.std_val);
logInfo("H3_conv  max_abs=%.4f  mean_abs=%.4f  std=%.4f", ...
    stats_matlab.H3_conv.max_abs, stats_matlab.H3_conv.mean_abs, stats_matlab.H3_conv.std_val);
logInfo("pool     max_abs=%.4f  mean_abs=%.4f", ...
    stats_matlab.pool.max_abs, stats_matlab.pool.mean_abs);
logInfo("logit    %.6f", stats_matlab.logit);
logInfo("Next: python diag1_python_forward.py --json %s", outPath);


% ===========================================================================
% Local functions  (script-local; requires MATLAB R2016b+)
% ===========================================================================

function model = d1_initModel(in_ch, hidden, seed)
rng(seed);
mkW = @(r, c) dlarray(randn(r, c, 'single') * sqrt(2 / r));
mkB = @(c)    dlarray(zeros(1, c, 'single'));
model.W1   = mkW(in_ch, hidden);
model.b1   = mkB(hidden);
model.W2   = mkW(hidden, hidden);
model.b2   = mkB(hidden);
model.W3   = mkW(hidden, hidden);
model.b3   = mkB(hidden);
model.Wfc1 = mkW(hidden, hidden / 2);
model.bfc1 = mkB(hidden / 2);
model.Wfc2 = mkW(hidden / 2, 1);
model.bfc2 = mkB(1);
end


function A_norm = d1_normalizeAdj(adj)
% D^{-1/2}(A+I)D^{-1/2}, same formula as normalizeAdj_plain in core.
A_hat  = double(adj) + eye(size(adj, 1));
d      = sum(A_hat, 2);
d_inv  = 1 ./ sqrt(d + 1e-8);
A_norm = single((d_inv .* A_hat) .* d_inv');
end


function H = d1_gcnConv(A, X, W, b)
% Batched GCN conv via pagemtimes (same logic as gcnConvBatch in core).
% size(AXd, 3) returns 1 for 2D arrays -- handles B=1 where MATLAB drops
% trailing singleton dimension from size() output.
AX   = pagemtimes(A, X);
AXd  = extractdata(AX);             % plain array
N    = size(AXd, 1);
Fin  = size(AXd, 2);
B    = size(AXd, 3);                % 1 for 2D (B=1 case)
Fout = size(extractdata(W), 2);
H    = reshape(AX, N * B, Fin) * W + b;
H    = reshape(H, N, Fout, B);
end


function g = d1_globalMeanPool(H, mask)
% Masked mean pool: N x F x B -> B x F (same logic as globalMeanPoolBatch).
g  = sum(H .* mask, 1) ./ max(sum(mask, 1), single(1));
Hd = extractdata(H);
F  = size(Hd, 2);
B  = size(Hd, 3);    % 1 for 2D (B=1 case)
g  = reshape(g, F, B)';            % B x F
end


function s = d1_stats(H)
d = double(extractdata(H(:)));
s.max_abs  = max(abs(d));
s.mean_abs = mean(abs(d));
s.mean_val = mean(d);
s.std_val  = std(d);
end
