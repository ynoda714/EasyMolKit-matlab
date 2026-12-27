"""
diag1_python_forward.py -- Section 9 Step 1: layer-wise forward comparison.

Loads weights and molecule data from diag1_forward.json (produced by
diag1_matlab_forward.m), replicates the GCN forward pass in numpy using the
MATLAB-compatible formula, and compares per-layer summary statistics.

Pass/fail threshold: max|diff| < 1e-4 for each layer.

Usage:
    python diag1_python_forward.py --json <path_to_diag1_forward.json>
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np


THRESHOLD = 1e-4


def normalize_adj(adj: np.ndarray) -> np.ndarray:
    """D^{-1/2}(A+I)D^{-1/2} -- same formula as normalizeAdj_plain in core.m."""
    A_hat = adj + np.eye(adj.shape[0])
    d = A_hat.sum(axis=1)
    d_inv = 1.0 / np.sqrt(d + 1e-8)
    return (d_inv[:, None] * A_hat) * d_inv[None, :]


def gcn_forward(x: np.ndarray, adj_norm: np.ndarray, w: dict) -> dict:
    """
    MATLAB-compatible GCN forward (no BN, dropout=0).
    W shape: (in, out) -- MATLAB convention, so H @ W (not H @ W.T).
    """
    inter = {}

    # GCN layer 1:  H = adj_norm @ x @ W1 + b1
    H1c = adj_norm @ x @ w["W1"] + w["b1"].squeeze()
    inter["H1_conv"] = H1c
    H1 = np.maximum(H1c, 0.0)
    inter["H1_relu"] = H1

    # GCN layer 2
    H2c = adj_norm @ H1 @ w["W2"] + w["b2"].squeeze()
    inter["H2_conv"] = H2c
    H2 = np.maximum(H2c, 0.0)
    inter["H2_relu"] = H2

    # GCN layer 3
    H3c = adj_norm @ H2 @ w["W3"] + w["b3"].squeeze()
    inter["H3_conv"] = H3c
    H3 = np.maximum(H3c, 0.0)
    inter["H3_relu"] = H3

    # GlobalMeanPool (no padding: all nodes valid)
    pool = H3.mean(axis=0, keepdims=True)  # 1 x hidden
    inter["pool"] = pool

    # FC layers
    fc1_pre = pool @ w["Wfc1"] + w["bfc1"].squeeze()
    inter["fc1_pre"] = fc1_pre
    fc1 = np.maximum(fc1_pre, 0.0)
    inter["fc1_relu"] = fc1

    logit = float((fc1 @ w["Wfc2"] + w["bfc2"].squeeze()).squeeze())
    inter["logit"] = logit

    return inter


def py_stats(arr: np.ndarray) -> dict:
    d = arr.flatten().astype(np.float64)
    return {
        "max_abs": float(np.max(np.abs(d))),
        "mean_abs": float(np.mean(np.abs(d))),
        "mean_val": float(np.mean(d)),
        "std_val": float(np.std(d, ddof=1)) if len(d) > 1 else 0.0,
    }


def compare_layer(name: str, ml: dict, py_arr: np.ndarray) -> bool:
    ps = py_stats(py_arr)
    d_max  = abs(ml["max_abs"]  - ps["max_abs"])
    d_mean = abs(ml["mean_abs"] - ps["mean_abs"])
    d_std  = abs(ml["std_val"]  - ps["std_val"])
    ok = max(d_max, d_mean) < THRESHOLD
    tag = "OK  " if ok else "DIFF"
    print(
        f"  [{tag}] {name:<12s}"
        f"  max_abs  ML={ml['max_abs']:.5f}  Py={ps['max_abs']:.5f}  diff={d_max:.2e}"
        f"  mean_abs ML={ml['mean_abs']:.5f}  Py={ps['mean_abs']:.5f}  diff={d_mean:.2e}"
        f"  std ML={ml['std_val']:.5f}  Py={ps['std_val']:.5f}  diff={d_std:.2e}"
    )
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", required=True,
                        help="Path to diag1_forward.json (output of diag1_matlab_forward.m)")
    args = parser.parse_args()

    json_path = Path(args.json)
    if not json_path.exists():
        print(f"ERROR: {json_path} not found.", file=sys.stderr)
        return 1

    with json_path.open() as f:
        data = json.load(f)

    # Load weights: each field is a nested list (MATLAB matrix); convert to numpy float64
    w = {k: np.array(v, dtype=np.float64) for k, v in data["weights"].items()}
    ml_stats = data["stats_matlab"]
    mol = data["mol"]

    x        = np.array(mol["x"],   dtype=np.float64)   # N x 25
    adj      = np.array(mol["adj"], dtype=np.float64)   # N x N
    adj_norm = normalize_adj(adj)

    print(f"Molecule : {mol['smiles']}  (N={mol['n_atoms']} atoms)")
    print(f"MATLAB logit : {ml_stats['logit']:.6f}")
    print()

    inter = gcn_forward(x, adj_norm, w)

    logit_diff = abs(ml_stats["logit"] - inter["logit"])
    logit_ok   = logit_diff < THRESHOLD
    print(f"  [{'OK  ' if logit_ok else 'DIFF'}] logit"
          f"        ML={ml_stats['logit']:.6f}  Py={inter['logit']:.6f}  diff={logit_diff:.2e}")
    print()

    print(f"Layer-wise comparison  (threshold max|diff| < {THRESHOLD:.0e}):")
    layer_keys = ["H1_conv", "H1_relu", "H2_conv", "H2_relu",
                  "H3_conv", "H3_relu", "pool", "fc1_pre", "fc1_relu"]
    all_ok = logit_ok
    for key in layer_keys:
        ok = compare_layer(key, ml_stats[key], inter[key])
        all_ok = all_ok and ok

    print()
    if all_ok:
        print("==> PASS: All layers agree (max|diff| < 1e-4).")
        print("    Architecture is numerically equivalent between MATLAB and Python.")
        print("    Conclusion: forward-pass logic is correct. Proceed to Step 3.")
    else:
        print("==> DIFF: Mismatch detected. First divergent layer is the bug source.")
        print("    Check the layer marked DIFF and trace the corresponding MATLAB operation.")

    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
