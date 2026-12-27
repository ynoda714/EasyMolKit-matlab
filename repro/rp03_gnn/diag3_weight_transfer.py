"""
diag3_weight_transfer.py -- Section 9 Step 3: MATLAB weights -> Python inference AUC.

For each fold, loads best_weights_fold{k}.json saved by rp03_gnn_matlab_core.m,
runs Python inference (numpy, no BN, same formula as diag1_python_forward.py),
and computes test-fold AUC.

Judgement:
  AUC_py < 0.60   -> weights are poor  (learning failure / BN absence is root cause)
  0.60-0.75       -> partial (mixed inference bug + learning failure); proceed to Step 2
  AUC_py > 0.75   -> MATLAB inference has a bug (weights are valid, forward is wrong)

Usage:
    python diag3_weight_transfer.py --run-dir <rp03_gnn_matlab_run_dir>
                                    [--fold-json <outer_fold_indices.json>]
                                    [--feat-json <featurized.json>]

If --fold-json is omitted, the script auto-searches result/runs/*rp02_bbbp* from
the project root (two levels up from this script's directory).
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def normalize_adj(adj: np.ndarray) -> np.ndarray:
    """D^{-1/2}(A+I)D^{-1/2} -- identical to normalizeAdj_plain in core.m."""
    A_hat = adj + np.eye(adj.shape[0])
    d = A_hat.sum(axis=1)
    d_inv = 1.0 / np.sqrt(d + 1e-8)
    return (d_inv[:, None] * A_hat) * d_inv[None, :]


def gcn_forward_matlab_style(x, adj_norm, w):
    """
    MATLAB-compatible GCN forward (no BN, dropout=0).
    W shape [in, out] (MATLAB convention) -> use H @ W, not H @ W.T.
    """
    H = adj_norm @ x    @ w["W1"] + w["b1"].squeeze()
    H = np.maximum(H, 0.0)
    H = adj_norm @ H    @ w["W2"] + w["b2"].squeeze()
    H = np.maximum(H, 0.0)
    H = adj_norm @ H    @ w["W3"] + w["b3"].squeeze()
    H = np.maximum(H, 0.0)
    g = H.mean(axis=0)                                          # GlobalMeanPool
    g = np.maximum(g @ w["Wfc1"] + w["bfc1"].squeeze(), 0.0)  # FC1 + ReLU
    return float((g @ w["Wfc2"] + w["bfc2"].squeeze()).squeeze())  # logit scalar


def roc_auc(scores, labels):
    """Trapezoidal ROC-AUC."""
    labels = np.asarray(labels, dtype=float)
    scores = np.asarray(scores, dtype=float)
    if len(np.unique(labels)) < 2:
        return 0.5
    order = np.argsort(scores)[::-1]
    srt = labels[order]
    n_pos = (labels == 1).sum()
    n_neg = (labels == 0).sum()
    tpr = np.concatenate([[0.0], np.cumsum(srt == 1) / n_pos])
    fpr = np.concatenate([[0.0], np.cumsum(srt == 0) / n_neg])
    return float(np.trapz(tpr, fpr))


def find_latest_run(root: Path, pattern: str) -> Path | None:
    candidates = sorted(
        (root / "result" / "runs").glob(pattern),
        key=lambda p: p.stat().st_mtime, reverse=True
    )
    return candidates[0] if candidates else None


def load_weights(path: Path) -> dict:
    with path.open() as f:
        raw = json.load(f)
    return {k: np.array(v, dtype=np.float64) for k, v in raw.items()}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True,
                        help="Path to rp03_gnn_matlab run dir containing "
                             "best_weights_fold*.json and featurized.json")
    parser.add_argument("--fold-json", default=None,
                        help="Path to outer_fold_indices.json (auto-searched if omitted)")
    parser.add_argument("--feat-json", default=None,
                        help="Path to featurized.json (defaults to <run-dir>/featurized.json)")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    if not run_dir.exists():
        print(f"ERROR: run-dir not found: {run_dir}", file=sys.stderr)
        return 1

    # featurized.json
    feat_path = Path(args.feat_json) if args.feat_json else run_dir / "featurized.json"
    if not feat_path.exists():
        print(f"ERROR: featurized.json not found: {feat_path}", file=sys.stderr)
        return 1
    with feat_path.open() as f:
        feat_data = json.load(f)
    molecules = feat_data["molecules"]
    print(f"Loaded {len(molecules)} molecules from {feat_path.name}")

    # outer_fold_indices.json
    if args.fold_json:
        fold_path = Path(args.fold_json)
    else:
        project_root = Path(__file__).parent.parent.parent
        rp02_run = find_latest_run(project_root, "*rp02_bbbp*")
        if rp02_run is None:
            print("ERROR: outer_fold_indices.json not found. "
                  "Pass --fold-json explicitly.", file=sys.stderr)
            return 1
        fold_path = rp02_run / "outer_fold_indices.json"
    if not fold_path.exists():
        print(f"ERROR: fold indices not found: {fold_path}", file=sys.stderr)
        return 1
    with fold_path.open() as f:
        fold_idx = json.load(f)
    print(f"Loaded fold indices from {fold_path.name}")

    # Precompute adj_norm and labels
    labels = np.array([float(m["label"]) for m in molecules])
    adj_norms = []
    xs = []
    for m in molecules:
        x   = np.array(m["x"],   dtype=np.float64)
        adj = np.array(m["adj"], dtype=np.float64)
        xs.append(x)
        adj_norms.append(normalize_adj(adj))

    # Per-fold inference
    n_fold = sum(1 for k in fold_idx if k.endswith("_test"))
    print()
    print(f"Running Python inference with MATLAB-trained weights ({n_fold} folds) ...")
    print()

    fold_aucs = []
    for k in range(1, n_fold + 1):
        wpath = run_dir / f"best_weights_fold{k}.json"
        if not wpath.exists():
            print(f"  [Fold {k}] SKIP -- {wpath.name} not found "
                  f"(run rp03_gnn_matlab.m first to generate weights)")
            continue

        w      = load_weights(wpath)
        te_idx = [int(i) for i in fold_idx[f"fold{k}_test"]]  # 0-based

        scores = [gcn_forward_matlab_style(xs[i], adj_norms[i], w) for i in te_idx]
        # convert logits to probabilities for display (AUC uses raw scores)
        probs  = [1.0 / (1.0 + np.exp(-s)) for s in scores]
        auc    = roc_auc(scores, labels[te_idx])
        fold_aucs.append(auc)
        print(f"  Fold {k}: test_AUC={auc:.4f}  "
              f"(n_test={len(te_idx)}  "
              f"score_range=[{min(scores):.3f}, {max(scores):.3f}])")

    if not fold_aucs:
        print("No weight files found. Run rp03_gnn_matlab.m Section 3 first.")
        return 1

    cv_auc = float(np.mean(fold_aucs))
    cv_std = float(np.std(fold_aucs, ddof=1)) if len(fold_aucs) > 1 else 0.0

    print()
    print(f"Python inference AUC CV = {cv_auc:.4f} +/- {cv_std:.4f}"
          f"  (from {len(fold_aucs)}/{n_fold} folds)")
    print()
    print("Judgement:")
    if cv_auc > 0.75:
        print(f"  ==> AUC {cv_auc:.4f} > 0.75 : MATLAB inference PATH has a bug.")
        print("      The trained weights are valid; the forward/inference code in MATLAB")
        print("      is producing wrong outputs. Check gcnForwardBatch / evalAUCBatch.")
    elif cv_auc >= 0.60:
        print(f"  ==> AUC {cv_auc:.4f} in [0.60, 0.75] : mixed problem.")
        print("      Possible inference bug AND learning failure. Proceed to Step 2")
        print("      (loss/gradient comparison) for further decomposition.")
    else:
        print(f"  ==> AUC {cv_auc:.4f} < 0.60 : weights are poor.")
        print("      Learning is failing (BN absence or other learning-dynamics issue).")
        print("      Inference path appears correct; root cause is training, not forward pass.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
