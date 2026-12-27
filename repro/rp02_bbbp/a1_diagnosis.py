"""a1_diagnosis.py  A1 audit: AUC gap diagnosis (RP02 vs RP05)

Diagnoses the +0.027 AUC gap between:
  RP02: MATLAB fitclinear (Lambda=1/n) + cvpartition(seed=42)  -> AUC=0.8826
  RP05: sklearn LR (C=1.0, lbfgs)     + StratifiedKFold(seed=42) -> AUC=0.9096

Theory: Lambda=1/n in fitclinear corresponds to C=1.0 in sklearn LR, so
regularization strength should be identical. Four experiments decompose the gap:

  E1  RP05 reproduction : sklearn LR C=1.0, StratifiedKFold(seed=42)
  E2  Fold variance     : sklearn LR C=1.0, StratifiedKFold seeds 0-9
  E3  C grid search     : C=[0.01..10], StratifiedKFold(seed=42)
  E4  MATLAB folds      : sklearn LR C=1.0, MATLAB cvpartition indices

Gap decomposition (requires E4):
  solver_contribution = E4_mean - RP02_mean   (same folds, different solver)
  fold_contribution   = E1_mean - E4_mean     (same solver, different folds)
"""

import json
import numpy as np
import pandas as pd
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as rfg
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.metrics import roc_auc_score


def _load_ecfp4(csv_path, radius=2, n_bits=2048):
    """Load BBBP CSV, compute ECFP4. Returns (X, y)."""
    df = pd.read_csv(csv_path)
    smiles_col = "smiles" if "smiles" in df.columns else "SMILES"
    label_col  = "p_np"   if "p_np"   in df.columns else "BBB"

    valid = np.array([Chem.MolFromSmiles(str(s)) is not None for s in df[smiles_col]])
    df    = df[valid].reset_index(drop=True)

    gen  = rfg.GetMorganGenerator(radius=radius, fpSize=n_bits)
    mols = [Chem.MolFromSmiles(str(s)) for s in df[smiles_col]]
    X    = np.array([gen.GetFingerprintAsNumPy(m) for m in mols], dtype="float64")
    y    = df[label_col].values.astype(int)
    return X, y


def _lr(C=1.0):
    return LogisticRegression(C=C, solver="lbfgs", max_iter=2000)


def run_a1_diagnosis(csv_path, matlab_fold_path=None):
    """Run all experiments and return JSON string.

    Args:
        csv_path:         Path to data/benchmark/bbbp.csv.
        matlab_fold_path: Path to matlab_folds.json (0-indexed fold indices
                          exported from MATLAB cvpartition). None to skip E4.
    """
    X, y = _load_ecfp4(csv_path)
    out = {
        "n_valid":   int(len(y)),
        "n_bbb_pos": int(y.sum()),
        "n_bbb_neg": int((y == 0).sum()),
    }

    # E1: reproduce RP05
    skf42  = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    e1     = cross_val_score(_lr(1.0), X, y, cv=skf42, scoring="roc_auc")
    out["E1_rp05_repro"] = {
        "desc":  "sklearn LR C=1.0, StratifiedKFold seed=42 (RP05 repro)",
        "folds": e1.tolist(),
        "mean":  float(e1.mean()),
        "std":   float(e1.std()),
    }

    # E2: fold variance (natural spread across seeds)
    e2_means = []
    for s in range(10):
        skf  = StratifiedKFold(n_splits=5, shuffle=True, random_state=s)
        aucs = cross_val_score(_lr(1.0), X, y, cv=skf, scoring="roc_auc")
        e2_means.append(float(aucs.mean()))
    out["E2_fold_variance"] = {
        "desc":        "sklearn LR C=1.0, StratifiedKFold seeds 0-9",
        "auc_by_seed": e2_means,
        "mean":        float(np.mean(e2_means)),
        "std":         float(np.std(e2_means)),
        "min":         float(np.min(e2_means)),
        "max":         float(np.max(e2_means)),
    }

    # E3: regularization strength search
    c_grid = [0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
    e3_rows = []
    for C in c_grid:
        skf  = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        aucs = cross_val_score(_lr(C), X, y, cv=skf, scoring="roc_auc")
        e3_rows.append({"C": C, "mean": float(aucs.mean()), "std": float(aucs.std())})
    best = max(e3_rows, key=lambda r: r["mean"])
    out["E3_C_grid"] = {
        "desc":     "sklearn LR, C in [0.01..10], StratifiedKFold seed=42",
        "results":  e3_rows,
        "best_C":   best["C"],
        "best_auc": best["mean"],
    }

    # E4: MATLAB fold indices (isolates solver contribution)
    if matlab_fold_path and Path(str(matlab_fold_path)).exists():
        with open(str(matlab_fold_path)) as f:
            fold_data = json.load(f)
        e4_aucs = []
        for k in range(1, 6):
            tr   = np.array(fold_data[f"fold{k}_train"], dtype=int)
            te   = np.array(fold_data[f"fold{k}_test"],  dtype=int)
            prob = _lr(1.0).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
            e4_aucs.append(float(roc_auc_score(y[te], prob)))
        out["E4_matlab_folds"] = {
            "desc":  "sklearn LR C=1.0, MATLAB cvpartition fold indices",
            "folds": e4_aucs,
            "mean":  float(np.mean(e4_aucs)),
            "std":   float(np.std(e4_aucs)),
        }
    else:
        out["E4_matlab_folds"] = {
            "desc": "Skipped: matlab_fold_path not provided or not found",
            "mean": None,
        }

    return json.dumps(out, indent=2)


# CLI usage (not via MATLAB pyrun):
#   python repro/rp02_bbbp/a1_diagnosis.py <csv_path> [<fold_json_path>]
