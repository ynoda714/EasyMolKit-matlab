# d_sklearn_ridge.py  D-RP06: sklearn Ridge / fitrlinear least-squares parity
#
# Compares sklearn Ridge against the empirically validated fitrlinear(leastsquares)
# regularization mapping:
#
#   MATLAB fitrlinear: average loss + ridge penalty
#   sklearn Ridge:     ||y - Xw||^2 + alpha * ||w||^2  (no n-normalization)
#
# Configurations:
#   E1: sklearn Ridge(alpha=1.0)          -- sklearn default; equiv MATLAB Lambda ~= 1/n_train ~= 0.0019
#   E2: sklearn Ridge(alpha=n_train*L)    -- empirically parity-matched to fitrlinear(leastsquares, Lambda=L)
#
# The key parity check is E2 vs the exact centered Ridge reference.
#
# Receives from MATLAB (via pyrun exec pattern):
#   csv_path    : str   -- path to freesolv.csv
#   fold_json   : str   -- JSON with fold indices, 0-based, keys fold1_train/fold1_test ...
#   n_valid     : int   -- expected number of valid molecules
#   lambda_matlab : float -- MATLAB Lambda; Python derives alpha per fold as n_train * Lambda
#
# Returns: JSON string (result_json)
#
# Called via:
#   exec(open(script_path).read()); result_json = run_d(csv_path, fold_json, n_valid, lambda_matlab)

import json
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as rfg
from sklearn.linear_model import Ridge

RADIUS = 2
N_BITS = 2048


def run_d(csv_path, fold_json, n_valid, lambda_matlab):
    csv_path = str(csv_path)
    fold_json = str(fold_json)
    n_valid = int(n_valid)
    lambda_matlab = float(lambda_matlab)

    # --- Load and parse CSV ---
    df = pd.read_csv(csv_path)
    gen = rfg.GetMorganGenerator(radius=RADIUS, fpSize=N_BITS)

    valid_mols = []
    y_list = []

    # freesolv.csv column names: smiles, iupac, expt, calc
    # emk.dataset.freesolv() exposes DeltaG_exp = expt column
    smiles_col = None
    target_col = None
    for s in ["smiles", "SMILES"]:
        if s in df.columns:
            smiles_col = s
            break
    for t in ["expt", "DeltaG_exp"]:
        if t in df.columns:
            target_col = t
            break

    if smiles_col is None or target_col is None:
        return json.dumps({
            "success": False,
            "error": f"Could not find SMILES or target columns. Columns: {list(df.columns)}"
        })

    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row[smiles_col]))
        if mol is not None:
            valid_mols.append(mol)
            y_list.append(float(row[target_col]))

    if len(y_list) != n_valid:
        return json.dumps({
            "success": False,
            "error": f"n_valid mismatch: Python got {len(y_list)}, MATLAB expected {n_valid}"
        })

    # Batch ECFP4
    bitstrings = [gen.GetFingerprint(m).ToBitString() for m in valid_mols]
    bad = [i for i, s in enumerate(bitstrings) if len(s) != N_BITS]
    if bad:
        return json.dumps({
            "success": False,
            "error": f"Fingerprint length mismatch at indices {bad[:10]}"
        })
    X = np.array([[c == "1" for c in s] for s in bitstrings], dtype=np.float64)
    y = np.array(y_list, dtype=np.float64)

    # --- Parse fold indices ---
    folds = json.loads(fold_json)
    fold_count = sum(1 for k in folds if k.endswith("_train"))

    # E1: alpha=1.0 -- sklearn default; much less regularized than MATLAB Lambda=1.0.
    # E2: alpha = n_train*Lambda for each fold -- empirically parity-matched to
    #     MATLAB fitrlinear(Learner='leastsquares', Lambda=1.0, FitBias=true).
    configs = [
        {"label": "E1_sklearn_alpha1p0", "alpha_mode": "fixed_1p0"},
        {"label": "E2_sklearn_alpha_equiv", "alpha_mode": "match_matlab_lambda"},
    ]

    exp_results = []
    for cfg in configs:
        fold_rmses = []
        alpha_per_fold = []
        for k in range(1, fold_count + 1):
            tr = np.array(folds[f"fold{k}_train"], dtype=int)
            te = np.array(folds[f"fold{k}_test"], dtype=int)
            if cfg["alpha_mode"] == "fixed_1p0":
                alpha = 1.0
            else:
                alpha = len(tr) * lambda_matlab
            alpha_per_fold.append(float(alpha))
            ridge = Ridge(alpha=alpha, fit_intercept=True)
            ridge.fit(X[tr], y[tr])
            pred = ridge.predict(X[te])
            fold_rmses.append(float(np.sqrt(np.mean((y[te] - pred) ** 2))))

        exp_results.append({
            "label":         cfg["label"],
            "alpha":         float(np.mean(alpha_per_fold)),
            "alpha_per_fold": alpha_per_fold,
            "rmse_per_fold": fold_rmses,
            "rmse_mean":     float(np.mean(fold_rmses)),
            "rmse_std":      float(np.std(fold_rmses, ddof=1)),
        })

    return json.dumps({
        "success":       True,
        "n_valid":       n_valid,
        "lambda_matlab": lambda_matlab,
        "results":       exp_results,
    })
