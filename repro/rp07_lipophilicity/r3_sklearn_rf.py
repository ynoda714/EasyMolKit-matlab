# r3_sklearn_rf.py  R3-RP07: sklearn RF max_features decomposition
#
# Uses the exact MATLAB-exported X/y matrices and fold indices so the
# sklearn comparison cannot drift due to independent CSV parsing or SMILES
# validity decisions.

import json
import numpy as np
from sklearn.ensemble import RandomForestRegressor

N_TREES = 100
RANDOM_STATE = 42


def run_r3(x_csv_path, y_csv_path, fold_json, meta_json):
    try:
        x_csv_path = str(x_csv_path)
        y_csv_path = str(y_csv_path)
        fold_json = str(fold_json)
        meta = json.loads(str(meta_json))

        X = np.loadtxt(x_csv_path, delimiter=",", dtype=np.float32)
        y = np.loadtxt(y_csv_path, delimiter=",", dtype=np.float64)
        if X.ndim == 1:
            X = X.reshape(1, -1)
        if y.ndim != 1:
            y = y.reshape(-1)

        n_valid = int(meta["n_valid"])
        n_bits = int(meta["n_bits"])
        n_mf_matlab = int(meta["n_mf_matlab_default"])
        min_leaf = int(meta["min_leaf_size"])

        if X.shape != (n_valid, n_bits):
            raise ValueError(
                f"X shape mismatch: got {X.shape}, expected ({n_valid}, {n_bits})"
            )
        if y.shape[0] != n_valid:
            raise ValueError(
                f"y length mismatch: got {y.shape[0]}, expected {n_valid}"
            )

        folds = json.loads(fold_json)
        fold_count = sum(1 for k in folds if k.endswith("_train"))

        configs = [
            {"label": "E1_sklearn_default_all_leaf1", "max_features": 1.0, "min_samples_leaf": 1},
            {"label": "E2_sklearn_matched_1_3_leaf1", "max_features": n_mf_matlab, "min_samples_leaf": 1},
            {"label": "E3_sklearn_sqrt_leaf1",        "max_features": "sqrt", "min_samples_leaf": 1},
            {"label": "E4_sklearn_matched_1_3_leaf5", "max_features": n_mf_matlab, "min_samples_leaf": min_leaf},
            {"label": "E5_sklearn_all_leaf5",         "max_features": 1.0, "min_samples_leaf": min_leaf},
        ]

        exp_results = []
        for cfg in configs:
            fold_rmses = []
            for k in range(1, fold_count + 1):
                tr = np.array(folds[f"fold{k}_train"], dtype=int)
                te = np.array(folds[f"fold{k}_test"], dtype=int)
                rf = RandomForestRegressor(
                    n_estimators=N_TREES,
                    max_features=cfg["max_features"],
                    min_samples_leaf=cfg["min_samples_leaf"],
                    random_state=RANDOM_STATE + k,
                    n_jobs=-1,
                )
                rf.fit(X[tr], y[tr])
                pred = rf.predict(X[te])
                fold_rmses.append(float(np.sqrt(np.mean((y[te] - pred) ** 2))))

            exp_results.append({
                "label":              cfg["label"],
                "max_features":       str(cfg["max_features"]),
                "min_samples_leaf":   int(cfg["min_samples_leaf"]),
                "rmse_per_fold":      fold_rmses,
                "rmse_mean":          float(np.mean(fold_rmses)),
                "rmse_std":           float(np.std(fold_rmses, ddof=1)),
            })

        return json.dumps({
            "success":               True,
            "n_valid":               n_valid,
            "n_bits":                n_bits,
            "n_mf_matlab_default":   n_mf_matlab,
            "min_leaf_size":         min_leaf,
            "results":               exp_results,
        })
    except Exception as exc:
        return json.dumps({
            "success": False,
            "error": str(exc),
        })
