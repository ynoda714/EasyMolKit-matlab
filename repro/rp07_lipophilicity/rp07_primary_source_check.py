import ast
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import sklearn
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold


def _rmse(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    return float(np.sqrt(np.mean((y_true - y_pred) ** 2)))


def _r2(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    ss_res = float(np.sum((y_true - y_pred) ** 2))
    ss_tot = float(np.sum((y_true - np.mean(y_true)) ** 2))
    if ss_tot <= 0.0:
        return math.nan
    return float(1.0 - ss_res / ss_tot)


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_text(path):
    return Path(path).read_text(encoding="utf-8")


def _extract_regex(text, pattern, name, flags=0, group=1):
    m = re.search(pattern, text, flags)
    if m is None:
        raise ValueError(f"Could not extract {name} with pattern: {pattern}")
    return m.group(group)


def _extract_literal(text, pattern, name, flags=0, group=1):
    literal = _extract_regex(text, pattern, name, flags=flags, group=group)
    return ast.literal_eval(literal)


def _extract_check_availability(text):
    feat = _extract_literal(
        text,
        r"\('lipo'\s*,\s*'rf_regression'\)\s*:\s*(\[[^\n]+?\])",
        "lipo rf_regression featurizer mapping",
    )
    if len(feat) < 2:
        raise ValueError("lipo rf_regression featurizer mapping is malformed.")

    split_literal = _extract_literal(
        text,
        r"'lipo'\s*:\s*(\[[^\]]+\])",
        "lipo allowed_splits",
    )

    return {
        "lipo_rf_regression_featurizer": str(feat[0]),
        "lipo_rf_regression_n_bits": int(feat[1]),
        "allowed_splits": [str(v) for v in split_literal],
    }


def _extract_run_benchmark_models(text):
    constructor = _extract_regex(
        text,
        r"(RandomForestRegressor\s*\([^)]+\))",
        "rf_regression constructor",
    )
    return {
        "rf_regression_constructor": constructor,
        "max_features_explicitly_set": "max_features=" in constructor,
        "min_samples_leaf_explicitly_set": "min_samples_leaf=" in constructor,
    }


def _extract_preset_hparams(text):
    block = _extract_literal(
        text,
        r"hps\['rf_regression'\]\s*=\s*(\{[^\n]+\})",
        "rf_regression preset hyperparameters",
    )
    return {
        "rf_regression": block,
        "n_estimators": int(block["n_estimators"]),
    }


def _extract_lipo_dataset_source(text):
    dataset_url = _extract_regex(
        text,
        r"(https://deepchemdata\.s3-us-west-1\.amazonaws\.com/datasets/Lipophilicity\.csv)",
        "Lipophilicity dataset URL",
    )
    default_split = _extract_regex(
        text,
        r"splitter\s*:\s*Union\[dc\.splits\.Splitter,\s*str,\s*None\]\s*=\s*['\"]([A-Za-z_]+)['\"]",
        "lipo default split",
    )
    recommended = "Scaffold splitting is recommended for this dataset." in text
    return {
        "dataset_url": dataset_url,
        "loader_default_split": default_split,
        "loader_note": (
            "Scaffold splitting is recommended for this dataset."
            if recommended
            else "Recommendation string not found."
        ),
        "loader_recommends_scaffold": bool(recommended),
    }


def _extract_circular_fingerprint(text):
    radius = int(
        _extract_regex(
            text,
            r"radius\s*:\s*int\s*=\s*(\d+)",
            "CircularFingerprint radius default",
        )
    )
    size = int(
        _extract_regex(
            text,
            r"size\s*:\s*int\s*=\s*(\d+)",
            "CircularFingerprint size default",
        )
    )
    return {
        "class": "CircularFingerprint",
        "radius_default": radius,
        "size_default": size,
    }


def _audit_primary_sources(source_manifest):
    extractors = {
        "check_availability_py": _extract_check_availability,
        "run_benchmark_models_py": _extract_run_benchmark_models,
        "preset_hyper_parameters_py": _extract_preset_hparams,
        "lipo_datasets_py": _extract_lipo_dataset_source,
        "circular_fingerprint_py": _extract_circular_fingerprint,
    }

    audited = {}
    for key, spec in source_manifest.items():
        text = _read_text(spec["local_path"])
        extracted = extractors[key](text)
        audited[key] = {
            "url": spec["url"],
            "local_path": spec["local_path"],
            "sha256": _sha256_file(spec["local_path"]),
            "line_count": int(text.count("\n") + 1),
            "extracted": extracted,
        }
    return audited


def _make_config(
    label,
    n_bits,
    n_estimators,
    min_samples_leaf,
    max_features_mode,
    max_features_value,
    source_basis,
):
    return {
        "label": label,
        "n_bits": int(n_bits),
        "n_estimators": int(n_estimators),
        "min_samples_leaf": int(min_samples_leaf),
        "max_features_mode": str(max_features_mode),
        "max_features_value": max_features_value,
        "source_basis": source_basis,
    }


def _label_salt(label):
    total = 0
    for idx, ch in enumerate(str(label), start=1):
        total += idx * ord(ch)
    return int(total)


def _derived_model_seed(seed, label, fold_index=None):
    salt = _label_salt(label)
    if fold_index is None:
        return int(seed * 1000 + salt)
    return int(seed * 100000 + salt * 10 + fold_index)


def _run_protocol_for_config(X, y, seed_list, config):
    n_valid = X.shape[0]
    rmse_cv_oof = []
    r2_cv_concat = []
    rmse_split_train = []
    rmse_split_valid = []
    rmse_split_test = []
    n_train_list = []
    n_valid_list = []
    n_test_list = []
    rf_kwargs = {
        "n_estimators": config["n_estimators"],
        "min_samples_leaf": config["min_samples_leaf"],
        "n_jobs": -1,
    }
    if config["max_features_mode"] == "explicit_int":
        rf_kwargs["max_features"] = int(config["max_features_value"])
    elif config["max_features_mode"] != "sklearn_default":
        raise ValueError(f"Unknown max_features_mode: {config['max_features_mode']}")

    for seed in seed_list:
        kf = KFold(n_splits=5, shuffle=True, random_state=seed)
        y_pred_cv = np.zeros(n_valid, dtype=np.float64)
        for fold_idx, (tr, te) in enumerate(kf.split(X), start=1):
            rf = RandomForestRegressor(
                **rf_kwargs,
                random_state=_derived_model_seed(seed, config["label"], fold_idx),
            )
            rf.fit(X[tr], y[tr])
            y_pred_cv[te] = rf.predict(X[te])

        rmse_cv_oof.append(_rmse(y, y_pred_cv))
        r2_cv_concat.append(_r2(y, y_pred_cv))

        rng = np.random.RandomState(seed)
        perm = rng.permutation(n_valid)
        n_train = int(np.floor(0.8 * n_valid))
        n_val = int(np.floor(0.1 * n_valid))
        train_idx = perm[:n_train]
        valid_idx = perm[n_train:n_train + n_val]
        test_idx = perm[n_train + n_val:]

        n_train_list.append(int(train_idx.shape[0]))
        n_valid_list.append(int(valid_idx.shape[0]))
        n_test_list.append(int(test_idx.shape[0]))

        rf = RandomForestRegressor(
            **rf_kwargs,
            random_state=_derived_model_seed(seed, config["label"]),
        )
        rf.fit(X[train_idx], y[train_idx])
        pred_train = rf.predict(X[train_idx])
        pred_valid = rf.predict(X[valid_idx])
        pred_test = rf.predict(X[test_idx])

        rmse_split_train.append(_rmse(y[train_idx], pred_train))
        rmse_split_valid.append(_rmse(y[valid_idx], pred_valid))
        rmse_split_test.append(_rmse(y[test_idx], pred_test))

    return {
        "label": config["label"],
        "source_basis": config["source_basis"],
        "model": {
            "family": "RandomForestRegressor",
            "n_estimators": config["n_estimators"],
            "max_features_mode": config["max_features_mode"],
            "max_features": (
                int(config["max_features_value"])
                if config["max_features_mode"] == "explicit_int"
                else "sklearn default"
            ),
            "min_samples_leaf": config["min_samples_leaf"],
            "random_state_policy": (
                "split generator uses seed; model seeds are derived as "
                "label-salted deterministic functions of (seed, label, fold), so "
                "reordering the config grid does not change the RNG stream."
            ),
        },
        "featurization": {
            "type": "ECFP",
            "radius": 2,
            "n_bits": config["n_bits"],
        },
        "protocols": {
            "cv_5fold_random": {
                "rmse_oof_per_seed": rmse_cv_oof,
                "r2_concat_per_seed": r2_cv_concat,
                "rmse_oof_mean": float(np.mean(rmse_cv_oof)),
                "rmse_oof_std": _sample_std(rmse_cv_oof),
            },
            "random_80_10_10": {
                "n_train_per_seed": n_train_list,
                "n_valid_per_seed": n_valid_list,
                "n_test_per_seed": n_test_list,
                "rmse_train_per_seed": rmse_split_train,
                "rmse_valid_per_seed": rmse_split_valid,
                "rmse_test_per_seed": rmse_split_test,
                "rmse_test_mean": float(np.mean(rmse_split_test)),
                "rmse_test_std": _sample_std(rmse_split_test),
            },
        },
    }


def _sample_std(values):
    values = np.asarray(values, dtype=np.float64)
    if values.size < 2:
        return math.nan
    return float(np.std(values, ddof=1))


def _comparison_stats(values, reference):
    values = np.asarray(values, dtype=np.float64)
    diff = values - reference
    n = int(diff.shape[0])
    mu = float(np.mean(diff))
    sd = float(np.std(diff, ddof=1)) if n > 1 else math.nan
    se = float(sd / math.sqrt(n)) if n > 1 else math.nan
    return {
        "mean_diff": mu,
        "std_diff": sd,
        "se_diff": se,
        "n": n,
    }


def run_primary_check(x2048_csv_path, x1024_csv_path, x1024_subset_csv_path, y_csv_path, meta_json, source_manifest_json):
    try:
        meta = json.loads(str(meta_json))
        source_manifest = json.loads(str(source_manifest_json))
        raw_seed_list = meta["seed_list"]
        if isinstance(raw_seed_list, list):
            seed_list = [int(v) for v in raw_seed_list]
        else:
            seed_list = [int(raw_seed_list)]
        run_mode = str(meta.get("run_mode", "smoke"))
        wu_ref_rmse = float(meta["wu_reference_rmse"])

        X2048 = np.loadtxt(str(x2048_csv_path), delimiter=",", dtype=np.float32)
        X1024 = np.loadtxt(str(x1024_csv_path), delimiter=",", dtype=np.float32)
        X1024_subset = np.loadtxt(str(x1024_subset_csv_path), delimiter=",", dtype=np.float32)
        y = np.loadtxt(str(y_csv_path), delimiter=",", dtype=np.float64)
        if X2048.ndim == 1:
            X2048 = X2048.reshape(1, -1)
        if X1024.ndim == 1:
            X1024 = X1024.reshape(1, -1)
        if X1024_subset.ndim == 1:
            X1024_subset = X1024_subset.reshape(1, -1)
        if y.ndim != 1:
            y = y.reshape(-1)

        n_valid = int(meta["n_valid"])
        source_n_bits_expected = int(meta["source_n_bits_expected"])
        if X2048.shape != (n_valid, int(meta["main_n_bits"])):
            raise ValueError("Input X2048 shape mismatch against meta.")
        if X1024.shape != (n_valid, source_n_bits_expected):
            raise ValueError("Input X1024 shape mismatch against expected source bit width.")
        if X1024_subset.shape != (n_valid, source_n_bits_expected):
            raise ValueError("Input X1024 subset shape mismatch against expected source bit width.")
        if y.shape[0] != n_valid:
            raise ValueError("Input X/y length mismatch against meta.")

        audited_sources = _audit_primary_sources(source_manifest)
        extracted = {k: v["extracted"] for k, v in audited_sources.items()}

        source_n_bits = int(extracted["check_availability_py"]["lipo_rf_regression_n_bits"])
        if source_n_bits != source_n_bits_expected:
            raise ValueError(
                "Primary-source n_bits mismatch: MATLAB generated "
                f"{source_n_bits_expected}-bit features but DeepChem source audit extracted "
                f"{source_n_bits} bits."
            )
        source_n_estimators = int(extracted["preset_hyper_parameters_py"]["n_estimators"])
        if extracted["run_benchmark_models_py"]["min_samples_leaf_explicitly_set"]:
            raise ValueError(
                "run_benchmark_models.py now sets min_samples_leaf explicitly; "
                "update the extractor instead of assuming a default."
            )
        source_min_leaf = int(RandomForestRegressor().get_params()["min_samples_leaf"])
        main_max_features = int(round(int(meta["main_n_bits"]) / 3.0))

        config_grid = [
            _make_config(
                "A_main_exact",
                int(meta["main_n_bits"]),
                int(meta["main_n_estimators"]),
                int(meta["main_min_leaf_size"]),
                "explicit_int",
                main_max_features,
                "reference_main_repro",
            ),
            _make_config(
                "B_max_features_only",
                int(meta["main_n_bits"]),
                int(meta["main_n_estimators"]),
                int(meta["main_min_leaf_size"]),
                "sklearn_default",
                None,
                "main_repro_plus_sklearn_max_features_default",
            ),
            _make_config(
                "C_bits_only_1024",
                source_n_bits,
                int(meta["main_n_estimators"]),
                int(meta["main_min_leaf_size"]),
                "sklearn_default",
                None,
                "source_bits_only_after_max_features_alignment",
            ),
            _make_config(
                "D_bits_and_trees",
                source_n_bits,
                source_n_estimators,
                int(meta["main_min_leaf_size"]),
                "sklearn_default",
                None,
                "source_bits_plus_n_estimators",
            ),
            _make_config(
                "E_full_benchmark_like",
                source_n_bits,
                source_n_estimators,
                source_min_leaf,
                "sklearn_default",
                None,
                "source_bits_plus_n_estimators_plus_sklearn_leaf_default",
            ),
        ]

        results = []
        for config in config_grid:
            X = X2048 if config["n_bits"] == int(meta["main_n_bits"]) else X1024
            result = _run_protocol_for_config(X, y, seed_list, config)
            result["comparisons"] = {
                "split_test_minus_cv_oof": _comparison_stats(
                    result["protocols"]["random_80_10_10"]["rmse_test_per_seed"],
                    np.asarray(result["protocols"]["cv_5fold_random"]["rmse_oof_per_seed"]),
                ),
                "split_test_minus_wu_ref": _comparison_stats(
                    result["protocols"]["random_80_10_10"]["rmse_test_per_seed"],
                    wu_ref_rmse,
                ),
            }
            results.append(result)

        main_like = next(r for r in results if r["label"] == "A_main_exact")
        full_like = next(r for r in results if r["label"] == "E_full_benchmark_like")

        regen_cfg = _make_config(
            "B_bits_only_1024_regenerated",
            source_n_bits_expected,
            int(meta["main_n_estimators"]),
            int(meta["main_min_leaf_size"]),
            "sklearn_default",
            None,
            "bit_sensitivity_regenerated_1024",
        )
        subset_cfg = _make_config(
            "B_bits_only_1024_subset_projected",
            source_n_bits_expected,
            int(meta["main_n_estimators"]),
            int(meta["main_min_leaf_size"]),
            "sklearn_default",
            None,
            "bit_sensitivity_subset_projected_1024",
        )
        regen_result = _run_protocol_for_config(X1024, y, seed_list, regen_cfg)
        subset_result = _run_protocol_for_config(X1024_subset, y, seed_list, subset_cfg)
        bit_sensitivity = {
            "regenerated_1024": regen_result,
            "subset_projected_1024": subset_result,
            "random_80_10_10_test": {
                "regenerated_minus_subset": _comparison_stats(
                    regen_result["protocols"]["random_80_10_10"]["rmse_test_per_seed"],
                    np.asarray(subset_result["protocols"]["random_80_10_10"]["rmse_test_per_seed"]),
                )
            },
            "cv_5fold_oof": {
                "regenerated_minus_subset": _comparison_stats(
                    regen_result["protocols"]["cv_5fold_random"]["rmse_oof_per_seed"],
                    np.asarray(subset_result["protocols"]["cv_5fold_random"]["rmse_oof_per_seed"]),
                )
            },
        }

        result = {
            "success": True,
            "sklearn_version": sklearn.__version__,
            "source_audit": audited_sources,
            "seed_policy": {
                "seed_list": seed_list,
                "run_mode": run_mode,
                "label_salts": {cfg["label"]: _label_salt(cfg["label"]) for cfg in config_grid},
                "note": (
                    "This script uses a distinct seed panel from the earlier RP07 checks. "
                    "Model RNG seeds are derived from seed plus a deterministic label salt, "
                    "not from config-grid position."
                ),
            },
            "benchmark_rerun": {
                "wu_reference_rmse": wu_ref_rmse,
                "experiments": results,
                "headline_comparison": {
                    "main_exact_random_80_10_10_rmse_mean": (
                        main_like["protocols"]["random_80_10_10"]["rmse_test_mean"]
                    ),
                    "full_benchmark_like_random_80_10_10_rmse_mean": (
                        full_like["protocols"]["random_80_10_10"]["rmse_test_mean"]
                    ),
                    "delta_full_like_minus_main_exact": (
                        full_like["protocols"]["random_80_10_10"]["rmse_test_mean"]
                        - main_like["protocols"]["random_80_10_10"]["rmse_test_mean"]
                    ),
                },
            },
            "bit_reduction_sensitivity": bit_sensitivity,
            "interpretation": {
                "published_random_80_10_10_verified_from_primary_code": False,
                "split_basis_conflict": {
                    "table_1_recommended_split": "random",
                    "loader_default_split": extracted["lipo_datasets_py"]["loader_default_split"],
                },
                "source_min_leaf_basis": (
                    "run_benchmark_models.py does not set min_samples_leaf explicitly; "
                    "the active sklearn runtime default is therefore used."
                ),
                "note": (
                    "Fetched source files show that the benchmark harness could run random "
                    "splits and that the lipo loader currently defaults to scaffold. "
                    "They do not prove which split produced the published Lipophilicity RF number."
                ),
            },
        }
        return json.dumps(result)
    except Exception as exc:
        return json.dumps({"success": False, "error": str(exc)})
