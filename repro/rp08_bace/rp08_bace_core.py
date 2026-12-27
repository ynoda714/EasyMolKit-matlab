"""rp08_bace_core.py  RP08: BACE Classification (ECFP4 + Random Forest, Scaffold Nested CV)

Implements Bemis-Murcko scaffold-stratified nested CV:
  Outer 5-fold scaffold GroupKFold
    Inner 3-fold scaffold GroupKFold for n_estimators selection [50, 100, 200, 500]

Called from rp08_bace.m via:
    exec(open(script_path).read())
    result_json = run_rp08_bace(csv_path)

Return contract: always returns valid JSON with a "success" bool field.
  success=True  -> normal result fields present
  success=False -> "error" and "traceback" fields describe the failure

Note (S1): GroupKFold does NOT shuffle; scaffold group order is determined
by insertion order from _load_bace_ecfp4 (SMILES row order in CSV). This
makes the split deterministic without a random seed. Consequently, any
change in CSV row order (e.g., a different version of bace.csv) will alter
group IDs and therefore produce a different CV partition.

Note (S2): GroupKFold cannot stratify by class. BACE has ~54% active /
~46% inactive, which is reasonably balanced; per-fold class imbalance is
expected to be small.
"""

import json
import hashlib
import traceback
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as rfg
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score


_N_ESTIMATORS_GRID = [50, 100, 200, 500]
_RANDOM_STATE = 42
_SCAFFOLD_ERROR_SENTINEL = "\x00scaffold_error\x00"
_ACYCLIC_SCAFFOLD_SENTINEL = "\x00acyclic\x00"


def _murcko_scaffold_from_mol(mol):
    """Return scaffold label and category for a parsed RDKit Mol.

    Categories:
      - "scaffold": normal non-empty Murcko scaffold
      - "acyclic": valid molecule with no ring-system scaffold
      - "scaffold_error": Murcko scaffold computation raised
    """
    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(
            mol=mol, includeChirality=False
        )
    except Exception:
        return _SCAFFOLD_ERROR_SENTINEL, "scaffold_error"
    if scaffold == "":
        return _ACYCLIC_SCAFFOLD_SENTINEL, "acyclic"
    return scaffold, "scaffold"


def _count_binary(y):
    """Return binary-class counts as plain Python ints."""
    y_arr = np.asarray(y, dtype=int)
    return {
        "n_inactive": int((y_arr == 0).sum()),
        "n_active": int((y_arr == 1).sum()),
    }


def _minority_stats(y):
    """Return minority-class count and fraction for a binary label vector."""
    counts = _count_binary(y)
    total = counts["n_active"] + counts["n_inactive"]
    minority_count = int(min(counts["n_active"], counts["n_inactive"]))
    minority_fraction = float(minority_count / total) if total > 0 else 0.0
    return {
        "minority_count": minority_count,
        "minority_fraction": minority_fraction,
        "total_count": int(total),
    }


def _normalize_int_list(values):
    """Convert MATLAB/Python mixed scalar containers into a flat Python int list."""
    normalized = []
    for value in values:
        arr = np.asarray(value).reshape(-1)
        if arr.size != 1:
            raise ValueError(f"Expected scalar-like seed value, got shape {arr.shape}")
        normalized.append(int(arr[0]))
    return normalized


def _group_summary(group_keys):
    """Summarize special scaffold groups and overall group cardinality."""
    keys = list(group_keys)
    return {
        "n_unique_groups": int(len(set(keys))),
        "n_acyclic_molecules": int(sum(k == _ACYCLIC_SCAFFOLD_SENTINEL for k in keys)),
        "n_scaffold_error_molecules": int(
            sum(k == _SCAFFOLD_ERROR_SENTINEL for k in keys)
        ),
        "n_nonempty_scaffold_molecules": int(
            sum(
                (k != _ACYCLIC_SCAFFOLD_SENTINEL) and (k != _SCAFFOLD_ERROR_SENTINEL)
                for k in keys
            )
        ),
    }


def _encode_groups(group_keys, group_order_seed=None):
    """Encode scaffold keys as deterministic integer group ids.

    When group_order_seed is None, ids follow first-seen insertion order.
    Otherwise unique scaffold keys are permuted before id assignment to probe
    GroupKFold tie-break sensitivity to deterministic scaffold ordering.
    """
    unique_keys = list(dict.fromkeys(group_keys))
    if group_order_seed is not None:
        rng = np.random.default_rng(int(group_order_seed))
        perm = rng.permutation(len(unique_keys))
        ordered_keys = [unique_keys[i] for i in perm]
    else:
        ordered_keys = unique_keys
    key_to_group = {key: idx for idx, key in enumerate(ordered_keys)}
    groups = np.array([key_to_group[key] for key in group_keys], dtype=int)
    return groups


def _group_counts_for_indices(group_keys, indices):
    """Count acyclic/error members in a train/test partition."""
    selected = [group_keys[i] for i in indices]
    return {
        "n_acyclic_molecules": int(
            sum(k == _ACYCLIC_SCAFFOLD_SENTINEL for k in selected)
        ),
        "n_scaffold_error_molecules": int(
            sum(k == _SCAFFOLD_ERROR_SENTINEL for k in selected)
        ),
        "n_unique_groups": int(len(set(selected))),
    }


def _group_signature_for_indices(group_keys, indices):
    """Return a stable signature for the unique scaffold groups in a split."""
    selected = [group_keys[i] for i in indices]
    unique_keys = sorted(set(selected))
    digest = hashlib.sha256("\n".join(unique_keys).encode("utf-8")).hexdigest()
    return {
        "sha256": digest,
        "n_unique_groups": int(len(unique_keys)),
        "n_molecules": int(len(selected)),
    }


def _evaluate_group_auc(model, X_tr, y_tr, X_te, y_te):
    """Fit classifier and compute ROC-AUC with an explicit single-class guard."""
    y_te = np.asarray(y_te, dtype=int)
    unique = np.unique(y_te)
    if unique.size < 2:
        raise ValueError(
            "ROC-AUC undefined because a held-out fold contains only one class: "
            f"{unique.tolist()}"
        )
    prob = model.fit(X_tr, y_tr).predict_proba(X_te)[:, 1]
    return float(roc_auc_score(y_te, prob)), prob


def _generate_scaffold_sets_deepchem_like(group_keys):
    """Reproduce DeepChem ScaffoldSplitter scaffold-set ordering."""
    scaffolds = {}
    for idx, scaffold in enumerate(group_keys):
        if scaffold not in scaffolds:
            scaffolds[scaffold] = []
        scaffolds[scaffold].append(int(idx))
    scaffolds = {key: sorted(value) for key, value in scaffolds.items()}
    scaffold_sets = [
        {
            "group_key": scaffold,
            "indices": scaffold_set,
            "group_size": int(len(scaffold_set)),
            "first_index": int(scaffold_set[0]),
        }
        for scaffold, scaffold_set in sorted(
            scaffolds.items(),
            key=lambda item: (len(item[1]), item[1][0]),
            reverse=True,
        )
    ]
    return scaffold_sets


def _assert_disjoint_splits(split_indices):
    """Assert split indices are disjoint and cover the union exactly once."""
    seen = set()
    for split_name, indices in split_indices.items():
        idx_set = set(int(i) for i in indices)
        if len(idx_set) != len(indices):
            raise AssertionError(f"Split '{split_name}' contains duplicate indices.")
        overlap = seen & idx_set
        if overlap:
            sample = sorted(list(overlap))[:10]
            raise AssertionError(
                f"Split '{split_name}' overlaps with previous splits at indices {sample}."
            )
        seen |= idx_set


def _deepchem_like_scaffold_train_valid_test_split(
    group_keys,
    frac_train=0.8,
    frac_valid=0.1,
    frac_test=0.1,
):
    """Reproduce DeepChem ScaffoldSplitter train/valid/test allocation."""
    ratio_sum = float(frac_train + frac_valid + frac_test)
    if not np.isclose(ratio_sum, 1.0):
        raise ValueError("frac_train + frac_valid + frac_test must equal 1.")
    total_n = int(len(group_keys))
    train_cutoff = float(frac_train * total_n)
    valid_cutoff = float((frac_train + frac_valid) * total_n)
    train_inds = []
    valid_inds = []
    test_inds = []
    assignments = []

    scaffold_sets = _generate_scaffold_sets_deepchem_like(group_keys)
    for scaffold_set in scaffold_sets:
        current_indices = scaffold_set["indices"]
        if len(train_inds) + len(current_indices) > train_cutoff:
            if len(train_inds) + len(valid_inds) + len(current_indices) > valid_cutoff:
                split_name = "test"
                test_inds += current_indices
            else:
                split_name = "valid"
                valid_inds += current_indices
        else:
            split_name = "train"
            train_inds += current_indices
        assignments.append(
            {
                "group_key": scaffold_set["group_key"],
                "group_size": int(scaffold_set["group_size"]),
                "split": split_name,
                "first_index": int(scaffold_set["first_index"]),
            }
        )

    split_indices = {
        "train": train_inds,
        "valid": valid_inds,
        "test": test_inds,
    }
    _assert_disjoint_splits(split_indices)

    split_summary = {}
    for split_name, target_ratio in zip(
        ["train", "valid", "test"], [frac_train, frac_valid, frac_test]
    ):
        assigned = split_indices[split_name]
        split_summary[split_name] = {
            "target_ratio": float(target_ratio),
            "target_count": float(target_ratio * total_n),
            "assigned_count": int(len(assigned)),
            "assigned_fraction": float(len(assigned) / total_n) if total_n > 0 else 0.0,
            "n_groups": int(len({group_keys[i] for i in assigned})),
        }
    return {
        "split_indices": split_indices,
        "split_summary": split_summary,
        "assignment_strategy": (
            "DeepChem-like ScaffoldSplitter: scaffold sets sorted by "
            "(group_size, first_index) descending, then filled sequentially "
            "into train, valid, and test by molecule-count cutoffs"
        ),
        "assignments": assignments,
    }


def _inner_cv_mean_auc(X, y, groups, n_splits, n_estimators, random_state):
    """Manual GroupKFold inner CV to expose diagnostics and single-class failures."""
    inner_cv = GroupKFold(n_splits=n_splits)
    fold_aucs = []
    fold_diags = []
    for inner_fold_idx, (tr_idx, te_idx) in enumerate(inner_cv.split(X, y, groups), start=1):
        test_counts = _count_binary(y[te_idx])
        test_minority = _minority_stats(y[te_idx])
        if min(test_counts["n_active"], test_counts["n_inactive"]) == 0:
            raise ValueError(
                "Inner CV produced a single-class validation fold "
                f"(inner fold {inner_fold_idx}, n_active={test_counts['n_active']}, "
                f"n_inactive={test_counts['n_inactive']})."
            )
        auc, _ = _evaluate_group_auc(
            _rf(n_estimators, random_state=random_state),
            X[tr_idx],
            y[tr_idx],
            X[te_idx],
            y[te_idx],
        )
        fold_aucs.append(auc)
        fold_diags.append(
            {
                "fold": int(inner_fold_idx),
                "train_size": int(len(tr_idx)),
                "test_size": int(len(te_idx)),
                "test_class_counts": test_counts,
                "test_minority_stats": test_minority,
                "test_n_unique_groups": int(np.unique(groups[te_idx]).size),
                "test_auc": float(auc),
            }
        )
    return float(np.mean(fold_aucs)), fold_diags


def _load_bace_ecfp4(csv_path, radius=2, n_bits=2048):
    """Load BACE CSV, compute ECFP4, and assign Bemis-Murcko scaffold group IDs."""
    import pandas as pd
    df = pd.read_csv(csv_path)

    # N1: MoleculeNet BACE uses 'mol' for SMILES and 'Class' for label.
    # Fallback detection for alternate column names.
    if "mol" in df.columns:
        smiles_col = "mol"
    elif "smiles" in df.columns:
        smiles_col = "smiles"
    elif "SMILES" in df.columns:
        smiles_col = "SMILES"
    else:
        raise ValueError(
            f"No SMILES column found; expected 'mol', 'smiles', or 'SMILES', "
            f"got: {list(df.columns)}"
        )

    if "Class" in df.columns:
        label_col = "Class"
    elif "class" in df.columns:
        label_col = "class"
    else:
        raise ValueError(
            f"No label column found; expected 'Class' or 'class', "
            f"got: {list(df.columns)}"
        )

    parsed_mols = [Chem.MolFromSmiles(str(s)) for s in df[smiles_col]]
    valid = np.array([m is not None for m in parsed_mols])
    df = df[valid].reset_index(drop=True)
    mols = [m for m in parsed_mols if m is not None]

    gen = rfg.GetMorganGenerator(radius=radius, fpSize=n_bits)
    X = np.array([gen.GetFingerprintAsNumPy(m) for m in mols], dtype="float64")
    y = df[label_col].values.astype(int)

    scaffold_info = [_murcko_scaffold_from_mol(mol) for mol in mols]
    group_keys = [scaffold_key for scaffold_key, _ in scaffold_info]
    scaffold_categories = [category for _, category in scaffold_info]
    n_scaffold_errors = int(sum(cat == "scaffold_error" for cat in scaffold_categories))
    n_acyclic = int(sum(cat == "acyclic" for cat in scaffold_categories))

    scaffold_summary = _group_summary(group_keys)
    if scaffold_summary["n_scaffold_error_molecules"] != n_scaffold_errors:
        raise AssertionError("scaffold error counts are inconsistent")
    if scaffold_summary["n_acyclic_molecules"] != n_acyclic:
        raise AssertionError("acyclic scaffold counts are inconsistent")

    split_tags = None
    if "Model" in df.columns:
        split_tags = [str(v) for v in df["Model"].tolist()]

    return (
        X,
        y,
        df[smiles_col].tolist(),
        group_keys,
        scaffold_categories,
        scaffold_summary,
        split_tags,
    )


def _rf(n_estimators, random_state):
    return RandomForestClassifier(
        n_estimators=n_estimators,
        random_state=random_state,
        n_jobs=-1,
    )


def run_rp08_bace(
    csv_path,
    n_outer=5,
    n_inner=3,
    n_est_grid=None,
    random_state=_RANDOM_STATE,
    group_order_seed=None,
):
    """Run scaffold-stratified nested CV and return JSON string.

    Outer: 5-fold GroupKFold (Bemis-Murcko scaffold groups)
    Inner: 3-fold GroupKFold on train portion for n_estimators selection

    H1: Coverage assertion verifies that GroupKFold assigns every sample
    to exactly one test fold, guarding against silent off-by-one errors.

    H2: Python exceptions are caught and returned as JSON {success: false},
    so that MATLAB receives a parseable error rather than a pyrun crash.
    """
    try:
        if n_est_grid is None:
            n_est_grid = _N_ESTIMATORS_GRID
        if not n_est_grid:
            raise ValueError("n_est_grid is empty; provide at least one n_estimators value.")

        (
            X,
            y,
            smiles_list,
            group_keys,
            scaffold_categories,
            scaffold_summary,
            split_tags,
        ) = _load_bace_ecfp4(csv_path)
        groups = _encode_groups(group_keys, group_order_seed=group_order_seed)
        n_unique_scaffolds = int(np.unique(groups).size)

        outer_cv       = GroupKFold(n_splits=n_outer)
        fold_results   = []
        all_test_prob  = np.full(len(y), np.nan)
        count_assigned = np.zeros(len(y), dtype=int)

        for k, (tr, te) in enumerate(outer_cv.split(X, y, groups)):
            fold_idx = k + 1
            count_assigned[te] += 1

            # Inner CV: select best n_estimators on outer-train partition
            # N2: min() guard ensures n_inner <= unique scaffold groups in train.
            # Additional guard: GroupKFold requires n_splits >= 2; raise early when
            # n_inner_groups < 2 to produce a clear error instead of a sklearn ValueError.
            n_inner_groups = int(np.unique(groups[tr]).size)
            if n_inner_groups < 2:
                raise ValueError(
                    f"Outer fold {fold_idx}: train set has only {n_inner_groups} unique "
                    f"scaffold group(s); inner scaffold GroupKFold requires at least 2. "
                    f"Reduce n_outer or n_inner."
                )
            actual_n_inner = min(n_inner, n_inner_groups)

            best_ne, best_inner = None, -1.0
            inner_grid = []
            for ne in n_est_grid:
                mu, inner_fold_diags = _inner_cv_mean_auc(
                    X[tr],
                    y[tr],
                    groups[tr],
                    n_splits=actual_n_inner,
                    n_estimators=ne,
                    random_state=random_state,
                )
                inner_grid.append(
                    {
                        "n_estimators": int(ne),
                        "inner_auc": float(mu),
                        "inner_fold_diagnostics": inner_fold_diags,
                    }
                )
                if mu > best_inner:
                    best_inner, best_ne = mu, ne

            # Fit on full outer-train, evaluate on outer-test
            outer_auc, prob = _evaluate_group_auc(
                _rf(best_ne, random_state=random_state),
                X[tr],
                y[tr],
                X[te],
                y[te],
            )
            all_test_prob[te] = prob

            train_class_counts = _count_binary(y[tr])
            test_class_counts = _count_binary(y[te])
            train_minority_stats = _minority_stats(y[tr])
            test_minority_stats = _minority_stats(y[te])
            train_group_diag = _group_counts_for_indices(group_keys, tr)
            test_group_diag = _group_counts_for_indices(group_keys, te)
            train_group_signature = _group_signature_for_indices(group_keys, tr)
            test_group_signature = _group_signature_for_indices(group_keys, te)

            fold_results.append({
                "fold":              fold_idx,
                "train_size":        int(len(tr)),
                "test_size":         int(len(te)),
                "random_state":      int(random_state),
                "actual_n_inner":    int(actual_n_inner),
                "inner_n_groups":    int(n_inner_groups),
                "best_n_estimators": int(best_ne),
                "inner_auc":         float(best_inner),
                "test_auc":          float(outer_auc),
                "train_class_counts": train_class_counts,
                "train_minority_stats": train_minority_stats,
                "test_class_counts":  test_class_counts,
                "test_minority_stats": test_minority_stats,
                "train_group_diagnostics": train_group_diag,
                "test_group_diagnostics":  test_group_diag,
                "train_group_signature": train_group_signature,
                "test_group_signature": test_group_signature,
                "inner_n_est_grid":  inner_grid,
            })

        # H1: assert every sample appeared in exactly one test fold
        uncovered  = np.where(count_assigned == 0)[0].tolist()
        duplicated = np.where(count_assigned > 1)[0].tolist()
        if uncovered:
            raise AssertionError(
                f"GroupKFold did not cover all indices; "
                f"{len(uncovered)} samples never appeared in a test fold: {uncovered[:10]}"
            )
        if duplicated:
            raise AssertionError(
                f"GroupKFold assigned {len(duplicated)} samples to multiple "
                f"test folds (later fold would silently overwrite earlier prob): "
                f"{duplicated[:10]}"
            )

        # H1b: explicit NaN guard -- catches any assignment bug that H1 missed.
        nan_indices = np.where(np.isnan(all_test_prob))[0].tolist()
        if nan_indices:
            raise AssertionError(
                f"all_test_prob has {len(nan_indices)} NaN entries after H1 passed: "
                f"{nan_indices[:10]}"
            )

        aucs     = [r["test_auc"]          for r in fold_results]
        best_nes = [r["best_n_estimators"] for r in fold_results]

        return json.dumps({
            "success":                    True,
            "n_valid":                    int(len(y)),
            "n_active":                   int(y.sum()),
            "n_inactive":                 int((y == 0).sum()),
            "n_unique_scaffolds":         n_unique_scaffolds,
            "scaffold_group_summary":     scaffold_summary,
            "auc_per_fold":               aucs,
            "auc_mean":                   float(np.mean(aucs)),
            "auc_std":                    float(np.std(aucs, ddof=1)),  # sample std (ddof=1)
            "best_n_estimators_per_fold": best_nes,
            "fold_results":               fold_results,
            "y_true":                     y.tolist(),
            "y_prob":                     all_test_prob.tolist(),
            "random_state":               int(random_state),
            "group_order_seed":          None if group_order_seed is None else int(group_order_seed),
            "smiles_list":                smiles_list,
            "scaffold_categories":        scaffold_categories,
        }, indent=2)

    except Exception as exc:  # H2: propagate Python failures to MATLAB via JSON
        return json.dumps({
            "success":   False,
            "error":     str(exc),
            "traceback": traceback.format_exc(),
        }, indent=2)


def run_rp08_bace_seed_panel(
    csv_path,
    seed_list=None,
    n_outer=5,
    n_inner=3,
    n_est_grid=None,
):
    """Run RP08 across a small RF seed panel for sensitivity diagnostics."""
    try:
        if seed_list is None:
            seed_list = list(range(42, 52))
        seed_list = _normalize_int_list(seed_list)
        if not seed_list:
            raise ValueError("seed_list is empty; provide at least one seed.")

        seed_results = []
        for seed in seed_list:
            raw = json.loads(
                run_rp08_bace(
                    csv_path=csv_path,
                    n_outer=n_outer,
                    n_inner=n_inner,
                    n_est_grid=n_est_grid,
                    random_state=int(seed),
                )
            )
            if not raw.get("success", False):
                raise RuntimeError(
                    f"Seed-panel sub-run failed for seed={seed}: {raw.get('error', 'unknown error')}"
                )
            weakest_fold = min(raw["fold_results"], key=lambda fr: fr["test_auc"])
            seed_results.append(
                {
                    "seed": int(seed),
                    "auc_mean": float(raw["auc_mean"]),
                    "auc_std": float(raw["auc_std"]),
                    "auc_per_fold": raw["auc_per_fold"],
                    "best_n_estimators_per_fold": raw["best_n_estimators_per_fold"],
                    "min_fold_auc": float(min(raw["auc_per_fold"])),
                    "max_fold_auc": float(max(raw["auc_per_fold"])),
                    "min_test_minority_count": int(
                        min(fr["test_minority_stats"]["minority_count"] for fr in raw["fold_results"])
                    ),
                    "min_test_minority_fraction": float(
                        min(fr["test_minority_stats"]["minority_fraction"] for fr in raw["fold_results"])
                    ),
                    "weakest_fold": {
                        "fold": int(weakest_fold["fold"]),
                        "test_auc": float(weakest_fold["test_auc"]),
                        "test_group_signature": weakest_fold["test_group_signature"],
                    },
                }
            )

        auc_means = np.array([r["auc_mean"] for r in seed_results], dtype=float)
        min_fold_aucs = np.array([r["min_fold_auc"] for r in seed_results], dtype=float)
        min_test_minority_counts = np.array(
            [r["min_test_minority_count"] for r in seed_results], dtype=int
        )
        min_test_minority_fracs = np.array(
            [r["min_test_minority_fraction"] for r in seed_results], dtype=float
        )
        return json.dumps(
            {
                "success": True,
                "seed_list": [int(s) for s in seed_list],
                "n_seed": int(len(seed_results)),
                "auc_mean_across_seeds": float(np.mean(auc_means)),
                "auc_std_across_seeds": float(np.std(auc_means, ddof=1))
                if len(seed_results) > 1
                else 0.0,
                "auc_min_across_seeds": float(np.min(auc_means)),
                "auc_max_across_seeds": float(np.max(auc_means)),
                "min_fold_auc_across_seeds": float(np.min(min_fold_aucs)),
                "min_single_fold_auc_across_all_runs": float(np.min(min_fold_aucs)),
                "min_test_minority_count_across_seeds": int(np.min(min_test_minority_counts)),
                "min_test_minority_fraction_across_seeds": float(np.min(min_test_minority_fracs)),
                "argmin_single_fold": min(
                    seed_results, key=lambda row: row["weakest_fold"]["test_auc"]
                ),
                "seed_results": seed_results,
            },
            indent=2,
        )
    except Exception as exc:
        return json.dumps(
            {
                "success": False,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            },
            indent=2,
        )


def run_rp08_bace_group_order_panel(
    csv_path,
    order_seed_list=None,
    n_outer=5,
    n_inner=3,
    n_est_grid=None,
    random_state=_RANDOM_STATE,
):
    """Probe deterministic split sensitivity by varying scaffold-id ordering."""
    try:
        if order_seed_list is None:
            order_seed_list = list(range(101, 111))
        order_seed_list = _normalize_int_list(order_seed_list)
        if not order_seed_list:
            raise ValueError("order_seed_list is empty; provide at least one seed.")

        order_results = []
        for order_seed in order_seed_list:
            raw = json.loads(
                run_rp08_bace(
                    csv_path=csv_path,
                    n_outer=n_outer,
                    n_inner=n_inner,
                    n_est_grid=n_est_grid,
                    random_state=int(random_state),
                    group_order_seed=int(order_seed),
                )
            )
            if not raw.get("success", False):
                raise RuntimeError(
                    f"Group-order panel sub-run failed for order_seed={order_seed}: "
                    f"{raw.get('error', 'unknown error')}"
                )
            weakest_fold = min(raw["fold_results"], key=lambda fr: fr["test_auc"])
            order_results.append(
                {
                    "order_seed": int(order_seed),
                    "auc_mean": float(raw["auc_mean"]),
                    "auc_std": float(raw["auc_std"]),
                    "auc_per_fold": raw["auc_per_fold"],
                    "min_fold_auc": float(min(raw["auc_per_fold"])),
                    "max_fold_auc": float(max(raw["auc_per_fold"])),
                    "min_test_minority_count": int(
                        min(fr["test_minority_stats"]["minority_count"] for fr in raw["fold_results"])
                    ),
                    "min_test_minority_fraction": float(
                        min(fr["test_minority_stats"]["minority_fraction"] for fr in raw["fold_results"])
                    ),
                    "fold_group_signatures": [
                        {
                            "fold": int(fr["fold"]),
                            "test_auc": float(fr["test_auc"]),
                            "test_group_signature": fr["test_group_signature"],
                        }
                        for fr in raw["fold_results"]
                    ],
                    "weakest_fold": {
                        "fold": int(weakest_fold["fold"]),
                        "test_auc": float(weakest_fold["test_auc"]),
                        "test_group_signature": weakest_fold["test_group_signature"],
                    },
                }
            )

        auc_means = np.array([r["auc_mean"] for r in order_results], dtype=float)
        min_fold_aucs = np.array([r["min_fold_auc"] for r in order_results], dtype=float)
        min_test_minority_counts = np.array(
            [r["min_test_minority_count"] for r in order_results], dtype=int
        )
        min_test_minority_fracs = np.array(
            [r["min_test_minority_fraction"] for r in order_results], dtype=float
        )
        return json.dumps(
            {
                "success": True,
                "order_seed_list": [int(s) for s in order_seed_list],
                "n_order_seed": int(len(order_results)),
                "auc_mean_across_orders": float(np.mean(auc_means)),
                "auc_std_across_orders": float(np.std(auc_means, ddof=1))
                if len(order_results) > 1
                else 0.0,
                "auc_min_across_orders": float(np.min(auc_means)),
                "auc_max_across_orders": float(np.max(auc_means)),
                "min_fold_auc_across_orders": float(np.min(min_fold_aucs)),
                "min_single_fold_auc_across_all_runs": float(np.min(min_fold_aucs)),
                "min_test_minority_count_across_orders": int(np.min(min_test_minority_counts)),
                "min_test_minority_fraction_across_orders": float(np.min(min_test_minority_fracs)),
                "argmin_single_fold": min(
                    order_results, key=lambda row: row["weakest_fold"]["test_auc"]
                ),
                "order_results": order_results,
            },
            indent=2,
        )
    except Exception as exc:
        return json.dumps(
            {
                "success": False,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            },
            indent=2,
        )


def run_rp08_bace_fixed_scaffold_split(
    csv_path,
    n_est_grid=None,
    random_state=_RANDOM_STATE,
    selected_n_estimators_fallback=None,
    selected_support_count=None,
    selected_support_total=None,
    imbalance_count_below=10,
    imbalance_fraction_below=0.05,
):
    """Run a deterministic fixed 80/10/10 scaffold split experiment."""
    try:
        if n_est_grid is None:
            n_est_grid = _N_ESTIMATORS_GRID
        if not n_est_grid:
            raise ValueError("n_est_grid is empty; provide at least one n_estimators value.")
        if selected_n_estimators_fallback is None:
            raise ValueError(
                "selected_n_estimators_fallback must be provided from the canonical outer-fold mode."
            )
        if selected_support_count is None or selected_support_total is None:
            raise ValueError(
                "selected_support_count and selected_support_total must be provided "
                "with the canonical outer-fold mode."
            )

        (
            X,
            y,
            smiles_list,
            group_keys,
            scaffold_categories,
            scaffold_summary,
            split_tags,
        ) = _load_bace_ecfp4(csv_path)

        split_plan = _deepchem_like_scaffold_train_valid_test_split(
            group_keys,
            frac_train=0.8,
            frac_valid=0.1,
            frac_test=0.1,
        )
        train_idx = np.asarray(split_plan["split_indices"]["train"], dtype=int)
        valid_idx = np.asarray(split_plan["split_indices"]["valid"], dtype=int)
        test_idx = np.asarray(split_plan["split_indices"]["test"], dtype=int)
        if min(len(train_idx), len(valid_idx), len(test_idx)) == 0:
            raise ValueError(
                "Deterministic fixed scaffold split produced an empty partition: "
                f"train={len(train_idx)}, valid={len(valid_idx)}, test={len(test_idx)}."
            )
        group_overlap_train_valid = sorted(
            set(group_keys[i] for i in train_idx) & set(group_keys[i] for i in valid_idx)
        )
        group_overlap_train_test = sorted(
            set(group_keys[i] for i in train_idx) & set(group_keys[i] for i in test_idx)
        )
        group_overlap_valid_test = sorted(
            set(group_keys[i] for i in valid_idx) & set(group_keys[i] for i in test_idx)
        )
        if group_overlap_train_valid or group_overlap_train_test or group_overlap_valid_test:
            raise AssertionError(
                "Fixed scaffold split leaked scaffold groups across train/valid/test."
            )

        valid_minority = _minority_stats(y[valid_idx])
        fallback_ne = int(selected_n_estimators_fallback)
        valid_grid = []
        test_grid = []
        for ne in n_est_grid:
            valid_auc, _ = _evaluate_group_auc(
                _rf(ne, random_state=random_state),
                X[train_idx],
                y[train_idx],
                X[valid_idx],
                y[valid_idx],
            )
            valid_grid.append({"n_estimators": int(ne), "valid_auc": float(valid_auc)})
            test_auc_train_only_grid, _ = _evaluate_group_auc(
                _rf(ne, random_state=random_state),
                X[train_idx],
                y[train_idx],
                X[test_idx],
                y[test_idx],
            )
            train_valid_idx_grid = np.concatenate([train_idx, valid_idx])
            test_auc_refit_train_valid_grid, _ = _evaluate_group_auc(
                _rf(ne, random_state=random_state),
                X[train_valid_idx_grid],
                y[train_valid_idx_grid],
                X[test_idx],
                y[test_idx],
            )
            test_grid.append(
                {
                    "n_estimators": int(ne),
                    "test_auc_train_only": float(test_auc_train_only_grid),
                    "test_auc_refit_train_valid": float(test_auc_refit_train_valid_grid),
                    "refit_delta_vs_train_only": float(
                        test_auc_refit_train_valid_grid - test_auc_train_only_grid
                    ),
                }
            )

        fallback_used = (
            valid_minority["minority_count"] < int(imbalance_count_below)
            or valid_minority["minority_fraction"] < float(imbalance_fraction_below)
        )
        if fallback_used:
            selected_ne = fallback_ne
            selection_mode = "fallback_from_canonical_outer_mode"
            selection_rationale = (
                f"Fixed-split valid minority stats ({valid_minority['minority_count']} samples, "
                f"{valid_minority['minority_fraction']:.3f} fraction) fall below warning "
                f"thresholds ({int(imbalance_count_below)}, {float(imbalance_fraction_below):.3f}); "
                f"n_estimators={fallback_ne} reused from the canonical outer-fold mode "
                f"({int(selected_support_count)} of {int(selected_support_total)} folds)."
            )
        else:
            best_row = max(valid_grid, key=lambda row: (row["valid_auc"], -row["n_estimators"]))
            selected_ne = int(best_row["n_estimators"])
            selection_mode = "best_valid_auc"
            selection_rationale = (
                f"Fixed-split valid subset passed imbalance checks, so n_estimators={selected_ne} "
                "was selected by deterministic valid AUC."
            )

        sorted_valid_grid = sorted(
            valid_grid, key=lambda row: (row["valid_auc"], -row["n_estimators"]), reverse=True
        )
        runner_up_gap = None
        if len(sorted_valid_grid) > 1:
            runner_up_gap = float(
                sorted_valid_grid[0]["valid_auc"] - sorted_valid_grid[1]["valid_auc"]
            )
        runner_up_n_estimators = None
        if len(sorted_valid_grid) > 1:
            runner_up_n_estimators = int(sorted_valid_grid[1]["n_estimators"])

        selected_valid_auc = next(
            float(item["valid_auc"]) for item in valid_grid if int(item["n_estimators"]) == selected_ne
        )
        selected_test_row = next(
            row for row in test_grid if int(row["n_estimators"]) == selected_ne
        )
        runner_up_test_row = None
        if runner_up_n_estimators is not None:
            runner_up_test_row = next(
                row for row in test_grid if int(row["n_estimators"]) == runner_up_n_estimators
            )
        test_auc_train_only, _ = _evaluate_group_auc(
            _rf(selected_ne, random_state=random_state),
            X[train_idx],
            y[train_idx],
            X[test_idx],
            y[test_idx],
        )
        train_valid_idx = np.concatenate([train_idx, valid_idx])
        test_auc_refit_train_valid, _ = _evaluate_group_auc(
            _rf(selected_ne, random_state=random_state),
            X[train_valid_idx],
            y[train_valid_idx],
            X[test_idx],
            y[test_idx],
        )

        return json.dumps(
            {
                "success": True,
                "random_state": int(random_state),
                "split_source": "deterministic_scaffold_80_10_10",
                "assignment_strategy": split_plan["assignment_strategy"],
                "split_sizes": {
                    "train": int(len(train_idx)),
                    "valid": int(len(valid_idx)),
                    "test": int(len(test_idx)),
                },
                "split_plan_summary": split_plan["split_summary"],
                "split_class_counts": {
                    "train": _count_binary(y[train_idx]),
                    "valid": _count_binary(y[valid_idx]),
                    "test": _count_binary(y[test_idx]),
                },
                "split_minority_stats": {
                    "train": _minority_stats(y[train_idx]),
                    "valid": valid_minority,
                    "test": _minority_stats(y[test_idx]),
                },
                "split_group_signatures": {
                    "train": _group_signature_for_indices(group_keys, train_idx),
                    "valid": _group_signature_for_indices(group_keys, valid_idx),
                    "test": _group_signature_for_indices(group_keys, test_idx),
                },
                "split_overlap_assertions": {
                    "train_valid_group_overlap_count": int(len(group_overlap_train_valid)),
                    "train_test_group_overlap_count": int(len(group_overlap_train_test)),
                    "valid_test_group_overlap_count": int(len(group_overlap_valid_test)),
                },
                "valid_grid": valid_grid,
                "test_grid": test_grid,
                "selection_mode": selection_mode,
                "selection_rationale": selection_rationale,
                "fallback_used": bool(fallback_used),
                "selection_support": {
                    "top_valid_auc": float(sorted_valid_grid[0]["valid_auc"]),
                    "runner_up_valid_auc": None
                    if len(sorted_valid_grid) < 2
                    else float(sorted_valid_grid[1]["valid_auc"]),
                    "top_minus_runner_up": runner_up_gap,
                    "selected_test_auc_train_only": float(selected_test_row["test_auc_train_only"]),
                    "selected_test_auc_refit_train_valid": float(
                        selected_test_row["test_auc_refit_train_valid"]
                    ),
                    "runner_up_n_estimators": runner_up_n_estimators,
                    "runner_up_test_auc_train_only": None
                    if runner_up_test_row is None
                    else float(runner_up_test_row["test_auc_train_only"]),
                    "runner_up_test_auc_refit_train_valid": None
                    if runner_up_test_row is None
                    else float(runner_up_test_row["test_auc_refit_train_valid"]),
                },
                "canonical_outer_mode": {
                    "selected_n_estimators": int(fallback_ne),
                    "support_count": int(selected_support_count),
                    "support_total": int(selected_support_total),
                },
                "imbalance_thresholds": {
                    "minority_count_below": int(imbalance_count_below),
                    "minority_fraction_below": float(imbalance_fraction_below),
                },
                "selected_n_estimators": int(selected_ne),
                "selected_valid_auc": float(selected_valid_auc),
                "fixed_scaffold_80_10_10_auc": float(test_auc_train_only),
                "test_auc_train_only": float(test_auc_train_only),
                "test_auc_refit_train_valid": float(test_auc_refit_train_valid),
                "refit_delta_vs_train_only": float(
                    test_auc_refit_train_valid - test_auc_train_only
                ),
            },
            indent=2,
        )
    except Exception as exc:
        return json.dumps(
            {
                "success": False,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            },
            indent=2,
        )


def run_rp08_bace_predefined_split(
    csv_path,
    n_est_grid=None,
    random_state=_RANDOM_STATE,
    selected_n_estimators=None,
    selected_support_count=None,
    selected_support_total=None,
):
    """Run an auxiliary CSV-native fixed-split comparison using the Model column.

    This diagnostic does not perform hyperparameter selection on the CSV Valid split.
    Instead it reuses the canonical outer-fold mode supplied by MATLAB, while the
    CSV Valid split has only one minority-class sample and therefore cannot support
    a meaningful AUC-based model selection step.
    """
    try:
        if n_est_grid is None:
            n_est_grid = _N_ESTIMATORS_GRID
        if not n_est_grid:
            raise ValueError("n_est_grid is empty; provide at least one n_estimators value.")

        (
            X,
            y,
            smiles_list,
            group_keys,
            scaffold_categories,
            scaffold_summary,
            split_tags,
        ) = _load_bace_ecfp4(csv_path)
        if split_tags is None:
            raise ValueError("CSV does not contain a Model column for predefined split comparison.")

        split_tags = np.asarray(split_tags, dtype=object)
        train_idx = np.where(split_tags == "Train")[0]
        valid_idx = np.where(split_tags == "Valid")[0]
        test_idx = np.where(split_tags == "Test")[0]
        if min(len(train_idx), len(valid_idx), len(test_idx)) == 0:
            raise ValueError(
                "Predefined split requires non-empty Train/Valid/Test partitions; "
                f"got sizes train={len(train_idx)}, valid={len(valid_idx)}, test={len(test_idx)}."
            )

        valid_grid = []
        test_grid = []
        for ne in n_est_grid:
            valid_auc, _ = _evaluate_group_auc(
                _rf(ne, random_state=random_state),
                X[train_idx],
                y[train_idx],
                X[valid_idx],
                y[valid_idx],
            )
            valid_grid.append({"n_estimators": int(ne), "valid_auc": float(valid_auc)})
            test_auc_train_only, _ = _evaluate_group_auc(
                _rf(ne, random_state=random_state),
                X[train_idx],
                y[train_idx],
                X[test_idx],
                y[test_idx],
            )
            train_valid_idx = np.concatenate([train_idx, valid_idx])
            test_auc_refit_train_valid, _ = _evaluate_group_auc(
                _rf(ne, random_state=random_state),
                X[train_valid_idx],
                y[train_valid_idx],
                X[test_idx],
                y[test_idx],
            )
            test_grid.append(
                {
                    "n_estimators": int(ne),
                    "test_auc_train_only": float(test_auc_train_only),
                    "test_auc_refit_train_valid": float(test_auc_refit_train_valid),
                    "refit_delta_vs_train_only": float(
                        test_auc_refit_train_valid - test_auc_train_only
                    ),
                }
            )

        if selected_n_estimators is None:
            raise ValueError(
                "selected_n_estimators must be provided from the canonical outer-fold mode."
            )
        if selected_support_count is None or selected_support_total is None:
            raise ValueError(
                "selected_support_count and selected_support_total must be provided "
                "with the canonical outer-fold mode."
            )

        selected_ne = int(selected_n_estimators)
        selected_support_count = int(selected_support_count)
        selected_support_total = int(selected_support_total)
        if selected_support_count < 1 or selected_support_total < 1:
            raise ValueError(
                "selected_support_count and selected_support_total must be positive."
            )
        if selected_ne not in [int(ne) for ne in n_est_grid]:
            raise ValueError(
                f"Selected canonical n_estimators={selected_ne} is absent from n_est_grid={n_est_grid}."
            )
        selected_valid_auc = next(
            float(item["valid_auc"]) for item in valid_grid if int(item["n_estimators"]) == selected_ne
        )
        selected_test_row = next(
            row for row in test_grid if int(row["n_estimators"]) == selected_ne
        )

        return json.dumps(
            {
                "success": True,
                "random_state": int(random_state),
                "split_source": "csv_Model_column",
                "split_sizes": {
                    "train": int(len(train_idx)),
                    "valid": int(len(valid_idx)),
                    "test": int(len(test_idx)),
                },
                "split_class_counts": {
                    "train": _count_binary(y[train_idx]),
                    "valid": _count_binary(y[valid_idx]),
                    "test": _count_binary(y[test_idx]),
                },
                "split_minority_stats": {
                    "train": _minority_stats(y[train_idx]),
                    "valid": _minority_stats(y[valid_idx]),
                    "test": _minority_stats(y[test_idx]),
                },
                "valid_grid": valid_grid,
                "test_grid": test_grid,
                "selection_mode": "fixed_from_canonical_outer_mode",
                "selection_rationale": (
                    f"n_estimators={selected_ne} reused because it was selected in "
                    f"{selected_support_count} of {selected_support_total} canonical "
                    "outer folds; CSV Valid split has minority_count=1, so AUC-based "
                    "tuning is treated as non-informative."
                ),
                "canonical_outer_mode": {
                    "selected_n_estimators": int(selected_ne),
                    "support_count": int(selected_support_count),
                    "support_total": int(selected_support_total),
                },
                "valid_auc_note": (
                    "The CSV Valid split has only one minority-class sample, so ROC-AUC is "
                    "effectively determined by a single ranking event and is retained for "
                    "diagnostics only."
                ),
                "selected_n_estimators": int(selected_ne),
                "selected_valid_auc": float(selected_valid_auc),
                "test_auc_train_only": float(selected_test_row["test_auc_train_only"]),
                "test_auc_refit_train_valid": float(
                    selected_test_row["test_auc_refit_train_valid"]
                ),
                "refit_delta_vs_train_only": float(
                    selected_test_row["refit_delta_vs_train_only"]
                ),
            },
            indent=2,
        )
    except Exception as exc:
        return json.dumps(
            {
                "success": False,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            },
            indent=2,
        )
