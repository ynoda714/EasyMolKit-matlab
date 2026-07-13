"""
rp10_lipinski_core.py  Batch Ro5 descriptor computation for RP10.

Single entry point called from rp10_lipinski.m via pyrunfile.
Returns JSON with MW, LogP, HBD, HBA to minimise MATLAB-Python IPC
round-trips per ADR-002 rev.3.

JSON null handling
------------------
Python None is serialised as JSON null.  When MATLAB's jsondecode parses
an array that contains at least one null, it returns a cell array where
each null becomes an empty double [].  If all values are non-null, jsondecode
returns a plain double array instead.  The MATLAB caller uses parseNullable_()
to normalise both representations to a column vector with NaN for missing
entries.

Testability
-----------
MATLAB's pyrunfile executes the script with __name__ == "__main__", so the
standard ``if __name__ == "__main__":`` guard is not a reliable separator.
Instead, pyrunfile injects the caller's variables (here: ``smiles_list``)
into the script's global namespace before execution.  The test block below
is guarded by checking whether ``smiles_list`` is present in ``vars()``:
absent  => standalone run  => execute self-test
present => pyrunfile call  => skip test, run production path
"""

import json
import traceback
import warnings


def compute_ro5_batch(smiles_list) -> str:
    """
    Compute Ro5 descriptors (MW, LogP, NumHDonors, NumHAcceptors) for a list
    of SMILES strings.

    Descriptor policy
    -----------------
    RP10 follows the KNOWN_ISSUES remediation policy:
    - Multi-fragment SMILES are reduced to the largest fragment by heavy-atom
      count before descriptor calculation. This approximates removal of salts
      and counterions from formulation-style entries.
    - HBA/HBD use RDKit's traditional Lipinski definitions
      (Lipinski.NumHAcceptors / Lipinski.NumHDonors), not the broader
      SMARTS-based CalcNumHBA / CalcNumHBD helpers.

    Parameters
    ----------
    smiles_list : iterable of str
        SMILES strings to process.

    Returns
    -------
    str
        JSON-encoded dict with keys:
          success         : bool
          mol_wt          : list[float | None]  (None for invalid/failed SMILES)
          log_p           : list[float | None]
          num_h_donors    : list[int | None]
          num_h_acceptors : list[int | None]
          n_valid         : int
          n_invalid       : int
        On failure:
          success   : false
          error     : str
          traceback : str
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, Lipinski

        mol_wt          = []
        log_p           = []
        num_h_donors    = []
        num_h_acceptors = []
        n_valid   = 0
        n_invalid = 0

        for smi in smiles_list:
            smi_str = ""  # initialise before try so except handlers always have a valid reference
            try:
                smi_str = str(smi).strip()
                if not smi_str:
                    mol_wt.append(None)
                    log_p.append(None)
                    num_h_donors.append(None)
                    num_h_acceptors.append(None)
                    n_invalid += 1
                    continue
                mol = Chem.MolFromSmiles(smi_str)
                if mol is not None:
                    mol = _select_largest_fragment(mol)
                    mol_wt.append(float(Descriptors.MolWt(mol)))
                    log_p.append(float(Descriptors.MolLogP(mol)))
                    num_h_donors.append(int(Lipinski.NumHDonors(mol)))
                    num_h_acceptors.append(int(Lipinski.NumHAcceptors(mol)))
                    n_valid += 1
                else:
                    mol_wt.append(None)
                    log_p.append(None)
                    num_h_donors.append(None)
                    num_h_acceptors.append(None)
                    n_invalid += 1
            except (ValueError, RuntimeError) as exc:
                # Expected RDKit errors: malformed input or internal
                # calculation failure.  Record and continue.
                # Fall back to repr(smi) when smi_str is empty (str() assignment itself failed).
                smi_label = smi_str[:60] if smi_str else repr(smi)[:60]
                warnings.warn(
                    f"Known RDKit error for '{smi_label}': {exc!r}",
                    stacklevel=2,
                )
                mol_wt.append(None)
                log_p.append(None)
                num_h_donors.append(None)
                num_h_acceptors.append(None)
                n_invalid += 1
            except Exception as exc:
                # Fallback for unexpected exception types from RDKit's C++
                # bindings (Boost.Python / pybind11 exceptions such as
                # rdkit.Chem.AtomValenceException) that do not subclass
                # ValueError or RuntimeError.  Warn with type information
                # so callers can diagnose, then treat the molecule as invalid.
                smi_label = smi_str[:60] if smi_str else repr(smi)[:60]
                warnings.warn(
                    f"Unexpected {type(exc).__name__} for "
                    f"'{smi_label}': {exc!r}",
                    stacklevel=2,
                )
                mol_wt.append(None)
                log_p.append(None)
                num_h_donors.append(None)
                num_h_acceptors.append(None)
                n_invalid += 1

        return json.dumps({
            "success":         True,
            "mol_wt":          mol_wt,
            "log_p":           log_p,
            "num_h_donors":    num_h_donors,
            "num_h_acceptors": num_h_acceptors,
            "n_valid":         n_valid,
            "n_invalid":       n_invalid,
        })

    except Exception as exc:
        return json.dumps({
            "success":   False,
            "error":     str(exc),
            "traceback": traceback.format_exc(),
        })


def _select_largest_fragment(mol):
    """
    Return the fragment with the largest heavy-atom count.

    This approximates the parent drug substance when the input SMILES encodes
    a salt, solvate, or counterion together with the active moiety. Ties are
    broken by molecular weight, then by fragment order for determinism.
    """
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    frags = Chem.GetMolFrags(mol, asMols=True)
    if not frags:
        return mol
    if len(frags) == 1:
        return frags[0]
    return max(
        frags,
        key=lambda frag: (frag.GetNumHeavyAtoms(), Descriptors.MolWt(frag)),
    )


# ---------------------------------------------------------------------------
# pyrunfile entry point.
# MATLAB injects 'smiles_list' into this script's globals before execution.
if "smiles_list" in vars():
    result_json = compute_ro5_batch(smiles_list)  # noqa: F821 (injected by pyrunfile)

# ---------------------------------------------------------------------------
# Standalone self-test.
# Runs only when the script is executed directly (smiles_list not injected).
else:
    _test_smiles = [
        "CC(=O)Oc1ccccc1C(=O)O",  # aspirin  -- valid
        "c1ccccc1",               # benzene  -- valid
        "INVALID_SMILES",         # invalid  -- should produce None
        "",                       # empty    -- should produce None
    ]
    _out = json.loads(compute_ro5_batch(_test_smiles))
    assert _out["success"],         f"Unexpected failure: {_out}"
    assert _out["n_valid"]   == 2,  f"Expected 2 valid, got {_out['n_valid']}"
    assert _out["n_invalid"] == 2,  f"Expected 2 invalid, got {_out['n_invalid']}"
    print("compute_ro5_batch: all assertions passed.")
    print(_out)
