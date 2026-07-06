"""
rp09_qed_core.py  Batch QED computation for RP09.

Single entry point called from rp09_qed.m via pyrunfile.
Returns per-molecule status records as JSON so MATLAB can apply strict
fail-fast validation without silently rewriting counts.
"""

import json
import math
import traceback


ALLOWED_STATUSES = ("ok", "empty", "parse_fail", "qed_nan", "exception")


def _new_record(index, smiles):
    return {
        "index": index,
        "smiles": smiles,
        "status": None,
        "qed": None,
        "message": "",
    }


def _status_counts_template():
    return {key: 0 for key in ALLOWED_STATUSES}


def compute_qed_batch(smiles_list):
    """
    Compute QED scores for a list of SMILES strings.

    Parameters
    ----------
    smiles_list : iterable of str
        SMILES strings to process. Accepts both MATLAB ``py.list`` and plain
        Python ``list``; each element is coerced to ``str`` before parsing.

    Returns
    -------
    str
        JSON-encoded dict with keys:
          success       : bool
          records       : list[dict]
          status_counts : dict[str, int]
          n_total       : int
        On failure:
          success       : false
          error         : str
          traceback     : str
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import QED
        from rdkit import RDLogger

        RDLogger.DisableLog("rdApp.error")

        records = []
        status_counts = _status_counts_template()

        for index, smi in enumerate(smiles_list):
            smi_str = ""
            rec = _new_record(index, "")
            try:
                smi_str = str(smi).strip()
                rec["smiles"] = smi_str

                if not smi_str:
                    rec["status"] = "empty"
                    rec["message"] = "Blank or whitespace-only SMILES"
                else:
                    mol = Chem.MolFromSmiles(smi_str)
                    if mol is None:
                        rec["status"] = "parse_fail"
                        rec["message"] = "RDKit MolFromSmiles returned None"
                    else:
                        score = float(QED.qed(mol))
                        if math.isnan(score) or not math.isfinite(score):
                            rec["status"] = "qed_nan"
                            rec["message"] = "RDKit QED.qed returned NaN or non-finite"
                        else:
                            rec["status"] = "ok"
                            rec["qed"] = score
            except Exception as exc:
                rec["status"] = "exception"
                rec["message"] = str(exc)

            if rec["status"] not in status_counts:
                raise RuntimeError(f"Unexpected status generated: {rec['status']}")

            status_counts[rec["status"]] += 1
            records.append(rec)

        return json.dumps({
            "success": True,
            "records": records,
            "status_counts": status_counts,
            "n_total": len(records),
        })

    except Exception as exc:
        return json.dumps({
            "success": False,
            "error": str(exc),
            "traceback": traceback.format_exc(),
        })


try:
    result_json = compute_qed_batch(smiles_list)
except NameError as exc:
    result_json = json.dumps({
        "success": False,
        "error": f"Variable injection failed -- smiles_list not defined: {exc}",
        "traceback": traceback.format_exc(),
    })
except Exception as exc:
    result_json = json.dumps({
        "success": False,
        "error": str(exc),
        "traceback": traceback.format_exc(),
    })
