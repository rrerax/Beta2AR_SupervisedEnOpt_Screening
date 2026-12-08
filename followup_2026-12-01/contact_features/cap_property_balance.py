#!/usr/bin/env python3
"""Does widening the caliper cap preserve property matching, or break it?

The December report recommended raising the negatives-per-active cap from 5 to 50
because it is free: the negatives were already docked. That recommendation was
made on the basis of AUROC alone, which went from 0.584 to 0.609.

This script asks the question that recommendation did not: what happens to the
property balance of the pool when the cap grows? At cap 5 the two sides had logP
medians of 3.07 and 3.16. If the cap-50 pool has drifted apart, then the extra
statistical power is bought with a fresh confound, and the recommendation needs
qualifying.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EXAM = REPO / "followup_2026-12-01/exam_evaluable_2026-12-01/run_exam_v2.py"
CAPS = [5, 10, 20, 50]


def load_exam():
    spec = importlib.util.spec_from_file_location("exam_v2", EXAM)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    exam = load_exam()

    library = exam.load_wide(REPO / "results/tables/docking_scores.csv").dropna()
    decoys = exam.load_wide(REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    scores = pd.concat([decoys, library])
    scores = scores[~scores.index.duplicated()]

    act_tbl = pd.concat([
        pd.read_csv(REPO / "data/training/beta2ar_actives_in_library.csv",
                    usecols=["molecule_chembl_id", "smiles"]).rename(
                        columns={"molecule_chembl_id": "ligand_id"}),
        pd.read_csv(REPO / "data/training/beta2ar_actives_expand_docked.csv",
                    usecols=["ligand_id", "smiles"]),
    ], ignore_index=True).drop_duplicates("ligand_id")

    smiles = {str(a): b for a, b in act_tbl[["ligand_id", "smiles"]].itertuples(index=False)}
    man = pd.read_csv(REPO / "results/tables/ligand_manifest.csv",
                      usecols=["ligand_id", "smiles"])
    for lid, smi in man[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(lid), smi)

    props = {}
    for lid, smi in smiles.items():
        rec = exam.describe(smi)
        if rec:
            props[lid] = rec
    properties = pd.DataFrame.from_dict(props, orient="index")

    actives = properties.loc[[a for a in act_tbl["ligand_id"].astype(str)
                              if a in properties.index and a in scores.index]]
    canon = set(actives["canonical_smiles"])
    lib_ids = [m for m in library.index.astype(str)
               if m in properties.index and m not in set(actives.index)
               and properties.at[m, "canonical_smiles"] not in canon]
    lib_props = properties.loc[lib_ids]

    rows = []
    for cap in CAPS:
        exam.K_NEGATIVES = cap
        pairs = exam.match_pairs(actives, lib_props)
        covered = sorted(set(pairs["active_id"]))
        negatives = sorted(set(pairs["negative_id"]))
        a = properties.loc[covered]
        n = properties.loc[negatives]
        molecules = len(covered) + len(negatives)
        rows.append({
            "cap": cap,
            "actives": len(covered),
            "negatives": len(negatives),
            "molecules": molecules,
            "top1_slots": int(molecules * 0.01),
            "actives_logp_median": round(float(a["logp"].median()), 3),
            "negatives_logp_median": round(float(n["logp"].median()), 3),
            "logp_gap": round(float(n["logp"].median() - a["logp"].median()), 3),
            "actives_mw_median": round(float(a["mw"].median()), 1),
            "negatives_mw_median": round(float(n["mw"].median()), 1),
            "mw_gap": round(float(n["mw"].median() - a["mw"].median()), 1),
            "actives_hac_median": float(a["hac"].median()),
            "negatives_hac_median": float(n["hac"].median()),
        })

    table = pd.DataFrame(rows)
    table.to_csv(HERE / "cap_property_balance.csv", index=False)
    print(table.to_string(index=False))

    original = pd.DataFrame([
        {"pool": "unmatched (206/2978)", "actives_logp": 3.003, "negatives_logp": 1.910},
    ])
    print()
    print("reference: unmatched pool had actives 3.003 vs decoys 1.910, "
          "a gap of +1.09 in favour of the actives.")

    # does a single descriptor separate the cap-50 pool?
    from sklearn.metrics import roc_auc_score
    exam.K_NEGATIVES = 50
    pairs = exam.match_pairs(actives, lib_props)
    covered = sorted(set(pairs["active_id"]))
    negatives = sorted(set(pairs["negative_id"]))
    mols = covered + negatives
    y = np.array([1 if m in set(covered) else 0 for m in mols])
    logp = properties.loc[mols, "logp"].to_numpy(dtype=float)
    auc = roc_auc_score(y, -logp)   # less greasy = predicted active
    print(f"cap-50 pool, logP alone with the sign learned from data: "
          f"AUROC {max(auc, 1-auc):.3f} (orientation {'negative' if auc > 0.5 else 'positive'})")

    summary = {
        "caps": rows,
        "cap50_logp_gap": rows[-1]["logp_gap"],
        "cap5_logp_gap": rows[0]["logp_gap"],
        "note": ("a negative gap means the negatives are greasier than the actives, "
                 "which is the reverse of the unmatched pool and still a confound"),
    }
    (HERE / "cap_property_balance.json").write_text(json.dumps(summary, indent=2),
                                                   encoding="utf-8")


if __name__ == "__main__":
    main()
