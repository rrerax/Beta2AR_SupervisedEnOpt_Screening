#!/usr/bin/env python3
"""Is the pilot panel a fair draw from the cap-50 pool?

The panel's negatives have a median logP of 3.409 while the pool they were drawn
from has 2.964. A uniform draw of 100 from 6,365 should not move a median that far,
so this script tests the sampler rather than assuming it is fine.

Steps
-----
1. rebuild properties once and cache them, so later steps are fast
2. rebuild the cap-50 pool and cache it
3. report the panel against the pool on four properties
4. repeat the same draw under 500 other seeds and locate seed 20261208 in that
   distribution

Output: panel_fairness.json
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
CACHE = HERE / "cache"
SEED = 20261208
N_DRAW = 100


def load_exam():
    spec = importlib.util.spec_from_file_location("exam_v2", EXAM)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_cache(exam) -> tuple[pd.DataFrame, list[str], list[str]]:
    CACHE.mkdir(exist_ok=True)
    props_path = CACHE / "properties.csv"
    pool_path = CACHE / "cap50_pool.json"

    if props_path.exists() and pool_path.exists():
        props = pd.read_csv(props_path, index_col=0)
        pool = json.loads(pool_path.read_text())
        return props, pool["actives"], pool["negatives"]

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
    for a, b in man[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(a), b)

    described = {}
    for lid, smi in smiles.items():
        rec = exam.describe(smi)
        if rec:
            described[lid] = rec
    props = pd.DataFrame.from_dict(described, orient="index")
    props.to_csv(props_path)

    actives = props.loc[[a for a in act_tbl["ligand_id"].astype(str)
                         if a in props.index and a in scores.index]]
    canon = set(actives["canonical_smiles"])
    lib_ids = [m for m in library.index.astype(str)
               if m in props.index and m not in set(actives.index)
               and props.at[m, "canonical_smiles"] not in canon]
    exam.K_NEGATIVES = 50
    pairs = exam.match_pairs(actives, props.loc[lib_ids])
    pool = {"actives": sorted(set(pairs["active_id"])),
            "negatives": sorted(set(pairs["negative_id"]))}
    pool_path.write_text(json.dumps(pool))
    return props, pool["actives"], pool["negatives"]


def main() -> None:
    exam = load_exam()
    props, covered, negatives = build_cache(exam)
    print(f"pool: {len(covered)} actives, {len(negatives)} negatives")

    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    pn = panel[panel.ligand_class != "active"]["ligand_id"].tolist()
    pa = panel[panel.ligand_class == "active"]["ligand_id"].tolist()

    cols = ["logp", "mw", "hac", "hbd"]
    pool_neg = props.loc[negatives, cols]
    pool_act = props.loc[covered, cols]
    drawn_neg = props.loc[pn, cols]
    drawn_act = props.loc[pa, cols]

    print("\n=== negatives: drawn vs pool ===")
    for c in cols:
        print(f"  {c:<6} pool median {pool_neg[c].median():8.2f}   "
              f"drawn median {drawn_neg[c].median():8.2f}   "
              f"shift {drawn_neg[c].median()-pool_neg[c].median():+7.2f}")

    print("\n=== actives: drawn vs pool ===")
    for c in cols:
        print(f"  {c:<6} pool median {pool_act[c].median():8.2f}   "
              f"drawn median {drawn_act[c].median():8.2f}   "
              f"shift {drawn_act[c].median()-pool_act[c].median():+7.2f}")

    # where does this draw sit among 500 other draws?
    logp_neg = pool_neg["logp"].to_numpy()
    rng = np.random.default_rng(0)
    meds = []
    for _ in range(500):
        idx = rng.choice(len(logp_neg), size=N_DRAW, replace=False)
        meds.append(np.median(logp_neg[idx]))
    meds = np.array(meds)

    # the actual draw, reproduced
    rng2 = np.random.default_rng(SEED)
    pick_act = sorted(rng2.choice(covered, size=min(N_DRAW, len(covered)), replace=False))
    pick_neg = sorted(rng2.choice(negatives, size=min(N_DRAW, len(negatives)), replace=False))
    got_median = float(np.median(props.loc[list(pick_neg), "logp"]))
    pct = float((meds >= got_median).mean())

    print(f"\n=== is the draw typical? ===")
    print(f"  500 uniform draws of {N_DRAW}: median of medians {np.median(meds):.3f}, "
          f"sd {meds.std(ddof=1):.3f}")
    print(f"  the actual draw gives {got_median:.3f}")
    print(f"  fraction of uniform draws at least this high: {pct:.3f}")

    out = {
        "pool": {"actives": len(covered), "negatives": len(negatives)},
        "negatives_drawn_vs_pool": {
            c: {"pool_median": round(float(pool_neg[c].median()), 3),
                "drawn_median": round(float(drawn_neg[c].median()), 3)}
            for c in cols},
        "actives_drawn_vs_pool": {
            c: {"pool_median": round(float(pool_act[c].median()), 3),
                "drawn_median": round(float(drawn_act[c].median()), 3)}
            for c in cols},
        "uniform_draw_medians": {"median": round(float(np.median(meds)), 3),
                                 "sd": round(float(meds.std(ddof=1)), 3),
                                 "min": round(float(meds.min()), 3),
                                 "max": round(float(meds.max()), 3)},
        "actual_draw_median": round(got_median, 3),
        "p_value_one_sided": round(pct, 4),
    }
    (HERE / "panel_fairness.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\nwrote panel_fairness.json")


if __name__ == "__main__":
    main()
