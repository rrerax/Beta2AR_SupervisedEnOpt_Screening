#!/usr/bin/env python3
"""Redraw the pilot panel with logP-matched pairs (v2).

Why this replaces v1
--------------------
v1 drew 100 actives and 100 negatives independently from the cap-50 pool. The
pool itself is well matched (actives logP 2.969, negatives 2.964), but the draw
came out imbalanced: actives 2.821, negatives 3.409. `check_panel_fairness.py`
puts that at p = 0.008 against 500 uniform draws of the same size, and the shift
goes both ways at once, which widens the gap.

The pilot exists to test contact features on a pool that can attribute signal to
the method. A panel with a 0.59 logP gap reintroduces exactly the confound the
December work identified, in the opposite direction, and would make a negative
result uninterpretable.

What v2 does
------------
Draws 100 pairs instead of 100 + 100 independently: each active is paired with one
negative whose logP is within 0.15 and whose molecular weight is within 30 Da,
using the same greedy matcher as the December exam, with the caliper tightened.
Pairs where no negative qualifies are dropped rather than forced.

This is declared before the comparison runs, and does not change the four models,
the folds, the seeds, or the pass rule.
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
N_PAIRS = 100
TIGHT = {"logp": 0.15, "mw": 30.0, "hbd": 1.0, "hba": 1.0, "charge": 0.0}


def load_exam():
    spec = importlib.util.spec_from_file_location("exam_v2", EXAM)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    exam = load_exam()
    props = pd.read_csv(CACHE / "properties.csv", index_col=0)
    pool = json.loads((CACHE / "cap50_pool.json").read_text())
    covered, negatives = pool["actives"], pool["negatives"]

    library = exam.load_wide(REPO / "results/tables/docking_scores.csv").dropna()
    decoys = exam.load_wide(REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    scores = pd.concat([decoys, library])
    scores = scores[~scores.index.duplicated()]

    act_props = props.loc[[a for a in covered if a in props.index]]
    neg_props = props.loc[[n for n in negatives if n in props.index]]

    exam.CALIPER = TIGHT
    exam.MATCH_FEATURES = ["logp", "mw", "hbd", "hba", "charge"]
    exam.K_NEGATIVES = 1
    pairs = exam.match_pairs(act_props, neg_props)
    print(f"tight caliper (logP +-{TIGHT['logp']}, MW +-{TIGHT['mw']:.0f}): "
          f"{len(pairs)} pairs from {len(act_props)} actives")

    rng = np.random.default_rng(SEED)
    if len(pairs) > N_PAIRS:
        idx = rng.choice(len(pairs), size=N_PAIRS, replace=False)
        pairs = pairs.iloc[np.sort(idx)].reset_index(drop=True)

    rows = []
    for r in pairs.itertuples(index=False):
        for lid, cls in ((r.active_id, "active"), (r.negative_id, "matched_negative")):
            if lid not in scores.index:
                continue
            rows.append(dict(ligand_id=lid, ligand_class=cls,
                             pair_id=f"{r.active_id}|{r.negative_id}",
                             logp=float(props.at[lid, "logp"]),
                             mw=float(props.at[lid, "mw"]),
                             hac=float(props.at[lid, "hac"])))
    panel = pd.DataFrame(rows)

    # need SMILES for preparation
    smiles = {}
    man = pd.read_csv(REPO / "results/tables/ligand_manifest.csv",
                      usecols=["ligand_id", "smiles"])
    for a, b in man[["ligand_id", "smiles"]].itertuples(index=False):
        smiles[str(a)] = b
    act_tbl = pd.concat([
        pd.read_csv(REPO / "data/training/beta2ar_actives_in_library.csv",
                    usecols=["molecule_chembl_id", "smiles"]).rename(
                        columns={"molecule_chembl_id": "ligand_id"}),
        pd.read_csv(REPO / "data/training/beta2ar_actives_expand_docked.csv",
                    usecols=["ligand_id", "smiles"]),
    ], ignore_index=True).drop_duplicates("ligand_id")
    for a, b in act_tbl[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(a), b)
    panel["smiles"] = panel.ligand_id.map(smiles)
    panel = panel.dropna(subset=["smiles"]).drop_duplicates("ligand_id")
    panel.to_csv(HERE / "pilot_ligands_v2.csv", index=False)

    a = panel[panel.ligand_class == "active"]
    n = panel[panel.ligand_class == "matched_negative"]
    summary = {
        "seed": SEED,
        "design": "one negative per active, logP within 0.15, MW within 30 Da",
        "caliper": TIGHT,
        "drawn_actives": len(a),
        "drawn_negatives": len(n),
        "logp_median_actives": round(float(a.logp.median()), 3),
        "logp_median_negatives": round(float(n.logp.median()), 3),
        "logp_gap": round(float(n.logp.median() - a.logp.median()), 3),
        "mw_median_actives": round(float(a.mw.median()), 1),
        "mw_median_negatives": round(float(n.mw.median()), 1),
        "hac_median_actives": float(a.hac.median()),
        "hac_median_negatives": float(n.hac.median()),
        "runs_if_five_conformations": int(5 * len(panel)),
    }
    (HERE / "pilot_panel_v2.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
