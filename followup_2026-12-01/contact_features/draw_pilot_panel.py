#!/usr/bin/env python3
"""Stage A of the contact-fingerprint pilot: draw the ligand panel.

The panel is drawn from the cap-50 caliper-matched pool that the December exam
built, so that the comparison happens on a pool that can attribute signal to the
method. Nothing is cherry-picked: one fixed seed decides which actives and which
matched negatives enter the pilot.

Outputs
-------
pilot_ligands.csv   ligand_id, class, smiles
pilot_panel.json    the draw, the pool it came from, and the counts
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

SEED = 20261208
N_ACTIVES = 100
N_DECOYS = 100
CAP = 50          # the pool the December work recommended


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

    smiles = {}
    for lid, smi in act_tbl[["ligand_id", "smiles"]].itertuples(index=False):
        smiles[str(lid)] = smi
    man = pd.read_csv(REPO / "results/tables/ligand_manifest.csv",
                      usecols=["ligand_id", "smiles"])
    for lid, smi in man[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(lid), smi)
    dec_tbl = pd.read_csv(REPO / "data/training/dude_decoys_for_dock.csv",
                          usecols=["ligand_id", "smiles"])
    for lid, smi in dec_tbl[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(lid), smi)

    props = {}
    for lid, smi in smiles.items():
        rec = exam.describe(smi)
        if rec:
            props[lid] = rec
    properties = pd.DataFrame.from_dict(props, orient="index")

    actives = properties.loc[[a for a in act_tbl["ligand_id"].astype(str)
                              if a in properties.index and a in scores.index]]
    active_canon = set(actives["canonical_smiles"])
    lib_ids = [m for m in library.index.astype(str)
               if m in properties.index and m not in set(actives.index)
               and properties.at[m, "canonical_smiles"] not in active_canon]
    lib_props = properties.loc[lib_ids]

    # rebuild the cap-50 caliper-matched pool
    exam.K_NEGATIVES = CAP
    pairs = exam.match_pairs(actives, lib_props)
    covered = sorted(set(pairs["active_id"]))
    negatives = sorted(set(pairs["negative_id"]))
    print(f"cap-{CAP} pool: {len(covered)} actives, {len(negatives)} matched negatives")

    rng = np.random.default_rng(SEED)
    pick_act = sorted(rng.choice(covered, size=min(N_ACTIVES, len(covered)), replace=False))
    pick_neg = sorted(rng.choice(negatives, size=min(N_DECOYS, len(negatives)), replace=False))

    rows = []
    for lid in pick_act:
        rows.append(dict(ligand_id=lid, ligand_class="active",
                         smiles=smiles[lid],
                         logp=properties.at[lid, "logp"],
                         hac=properties.at[lid, "hac"]))
    for lid in pick_neg:
        rows.append(dict(ligand_id=lid, ligand_class="matched_negative",
                         smiles=smiles[lid],
                         logp=properties.at[lid, "logp"],
                         hac=properties.at[lid, "hac"]))
    panel = pd.DataFrame(rows).drop_duplicates("ligand_id")
    panel.to_csv(HERE / "pilot_ligands.csv", index=False)

    a = panel[panel.ligand_class == "active"]
    n = panel[panel.ligand_class == "matched_negative"]
    summary = {
        "seed": SEED,
        "pool_cap": CAP,
        "pool_actives": len(covered),
        "pool_negatives": len(negatives),
        "drawn_actives": len(a),
        "drawn_negatives": len(n),
        "runs_if_five_conformations": int(5 * len(panel)),
        "logp_median_actives": round(float(a.logp.median()), 3),
        "logp_median_negatives": round(float(n.logp.median()), 3),
        "hac_median_actives": float(a.hac.median()),
        "hac_median_negatives": float(n.hac.median()),
    }
    (HERE / "pilot_panel.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
