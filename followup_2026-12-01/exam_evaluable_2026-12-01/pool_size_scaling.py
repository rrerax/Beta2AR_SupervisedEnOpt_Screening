"""Step 1 of fixing the benchmark: enlarge the caliper-matched pool.

The December exam used at most five negatives per active, which gave 203 actives
and 993 negatives, i.e. 11 top-1% slots. That is the minimum the pre-registered
rule will accept, and at that size the enrichment estimate is unstable.

The negatives are already docked. Raising the cap costs no docking runs and
buys statistical power. This script reports the pool at caps of 5, 20 and 50 and
scores each one, so the effect of pool size is visible directly.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

OUT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("exam_v2", OUT / "run_exam_v2.py")
exam = importlib.util.module_from_spec(spec)
spec.loader.exec_module(exam)

CAPS = [5, 20, 50]
SEED = 42


def enrich(scores, labels, pct):
    k = max(int(len(scores) * pct), 1)
    order = np.argsort(-np.asarray(scores, dtype=float))
    pos = max(int(labels.sum()), 1)
    return float(labels[order[:k]].sum() / pos) / pct, k, int(labels[order[:k]].sum())


def main() -> None:
    library = exam.load_wide(exam.REPO / "results/tables/docking_scores.csv").dropna()
    decoys = exam.load_wide(exam.REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    scores = pd.concat([decoys, library])
    scores = scores[~scores.index.duplicated()]

    actives_tbl = pd.concat([
        pd.read_csv(exam.REPO / "data/training/beta2ar_actives_in_library.csv",
                    usecols=["molecule_chembl_id", "smiles"]).rename(
                        columns={"molecule_chembl_id": "ligand_id"}),
        pd.read_csv(exam.REPO / "data/training/beta2ar_actives_expand_docked.csv",
                    usecols=["ligand_id", "smiles"]),
    ], ignore_index=True).drop_duplicates("ligand_id")

    smiles = {}
    for path, col in (("results/tables/ligand_manifest.csv", "ligand_id"),):
        frame = pd.read_csv(exam.REPO / path, usecols=[col, "smiles"])
        for lid, smi in frame[[col, "smiles"]].itertuples(index=False):
            smiles.setdefault(str(lid), smi)
    for lid, smi in actives_tbl[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(lid), smi)

    props = {}
    for lid, smi in smiles.items():
        rec = exam.describe(smi)
        if rec:
            props[lid] = rec
    properties = pd.DataFrame.from_dict(props, orient="index")

    actives = properties.loc[[a for a in actives_tbl["ligand_id"].astype(str)
                              if a in properties.index and a in scores.index]]
    library_ids = [m for m in library.index.astype(str)
                   if m in properties.index and m not in set(actives.index)
                   and properties.at[m, "canonical_smiles"] not in set(actives["canonical_smiles"])]
    lib_props = properties.loc[library_ids]

    print(f"actives available: {len(actives)}   library non-actives available: {len(lib_props)}\n")
    rows = []
    for cap in CAPS:
        exam.K_NEGATIVES = cap
        pairs = exam.match_pairs(actives, lib_props)
        covered = sorted(set(pairs["active_id"]))
        negatives = sorted(set(pairs["negative_id"]))
        molecules = covered + negatives
        labels = np.array([1 if m in set(covered) else 0 for m in molecules])
        oriented = -scores.loc[molecules, exam.CONF_4LDE].to_numpy(dtype=float)
        mean5 = -scores.loc[molecules, exam.SCORE_COLS].mean(axis=1).to_numpy(dtype=float)
        logp = lib_props["logp"] if False else properties.loc[molecules, "logp"].to_numpy(dtype=float)
        auc = roc_auc_score(labels, oriented)
        ef, k, hits = enrich(oriented, labels, 0.01)
        rows.append({
            "cap": cap,
            "actives": len(covered),
            "negatives": len(negatives),
            "molecules": len(molecules),
            "top1_slots": int(len(molecules) * 0.01),
            "auroc_4lde": round(float(auc), 4),
            "auroc_mean5": round(float(roc_auc_score(labels, mean5)), 4),
            "auroc_logp": round(float(roc_auc_score(labels, logp)), 4),
            "ef1_4lde": round(ef, 3),
            "top1_hits": hits,
        })
        print(f"cap={cap:<3d} actives={len(covered):<4d} negs={len(negatives):<5d} "
              f"molecules={len(molecules):<5d} top1={int(len(molecules)*0.01):<4d} "
              f"AUROC 4LDE={auc:.3f} mean5={rows[-1]['auroc_mean5']:.3f} "
              f"logP={rows[-1]['auroc_logp']:.3f}  EF1%={ef:.2f} ({hits} hits)")

    table = pd.DataFrame(rows)
    table.to_csv(OUT / "pool_size_scaling.csv", index=False)
    print(f"\nwrote {OUT / 'pool_size_scaling.csv'}")


if __name__ == "__main__":
    main()
