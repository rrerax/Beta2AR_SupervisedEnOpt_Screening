"""Does the five-conformation ensemble help as a *consensus filter* rather than a mean?

The repository already established that averaging the five conformations does not
beat the 4LDE score alone (AUROC 0.553 against 0.584, and top-1% enrichment 0.00
against 0.49). That result is about the mean.

There is a different way to use an ensemble, and it has not been tested here: a
molecule that scores well against every crystal conformation is a different claim
from a molecule that scores well on average. Averaging lets one very good
conformation carry four bad ones. A consensus rule does not.

This matters for a discovery list, which is short and read at the top, where the
mean was measured to be empty (top-1% enrichment 0.00). The question is whether
any selector produces a top 20 worth buying.

The pool is the evaluable one from 2026-12-01: library_property_matched, 203
actives and 993 negatives, all already docked. No new docking is run.

Usage:
    python consensus_selector.py
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
SCORES = ROOT / "results" / "tables" / "docking_scores.csv"
PAIRS = ROOT / "followup_2026-12-01" / "exam_evaluable_2026-12-01" / "library_matched_pairs.csv"
OUT = Path(__file__).resolve().parent

CONFS = [
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
    "active_gs_complex_3SN6",
    "inactive_carazolol_5D5A",
    "inactive_carazolol_2RH1",
]


def ef(hits_in_top, n_top, total_hits, n_total):
    if n_top == 0 or total_hits == 0:
        return float("nan")
    return (hits_in_top / n_top) / (total_hits / n_total)


def evaluate(name, score, label):
    label = np.asarray(label)
    score = np.asarray(score, dtype=float)
    auroc = roc_auc_score(label, score)
    order = np.argsort(-score)
    total_hits = int(label.sum())
    n = len(label)
    out = {"selector": name, "auroc": round(float(auroc), 4), "n": n, "n_active": total_hits}
    for frac, tag in [(0.01, "ef1"), (0.05, "ef5"), (0.10, "ef10")]:
        k = max(1, int(round(frac * n)))
        out[tag] = round(ef(int(label[order[:k]].sum()), k, total_hits, n), 3)
    for k in (20, 50):
        if k <= n:
            out[f"actives_top{k}"] = int(label[order[:k]].sum())
    return out


def load_wide(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    frame["ligand_id"] = frame["ligand_id"].astype(str)
    wide = frame.pivot_table(
        index="ligand_id", columns="conformation_id", values="best_score_kcal_mol", aggfunc="first",
    )
    return wide


def main():
    # The actives that are not library members sit in the decoy-set table, so the
    # pool has to be assembled from both files exactly as run_exam_v2 does.
    library_scores = load_wide(ROOT / "results" / "tables" / "docking_scores.csv").dropna()
    decoy_scores = load_wide(ROOT / "results" / "tables" / "docking_scores_decoy_set.csv").dropna()
    sc = pd.concat([decoy_scores, library_scores])
    sc = sc[~sc.index.duplicated(keep="first")]
    print(f"score table: {len(sc)} ligands with all five conformations")

    pairs = pd.read_csv(PAIRS)
    actives = set(pairs["active_id"].unique())
    negatives = set(pairs["negative_id"].unique())
    negatives -= actives
    present = [c for c in CONFS if c in sc.columns]
    missing = [c for c in CONFS if c not in sc.columns]
    if missing:
        raise SystemExit(f"missing conformations in score table: {missing}")
    oriented = -sc[present]
    wide = oriented
    pool_ids = [i for i in sc.index if i in actives or i in negatives]
    pool = pd.DataFrame({"ligand_id": pool_ids})
    pool["label"] = pool["ligand_id"].isin(actives).astype(int)
    label = pool["label"].to_numpy()
    print(f"pool: {len(pool)} molecules, {int(label.sum())} actives, {len(pool) - int(label.sum())} negatives")

    W = wide.loc[pool["ligand_id"]]
    rows = []
    rows.append(evaluate("oriented five-conf mean (published)", W[present].mean(axis=1).to_numpy(), label))
    rows.append(evaluate("4LDE alone (published best single)", W["active_bi167107_4LDE"].to_numpy(), label))

    # Consensus 1: the worst conformation decides. A molecule must be acceptable
    # everywhere, so its score is its minimum across the ensemble. Scores share a
    # units, so this is the physically interpretable version.
    rows.append(evaluate("consensus: min across conformations", W[present].min(axis=1).to_numpy(), label))

    # Consensus 2: rank-space worst case. Vina scores are not strictly comparable
    # across receptors, ranks are, so this version assumes each conformation has
    # its own score scale.
    ranks = W[present].rank(pct=True, ascending=False)
    rows.append(evaluate("consensus: worst percentile rank", (1.0 - ranks.max(axis=1)).to_numpy(), label))

    # Consensus 3: how many conformations place the molecule in the top 5%.
    in_top = (ranks <= 0.05).sum(axis=1)
    rows.append(evaluate("consensus: count of confs in top 5%", in_top.to_numpy(), label))

    res = pd.DataFrame(rows)
    print("\n=== selectors on the evaluable pool ===")
    print(res.to_string(index=False))

    print("\n=== what a purchase list of 20 or 50 would contain ===")
    for r in rows:
        print(
            f"  {r['selector']:<42s} actives in top20: {r.get('actives_top20', 'n/a'):>4}   "
            f"in top50: {r.get('actives_top50', 'n/a'):>4}"
        )

    res.to_csv(OUT / "consensus_selector.csv", index=False)
    (OUT / "consensus_selector.json").write_text(res.to_json(orient="records", indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
