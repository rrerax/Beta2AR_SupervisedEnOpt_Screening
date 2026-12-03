#!/usr/bin/env python3
"""Recompute the two Stage-2 consensus baselines with the correct score orientation.

Why this file exists
--------------------
`scripts/06_train_supervised_enopt.py` reported AUROC 0.4133 (ensemble mean) and
0.4667 (ensemble best) for the Stage-2 pool of 48 actives against the rest of the
library. Those two numbers are below chance, which is impossible for a consensus
of docking scores that carry any signal at all. The cause was a sign orientation
error: Vina scores are negative-is-better, while `roc_auc_score` and the local
`enrichment_factor` both rank higher-is-better. The two baselines were therefore
ordered worst-first.

Multiplying a score by -1 maps AUROC a to 1 - a, which is why the reported values
sum to one with the correct ones:

    0.4133 + 0.5867 = 1.0000
    0.4667 + 0.5333 = 1.0000

The learned model was unaffected, because XGBoost infers the sign from the data.

This script rewrites only the two baseline rows of
`results/supervised_enopt/enopt_supervised_metrics.csv`. The model row is left
untouched and is still the record of the original run. It does not retrain
anything and does not touch the pickle.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

REPO = Path(__file__).resolve().parents[2]
METRICS = REPO / "results/supervised_enopt/enopt_supervised_metrics.csv"


def enrichment_factor(scores: np.ndarray, labels: np.ndarray, percent: float) -> float:
    """EF at the top `percent` of the ranked list. Higher score ranks first."""
    k = max(int(len(scores) * percent), 1)
    order = np.argsort(-scores)
    hits = int(labels[order[:k]].sum())
    positives = max(int(labels.sum()), 1)
    return float(hits / positives) / percent


def main() -> None:
    scores = pd.read_csv(REPO / "results/tables/docking_scores.csv",
                         usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    scores["ligand_id"] = scores["ligand_id"].astype(str)
    wide = scores.pivot_table(index="ligand_id", columns="conformation_id",
                              values="best_score_kcal_mol", aggfunc="first").dropna()

    actives = pd.read_csv(REPO / "data/training/beta2ar_actives_in_library.csv",
                          usecols=["molecule_chembl_id"])
    active_ids = set(actives["molecule_chembl_id"].astype(str))

    molecules = list(wide.index)
    labels = np.array([1 if m in active_ids else 0 for m in molecules])
    print(f"pool: {len(molecules)} molecules, {int(labels.sum())} actives")

    # Negative-is-better, so negate before ranking.
    oriented_mean = -wide.loc[molecules].mean(axis=1).to_numpy(dtype=float)
    oriented_best = -wide.loc[molecules].min(axis=1).to_numpy(dtype=float)

    corrected = {
        "ensemble_mean": {
            "auroc": round(float(roc_auc_score(labels, oriented_mean)), 4),
            "ef_1pct": round(enrichment_factor(oriented_mean, labels, 0.01), 3),
            "ef_5pct": round(enrichment_factor(oriented_mean, labels, 0.05), 3),
        },
        "ensemble_best": {
            "auroc": round(float(roc_auc_score(labels, oriented_best)), 4),
            "ef_1pct": round(enrichment_factor(oriented_best, labels, 0.01), 3),
            "ef_5pct": round(enrichment_factor(oriented_best, labels, 0.05), 3),
        },
    }
    for name, values in corrected.items():
        print(f"  {name:<16s} AUROC {values['auroc']:.4f}  "
              f"EF1% {values['ef_1pct']:.3f}  EF5% {values['ef_5pct']:.3f}")

    rows = list(csv.DictReader(METRICS.open(encoding="utf-8")))
    changed = 0
    for row in rows:
        if row["method"] in corrected:
            before = (row["auroc"], row["ef_1pct"], row["ef_5pct"])
            row.update({k: f"{v:.4f}" if k == "auroc" else f"{v:.3f}"
                        for k, v in corrected[row["method"]].items()})
            if before != (row["auroc"], row["ef_1pct"], row["ef_5pct"]):
                changed += 1

    with METRICS.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["method", "auroc", "ef_1pct", "ef_5pct"])
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nrewrote {changed} baseline rows in {METRICS.relative_to(REPO)}")
    print("model row unchanged; it was never affected by the sign error")


if __name__ == "__main__":
    main()
