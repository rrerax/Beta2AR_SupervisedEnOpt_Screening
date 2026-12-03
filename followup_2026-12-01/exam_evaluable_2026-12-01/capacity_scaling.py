"""Would deeper architecture help? Test capacity scaling on the real pool.

The question behind ResNet and Transformer is whether a model is limited by
optimisation or by information. This script answers the second half directly:
fit models of increasing capacity to the same five docking scores and see
whether the ceiling moves.

If a linear model with six parameters and a deep boosted ensemble land in the
same place, the limit is the input, not the architecture.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from xgboost import XGBClassifier

REPO = Path(r"D:\repositories\Beta2AR_SupervisedEnOpt_Screening")
OUT = REPO / "followup_2026-12-01/exam_evaluable_2026-12-01"
SCORE_COLS = ["inactive_carazolol_2RH1", "inactive_carazolol_5D5A",
              "active_gs_complex_3SN6", "active_bi167107_4LDE", "active_hbi_4LDL"]


def load_wide(path):
    frame = pd.read_csv(path, usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    frame["ligand_id"] = frame["ligand_id"].astype(str)
    return frame.pivot_table(index="ligand_id", columns="conformation_id",
                             values="best_score_kcal_mol", aggfunc="first")[SCORE_COLS]


def oof(model_factory, X, y, groups, seeds=range(42, 52)):
    scores = np.zeros(len(X))
    for seed in seeds:
        splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
        fold = np.full(len(X), np.nan)
        for tr, te in splitter.split(X, y, groups):
            if len(np.unique(y[tr])) < 2:
                continue
            m = model_factory(seed)
            m.fit(X.iloc[tr], y[tr])
            fold[te] = m.predict_proba(X.iloc[te])[:, 1]
        scores += fold
    return scores / len(list(seeds))


def main() -> None:
    pairs = pd.read_csv(OUT / "library_matched_pairs.csv")
    actives = set(pairs["active_id"].astype(str))
    negatives = set(pairs["negative_id"].astype(str))
    wide = pd.concat([load_wide(REPO / "results/tables/docking_scores.csv"),
                      load_wide(REPO / "results/tables/docking_scores_decoy_set.csv")])
    wide = wide[~wide.index.duplicated()]

    molecules = [m for m in list(actives) + list(negatives) if m in wide.index]
    y = np.array([1 if m in actives else 0 for m in molecules])
    X = -wide.loc[molecules, SCORE_COLS]          # negate: higher = better
    groups = pd.Series([m[:8] for m in molecules]).to_numpy()

    print(f"pool {len(molecules)}  positives {y.sum()}  negatives {(1-y).sum()}")
    print(f"features {X.shape[1]}\n")

    def xgb(depth, n_est=15):
        return lambda seed: XGBClassifier(
            n_estimators=n_est, learning_rate=0.3, max_depth=depth,
            scale_pos_weight=(1 - y.mean()) / y.mean(),
            random_state=seed, n_jobs=1, verbosity=0, eval_metric="logloss")

    models = {
        "linear (logistic, 6 params)": lambda seed: make_pipeline(
            StandardScaler(), LogisticRegression(C=1.0, max_iter=1000)),
        "linear, 3-way interactions": lambda seed: make_pipeline(
            StandardScaler(), LogisticRegression(C=0.1, max_iter=2000)),
        "XGBoost depth 3": xgb(3),
        "XGBoost depth 6 (used)": xgb(6),
        "XGBoost depth 12": xgb(12),
        "XGBoost depth 12, 200 trees": xgb(12, 200),
    }

    results = {}
    print(f"{'model':<32s} {'AUROC':>7s}")
    print("-" * 42)
    for name, factory in models.items():
        s = oof(factory, X, y, groups)
        auc = roc_auc_score(y, s)
        results[name] = round(float(auc), 4)
        print(f"{name:<32s} {auc:7.4f}")

    # information ceiling: best single feature, and best 2-feature product
    best_single = max(roc_auc_score(y, X[c]) for c in X.columns)
    print(f"\n{'best single feature':<32s} {best_single:7.4f}")

    # how much of the 5 features is redundant? correlation matrix
    corr = X.corr().values
    off = corr[np.triu_indices_from(corr, 1)]
    print(f"\npairwise correlation between the 5 scores: "
          f"min {off.min():.2f}, median {np.median(off):.2f}, max {off.max():.2f}")
    print(f"effective independent features (1 / mean |corr| proxy): "
          f"{X.shape[1] / (1 + (X.shape[1]-1)*np.abs(off).mean()):.1f} of 5")

    (OUT / "capacity_scaling.json").write_text(
        json.dumps({"n_positives": int(y.sum()), "n_features": int(X.shape[1]),
                    "results": results, "best_single_feature": round(float(best_single), 4),
                    "mean_abs_pairewise_corr": round(float(np.abs(off).mean()), 3)}, indent=2),
        encoding="utf-8")
    print(f"\nwrote {OUT / 'capacity_scaling.json'}")


if __name__ == "__main__":
    main()
