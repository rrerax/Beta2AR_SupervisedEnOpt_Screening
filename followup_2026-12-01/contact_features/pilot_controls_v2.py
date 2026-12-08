"""Which controls are valid for the pilot, and what the contacts actually show.

Two corrections to the first control attempt
-------------------------------------------
The within-scaffold label permutation looked like it destroyed the signal
(real 0.840, null mean 0.838). It did not: 150 of the 200 panel molecules sit on
their own scaffold, so for three quarters of the panel the permutation cannot
change a label. That control was measuring itself.

The valid controls, in increasing strictness:

  C1  global label permutation            - tests whether anything at all is fitted
  C2  scaffold-block permutation          - the whole scaffold's labels move together,
                                            so the model cannot pass by memorising
                                            "this chemotype is active"
  C3  contact-feature inspection          - not a statistical control. It asks whether
                                            the features that separate the classes are
                                            the ones beta-2 chemistry already predicts.

C2 is the one that matters for the pilot's claim. Because most scaffolds are
singletons it is close to C1, but the difference is exactly the part attributable to
multi-molecule chemotypes, and reporting that split is more informative than
reporting either number alone.

Usage:
    python pilot_controls_v2.py [--n 200]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

from pilot_negative_control import build, oof

HERE = Path(__file__).resolve().parent
PHARMACOPHORE = ["n_ASP113", "p_ASP113", "d_ASP113",
                 "n_SER203", "p_SER203", "hb_SER203",
                 "n_SER207", "p_SER207", "hb_SER207",
                 "n_ASN312", "p_ASN312"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    args = ap.parse_args()

    matrix, desc_df, feat_cols, y, groups = build()
    rng = np.random.default_rng(20261209)
    X = matrix[feat_cols]

    real_auc = float(np.mean([roc_auc_score(y, oof(X, y, groups, s)) for s in range(42, 52)]))
    print(f"panel {len(y)}  actives {int(y.sum())}  real B2 AUROC {real_auc:.4f}")

    blocks = [np.where(groups == s)[0] for s in pd.unique(groups)]
    sizes = np.array([len(b) for b in blocks])
    print(f"scaffolds {len(blocks)}  singleton {int((sizes==1).sum())}  "
          f"multi {int((sizes>1).sum())} covering {int(sizes[sizes>1].sum())} molecules")

    # C1 global
    null1 = []
    for _ in range(args.n):
        yp = rng.permutation(y)
        if len(np.unique(yp)) < 2:
            continue
        null1.append(roc_auc_score(yp, oof(X, yp, groups, 42)))
    null1 = np.array(null1)

    # C2 scaffold-block: move each scaffold's label block as a unit, which keeps
    # the within-scaffold label pattern intact and destroys only the between-
    # scaffold correspondence. A model that memorises chemotypes cannot exploit it.
    lab_sets = [frozenset(y[b]) for b in blocks]
    null2 = []
    for _ in range(args.n):
        order = rng.permutation(len(blocks))
        yp = y.copy()
        for i, b in enumerate(blocks):
            src = blocks[order[i]]
            pat = y[src]
            # align pattern length: if the donor block differs in size, repeat it
            yp[b] = np.resize(pat, len(b))
        if len(np.unique(yp)) < 2 or yp.sum() < 10:
            continue
        null2.append(roc_auc_score(yp, oof(X, yp, groups, 42)))
    null2 = np.array(null2)

    print("\n=== controls ===")
    for name, arr in (("C1 global permutation", null1),
                      ("C2 scaffold-block permutation", null2)):
        p = float((arr >= real_auc).mean())
        print(f"  {name:30s} null mean {arr.mean():.4f}  p95 {np.percentile(arr,95):.4f}  "
              f"max {arr.max():.4f}   p={p:.4f}   n_draws={len(arr)}")

    # C3: are the discriminating features the expected ones?
    print("\n=== C3 which contact features separate the classes ===")
    rows = []
    for c in feat_cols:
        a = matrix.loc[y == 1, c].to_numpy(dtype=float)
        n = matrix.loc[y == 0, c].to_numpy(dtype=float)
        if np.all(np.isnan(a)) or np.all(np.isnan(n)):
            continue
        u = stats.mannwhitneyu(a, n, nan_policy="omit")
        rows.append({"feature": c, "active_mean": float(np.nanmean(a)),
                     "negative_mean": float(np.nanmean(n)),
                     "diff": float(np.nanmean(a) - np.nanmean(n)),
                     "p": float(u.pvalue)})
    tab = pd.DataFrame(rows).sort_values("p")
    tab["is_pharmacophore"] = tab.feature.isin(PHARMACOPHORE)
    print(tab.head(15).to_string(index=False))
    print(f"\npharmacophore features among the 15 most significant: "
          f"{int(tab.head(15)['is_pharmacophore'].sum())} of {int(tab['is_pharmacophore'].sum())} tested")

    # The single most diagnostic check: does the classic Asp113 salt bridge alone
    # separate the classes?
    print("\n=== single-feature AUROC for the pharmacophore contacts ===")
    single = []
    for c in PHARMACOPHORE:
        if c not in matrix.columns:
            continue
        v = matrix[c].to_numpy(dtype=float)
        if np.nanstd(v) == 0:
            single.append({"feature": c, "auroc": 0.5, "note": "constant"})
            continue
        single.append({"feature": c, "auroc": float(roc_auc_score(y, np.nan_to_num(v)))})
    print(pd.DataFrame(single).to_string(index=False))

    out = {
        "real_B2_auroc": real_auc,
        "C1_global": {"mean": float(null1.mean()), "p95": float(np.percentile(null1, 95)),
                      "max": float(null1.max()), "p": float((null1 >= real_auc).mean())},
        "C2_scaffold_block": {"mean": float(null2.mean()), "p95": float(np.percentile(null2, 95)),
                              "max": float(null2.max()), "p": float((null2 >= real_auc).mean()),
                              "n_draws": int(len(null2))},
        "scaffolds": {"total": int(len(blocks)), "singleton": int((sizes == 1).sum())},
        "top_features": tab.head(15).to_dict(orient="records"),
        "pharmacophore_single": single,
    }
    (HERE / "pilot_controls_v2.json").write_text(json.dumps(out, indent=2))
    tab.to_csv(HERE / "pilot_feature_discrimination.csv", index=False)
    print("\nwrote pilot_controls_v2.json, pilot_feature_discrimination.csv")


if __name__ == "__main__":
    main()
