"""Why does the contact model rank the triad molecule last?

`Z46204314` is the only panel molecule that reproduces the full agonist triad
(Asp113 + Ser203 + Ser207) in three of five receptor conformations, which is the
claim the purchase document is built on. The contact model, trained on the pilot,
puts it at 45 of 50 with a score of 0.036. Those two statements cannot both be
describing the same thing, so one of them is measuring something unintended.

This script finds out which, by decomposing the model's input for that molecule
against the panel molecules it prefers. It reports the per-feature contribution, so
the answer is a named feature rather than "the model disagrees".

Usage:
    python diagnose_contact_rank.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "followup_2026-12-01" / "contact_features"


def feature_columns(df):
    cols = ([c for c in df.columns if c[0] in "ndp" and c != "n_ligand_hydrogens"]
            + ["total_contacts", "distinct_residues", "hydrophobic_fraction",
               "polar_pairs", "buried_fraction"])
    return [c for c in dict.fromkeys(cols) if c in df.columns]


def main():
    from rescore_panel_with_contacts import feature_columns as fc

    pf = pd.read_csv(PILOT / "pilot_features.csv")
    pl = pd.read_csv(PILOT / "pilot_ligands.csv")
    fcols = fc(pf)
    Xtrain = pf.groupby("ligand_id")[fcols].mean()
    ytrain = pl.set_index("ligand_id").loc[Xtrain.index, "ligand_class"].eq("active").astype(int)

    mu = Xtrain.mean()
    sd = Xtrain.std(ddof=0).replace(0, np.nan)
    Z = ((Xtrain - mu) / sd).fillna(0.0)

    from sklearn.linear_model import LogisticRegression
    lr = LogisticRegression(C=1.0, max_iter=3000)
    lr.fit(Z, ytrain)
    coef = pd.Series(lr.coef_[0], index=fcols)

    panel = pd.read_csv(HERE / "purchase_panel.csv").set_index("ligand_id")
    pc = pd.read_csv(HERE / "panel_contacts_all.csv")
    Xpanel = pc.groupby("ligand")[fcols].mean()
    Zp = ((Xpanel - mu) / sd).fillna(0.0)
    contrib = Zp * coef  # per-feature log-odds contribution

    resc = pd.read_csv(HERE / "panel_contact_rescored.csv").set_index("ligand_id")
    top = resc.nsmallest(1, "contact_rank").index[0]

    print("=== the model's ten largest weights, in log-odds per SD ===")
    print(coef.reindex(coef.abs().sort_values(ascending=False).index).head(10).round(4).to_string())

    print(f"\n=== contribution comparison: Z46204314 vs {top} (contact rank 1) ===")
    cmp = pd.DataFrame({
        "Z46204314_value": Xpanel.loc["Z46204314"],
        "triad_contrib": contrib.loc["Z46204314"],
        f"{top}_value": Xpanel.loc[top],
        "top_contrib": contrib.loc[top],
    })
    cmp["advantage"] = cmp["triad_contrib"] - cmp["top_contrib"]
    print(cmp.sort_values("advantage").round(3).to_string())

    print("\n=== totals ===")
    for lid in ("Z46204314", top):
        c = contrib.loc[lid]
        print(f"  {lid:12s} total log-odds {c.sum():+.3f}   "
              f"positive {c[c>0].sum():+.3f}   negative {c[c<0].sum():+.3f}")

    # Which features drive the gap?
    gap = contrib.loc["Z46204314"] - contrib.loc[top]
    print("\n=== features costing Z46204314 the most against the top-ranked molecule ===")
    print(gap.nsmallest(8).round(3).to_string())
    print("\n=== features where it gains ===")
    print(gap.nlargest(8).round(3).to_string())

    # Is the model simply rewarding contact count? That would be the size confound
    # again, in a different costume.
    raw = Xpanel.copy()
    raw["contact_score"] = resc.loc[Xpanel.index, "contact_score"]
    for c in ("total_contacts", "distinct_residues", "buried_fraction"):
        if c in raw.columns:
            r = raw[["contact_score", c]].corr(method="spearman").iloc[0, 1]
            print(f"\nSpearman(contact_score, {c}) = {r:+.3f}")
    if "mw" in panel.columns:
        m = panel.loc[Xpanel.index, "mw"]
        r = np.corrcoef(raw["contact_score"], m)[0, 1]
        print(f"Pearson(contact_score, MW)        = {r:+.3f}")

    out = {
        "top_weight_features": coef.abs().sort_values(ascending=False).head(10).round(4).to_dict(),
        "triad_total_logodds": float(contrib.loc["Z46204314"].sum()),
        "top_total_logodds": float(contrib.loc[top].sum()),
        "biggest_losses": gap.nsmallest(8).round(3).to_dict(),
        "biggest_gains": gap.nlargest(8).round(3).to_dict(),
    }
    import json
    (HERE / "panel_rescore_diagnosis.json").write_text(json.dumps(out, indent=2))
    cmp.to_csv(HERE / "panel_rescore_contributions.csv")
    print("\nwrote panel_rescore_diagnosis.json, panel_rescore_contributions.csv")


if __name__ == "__main__":
    main()
