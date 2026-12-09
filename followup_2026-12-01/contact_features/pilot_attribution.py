"""Per-interaction-bit attribution for the contact model.

Why this is the next step
-------------------------
The pilot established that the 44 contact features reach AUROC 0.840, and that
`p_ASP113` alone gives 0.757. So roughly 0.76 of the 0.84 is one bit — whether any
ligand N/O/S comes within 3.5 A of any Asp113 N/O/S. What is not known is whether
the other 43 features carry anything independent, and which ones.

That matters for a concrete decision: extending to 15,420 docking runs costs 88
hours, and the feature set to carry forward should be settled before that. If five
features give the same AUROC as 44, the extension should compute five, which also
changes what the extraction has to store.

Four questions, in order of how much they would change the plan:

Q1  How does AUROC fall as features are removed, worst-first?
Q2  Does the 0.757 from p_ASP113 survive a control that has nothing to do with
    residues — i.e. is Asp113 proximity separable from "the ligand has a positively
    charged amine that Vina places near an acidic residue"?
Q3  Are the remaining features independent of p_ASP113, or do they re-express it?
Q4  Which residues would a purely data-driven anova rank first, against the ones
    chosen by hand?

Q2 is the one that could invalidate the interpretation rather than refine it, so it
is tested against a ligand-side descriptor as well.

Usage:
    python pilot_attribution.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from scipy import stats
from sklearn.feature_selection import f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
BASIC_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[#6]=[O,S,N])]")
PHARMACOPHORE = {"ASP113", "SER203", "SER204", "SER207", "ASN312"}


def feature_columns(df):
    cols = ([c for c in df.columns if c[0] in "ndp" and c != "n_ligand_hydrogens"]
            + ["total_contacts", "distinct_residues", "hydrophobic_fraction",
               "polar_pairs", "buried_fraction"])
    return [c for c in dict.fromkeys(cols) if c in df.columns]


def oof(X, y, groups, seed, folds=5):
    sp = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    out = np.full(len(X), np.nan)
    for tr, te in sp.split(X, y, groups):
        if len(np.unique(y[tr])) < 2:
            continue
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=3000))
        m.fit(X.iloc[tr], y[tr])
        out[te] = m.predict_proba(X.iloc[te])[:, 1]
    return out


def auc_of(X, y, groups, seeds=range(42, 47)):
    return float(np.mean([roc_auc_score(y, oof(X, y, groups, s)) for s in seeds]))


def main():
    from pilot_aggregation_and_decorrelation import feature_columns as _fc  # noqa: F401

    feats = pd.read_csv(HERE / "pilot_features.csv")
    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    fcols = feature_columns(feats)

    lig = panel.set_index("ligand_id")
    y_all = lig["ligand_class"].eq("active").astype(int)

    Xm = feats.groupby("ligand_id")[fcols].mean()
    keep = [i for i in Xm.index if i in y_all.index]
    X = Xm.loc[keep]
    y = y_all.loc[keep].to_numpy()

    # scaffold groups
    scaf = {}
    from rdkit.Chem.Scaffolds import MurckoScaffold
    for lid, r in lig.loc[keep].iterrows():
        mol = Chem.MolFromSmiles(r["smiles"])
        if mol is None:
            scaf[lid] = "ACYCLIC"
            continue
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        scaf[lid] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "ACYCLIC"
    groups = np.array([scaf[i] for i in keep])

    print(f"panel {len(y)}  actives {int(y.sum())}  features {len(fcols)}  scaffolds {len(set(groups))}")

    base = auc_of(X, y, groups, seeds=range(42, 52))
    print(f"\nbaseline all {len(fcols)} features: AUROC {base:.4f}")

    # ---------------------------------------------------------------- Q1
    print("\n=== Q1 leave-one-feature-out, worst first ===")
    solo = {}
    for c in fcols:
        solo[c] = auc_of(X[[c]], y, groups, seeds=range(42, 44))
    loo = {}
    for c in fcols:
        rest = [x for x in fcols if x != c]
        loo[c] = auc_of(X[rest], y, groups, seeds=range(42, 44))
    tab = pd.DataFrame({
        "feature": fcols,
        "solo_auroc": [solo[c] for c in fcols],
        "without_auroc": [loo[c] for c in fcols],
    })
    tab["loo_drop"] = base - tab["without_auroc"]
    tab = tab.sort_values("loo_drop", ascending=False)
    print(tab.head(12).to_string(index=False))
    print("\nmost redundant (removing them HELPS or does nothing):")
    print(tab.tail(8).to_string(index=False))

    # ---------------------------------------------------------------- Q1b
    print("\n=== Q1b greedy forward selection ===")
    chosen, remaining = [], list(fcols)
    curve = []
    while remaining and len(chosen) < 12:
        best_c, best_a = None, -1
        for c in remaining:
            a = auc_of(X[chosen + [c]], y, groups, seeds=range(42, 45))
            if a > best_a:
                best_a, best_c = a, c
        chosen.append(best_c)
        remaining.remove(best_c)
        curve.append({"n_features": len(chosen), "added": best_c, "auroc": round(best_a, 4)})
        print(f"  {len(chosen):2d}  +{best_c:22s} AUROC {best_a:.4f}")
    curve_df = pd.DataFrame(curve)

    # ---------------------------------------------------------------- Q2
    print("\n=== Q2 is p_ASP113 separable from a ligand-side amine count? ===")
    amine, npos, nbasic = [], [], []
    for lid in keep:
        mol = Chem.MolFromSmiles(lig.at[lid, "smiles"])
        if mol is None:
            amine.append(0)
            npos.append(0)
            continue
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        amine.append(int(mol.HasSubstructMatch(BASIC_AMINE)))
        npos.append(sum(1 for a in mol.GetAtoms()
                        if a.GetFormalCharge() > 0 and a.GetSymbol() in ("N", "O")))
    ligside = pd.DataFrame({"has_basic_amine": amine, "n_positive_atoms": npos}, index=keep)

    print(f"  ligands with a basic amine: {int(ligside.has_basic_amine.sum())} / {len(keep)}")
    print(f"  of the actives:  {int(ligside.loc[y == 1, 'has_basic_amine'].sum())} / {int(y.sum())}")
    print(f"  of the negatives:{int(ligside.loc[y == 0, 'has_basic_amine'].sum())} / {int((1-y).sum())}")
    if ligside.has_basic_amine.nunique() > 1:
        print(f"  AUROC of has_basic_amine alone: {roc_auc_score(y, ligside.has_basic_amine):.4f}")

    # Does p_ASP113 still separate within the amine-carrying subset?
    sub = ligside.has_basic_amine.to_numpy() == 1
    if sub.sum() > 40 and len(set(y[sub])) == 2:
        a_sub = roc_auc_score(y[sub], X.loc[sub, "p_ASP113"])
        print(f"  within the {int(sub.sum())} molecules that carry a basic amine, "
              f"p_ASP113 AUROC {a_sub:.4f}")
        ok = sub & ~np.isnan(X["p_ASP113"].to_numpy())
        ctab = pd.crosstab(X.loc[ok, "p_ASP113"], y[ok])
        print("  contingency of p_ASP113 against label, amine-carrying only:")
        print(ctab.to_string())
        if ctab.shape == (2, 2):
            odds, p = stats.fisher_exact(ctab.to_numpy())
            print(f"  Fisher exact p = {p:.3g}, odds ratio {odds:.2f}")

    # ---------------------------------------------------------------- Q3
    print("\n=== Q3 do the other features explain anything after p_ASP113? ===")
    resid_a = auc_of(pd.DataFrame({"p_ASP113": X["p_ASP113"]}), y, groups, seeds=range(42, 52))
    # each feature added on top of p_ASP113 alone
    add = {}
    for c in fcols:
        if c == "p_ASP113":
            continue
        add[c] = auc_of(X[["p_ASP113", c]], y, groups, seeds=range(42, 45))
    addtab = pd.DataFrame({"feature": list(add), "auroc_with_p": list(add.values())})
    addtab["gain_over_p"] = addtab["auroc_with_p"] - resid_a
    addtab = addtab.sort_values("gain_over_p", ascending=False)
    print(f"  p_ASP113 alone: {resid_a:.4f}")
    print(addtab.head(10).to_string(index=False))

    # ---------------------------------------------------------------- Q4
    print("\n=== Q4 data-driven residue ranking (anova F) vs hand-picked ===")
    F, p = f_classif(X, y)
    res = pd.DataFrame({"feature": fcols, "F": F, "p": p})
    res["residue"] = res.feature.str.extract(r"^(?:n|d|p|hb)_([A-Z]+\d+)")[0]
    byres = (res.dropna(subset=["residue"]).groupby("residue")
             .agg(best_F=("F", "max"), min_p=("p", "min"), n_feats=("feature", "size"))
             .sort_values("best_F", ascending=False))
    byres["hand_picked"] = [r in PHARMACOPHORE for r in byres.index]
    print(byres.round(3).to_string())

    out = {
        "panel": len(y), "actives": int(y.sum()), "n_features": len(fcols),
        "baseline_auroc": round(base, 4),
        "leave_one_out": tab.head(15).to_dict(orient="records"),
        "forward_curve": curve,
        "p_asp113_alone": round(float(resid_a), 4),
        "best_addition_to_p": addtab.head(10).to_dict(orient="records"),
        "residue_ranking": byres.reset_index().to_dict(orient="records"),
    }
    (HERE / "pilot_attribution.json").write_text(json.dumps(out, indent=2))
    tab.to_csv(HERE / "pilot_attribution_loo.csv", index=False)
    curve_df.to_csv(HERE / "pilot_attribution_forward.csv", index=False)
    addtab.to_csv(HERE / "pilot_attribution_additive.csv", index=False)
    res.to_csv(HERE / "pilot_attribution_f.csv", index=False)
    print("\nwrote pilot_attribution*.{json,csv}")


if __name__ == "__main__":
    main()
