"""What the contact model is worth once the ligand-side pharmacophore is controlled.

The pilot panel was matched on logP, MW and heavy-atom count, and not on the
pharmacophore. Every one of the 100 actives carries a basic amine; only 54 of the
100 negatives do. A single ligand-side feature — has a basic amine — therefore
reaches AUROC 0.730 on this panel with no structure at all.

That is a confound of the same kind this repository has already corrected once, in a
different dimension: logP was matched, the amine was not. It has a consequence for
how the pilot's 0.840 should be read, because part of that number may be "these
ligands have an amine and those do not" rather than "these poses reach Asp113".

The test that separates the two is to restrict everything to the 154 molecules that
do carry a basic amine, where the confound has no variance left, and repeat the
comparison. If the contact model keeps its advantage there, the result is about
contacts. If it collapses to the ligand-side baseline, it was about the amine.

This is reported whichever way it comes out.

Usage:
    python pilot_amine_confound.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
BASIC_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[#6]=[O,S,N])]")


def feature_columns(df):
    cols = ([c for c in df.columns if c[0] in "ndp" and c != "n_ligand_hydrogens"]
            + ["total_contacts", "distinct_residues", "hydrophobic_fraction",
               "polar_pairs", "buried_fraction"])
    return [c for c in dict.fromkeys(cols) if c in df.columns]


def oof(X, y, groups, seed, folds=5):
    counts = np.bincount(y)
    if counts.min() < folds:
        folds = max(2, int(counts.min()))
    sp = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    out = np.full(len(X), np.nan)
    for tr, te in sp.split(X, y, groups):
        if len(np.unique(y[tr])) < 2:
            continue
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=3000))
        m.fit(X.iloc[tr], y[tr])
        out[te] = m.predict_proba(X.iloc[te])[:, 1]
    return out


def auc(X, y, groups, seeds=range(42, 52)):
    vals = []
    for s in seeds:
        p = oof(X, y, groups, s)
        if np.isnan(p).any():
            continue
        vals.append(roc_auc_score(y, p))
    return float(np.mean(vals)), float(np.std(vals, ddof=1)), len(vals)


def main():
    from rdkit.Chem.Scaffolds import MurckoScaffold

    feats = pd.read_csv(HERE / "pilot_features.csv")
    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    fcols = feature_columns(feats)
    lig = panel.set_index("ligand_id")
    Xm = feats.groupby("ligand_id")[fcols].mean()
    keep = [i for i in Xm.index if i in lig.index]

    amine, scaf, desc = {}, {}, {}
    for lid in keep:
        mol = Chem.MolFromSmiles(lig.at[lid, "smiles"])
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        amine[lid] = int(mol.HasSubstructMatch(BASIC_AMINE))
        scaf[lid] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "ACYCLIC"
        desc[lid] = {
            "mw": Descriptors.MolWt(mol),
            "logp": Crippen.MolLogP(mol),
            "hac": rdMolDescriptors.CalcNumHeavyAtoms(mol),
        }
    A = pd.Series(amine)
    y_all = lig.loc[keep, "ligand_class"].eq("active").astype(int)

    print("=== the confound, stated exactly ===")
    tab = pd.crosstab(A, y_all)
    print(tab.to_string())
    print(f"\nactives with amine:  {int(tab.loc[1, 1])}/{int(y_all.sum())}")
    print(f"negatives with amine:{int(tab.loc[1, 0])}/{int((1-y_all).sum())}")
    print(f"Fisher exact p = {stats.fisher_exact(tab.to_numpy())[1]:.3g}")
    print(f"AUROC of the amine flag alone: {roc_auc_score(y_all, A):.4f}")

    X = Xm.loc[keep]
    groups_all = np.array([scaf[i] for i in keep])

    print("\n=== full panel, for reference ===")
    for name, cols in (("all 44 contacts", fcols),
                       ("p_ASP113 only", ["p_ASP113"]),
                       ("ligand descriptors", None)):
        if cols is None:
            d = pd.DataFrame(desc).T.loc[keep]
            m, s, n = auc(d[["mw", "logp", "hac"]], y_all.to_numpy(), groups_all)
            print(f"  {name:22s} AUROC {m:.4f} +- {s:.4f}  ({n} seeds)")
            continue
        m, s, n = auc(X[cols], y_all.to_numpy(), groups_all)
        print(f"  {name:22s} AUROC {m:.4f} +- {s:.4f}  ({n} seeds)")

    print("\n=== restricted to the 154 amine-carrying molecules ===")
    sub = A[A == 1].index
    Xs = X.loc[sub]
    ys = y_all.loc[sub].to_numpy()
    gs = np.array([scaf[i] for i in sub])
    print(f"n = {len(sub)}  actives {int(ys.sum())}  negatives {int((1-ys).sum())}  "
          f"scaffolds {len(set(gs))}")
    if len(set(ys)) < 2:
        print("one class only; nothing to test")
        return

    results = {}
    for name, cols in (("all 44 contacts", fcols),
                       ("p_ASP113 only", ["p_ASP113"]),
                       ("n_PHE290 only", ["n_PHE290"]),
                       ("contacts + amine-free descriptors", fcols)):
        m, s, n = auc(Xs[cols], ys, gs)
        results[name] = {"auroc": round(m, 4), "sd": round(s, 4), "seeds": n}
        print(f"  {name:34s} AUROC {m:.4f} +- {s:.4f}  ({n} seeds)")

    d = pd.DataFrame(desc).T.loc[sub]
    m, s, n = auc(d[["mw", "logp", "hac"]], ys, gs)
    results["ligand descriptors"] = {"auroc": round(m, 4), "sd": round(s, 4), "seeds": n}
    print(f"  {'ligand descriptors':34s} AUROC {m:.4f} +- {s:.4f}  ({n} seeds)")

    # The comparison that decides the reading: does p_ASP113 still separate?
    m113 = roc_auc_score(ys, Xs["p_ASP113"])
    print(f"\n  p_ASP113 as a single binary, amine-only subset: AUROC {m113:.4f}")
    ct = pd.crosstab(Xs["p_ASP113"], ys)
    print(ct.to_string())
    print(f"  Fisher exact p = {stats.fisher_exact(ct.to_numpy())[1]:.3g}")

    out = {
        "panel": len(keep),
        "amine_crosstab": tab.to_dict(),
        "amine_flag_auroc": round(float(roc_auc_score(y_all, A)), 4),
        "full_panel": {},
        "amine_only": results,
        "p_asp113_single_amine_only": round(float(m113), 4),
    }
    (HERE / "pilot_amine_confound.json").write_text(json.dumps(out, indent=2))
    print("\nwrote pilot_amine_confound.json")


if __name__ == "__main__":
    main()
