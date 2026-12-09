"""Does the docking baseline hold up on the amine-matched subset?

The attribution compared the contact model's 0.7685 on the 154 amine-carrying
molecules against the docking model's 0.611, but 0.611 was measured on all 200. Two
numbers from different molecule sets are not a comparison, and the verdict of the
pre-registered rule depends on it being one.

This recomputes every baseline on exactly the 154 molecules the contact result was
corrected to, so the claim either holds on matched footing or is withdrawn.

Usage:
    python pilot_amine_matched_baselines.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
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
    folds = max(2, min(folds, int(np.bincount(y).min())))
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
    v = []
    for s in seeds:
        p = oof(X, y, groups, s)
        if np.isnan(p).any():
            continue
        v.append(roc_auc_score(y, p))
    return (float(np.mean(v)), float(np.std(v, ddof=1)), len(v)) if v else (float("nan"), float("nan"), 0)


def main():
    feats = pd.read_csv(HERE / "pilot_features.csv")
    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    scores = pd.read_csv(HERE / "pilot_scores.csv").rename(columns={"new_score": "score"})
    scores = scores.dropna(subset=["score"])
    fcols = feature_columns(feats)
    lig = panel.set_index("ligand_id")

    CONFS = ["inactive_carazolol_2RH1", "inactive_carazolol_5D5A",
             "active_gs_complex_3SN6", "active_bi167107_4LDE", "active_hbi_4LDL"]
    wide = scores.pivot_table(index="ligand_id", columns="conformation_id",
                              values="score", aggfunc="first")
    wide.columns = [f"score_{c}" for c in wide.columns]

    Xm = feats.groupby("ligand_id")[fcols].mean()
    keep = [i for i in Xm.index if i in lig.index and i in wide.index]

    amine, scaf, desc = {}, {}, {}
    for lid in keep:
        mol = Chem.MolFromSmiles(lig.at[lid, "smiles"])
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        amine[lid] = int(mol.HasSubstructMatch(BASIC_AMINE))
        scaf[lid] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "ACYCLIC"
        desc[lid] = {"mw": Descriptors.MolWt(mol), "logp": Crippen.MolLogP(mol),
                     "hac": rdMolDescriptors.CalcNumHeavyAtoms(mol)}
    A = pd.Series(amine)
    sub = [i for i in keep if A[i] == 1]

    y_all = lig.loc[keep, "ligand_class"].eq("active").astype(int).to_numpy()
    y_sub = lig.loc[sub, "ligand_class"].eq("active").astype(int).to_numpy()
    g_all = np.array([scaf[i] for i in keep])
    g_sub = np.array([scaf[i] for i in sub])

    print(f"full panel {len(keep)} ({int(y_all.sum())} active)   "
          f"amine subset {len(sub)} ({int(y_sub.sum())} active)")

    X = Xm.loc[keep]
    d = pd.DataFrame(desc).T.loc[keep]
    S = wide.loc[keep]

    cases = {
        "B1 five docking scores": (S[[c for c in S.columns if c.startswith('score_')]], X),
        "B2 44 contact features": (X[fcols], X[fcols]),
        "p_ASP113 alone": (X[["p_ASP113"]], X[["p_ASP113"]]),
        "B4 three descriptors": (d[["mw", "logp", "hac"]], d[["mw", "logp", "hac"]]),
        "4LDE score alone": (S[["score_active_bi167107_4LDE"]], S[["score_active_bi167107_4LDE"]]),
        "amine flag alone": (pd.DataFrame({"a": [A[i] for i in keep]}, index=keep),
                             pd.DataFrame({"a": [A[i] for i in keep]}, index=keep)),
    }

    rows = []
    print(f"\n{'model':26s} {'full 200':>16s} {'amine 154':>16s}")
    for name, (Xf, Xs) in cases.items():
        m1, s1, n1 = auc(Xf.loc[keep], y_all, g_all)
        idx = [i for i in sub if i in Xs.index]
        m2, s2, n2 = auc(Xs.loc[idx], lig.loc[idx, "ligand_class"].eq("active").astype(int).to_numpy(),
                         np.array([scaf[i] for i in idx]))
        rows.append({"model": name, "full_auroc": round(m1, 4), "full_sd": round(s1, 4),
                     "amine_auroc": round(m2, 4), "amine_sd": round(s2, 4)})
        print(f"{name:26s} {m1:9.4f} +-{s1:4.3f} {m2:9.4f} +-{s2:4.3f}")

    tab = pd.DataFrame(rows)
    tab.to_csv(HERE / "pilot_amine_matched_baselines.csv", index=False)

    # The comparison that matters, now on one set of molecules
    b1 = tab.loc[tab.model == "B1 five docking scores", "amine_auroc"].iloc[0]
    b2 = tab.loc[tab.model == "B2 44 contact features", "amine_auroc"].iloc[0]
    p = tab.loc[tab.model == "p_ASP113 alone", "amine_auroc"].iloc[0]
    b4 = tab.loc[tab.model == "B4 three descriptors", "amine_auroc"].iloc[0]
    print(f"\non the SAME {len(sub)} molecules:")
    print(f"  44 contacts {b2:.4f}   p_ASP113 {p:.4f}   docking5 {b1:.4f}   descriptors {b4:.4f}")
    print(f"  contact - docking     {b2-b1:+.4f}")
    print(f"  44 contacts - p_ASP113 {b2-p:+.4f}")

    (HERE / "pilot_amine_matched_baselines.json").write_text(json.dumps({
        "amine_subset_n": len(sub), "amine_subset_actives": int(y_sub.sum()),
        "table": rows,
        "contact_minus_docking_amine_subset": round(float(b2 - b1), 4),
        "contact_minus_pasp113_amine_subset": round(float(b2 - p), 4),
    }, indent=2))


if __name__ == "__main__":
    main()
