"""Two experiments the field's repos suggest, runnable with data already on disk.

Both come from reading what other projects do, applied to the pilot panel. Neither
needs a docking run.

Experiment 1 — multi-pose aggregation (from SCORCH2's stated limitation)
-----------------------------------------------------------------------
SCORCH2's README says DUD-E cannot support multi-pose aggregation because only one
pose per compound is available. This repository has five contact vectors per
molecule, one per receptor conformation, and has only ever averaged them.

Averaging is the weakest possible aggregation and it is known to be wrong for the
docking scores, where the minimum across conformations beat the mean (AUROC 0.5805
against 0.5527) and the mean was empty at the top of the list. Whether the same
holds for contact features has never been tested. Variants:

    mean      the current choice
    min       worst conformation decides, matching the docking convention here
    max       best conformation decides
    std       how much the conformations disagree, as a feature in itself

Experiment 2 — the size-decorrelation check (from vina-rescore)
---------------------------------------------------------------
vina-rescore's headline claim is that its PLIF score is decorrelated from heavy-atom
count (Spearman -0.07) while raw Vina is strongly correlated (+0.51). That is a
direct diagnostic for the failure this repository just hit: the contact model
transferred badly between libraries because its top-weighted feature
(hydrophobic_fraction) shifted between them.

If the contact model's score correlates with molecular size or logP inside its own
training panel, it is re-encoding the same confound the docking score was accused
of, and the pilot's 0.840 would need re-reading. If it does not, that is a
transferable claim the docking score never had.

Usage:
    python pilot_aggregation_and_decorrelation.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent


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


def main():
    feats = pd.read_csv(HERE / "pilot_features.csv")
    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    fcols = feature_columns(feats)

    desc = {}
    for r in panel.itertuples(index=False):
        mol = Chem.MolFromSmiles(r.smiles)
        if mol is None:
            continue
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        desc[r.ligand_id] = {
            "mw": Descriptors.MolWt(mol),
            "logp": Crippen.MolLogP(mol),
            "hac": rdMolDescriptors.CalcNumHeavyAtoms(mol),
            "tpsa": rdMolDescriptors.CalcTPSA(mol),
            "scaffold": MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "ACYCLIC",
        }
    ddf = pd.DataFrame.from_dict(desc, orient="index")
    label = panel.set_index("ligand_id")["ligand_class"].eq("active").astype(int)
    common = [i for i in ddf.index if i in set(feats.ligand_id) and i in label.index]
    y = label.loc[common].to_numpy()
    groups = ddf.loc[common, "scaffold"].to_numpy()
    print(f"panel {len(common)}  actives {int(y.sum())}  features {len(fcols)}  scaffolds {len(set(groups))}")

    by_conf = feats.pivot_table(index="ligand_id", columns="conformation_id", values=fcols, aggfunc="first")
    # pivot with multiple value columns gives a MultiIndex; keep per (feature, conf)
    agg = {}
    for name, fn in (("mean", "mean"), ("min", "min"), ("max", "max"), ("std", "std")):
        blocks = {}
        for c in fcols:
            sub = feats.pivot_table(index="ligand_id", columns="conformation_id", values=c, aggfunc="first")
            blocks[c] = getattr(sub, fn)(axis=1)
        agg[name] = pd.DataFrame(blocks).loc[common].fillna(0.0)

    print("\n=== experiment 1: aggregation across the five conformations ===")
    seeds = list(range(42, 52))
    rows = []
    for name, X in agg.items():
        aucs = [roc_auc_score(y, oof(X, y, groups, s)) for s in seeds]
        rows.append({"aggregation": name, "auroc_mean": round(float(np.mean(aucs)), 4),
                     "auroc_sd": round(float(np.std(aucs, ddof=1)), 4)})
    # also: all 44 x 5 stacked, letting the model use the conformation identity
    stacked_blocks = {}
    for c in fcols:
        sub = feats.pivot_table(index="ligand_id", columns="conformation_id", values=c, aggfunc="first")
        for conf in sub.columns:
            stacked_blocks[f"{c}__{conf}"] = sub[conf]
    stacked = pd.DataFrame(stacked_blocks).loc[common].fillna(0.0)
    aucs = [roc_auc_score(y, oof(stacked, y, groups, s)) for s in seeds]
    rows.append({"aggregation": f"stacked ({stacked.shape[1]} cols)", "auroc_mean": round(float(np.mean(aucs)), 4),
                 "auroc_sd": round(float(np.std(aucs, ddof=1)), 4)})
    tab = pd.DataFrame(rows).sort_values("auroc_mean", ascending=False)
    print(tab.to_string(index=False))

    best = tab.iloc[0]["aggregation"]
    print(f"\nbest aggregation: {best}")

    # --- experiment 2: is the contact score decorrelated from size?
    print("\n=== experiment 2: size decorrelation (the vina-rescore check) ===")
    X_best = stacked if best.startswith("stacked") else agg[best]
    scores = oof(X_best, y, groups, 42)

    # the docking baseline, for the same panel, from the pilot scores
    sc = pd.read_csv(HERE / "pilot_scores.csv").rename(columns={"new_score": "score"}).dropna(subset=["score"])
    dock = sc.groupby("ligand_id")["score"].mean().reindex(common)
    dock_oriented = -dock  # more negative Vina is better

    print(f"{'':22s} {'vs logP':>10s} {'vs MW':>10s} {'vs HAC':>10s} {'vs TPSA':>10s}")
    for name, s in (("contact model (best agg)", scores),
                    ("five-score docking mean", dock_oriented.to_numpy())):
        ok = ~np.isnan(np.asarray(s, dtype=float))
        vals = []
        for prop in ("logp", "mw", "hac", "tpsa"):
            p = ddf.loc[common, prop].to_numpy()[ok]
            rho = stats.spearmanr(np.asarray(s, dtype=float)[ok], p).statistic
            vals.append(f"{rho:+.3f}")
        print(f"{name:22s} " + " ".join(f"{v:>10s}" for v in vals))

    # Bootstrap the contact-model correlation with logP so it is a claim with an interval
    rng = np.random.default_rng(20261209)
    rho_boot = []
    ok = ~np.isnan(scores)
    s_ok = scores[ok]
    p_ok = ddf.loc[common, "logp"].to_numpy()[ok]
    n = len(s_ok)
    for _ in range(2000):
        idx = rng.integers(0, n, n)
        rho_boot.append(stats.spearmanr(s_ok[idx], p_ok[idx]).statistic)
    lo, hi = np.percentile(rho_boot, [2.5, 97.5])
    print(f"\ncontact model vs logP: rho {stats.spearmanr(s_ok, p_ok).statistic:+.3f}  "
          f"95% CI [{lo:+.3f}, {hi:+.3f}]")

    out = {
        "panel": len(common),
        "aggregation": tab.to_dict(orient="records"),
        "best_aggregation": best,
        "spearman_vs_properties": {
            "contact_model": {p: round(float(stats.spearmanr(scores[ok], ddf.loc[common, p].to_numpy()[ok]).statistic), 4)
                              for p in ("logp", "mw", "hac", "tpsa")},
            "docking_mean": {p: round(float(stats.spearmanr(dock_oriented.to_numpy()[ok], ddf.loc[common, p].to_numpy()[ok]).statistic), 4)
                             for p in ("logp", "mw", "hac", "tpsa")},
        },
        "contact_vs_logp_ci95": [round(float(lo), 4), round(float(hi), 4)],
    }
    (HERE / "pilot_aggregation_decorrelation.json").write_text(json.dumps(out, indent=2))
    tab.to_csv(HERE / "pilot_aggregation.csv", index=False)
    print("\nwrote pilot_aggregation_decorrelation.json, pilot_aggregation.csv")


if __name__ == "__main__":
    main()
