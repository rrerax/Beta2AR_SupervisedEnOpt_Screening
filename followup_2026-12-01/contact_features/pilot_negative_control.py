"""Negative control for the pilot: can the 44 contact features fit noise?

A 44-feature model reaching AUROC 0.84 on 200 molecules is high enough that the
first question is not "is this good" but "is this real". Two ways it could not be:

1. **Leakage through the fold structure.** StratifiedGroupKFold splits by scaffold,
   but if related molecules sit on both sides of a split, the model can memorise a
   chemotype rather than learn a contact pattern.
2. **A pool artefact.** If actives and negatives were docked under different
   conditions, the features would separate the batches rather than the chemistry.

The randomised-label control tests both at once. The labels are permuted, the whole
pipeline is rerun with the same folds and seeds, and the resulting AUROC is the
value the model produces when there is nothing to learn. If the real labels score
meaningfully above this distribution, the signal is not an artefact of the design.

A second control permutes labels *within scaffold*, which is stricter: it preserves
the scaffold-to-label relationship that grouping could otherwise exploit, so any
remaining signal has to come from the contacts themselves.

Usage:
    python pilot_negative_control.py [--n 200]
"""

from __future__ import annotations

import argparse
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
CONFS = ["inactive_carazolol_2RH1", "inactive_carazolol_5D5A",
         "active_gs_complex_3SN6", "active_bi167107_4LDE", "active_hbi_4LDL"]


def build():
    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    feats = pd.read_csv(HERE / "pilot_features.csv")
    scores = pd.read_csv(HERE / "pilot_scores.csv").rename(columns={"new_score": "score"})
    scores = scores.dropna(subset=["score"])

    wide = scores.pivot_table(index="ligand_id", columns="conformation_id",
                              values="score", aggfunc="first")
    wide.columns = [f"score_{c}" for c in wide.columns]

    feat_cols = ([c for c in feats.columns if c[0] in "ndp"
                  and c not in ("n_ligand_hydrogens",)]
                 + ["total_contacts", "distinct_residues", "hydrophobic_fraction",
                    "polar_pairs", "buried_fraction"])
    feat_cols = [c for c in dict.fromkeys(feat_cols) if c in feats.columns]
    wide_mean = feats.groupby("ligand_id")[feat_cols].mean()
    matrix = wide_mean.join(wide, how="inner")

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
            "scaffold": MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "ACYCLIC",
        }
    desc_df = pd.DataFrame.from_dict(desc, orient="index")

    keep = [m for m in matrix.index if m in desc_df.index and m in set(panel.ligand_id)]
    matrix = matrix.loc[keep]
    desc_df = desc_df.loc[keep]
    label = panel.set_index("ligand_id").loc[keep, "ligand_class"].eq("active").astype(int)
    return matrix, desc_df, feat_cols, label.to_numpy(), desc_df["scaffold"].to_numpy()


def oof(X, y, groups, seed, folds=5):
    sp = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    out = np.full(len(X), np.nan)
    for tr, te in sp.split(X, y, groups):
        if len(np.unique(y[tr])) < 2:
            continue
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
        m.fit(X.iloc[tr], y[tr])
        out[te] = m.predict_proba(X.iloc[te])[:, 1]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    args = ap.parse_args()

    matrix, desc_df, feat_cols, y, groups = build()
    print(f"panel {len(y)}  actives {int(y.sum())}  features {len(feat_cols)}  scaffolds {len(set(groups))}")

    rng = np.random.default_rng(20261209)
    sets = {
        "B1_docking5": matrix[[c for c in matrix.columns if c.startswith("score_")]],
        "B2_contacts44": matrix[feat_cols],
        "B4_descriptors3": desc_df[["mw", "logp", "hac"]],
    }

    real = {}
    for name, X in sets.items():
        vals = [roc_auc_score(y, oof(X, y, groups, s)) for s in range(42, 52)]
        real[name] = float(np.mean(vals))
    print("\n=== real labels ===")
    for k, v in real.items():
        print(f"  {k:16s} AUROC {v:.4f}")

    # Control 1: permute labels globally, keeping the class balance.
    print(f"\n=== control 1: globally permuted labels, {args.n} draws ===")
    null = {k: [] for k in sets}
    for _ in range(args.n):
        yp = rng.permutation(y)
        for name, X in sets.items():
            null[name].append(roc_auc_score(yp, oof(X, yp, groups, 42)))
    for name in sets:
        arr = np.array(null[name])
        p = float((arr >= real[name]).mean())
        print(f"  {name:16s} null mean {arr.mean():.4f}  p95 {np.percentile(arr,95):.4f}  "
              f"max {arr.max():.4f}   real {real[name]:.4f}   p={p:.4f}")

    # Control 2: permute labels within scaffold. Tougher, because a model that
    # memorises a chemotype would still get the right answer.
    print(f"\n=== control 2: labels permuted within scaffold, {args.n} draws ===")
    scaf = pd.Series(groups)
    blocks = [np.where(scaf.to_numpy() == s)[0] for s in scaf.unique()]
    within = {k: [] for k in sets}
    for _ in range(args.n):
        yp = y.copy()
        for b in blocks:
            yp[b] = y[rng.permutation(b)]
        if len(np.unique(yp)) < 2:
            continue
        for name, X in sets.items():
            try:
                within[name].append(roc_auc_score(yp, oof(X, yp, groups, 42)))
            except ValueError:
                pass
    for name in sets:
        arr = np.array(within[name])
        p = float((arr >= real[name]).mean())
        print(f"  {name:16s} null mean {arr.mean():.4f}  p95 {np.percentile(arr,95):.4f}  "
              f"max {arr.max():.4f}   real {real[name]:.4f}   p={p:.4f}")

    out = {
        "panel": int(len(y)),
        "actives": int(y.sum()),
        "real": real,
        "global_permutation": {k: {"mean": float(np.mean(v)), "p95": float(np.percentile(v, 95)),
                                   "max": float(np.max(v)),
                                   "p": float((np.array(v) >= real[k]).mean())}
                               for k, v in null.items()},
        "within_scaffold_permutation": {k: {"mean": float(np.mean(v)), "p95": float(np.percentile(v, 95)),
                                            "max": float(np.max(v)),
                                            "p": float((np.array(v) >= real[k]).mean())}
                                        for k, v in within.items()},
    }
    (HERE / "pilot_negative_control.json").write_text(json.dumps(out, indent=2))
    print("\nwrote pilot_negative_control.json")


if __name__ == "__main__":
    main()
