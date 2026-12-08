#!/usr/bin/env python3
"""Stage B: compare four feature sets on the pilot panel, under the pre-declared rule.

Models, all on identical folds and seeds:

    B1  five docking scores
    B2  44 contact features
    B3  five scores + 44 contact features
    B4  molecular weight, logP, heavy atoms

The pass rule lives in pilot_protocol.py and is imported here rather than restated,
so the rule cannot drift after the numbers are seen.

Outputs a per-seed table, a summary, and a verdict string from INTERPRETATION.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def load_protocol():
    spec = importlib.util.spec_from_file_location("proto", HERE / "pilot_protocol.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


CONFS = ["inactive_carazolol_2RH1", "inactive_carazolol_5D5A",
         "active_gs_complex_3SN6", "active_bi167107_4LDE", "active_hbi_4LDL"]


def build_matrix(feats: pd.DataFrame, scores: pd.DataFrame) -> pd.DataFrame:
    """One row per ligand: five scores, then the 44 contact features."""
    wide = scores.pivot_table(index="ligand_id", columns="conformation_id",
                              values="score", aggfunc="first")
    wide.columns = [f"score_{c}" for c in wide.columns]

    feat_cols = ([c for c in feats.columns if c[0] in "ndp" and c not in
                  ("n_ligand_hydrogens",)] +
                 ["total_contacts", "distinct_residues", "hydrophobic_fraction",
                  "polar_pairs", "buried_fraction"])
    feat_cols = [c for c in dict.fromkeys(feat_cols) if c in feats.columns]

    wide_mean = feats.groupby("ligand_id")[feat_cols].mean()
    out = wide_mean.join(wide, how="inner")
    return out, feat_cols


def descriptors(smiles: str) -> dict | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
    scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    return {
        "mw": Descriptors.MolWt(mol),
        "logp": Crippen.MolLogP(mol),
        "hac": rdMolDescriptors.CalcNumHeavyAtoms(mol),
        "scaffold": scaf or "ACYCLIC",
    }


def oof(X, y, groups, seed, folds):
    splitter = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    scores = np.full(len(X), np.nan)
    for tr, te in splitter.split(X, y, groups):
        if len(np.unique(y[tr])) < 2:
            continue
        model = make_pipeline(StandardScaler(),
                              LogisticRegression(C=1.0, max_iter=2000))
        model.fit(X.iloc[tr], y[tr])
        scores[te] = model.predict_proba(X.iloc[te])[:, 1]
    return scores


def enrich(scores, y, pct):
    k = max(int(len(scores) * pct), 1)
    order = np.argsort(-np.asarray(scores, dtype=float))
    pos = max(int(y.sum()), 1)
    return float(y[order[:k]].sum() / pos) / pct


def main() -> None:
    proto = load_protocol()
    rule = proto.PASS_RULE
    seeds = proto.STAGE_B["outer_seeds"]
    folds = proto.STAGE_B["folds"]

    panel = pd.read_csv(HERE / "pilot_ligands.csv")
    feats = pd.read_csv(HERE / "pilot_features.csv")
    scores = pd.read_csv(HERE / "pilot_scores.csv").rename(columns={"new_score": "score"})
    scores = scores.dropna(subset=["score"])

    matrix, feat_cols = build_matrix(feats, scores)
    desc = {r.ligand_id: descriptors(r.smiles) for r in panel.itertuples(index=False)}
    desc = {k: v for k, v in desc.items() if v}
    desc_df = pd.DataFrame.from_dict(desc, orient="index")

    keep = [m for m in matrix.index if m in desc_df.index and m in set(panel.ligand_id)]
    matrix = matrix.loc[keep]
    desc_df = desc_df.loc[keep]
    label = panel.set_index("ligand_id").loc[keep, "ligand_class"].eq("active").astype(int)
    y = label.to_numpy()
    groups = desc_df["scaffold"].to_numpy()

    print(f"panel used: {len(keep)}  actives {int(y.sum())}  negatives {int((1-y).sum())}")
    print(f"contact features: {len(feat_cols)}")
    print(f"scaffolds: {len(set(groups))}")

    sets = {
        "B1_docking5": [c for c in matrix.columns if c.startswith("score_")],
        "B2_contacts44": feat_cols,
        "B3_combined49": [c for c in matrix.columns if c.startswith("score_")] + feat_cols,
        "B4_descriptors3": ["mw", "logp", "hac"],
    }

    rows = []
    for name, cols in sets.items():
        src = desc_df if name == "B4_descriptors3" else matrix
        X = src[cols]
        for seed in seeds:
            s = oof(X, y, groups, seed, folds)
            rows.append(dict(
                model=name, seed=seed,
                auroc=roc_auc_score(y, s),
                ef5=enrich(s, y, 0.05),
            ))
    res = pd.DataFrame(rows)
    res.to_csv(HERE / "pilot_results.csv", index=False)

    print("\n=== mean over seeds ===")
    print(res.groupby("model")[["auroc", "ef5"]].agg(["mean", "std"]).round(4).to_string())

    # apply the pre-declared rule
    pivot_auroc = res.pivot(index="seed", columns="model", values="auroc")
    pivot_ef5 = res.pivot(index="seed", columns="model", values="ef5")
    se = res.groupby("model").auroc.std(ddof=1)

    beats_b1 = (pivot_auroc["B2_contacts44"] >
                pivot_auroc["B1_docking5"] + se["B2_contacts44"]).sum()
    beats_b4 = (pivot_auroc["B2_contacts44"] >
                pivot_auroc["B4_descriptors3"] + se["B2_contacts44"]).sum()
    ef_b1 = (pivot_ef5["B2_contacts44"] > pivot_ef5["B1_docking5"]).sum()
    ef_b4 = (pivot_ef5["B2_contacts44"] > pivot_ef5["B4_descriptors3"]).sum()

    need = rule["seeds_required"]
    p1 = beats_b1 >= need
    p2 = beats_b4 >= need
    p3 = (ef_b1 >= need) and (ef_b4 >= need)

    if p1 and p2 and p3:
        verdict = "pass"
    elif p1 and not p2:
        verdict = "fail_beats_docking_only"
    elif not p1 and not p2:
        verdict = "fail_all"
    else:
        verdict = "mixed"

    out = {
        "panel": len(keep),
        "actives": int(y.sum()),
        "n_contact_features": len(feat_cols),
        "beats_B1_seeds": int(beats_b1),
        "beats_B4_seeds": int(beats_b4),
        "ef5_beats_B1_seeds": int(ef_b1),
        "ef5_beats_B4_seeds": int(ef_b4),
        "P1": bool(p1), "P2": bool(p2), "P3": bool(p3),
        "verdict": verdict,
        "interpretation": proto.INTERPRETATION[verdict],
        "mean_auroc": res.groupby("model").auroc.mean().round(4).to_dict(),
        "mean_ef5": res.groupby("model").ef5.mean().round(4).to_dict(),
    }
    (HERE / "pilot_verdict.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\n" + json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
