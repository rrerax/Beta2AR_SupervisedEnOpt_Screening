#!/usr/bin/env python3
"""Single-property separation of the main validation pool.

The Stage-3 hard test is 206 actives against 2,978 DUD-E decoys. This asks the
question the manuscript never asked: how much of that pool is separable using
molecular properties alone, with no docking score and no model?

If one descriptor reaches high AUROC on the same pool, then any AUROC or
enrichment measured there is not attributable to the docking protocol.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from sklearn.metrics import roc_auc_score

RDLogger.DisableLog("rdApp.*")
import os


def _find_repo() -> Path:
    """The screening checkout that holds results/tables/docking_scores.csv.

    Looked up rather than assumed, so this file runs both inside that repository
    and inside the companion repository that carries only the December analyses.
    Override with the BETA2AR_REPO environment variable.
    """
    marker = Path("results/tables/docking_scores.csv")
    here = Path(__file__).resolve()
    for start in (os.environ.get("BETA2AR_REPO"), *(str(p) for p in here.parents)):
        if start and (Path(start) / marker).exists():
            return Path(start)
    for parent in here.parents:
        for name in ("Beta2AR_SupervisedEnOpt_Screening", "Beta2AR_EnOpt_GPCR_Screening"):
            if (parent / name / marker).exists():
                return parent / name
    raise SystemExit("Cannot find the screening repository; set BETA2AR_REPO to it.")


REPO = _find_repo()
OUT = Path(__file__).resolve().parent
SCORE_COLS = ["inactive_carazolol_2RH1", "inactive_carazolol_5D5A",
              "active_gs_complex_3SN6", "active_bi167107_4LDE", "active_hbi_4LDL"]


def load_wide(path):
    frame = pd.read_csv(path, usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    frame["ligand_id"] = frame["ligand_id"].astype(str)
    return frame.pivot_table(index="ligand_id", columns="conformation_id",
                             values="best_score_kcal_mol", aggfunc="first")[SCORE_COLS]


def describe(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = max(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True),
              key=lambda f: f.GetNumHeavyAtoms())
    return {
        "canonical_smiles": Chem.MolToSmiles(mol, canonical=True),
        "mw": float(Descriptors.MolWt(mol)),
        "logp": float(Crippen.MolLogP(mol)),
        "hac": float(rdMolDescriptors.CalcNumHeavyAtoms(mol)),
        "hbd": float(Lipinski.NumHDonors(mol)),
        "hba": float(Lipinski.NumHAcceptors(mol)),
        "tpsa": float(rdMolDescriptors.CalcTPSA(mol)),
        "rotb": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
    }


def main() -> None:
    decoy_scores = load_wide(REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    library_scores = load_wide(REPO / "results/tables/docking_scores.csv").dropna()
    scores = pd.concat([decoy_scores, library_scores])
    scores = scores[~scores.index.duplicated(keep="first")]

    a = pd.read_csv(REPO / "data/training/beta2ar_actives_in_library.csv",
                    usecols=["molecule_chembl_id", "smiles"]).rename(columns={"molecule_chembl_id": "ligand_id"})
    b = pd.read_csv(REPO / "data/training/beta2ar_actives_expand_docked.csv",
                    usecols=["ligand_id", "smiles"])
    d = pd.read_csv(REPO / "data/training/dude_decoys_for_dock.csv",
                    usecols=["ligand_id", "smiles"])
    actives_table = pd.concat([a, b], ignore_index=True).drop_duplicates("ligand_id", keep="first")

    smiles = {str(k): v for k, v in d[["ligand_id", "smiles"]].itertuples(index=False)}
    for k, v in actives_table[["ligand_id", "smiles"]].itertuples(index=False):
        smiles.setdefault(str(k), v)

    active_ids = [str(i) for i in actives_table["ligand_id"] if str(i) in scores.index]
    decoy_ids = [str(i) for i in decoy_scores.index]
    actives = pd.DataFrame.from_dict({i: describe(smiles.get(i, "")) for i in active_ids},
                                    orient="index").dropna()
    decoys = pd.DataFrame.from_dict({i: describe(smiles.get(i, "")) for i in decoy_ids},
                                    orient="index").dropna()
    canon = set(actives["canonical_smiles"])
    decoys = decoys[[c not in canon for c in decoys["canonical_smiles"]]]

    molecules = list(actives.index) + list(decoys.index)
    labels = np.array([1] * len(actives) + [0] * len(decoys), dtype=int)
    props = pd.concat([actives, decoys]).loc[molecules]

    def ef(vector, percent=0.01):
        count = max(int(len(vector) * percent), 1)
        order = np.argsort(-np.asarray(vector, dtype=float))
        return float(labels[order[:count]].sum() / labels.sum()) / percent

    rows = []
    for column in ("logp", "mw", "hac", "hbd", "hba", "tpsa", "rotb"):
        vector = props[column].to_numpy(dtype=float)
        rows.append({"signal": column, "auroc": round(float(roc_auc_score(labels, vector)), 4),
                     "ef_1pct": round(ef(vector), 3),
                     "actives_median": round(float(actives[column].median()), 3),
                     "decoys_median": round(float(decoys[column].median()), 3)})
    pooled = (-scores.loc[molecules, SCORE_COLS].mean(axis=1)).to_numpy(dtype=float)
    rows.append({"signal": "docking_mean(5 conf)",
                 "auroc": round(float(roc_auc_score(labels, pooled)), 4),
                 "ef_1pct": round(ef(pooled), 3),
                 "actives_median": None, "decoys_median": None})
    rows.sort(key=lambda r: -r["auroc"])

    print(f"pool: {len(actives)} actives / {len(decoys)} decoys, top 1% = {int(len(molecules) * 0.01)} molecules\n")
    print(f"{'signal':>18s} {'AUROC':>7s} {'EF1%':>7s} {'actives':>9s} {'decoys':>9s}")
    for r in rows:
        am = "" if r["actives_median"] is None else f"{r['actives_median']:>9.3f}"
        dm = "" if r["decoys_median"] is None else f"{r['decoys_median']:>9.3f}"
        print(f"{r['signal']:>18s} {r['auroc']:>7.4f} {r['ef_1pct']:>7.2f} {am:>9s} {dm:>9s}")

    (OUT / "single_property_full_pool.json").write_text(json.dumps({
        "n_actives": int(len(actives)), "n_decoys": int(len(decoys)),
        "top1_count": int(len(molecules) * 0.01), "signals": rows}, indent=2), encoding="utf-8")
    print(f"\nwrote {OUT / 'single_property_full_pool.json'}")


if __name__ == "__main__":
    main()
