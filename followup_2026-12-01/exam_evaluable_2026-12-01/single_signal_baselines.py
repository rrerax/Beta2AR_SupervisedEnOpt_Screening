#!/usr/bin/env python3
"""Single-signal baselines inside each matched pool.

The pool exam asks whether an out-of-fold five-score ensemble beats a
three-descriptor model and beats the 4LDE score alone. This script asks the
more basic question underneath it: inside each matched pool, what does each raw
signal do on its own? A signal that is at chance here cannot be rescued by a
model fitted on five copies of it.

No training is done. No docking is started.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve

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
SCORE_COLS = [
    "inactive_carazolol_2RH1", "inactive_carazolol_5D5A", "active_gs_complex_3SN6",
    "active_bi167107_4LDE", "active_hbi_4LDL",
]


def load_wide(path):
    frame = pd.read_csv(path, usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    frame["ligand_id"] = frame["ligand_id"].astype(str)
    return frame.pivot_table(index="ligand_id", columns="conformation_id",
                             values="best_score_kcal_mol", aggfunc="first")[SCORE_COLS]


def main() -> None:
    library_scores = load_wide(REPO / "results/tables/docking_scores.csv").dropna()
    decoy_scores = load_wide(REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    scores = pd.concat([decoy_scores, library_scores])
    scores = scores[~scores.index.duplicated(keep="first")]

    lib = pd.read_csv(REPO / "data/raw/chembl37_ligand_library_30000.csv",
                      usecols=["ligand_id", "mol_weight", "heavy_atoms", "logp", "hbd", "hba"])
    lib = lib.rename(columns={"mol_weight": "mw", "heavy_atoms": "hac"})
    lib["ligand_id"] = lib["ligand_id"].astype(str)
    lib = lib.set_index("ligand_id")

    manifest = pd.read_csv(REPO / "results/tables/ligand_manifest.csv",
                           usecols=["ligand_id", "smiles"])
    smiles = {str(a): b for a, b in manifest[["ligand_id", "smiles"]].itertuples(index=False)}
    for name in ("data/training/beta2ar_actives_in_library.csv",):
        frame = pd.read_csv(REPO / name, usecols=["molecule_chembl_id", "smiles"])
        for a, b in frame[["molecule_chembl_id", "smiles"]].itertuples(index=False):
            smiles.setdefault(str(a), b)
    for name in ("data/training/beta2ar_actives_expand_docked.csv",
                 "data/training/dude_decoys_for_dock.csv"):
        frame = pd.read_csv(REPO / name, usecols=["ligand_id", "smiles"])
        for a, b in frame[["ligand_id", "smiles"]].itertuples(index=False):
            smiles.setdefault(str(a), b)

    prior = json.load(open(OUT / "exam_decision_v2.json", encoding="utf-8"))
    out = {}
    for key in ("same_chemotype", "dude_property_matched", "library_property_matched"):
        pool = prior[key]
        pairs_file = {
            "same_chemotype": "same_chemotype_pairs.csv",
            "dude_property_matched": "dude_matched_pairs.csv",
            "library_property_matched": "library_matched_pairs.csv",
        }[key]
        pairs = pd.read_csv(OUT / pairs_file)
        if pairs.empty:
            continue
        actives = sorted(set(pairs["active_id"].astype(str)))
        negatives = sorted(set(pairs["negative_id"].astype(str)))
        molecules = [m for m in actives + negatives if m in scores.index]
        labels = np.array([1 if m in set(actives) else 0 for m in molecules], dtype=int)

        signals = {}
        for column in SCORE_COLS:
            vector = -scores.loc[molecules, column].to_numpy(dtype=float)
            signals[f"neg_score_{column}"] = vector
        signals["neg_oriented_mean"] = -scores.loc[molecules, SCORE_COLS].mean(axis=1).to_numpy(dtype=float)
        signals["neg_score_std"] = scores.loc[molecules, SCORE_COLS].std(axis=1).to_numpy(dtype=float)
        if all(m in lib.index for m in molecules):
            for column in ("logp", "mw", "hac", "hbd", "hba"):
                signals[column] = lib.loc[molecules, column].to_numpy(dtype=float)
        else:
            from rdkit import Chem
            from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
            drawn = {}
            for m in molecules:
                mol = Chem.MolFromSmiles(smiles.get(m, ""))
                if mol is None:
                    continue
                drawn[m] = {
                    "logp": float(Crippen.MolLogP(mol)),
                    "mw": float(Descriptors.MolWt(mol)),
                    "hac": float(rdMolDescriptors.CalcNumHeavyAtoms(mol)),
                    "hbd": float(Lipinski.NumHDonors(mol)),
                    "hba": float(Lipinski.NumHAcceptors(mol)),
                }
            frame = pd.DataFrame.from_dict(drawn, orient="index")
            for column in frame.columns:
                vector = np.full(len(molecules), np.nan)
                position = {m: i for i, m in enumerate(molecules)}
                for m, value in frame[column].items():
                    vector[position[m]] = value
                if not np.isnan(vector).any():
                    signals[column] = vector

        rows = []
        for name, vector in signals.items():
            if np.isnan(vector).any():
                continue
            auc = float(roc_auc_score(labels, vector))
            rows.append({"signal": name, "auroc": round(auc, 4),
                         "abs_dev_from_chance": round(abs(auc - 0.5), 4)})
        rows.sort(key=lambda r: -r["abs_dev_from_chance"])
        out[key] = {
            "n_molecules": int(len(molecules)),
            "n_pos": int(labels.sum()),
            "n_neg": int(len(labels) - labels.sum()),
            "top1_count": int(len(molecules) * 0.01),
            "signals_ranked_by_abs_deviation": rows,
        }
    (OUT / "single_signal_baselines.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    for key, block in out.items():
        print(f"== {key}  n={block['n_molecules']} pos={block['n_pos']} neg={block['n_neg']} top1={block['top1_count']}")
        for row in block["signals_ranked_by_abs_deviation"]:
            print(f"   {row['signal']:<38s} AUROC {row['auroc']:.4f}")
        print()


if __name__ == "__main__":
    main()
