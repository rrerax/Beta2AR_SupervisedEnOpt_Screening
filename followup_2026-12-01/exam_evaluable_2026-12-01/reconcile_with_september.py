#!/usr/bin/env python3
"""Reproduce the September 2026 Stage-3 numbers, then vary one thing at a time.

The manuscript's Stage 3 reports, on 206 actives vs 2,978 DUD-E decoys with
3-fold out-of-fold CV at seed 42:

    supervised EnOpt   AUROC 0.696  EF1% 3.9
    oriented mean      AUROC 0.719  EF1% 1.9

The December exam used 5-fold CV, ten seeds, and a caliper-matched subset
(141 actives / 561 decoys), and got a different ordering. Before any of that
goes into the manuscript, this script checks that the pipeline reproduces the
September numbers at all, then changes one variable at a time so the source of
the difference is attributable.

No docking. Reads results/tables/docking_scores_decoy_set.csv.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from xgboost import XGBClassifier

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

SCORE_COLS = [
    "inactive_carazolol_2RH1", "inactive_carazolol_5D5A", "active_gs_complex_3SN6",
    "active_bi167107_4LDE", "active_hbi_4LDL",
]
CONF_4LDE = "active_bi167107_4LDE"


def load_wide(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    frame["ligand_id"] = frame["ligand_id"].astype(str)
    return frame.pivot_table(index="ligand_id", columns="conformation_id",
                             values="best_score_kcal_mol", aggfunc="first")[SCORE_COLS]


def largest_fragment(mol):
    return max(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True),
               key=lambda frag: frag.GetNumHeavyAtoms())


def describe(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = largest_fragment(mol)
    return {
        "canonical_smiles": Chem.MolToSmiles(mol, canonical=True),
        "mw": float(Descriptors.MolWt(mol)),
        "logp": float(Crippen.MolLogP(mol)),
        "hac": float(rdMolDescriptors.CalcNumHeavyAtoms(mol)),
        "hbd": float(Lipinski.NumHDonors(mol)),
        "hba": float(Lipinski.NumHAcceptors(mol)),
        "charge": float(Chem.GetFormalCharge(mol)),
    }


def enrichment(scores, labels, percent):
    count = max(int(len(scores) * percent), 1)
    order = np.argsort(-np.asarray(scores, dtype=float))
    positives = max(int(np.asarray(labels).sum()), 1)
    return float(np.asarray(labels)[order[:count]].sum() / positives) / percent


def oof(features, labels, n_splits, seed, groups=None):
    if groups is None:
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        iterator = splitter.split(features, labels)
    else:
        from sklearn.model_selection import StratifiedGroupKFold
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        iterator = splitter.split(features, labels, groups)
    out = np.full(len(features), np.nan)
    frame = features.reset_index(drop=True)
    for train_idx, test_idx in iterator:
        y = labels[train_idx]
        n_pos, n_neg = int(y.sum()), int(len(y) - y.sum())
        if n_pos == 0 or n_neg == 0:
            raise RuntimeError("single-class fold")
        model = XGBClassifier(n_estimators=15, learning_rate=0.3, max_depth=6,
                              scale_pos_weight=n_neg / n_pos, random_state=seed,
                              n_jobs=1, verbosity=0)
        model.fit(frame.iloc[train_idx], y)
        out[test_idx] = model.predict_proba(frame.iloc[test_idx])[:, 1]
    return out


def main() -> None:
    decoy_scores = load_wide(REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    library_scores = load_wide(REPO / "results/tables/docking_scores.csv").dropna()
    scores = pd.concat([decoy_scores, library_scores])
    scores = scores[~scores.index.duplicated(keep="first")]

    actives_in_library = pd.read_csv(
        REPO / "data/training/beta2ar_actives_in_library.csv",
        usecols=["molecule_chembl_id", "smiles"]).rename(columns={"molecule_chembl_id": "ligand_id"})
    actives_expanded = pd.read_csv(
        REPO / "data/training/beta2ar_actives_expand_docked.csv", usecols=["ligand_id", "smiles"])
    decoy_table = pd.read_csv(
        REPO / "data/training/dude_decoys_for_dock.csv", usecols=["ligand_id", "smiles"])

    active_table = pd.concat([actives_in_library, actives_expanded], ignore_index=True)
    active_table = active_table.drop_duplicates("ligand_id", keep="first")

    smiles = {}
    for frame in (active_table, decoy_table):
        for lid, value in frame[["ligand_id", "smiles"]].itertuples(index=False):
            smiles.setdefault(str(lid), value)

    active_ids = [str(l) for l in active_table["ligand_id"] if str(l) in scores.index]
    decoy_ids = [str(l) for l in decoy_scores.index]
    actives = pd.DataFrame.from_dict(
        {l: describe(smiles.get(l, "")) for l in active_ids}, orient="index").dropna()
    decoys = pd.DataFrame.from_dict(
        {l: describe(smiles.get(l, "")) for l in decoy_ids}, orient="index").dropna()
    active_canonical = set(actives["canonical_smiles"])
    decoys = decoys[[c not in active_canonical for c in decoys["canonical_smiles"]]]

    print(f"actives with scores+descriptors: {len(actives)}")
    print(f"decoys  with scores+descriptors: {len(decoys)}")

    scenarios = []

    def run(name, active_frame, negative_frame, n_splits, seeds, cap_note, use_groups=False):
        molecules = list(active_frame.index) + list(negative_frame.index)
        labels = np.array([1] * len(active_frame) + [0] * len(negative_frame), dtype=int)
        features = scores.loc[molecules, SCORE_COLS]
        props = pd.concat([active_frame, negative_frame]).loc[molecules]
        groups = props["hac"].to_numpy() if use_groups else None
        rows = []
        for seed in seeds:
            five = oof(features, labels, n_splits, seed, groups)
            descriptor = oof(props[["mw", "logp", "hac"]], labels, n_splits, seed, groups)
            mean_score = -scores.loc[molecules, SCORE_COLS].mean(axis=1).to_numpy(dtype=float)
            best_score = -scores.loc[molecules, SCORE_COLS].min(axis=1).to_numpy(dtype=float)
            lde = -scores.loc[molecules, CONF_4LDE].to_numpy(dtype=float)
            rows.append({
                "seed": seed,
                "five_score": roc_auc_score(labels, five),
                "five_ef1": enrichment(five, labels, 0.01),
                "descriptor": roc_auc_score(labels, descriptor),
                "oriented_mean": roc_auc_score(labels, mean_score),
                "oriented_mean_ef1": enrichment(mean_score, labels, 0.01),
                "oriented_best": roc_auc_score(labels, best_score),
                "oriented_4lde": roc_auc_score(labels, lde),
            })
        frame = pd.DataFrame(rows)
        summary = {
            "scenario": name,
            "n_actives": len(active_frame),
            "n_negatives": len(negative_frame),
            "n_splits": n_splits,
            "n_seeds": len(seeds),
            "note": cap_note,
        }
        for column in ("five_score", "descriptor", "oriented_mean", "oriented_best", "oriented_4lde"):
            summary[column] = round(float(frame[column].mean()), 4)
            summary[f"{column}_sd"] = round(float(frame[column].std(ddof=1)), 4) if len(seeds) > 1 else 0.0
        summary["five_ef1"] = round(float(frame["five_ef1"].mean()), 4)
        summary["oriented_mean_ef1"] = round(float(frame["oriented_mean_ef1"].mean()), 4)
        summary["top1_slots"] = int((len(molecules)) * 0.01)
        scenarios.append(summary)
        print(f"\n{name}")
        print(f"  n = {len(active_frame)}/{len(negative_frame)}  folds={n_splits}  seeds={len(seeds)}  "
              f"top-1% = {summary['top1_slots']}")
        for key in ("five_score", "oriented_mean", "oriented_best", "oriented_4lde", "descriptor"):
            print(f"    {key:<14s} {summary[key]:.3f} +/- {summary[key + '_sd']:.3f}")
        print(f"    EF1%  five {summary['five_ef1']:.2f}   mean {summary['oriented_mean_ef1']:.2f}")

    # S1: the September protocol, as written: 3-fold, seed 42, all actives, all decoys.
    run("S1_september_protocol_3fold_seed42", actives, decoys, 3, [42],
        "reproduces the manuscript Stage 3 if the pipeline matches")

    # S2: same pool, ten seeds, to measure seed variance.
    run("S2_3fold_ten_seeds", actives, decoys, 3, list(range(42, 52)),
        "same pool and folds, ten seeds")

    # S3: same pool, 5-fold, ten seeds.
    run("S3_5fold_ten_seeds", actives, decoys, 5, list(range(42, 52)),
        "fold count changed")

    # S4: caliper subset at the pre-registered cap of five, 5-fold, ten seeds.
    # Reuses the exact matcher from run_exam_v2 so the pool is identical (141/561).
    import importlib.util
    spec = importlib.util.spec_from_file_location("exam_v2", OUT / "run_exam_v2.py")
    exam = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(exam)
    actives_x = actives.copy()
    actives_x["scaffold"] = "NA"
    pairs = exam.match_pairs(actives_x, decoys)
    matched_actives = actives.loc[sorted(set(pairs["active_id"]))]
    matched_decoys = decoys.loc[sorted(set(pairs["negative_id"]))]
    print(f"\ncaliper match: {len(matched_actives)} actives, {len(matched_decoys)} decoys  "
          f"(pairs {len(pairs)})")
    run("S4_caliper_cap5_5fold_ten_seeds", matched_actives, matched_decoys, 5, list(range(42, 52)),
        "the December pool")

    (OUT / "reconciliation.json").write_text(json.dumps(scenarios, indent=2), encoding="utf-8")
    pd.DataFrame(scenarios).to_csv(OUT / "reconciliation.csv", index=False)
    print(f"\nwrote {OUT / 'reconciliation.csv'}")


if __name__ == "__main__":
    main()
