#!/usr/bin/env python3
"""Evaluable revision of the 2026-10-22 matched exam.

Why this folder exists
----------------------
`exam_2026-10-22/exam_decision.json` stopped on one reason for both pools:

    "reason": "top1_percent_below_10_molecules"

Same-chemotype pool: 178 molecules -> top 1% = 1 molecule.
DUD-E matched pool:  702 molecules -> top 1% = 7 molecules.
Pre-registered minimum: 10 molecules in the top 1%.

With 10 molecules required in the top 1%, a pool needs at least 1,000
molecules. Both pools were arithmetically too small for the rule, whatever the
model did. That is a resolution failure, not a model failure, and the original
decision record is correct to say so.

What changed, and what did not
------------------------------
NOT changed: the calipers, the negatives-per-active cap, the four methods, the
model hyperparameters, and the pass rule (a baseline is beaten only when
AUROC exceeds it by more than one AUROC standard error AND top-1% enrichment is
higher). MIN_TOP1 is still 10.

CHANGED: one new negative pool is added, `library_property_matched`. Its
negatives are the docked ChEMBL library non-actives matched on the same
calipers but WITHOUT the same-scaffold requirement. Those molecules are already
in `results/tables/docking_scores.csv`, so this pool costs zero new docking.

The new pool is declared here before any metric in this folder is read. The
two original pools are recomputed unchanged and must reproduce the 2026-10-22
numbers; that reproduction is the regression check.

What the new pool can and cannot say
------------------------------------
A ChEMBL library non-active is an unlabelled molecule, not a validated
inactive. The same-chemotype pool in the original exam has the same weakness.
So a pass here is evidence about ranking inside matched properties, not
evidence of a hit rate against measured inactives. The repo already treats
that distinction as load-bearing.

Secondary statistics, declared here, not used to pass the gate
--------------------------------------------------------------
The repo's decision record uses ten seeds (42-51). This script does the same
and reports mean +/- sd across seeds for every metric, plus top-5% and top-10%
enrichment, which are estimable at these pool sizes. Those columns are
secondary. The gate stays the top-1% rule with all original constants.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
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

# --- unchanged from exam_2026-10-22 -----------------------------------------
CALIPER = {"logp": 0.5, "mw": 50.0, "hbd": 1.0, "hba": 1.0, "charge": 0.0}
MATCH_FEATURES = ["logp", "mw", "hbd", "hba", "charge"]
DESCRIPTOR_FEATURES = ["mw", "logp", "hac"]
SCORE_COLS = [
    "inactive_carazolol_2RH1",
    "inactive_carazolol_5D5A",
    "active_gs_complex_3SN6",
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
]
CONF_4LDE = "active_bi167107_4LDE"
K_NEGATIVES = 5
MIN_ACTIVES = 30
MIN_NEGATIVES = 100
MIN_ACTIVE_SCAFFOLDS = 10
MIN_TOP1 = 10
N_SPLITS = 5
N_ESTIMATORS = 15
LEARNING_RATE = 0.3
MAX_DEPTH = 6
# --- added here -------------------------------------------------------------
SEEDS = list(range(42, 52))
BOOTSTRAP = 2000
BOOTSTRAP_SEED = 20261201


def load_wide(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    frame["ligand_id"] = frame["ligand_id"].astype(str)
    wide = frame.pivot_table(
        index="ligand_id", columns="conformation_id",
        values="best_score_kcal_mol", aggfunc="first",
    )
    missing = [column for column in SCORE_COLS if column not in wide.columns]
    if missing:
        raise SystemExit(f"{path} is missing conformations: {missing}")
    return wide[SCORE_COLS]


def largest_fragment(mol: Chem.Mol) -> Chem.Mol:
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    return max(fragments, key=lambda fragment: fragment.GetNumHeavyAtoms())


def describe(smiles: str) -> dict | None:
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = largest_fragment(mol)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    if not scaffold:
        scaffold = "ACYCLIC:" + Chem.MolToSmiles(mol, canonical=True)
    return {
        "canonical_smiles": Chem.MolToSmiles(mol, canonical=True),
        "mw": float(Descriptors.MolWt(mol)),
        "logp": float(Crippen.MolLogP(mol)),
        "hac": float(rdMolDescriptors.CalcNumHeavyAtoms(mol)),
        "hbd": float(Lipinski.NumHDonors(mol)),
        "hba": float(Lipinski.NumHAcceptors(mol)),
        "charge": float(Chem.GetFormalCharge(mol)),
        "scaffold": scaffold,
    }


def auc_se(auc: float, n_pos: int, n_neg: int) -> float:
    q1 = auc / (2.0 - auc)
    q2 = 2.0 * auc ** 2 / (1.0 + auc)
    return math.sqrt(
        (auc * (1.0 - auc) + (n_pos - 1) * (q1 - auc ** 2) + (n_neg - 1) * (q2 - auc ** 2))
        / (n_pos * n_neg)
    )


def enrichment(scores, labels, percent: float) -> tuple[float, int]:
    count = max(int(len(scores) * percent), 1)
    order = np.argsort(-np.asarray(scores, dtype=float))
    positives = max(int(np.asarray(labels).sum()), 1)
    value = float(np.asarray(labels)[order[:count]].sum() / positives) / percent
    return value, count


def measure(name: str, scores, labels) -> dict:
    labels = np.asarray(labels).astype(int)
    auc = float(roc_auc_score(labels, scores))
    n_pos = int(labels.sum())
    n_neg = int(len(labels) - n_pos)
    se = auc_se(auc, n_pos, n_neg)
    ef1, top1 = enrichment(scores, labels, 0.01)
    ef5, top5 = enrichment(scores, labels, 0.05)
    ef10, top10 = enrichment(scores, labels, 0.10)
    return {
        "method": name, "n_molecules": int(len(labels)),
        "n_pos": n_pos, "n_neg": n_neg,
        "top1_count": top1, "top5_count": top5, "top10_count": top10,
        "auroc": round(auc, 6), "auroc_se": round(se, 6),
        "auroc_ci95_lo": round(auc - 1.96 * se, 6),
        "auroc_ci95_hi": round(auc + 1.96 * se, 6),
        "ef_1pct": round(ef1, 6), "ef_5pct": round(ef5, 6), "ef_10pct": round(ef10, 6),
    }


def beats(challenger: dict, baseline: dict) -> bool:
    return (
        challenger["auroc"] > baseline["auroc"] + challenger["auroc_se"]
        and challenger["ef_1pct"] > baseline["ef_1pct"]
    )


def oof_predict(features: pd.DataFrame, labels: np.ndarray, groups: np.ndarray, seed: int) -> np.ndarray:
    splitter = StratifiedGroupKFold(n_splits=N_SPLITS, shuffle=True, random_state=seed)
    scores = np.full(len(features), np.nan)
    frame = features.reset_index(drop=True)
    for train_idx, test_idx in splitter.split(frame, labels, groups):
        train_labels = labels[train_idx]
        n_pos = int(train_labels.sum())
        n_neg = int(len(train_labels) - n_pos)
        if n_pos == 0 or n_neg == 0:
            raise RuntimeError("a training fold has only one class")
        model = XGBClassifier(
            n_estimators=N_ESTIMATORS, learning_rate=LEARNING_RATE, max_depth=MAX_DEPTH,
            scale_pos_weight=n_neg / n_pos, random_state=seed, n_jobs=1, verbosity=0,
        )
        model.fit(frame.iloc[train_idx], train_labels)
        scores[test_idx] = model.predict_proba(frame.iloc[test_idx])[:, 1]
    if np.isnan(scores).any():
        raise RuntimeError("out-of-fold scores are incomplete")
    return scores


def match_pairs(actives: pd.DataFrame, negatives: pd.DataFrame) -> pd.DataFrame:
    columns = ["active_id", "negative_id", "distance", "active_scaffold"]
    if actives.empty or negatives.empty:
        return pd.DataFrame(columns=columns)
    means = actives[MATCH_FEATURES].mean()
    stds = actives[MATCH_FEATURES].std(ddof=0).replace(0.0, np.nan)
    active_z = ((actives[MATCH_FEATURES] - means) / stds).fillna(0.0).to_numpy(dtype=float)
    negative_z = ((negatives[MATCH_FEATURES] - means) / stds).fillna(0.0).to_numpy(dtype=float)
    active_raw = actives[MATCH_FEATURES].to_numpy(dtype=float)
    negative_raw = negatives[MATCH_FEATURES].to_numpy(dtype=float)
    delta = np.abs(active_raw[:, None, :] - negative_raw[None, :, :])
    allowed = (
        (delta[:, :, 0] <= CALIPER["logp"])
        & (delta[:, :, 1] <= CALIPER["mw"])
        & (delta[:, :, 2] <= CALIPER["hbd"])
        & (delta[:, :, 3] <= CALIPER["hba"])
        & (delta[:, :, 4] <= CALIPER["charge"])
    )
    distance = np.sqrt(np.sum((active_z[:, None, :] - negative_z[None, :, :]) ** 2, axis=2))
    active_idx, negative_idx = np.where(allowed)
    if len(active_idx) == 0:
        return pd.DataFrame(columns=columns)
    pair_distance = distance[active_idx, negative_idx]
    order = np.lexsort((negative_idx, active_idx, pair_distance))
    active_ids = actives.index.to_numpy()
    negative_ids = negatives.index.to_numpy()
    used: set[str] = set()
    taken: dict[str, int] = {}
    rows = []
    for position in order:
        aid = str(active_ids[active_idx[position]])
        nid = str(negative_ids[negative_idx[position]])
        if taken.get(aid, 0) >= K_NEGATIVES or nid in used:
            continue
        used.add(nid)
        taken[aid] = taken.get(aid, 0) + 1
        rows.append({
            "active_id": aid, "negative_id": nid,
            "distance": round(float(pair_distance[position]), 6),
            "active_scaffold": actives.at[aid, "scaffold"],
        })
    return pd.DataFrame(rows)


def match_same_scaffold(actives: pd.DataFrame, library: pd.DataFrame) -> pd.DataFrame:
    frames = []
    for scaffold, active_group in actives.groupby("scaffold", sort=True):
        negative_group = library[library["scaffold"] == scaffold]
        if negative_group.empty:
            continue
        frames.append(match_pairs(active_group, negative_group))
    if not frames:
        return pd.DataFrame(columns=["active_id", "negative_id", "distance", "active_scaffold"])
    return pd.concat(frames, ignore_index=True)


def spearman(left, right) -> float:
    ranked_left = pd.Series(left).rank().to_numpy(dtype=float)
    ranked_right = pd.Series(right).rank().to_numpy(dtype=float)
    if np.std(ranked_left) == 0.0 or np.std(ranked_right) == 0.0:
        return float("nan")
    return float(np.corrcoef(ranked_left, ranked_right)[0, 1])


def cluster_bootstrap_auroc(scores, labels, clusters, n_boot=BOOTSTRAP) -> dict:
    """Resample whole scaffold clusters. Reported as a secondary interval only."""
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(int)
    clusters = np.asarray(clusters)
    unique = np.unique(clusters)
    members = {cluster: np.where(clusters == cluster)[0] for cluster in unique}
    values = []
    for _ in range(n_boot):
        drawn = rng.choice(unique, size=len(unique), replace=True)
        index = np.concatenate([members[cluster] for cluster in drawn])
        picked = labels[index]
        if picked.min() == picked.max():
            continue
        values.append(roc_auc_score(picked, scores[index]))
    if not values:
        return {"n_valid": 0}
    values = np.asarray(values)
    return {
        "n_valid": int(len(values)),
        "auroc_boot_mean": round(float(values.mean()), 6),
        "auroc_boot_ci95_lo": round(float(np.percentile(values, 2.5)), 6),
        "auroc_boot_ci95_hi": round(float(np.percentile(values, 97.5)), 6),
    }


def evaluate_pool(name: str, pairs: pd.DataFrame, properties: pd.DataFrame,
                  scores: pd.DataFrame) -> dict:
    covered = sorted(set(pairs["active_id"])) if not pairs.empty else []
    negatives = sorted(set(pairs["negative_id"])) if not pairs.empty else []
    active_scaffolds = int(properties.loc[covered, "scaffold"].nunique()) if covered else 0
    molecules = covered + negatives
    top1_possible = int(len(molecules) * 0.01)
    counts_ok = (len(covered) >= MIN_ACTIVES and len(negatives) >= MIN_NEGATIVES
                 and active_scaffolds >= MIN_ACTIVE_SCAFFOLDS)
    enrichment_estimable = top1_possible >= MIN_TOP1
    evaluable = bool(counts_ok and enrichment_estimable)
    if not counts_ok:
        reason = "matched_set_below_minimum"
    elif not enrichment_estimable:
        reason = "top1_percent_below_10_molecules"
    else:
        reason = "metrics_not_computed"

    result = {
        "pool": name,
        "n_pairs": int(len(pairs)),
        "n_covered_actives": int(len(covered)),
        "n_negatives": int(len(negatives)),
        "n_molecules": int(len(molecules)),
        "n_active_scaffolds": active_scaffolds,
        "top1_count": top1_possible,
        "top5_count": max(int(len(molecules) * 0.05), 1),
        "evaluable": evaluable,
        "pass_pool": False,
        "reason": reason,
        "metrics_used_for_gate": evaluable,
        "seeds_used": [],
        "seed_metrics": [],
        "seed_summary": {},
        "metrics": [],
    }
    if not counts_ok:
        return result

    chosen = properties.loc[molecules]
    covered_set = set(covered)
    labels = np.array([1 if ligand in covered_set else 0 for ligand in molecules], dtype=int)
    groups = chosen["scaffold"].to_numpy()
    oriented_4lde = -scores.loc[molecules, CONF_4LDE].to_numpy(dtype=float)
    oriented_mean = -scores.loc[molecules, SCORE_COLS].mean(axis=1).to_numpy(dtype=float)

    seed_rows = []
    vectors: dict[str, np.ndarray] = {}
    for seed in SEEDS:
        try:
            five = oof_predict(scores.loc[molecules, SCORE_COLS], labels, groups, seed)
            descriptor = oof_predict(chosen[DESCRIPTOR_FEATURES], labels, groups, seed)
        except (RuntimeError, ValueError) as exc:
            result["reason"] = f"scaffold_split_unavailable: {exc}"
            return result
        if seed == 42:
            vectors["five_score_oof"] = five
            vectors["descriptor_oof"] = descriptor
        row = {
            "seed": seed,
            "five_score_oof": measure("five_score_oof", five, labels),
            "descriptor_oof": measure("descriptor_oof", descriptor, labels),
            "oriented_4lde": measure("oriented_4lde", oriented_4lde, labels),
            "oriented_five_mean": measure("oriented_five_mean", oriented_mean, labels),
        }
        row["beats_descriptor"] = beats(row["five_score_oof"], row["descriptor_oof"])
        row["beats_4lde"] = beats(row["five_score_oof"], row["oriented_4lde"])
        row["passes_both"] = bool(row["beats_descriptor"] and row["beats_4lde"])
        seed_rows.append(row)

    result["seeds_used"] = SEEDS
    result["seed_metrics"] = [
        {key: value for key, value in row.items()} for row in seed_rows
    ]

    summary = {}
    for method in ("five_score_oof", "descriptor_oof", "oriented_4lde", "oriented_five_mean"):
        for metric in ("auroc", "ef_1pct", "ef_5pct", "ef_10pct"):
            values = np.array([row[method][metric] for row in seed_rows], dtype=float)
            summary[f"{method}__{metric}"] = {
                "mean": round(float(values.mean()), 6),
                "sd": round(float(values.std(ddof=1)), 6) if len(values) > 1 else 0.0,
                "min": round(float(values.min()), 6),
                "max": round(float(values.max()), 6),
            }
    summary["passes_both_count"] = int(sum(row["passes_both"] for row in seed_rows))
    summary["beats_descriptor_count"] = int(sum(row["beats_descriptor"] for row in seed_rows))
    summary["beats_4lde_count"] = int(sum(row["beats_4lde"] for row in seed_rows))
    summary["n_seeds"] = len(seed_rows)
    result["seed_summary"] = summary

    # One representative seed's metric block, kept in the original table shape.
    result["metrics"] = [row["five_score_oof"] for row in seed_rows[:1]]
    result["metrics"] += [row["descriptor_oof"] for row in seed_rows[:1]]
    result["metrics"] += [row["oriented_4lde"] for row in seed_rows[:1]]
    result["metrics"] += [row["oriented_five_mean"] for row in seed_rows[:1]]

    # Secondary: scaffold-cluster bootstrap on the three score-only rankings.
    second = {}
    for label, raw_scores in (
        ("five_score_oof_seed42", vectors["five_score_oof"]),
        ("descriptor_oof_seed42", vectors["descriptor_oof"]),
        ("oriented_4lde", oriented_4lde),
        ("oriented_five_mean", oriented_mean),
    ):
        second[label] = cluster_bootstrap_auroc(raw_scores, labels, groups)
    result["secondary_scaffold_bootstrap"] = second
    result["spearman_oriented_mean_logp"] = round(
        float(spearman(oriented_mean, chosen["logp"].to_numpy(dtype=float))), 6)

    if not evaluable:
        return result
    result["pass_pool"] = bool(summary["passes_both_count"] == summary["n_seeds"])
    if summary["passes_both_count"] == summary["n_seeds"]:
        result["reason"] = "five_score_beats_both_baselines_on_all_seeds"
    elif summary["passes_both_count"] == 0:
        result["reason"] = "five_score_beats_both_baselines_on_no_seed"
    else:
        result["reason"] = f"five_score_beats_both_baselines_on_{summary['passes_both_count']}_of_{summary['n_seeds']}_seeds"
    return result


def median_block(frame: pd.DataFrame, label: str) -> dict:
    out = {"set": label, "n": int(len(frame))}
    for column in ("logp", "mw", "hac", "hbd", "hba", "charge"):
        out[f"median_{column}"] = None if frame.empty else round(float(frame[column].median()), 4)
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    library_scores = load_wide(REPO / "results/tables/docking_scores.csv").dropna()
    decoy_scores = load_wide(REPO / "results/tables/docking_scores_decoy_set.csv").dropna()
    scores = pd.concat([decoy_scores, library_scores])
    scores = scores[~scores.index.duplicated(keep="first")]

    actives_in_library = pd.read_csv(
        REPO / "data/training/beta2ar_actives_in_library.csv",
        usecols=["molecule_chembl_id", "smiles"]).rename(columns={"molecule_chembl_id": "ligand_id"})
    actives_expanded = pd.read_csv(
        REPO / "data/training/beta2ar_actives_expand_docked.csv", usecols=["ligand_id", "smiles"])
    decoy_table = pd.read_csv(
        REPO / "data/training/dude_decoys_for_dock.csv", usecols=["ligand_id", "smiles"])
    manifest = pd.read_csv(
        REPO / "results/tables/ligand_manifest.csv", usecols=["ligand_id", "smiles"])

    active_table = pd.concat([actives_in_library, actives_expanded], ignore_index=True)
    active_table = active_table.drop_duplicates("ligand_id", keep="first")

    smiles = {}
    for frame in (active_table, decoy_table, manifest):
        for ligand_id, value in frame[["ligand_id", "smiles"]].itertuples(index=False):
            smiles.setdefault(str(ligand_id), value)

    described = {}
    missing = []
    needed = set(active_table["ligand_id"].astype(str))
    needed.update(str(ligand) for ligand in decoy_scores.index if str(ligand).startswith("decoy_"))
    needed.update(str(ligand) for ligand in library_scores.index)
    for ligand_id in sorted(needed):
        record = describe(smiles.get(ligand_id, ""))
        if record is None:
            missing.append(ligand_id)
            continue
        described[ligand_id] = record
    properties = pd.DataFrame.from_dict(described, orient="index")
    properties.index.name = "ligand_id"

    active_ids = [ligand for ligand in active_table["ligand_id"].astype(str) if ligand in properties.index]
    actives = properties.loc[active_ids]
    actives = actives[actives.index.isin(scores.index)]
    active_canonical = set(actives["canonical_smiles"])

    decoy_ids = [ligand for ligand in properties.index
                 if ligand.startswith("decoy_") and ligand in decoy_scores.index
                 and properties.at[ligand, "canonical_smiles"] not in active_canonical]
    decoys = properties.loc[decoy_ids]

    library_ids = [ligand for ligand in library_scores.index.astype(str)
                   if ligand in properties.index
                   and ligand not in actives.index
                   and not ligand.startswith("decoy_")
                   and properties.at[ligand, "canonical_smiles"] not in active_canonical]
    library = properties.loc[library_ids]

    same_pairs = match_same_scaffold(actives, library)
    dude_pairs = match_pairs(actives, decoys)
    # New pool: calipers only, no same-scaffold requirement. Zero new docking.
    library_pairs = match_pairs(actives, library)

    same_result = evaluate_pool("same_chemotype_library", same_pairs, properties, scores)
    dude_result = evaluate_pool("dude_property_matched", dude_pairs, properties, scores)
    library_result = evaluate_pool("library_property_matched", library_pairs, properties, scores)

    evaluable_pools = [r["pool"] for r in (same_result, dude_result, library_result) if r["evaluable"]]
    passing_pools = [r["pool"] for r in (same_result, dude_result, library_result) if r["pass_pool"]]

    decision = {
        "revision_of": "followup_2026-10-16/exam_2026-10-22/exam_decision.json",
        "why_revised": (
            "Both original pools were arithmetically too small for the top-1% rule: "
            "a pool needs at least 1000 molecules to place 10 molecules in the top 1%. "
            "The 2026-10-22 stop reason was top1_percent_below_10_molecules for both pools."
        ),
        "what_did_not_change": [
            "calipers", "negatives_per_active_cap", "four methods",
            "model hyperparameters", "pass rule", "MIN_TOP1=10",
        ],
        "what_changed": (
            "One new negative pool, library_property_matched: docked ChEMBL library "
            "non-actives matched on the same calipers without the same-scaffold "
            "requirement. Those molecules are already docked, so this costs zero Vina runs."
        ),
        "new_docking_started": False,
        "calipers": CALIPER,
        "negatives_per_active_cap": K_NEGATIVES,
        "minimums": {
            "covered_actives": MIN_ACTIVES, "negatives": MIN_NEGATIVES,
            "active_scaffolds": MIN_ACTIVE_SCAFFOLDS, "top1_count": MIN_TOP1,
        },
        "model": {
            "n_estimators": N_ESTIMATORS, "learning_rate": LEARNING_RATE,
            "max_depth": MAX_DEPTH, "n_splits": N_SPLITS, "seeds": SEEDS, "saved": False,
        },
        "n_active_ids_in_tables": int(len(active_table)),
        "n_actives_with_descriptors_and_scores": int(len(actives)),
        "n_dude_decoys_complete": int(len(decoys)),
        "n_library_non_actives_complete": int(len(library)),
        "n_missing_descriptors": int(len(missing)),
        "same_chemotype": same_result,
        "dude_property_matched": dude_result,
        "library_property_matched": library_result,
        "evaluable_pools": evaluable_pools,
        "passing_pools": passing_pools,
        "exam_pass_gate": bool(len(passing_pools) > 0),
        "use_learned_ranker": False,
        "start_representation_docking": False,
        "reason": (
            "no_pool_evaluable" if not evaluable_pools
            else ("pool_passed:" + ",".join(passing_pools) if passing_pools
                  else "no_pool_passed_but_pools_are_now_evaluable")
        ),
        "property_medians": [
            median_block(actives, "actives_206_complete"),
            median_block(decoys, "dude_decoys_complete"),
            median_block(properties.loc[same_pairs["active_id"].unique()], "same_chemotype_covered_actives")
            if not same_pairs.empty else median_block(actives.iloc[0:0], "same_chemotype_covered_actives"),
            median_block(properties.loc[same_pairs["negative_id"].unique()], "same_chemotype_negatives")
            if not same_pairs.empty else median_block(actives.iloc[0:0], "same_chemotype_negatives"),
            median_block(properties.loc[dude_pairs["active_id"].unique()], "dude_matched_actives")
            if not dude_pairs.empty else median_block(actives.iloc[0:0], "dude_matched_actives"),
            median_block(properties.loc[dude_pairs["negative_id"].unique()], "dude_matched_decoys")
            if not dude_pairs.empty else median_block(actives.iloc[0:0], "dude_matched_decoys"),
            median_block(properties.loc[library_pairs["active_id"].unique()], "library_matched_actives")
            if not library_pairs.empty else median_block(actives.iloc[0:0], "library_matched_actives"),
            median_block(properties.loc[library_pairs["negative_id"].unique()], "library_matched_negatives")
            if not library_pairs.empty else median_block(actives.iloc[0:0], "library_matched_negatives"),
        ],
    }

    same_pairs.to_csv(OUT / "same_chemotype_pairs.csv", index=False)
    dude_pairs.to_csv(OUT / "dude_matched_pairs.csv", index=False)
    library_pairs.to_csv(OUT / "library_matched_pairs.csv", index=False)
    for name, result in (("same_chemotype", same_result), ("dude_matched", dude_result),
                         ("library_matched", library_result)):
        pd.DataFrame(result["metrics"]).to_csv(OUT / f"{name}_metrics_seed42.csv", index=False)
    pd.DataFrame(decision["property_medians"]).to_csv(OUT / "property_medians.csv", index=False)
    (OUT / "exam_decision_v2.json").write_text(json.dumps(decision, indent=2), encoding="utf-8")

    brief = {}
    for result in (same_result, dude_result, library_result):
        brief[result["pool"]] = {
            key: result[key] for key in (
                "n_covered_actives", "n_negatives", "n_molecules", "n_active_scaffolds",
                "top1_count", "evaluable", "pass_pool", "reason",
            )
        }
        if result["seed_summary"]:
            brief[result["pool"]]["seed_summary"] = result["seed_summary"]
    print(json.dumps({
        "exam_pass_gate": decision["exam_pass_gate"],
        "evaluable_pools": evaluable_pools,
        "passing_pools": passing_pools,
        "reason": decision["reason"],
        "pools": brief,
    }, indent=2))


if __name__ == "__main__":
    main()
