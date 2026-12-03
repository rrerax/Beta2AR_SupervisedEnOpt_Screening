#!/usr/bin/env python3
"""How much evaluable pool was already sitting in the docked matrix?

The 2026-10-22 exam capped matched negatives at 5 per active
(`K_NEGATIVES = 5`) and required the same Bemis-Murcko scaffold for the
primary pool. Both are design constants, not data limits. This script measures
how many property-matched negatives were available in the *already docked*
ChEMBL library at caps of 1, 5, 10, 20 and 50, so the cost of expanding the
pool can be read off directly.

No docking is started. No score is computed. This is a count.

Output: pool_capacity.csv and pool_capacity.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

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

CALIPER = {"logp": 0.5, "mw": 50.0, "hbd": 1.0, "hba": 1.0, "charge": 0.0}
CAPS = [1, 5, 10, 20, 50]
SCORE_COLS = [
    "inactive_carazolol_2RH1", "inactive_carazolol_5D5A", "active_gs_complex_3SN6",
    "active_bi167107_4LDE", "active_hbi_4LDL",
]


def largest_fragment(mol):
    return max(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True),
               key=lambda fragment: fragment.GetNumHeavyAtoms())


def describe(smiles):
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

    actives_in_library = pd.read_csv(
        REPO / "data/training/beta2ar_actives_in_library.csv",
        usecols=["molecule_chembl_id", "smiles"]).rename(columns={"molecule_chembl_id": "ligand_id"})
    actives_expanded = pd.read_csv(
        REPO / "data/training/beta2ar_actives_expand_docked.csv", usecols=["ligand_id", "smiles"])
    manifest = pd.read_csv(REPO / "results/tables/ligand_manifest.csv", usecols=["ligand_id", "smiles"])
    active_table = pd.concat([actives_in_library, actives_expanded], ignore_index=True)
    active_table = active_table.drop_duplicates("ligand_id", keep="first")

    smiles = {}
    for frame in (active_table, manifest):
        for ligand_id, value in frame[["ligand_id", "smiles"]].itertuples(index=False):
            smiles.setdefault(str(ligand_id), value)

    library_ids = [ligand for ligand in library_scores.index.astype(str) if ligand in smiles]
    actives = {}
    library = {}
    for ligand in active_table["ligand_id"].astype(str):
        record = describe(smiles.get(ligand, ""))
        if record:
            actives[ligand] = record
    for ligand in library_ids:
        record = describe(smiles.get(ligand, ""))
        if record:
            library[ligand] = record

    a = pd.DataFrame.from_dict(actives, orient="index")
    l = pd.DataFrame.from_dict(library, orient="index")
    a = a[a.index.isin(scores.index)]
    l = l[l.index.isin(scores.index)]
    active_canonical = set(a["canonical_smiles"])
    l = l[[c not in active_canonical for c in l["canonical_smiles"]]]

    feats = ["logp", "mw", "hbd", "hba", "charge"]
    limits = np.array([CALIPER[f] for f in feats], dtype=float)
    a_raw = a[feats].to_numpy(dtype=float)
    l_raw = l[feats].to_numpy(dtype=float)
    inside = np.all(np.abs(a_raw[:, None, :] - l_raw[None, :, :]) <= limits[None, None, :], axis=2)
    per_active = inside.sum(axis=1)

    same_scaffold = np.array([
        int((l["scaffold"] == a.at[ligand, "scaffold"]).sum()) for ligand in a.index
    ])
    # caliper-matched AND same-scaffold, per active
    scaffold_and_caliper = np.array([
        int((((l["scaffold"] == a.at[ligand, "scaffold"]).to_numpy()) & inside[i]).sum())
        for i, ligand in enumerate(a.index)
    ])

    rows = []
    for cap in CAPS:
        available = int(min(int(per_active.sum()), cap * len(a)))
        negs = int(sum(min(int(count), cap) for count in per_active))
        molecules = int(len(a)) + negs
        rows.append({
            "cap_per_active": cap,
            "matched_negatives_available": negs,
            "covered_actives": int((per_active > 0).sum()),
            "pool_molecules": molecules,
            "top1_count": int(molecules * 0.01),
            "top1_rule_passes": bool(int(molecules * 0.01) >= 10),
            "new_vina_runs_needed": 0,
            "ceiling_note": available,
        })
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "pool_capacity.csv", index=False)

    scaffold_rows = []
    for cap in CAPS:
        negs = int(sum(min(int(count), cap) for count in scaffold_and_caliper))
        covered = int((scaffold_and_caliper > 0).sum())
        molecules = covered + negs
        scaffold_rows.append({
            "cap_per_active": cap,
            "same_scaffold_negatives": negs,
            "covered_actives": covered,
            "pool_molecules": molecules,
            "top1_count": int(molecules * 0.01),
            "top1_rule_passes": bool(int(molecules * 0.01) >= 10),
            "new_vina_runs_needed": 0,
        })
    scaffold_table = pd.DataFrame(scaffold_rows)
    scaffold_table.to_csv(OUT / "pool_capacity_same_scaffold.csv", index=False)

    summary = {
        "question": "How many property-matched negatives were already docked?",
        "new_docking_started": False,
        "n_actives_with_scores_and_descriptors": int(len(a)),
        "n_library_non_actives_docked": int(len(l)),
        "per_active_matched_median": float(np.median(per_active)),
        "per_active_matched_max": int(per_active.max()),
        "per_active_matched_min": int(per_active.min()),
        "actives_with_zero_matched": int((per_active == 0).sum()),
        "same_scaffold_negatives_available_total": int(same_scaffold.sum()),
        "same_scaffold_actives_with_hit": int((same_scaffold > 0).sum()),
        "same_scaffold_and_caliper_actives_with_hit": int((scaffold_and_caliper > 0).sum()),
        "same_scaffold_and_caliper_negatives_total": int(scaffold_and_caliper.sum()),
        "caps": rows,
        "caps_same_scaffold": scaffold_rows,
    }
    (OUT / "pool_capacity.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print()
    print(scaffold_table.to_string(index=False))


if __name__ == "__main__":
    main()
