#!/usr/bin/env python3
"""Find published beta2-AR congeneric series that FEP could actually be scored against.

Why this script exists
----------------------
`followup_2026-10-16/README.md` records the same sentence in five places: a
relative free-energy calculation was not started. The stated reason there is
that no ligand was placed. The reason that matters for FEP is different: FEP
returns relative values, so it needs a series of measured affinities spanning a
range larger than the experimental noise floor, with small structural
perturbations and one binding mode.

This script asks whether such a series exists in ChEMBL for ADRB2 (CHEMBL210),
and answers with counts instead of an opinion.

What it queries
---------------
Every activity record for CHEMBL210 with standard_type Ki, relation '=', unit
nM, and a pChEMBL value. Records are grouped by assay, so "one series" means
one assay in one paper, not a merge across papers.

What it computes per assay
--------------------------
- n distinct molecules, and the pKi span in kcal/mol
- number of distinct Bemis-Murcko scaffolds, and the largest scaffold share
- the maximum common substructure over the whole series, and the resulting
  largest perturbation in heavy atoms
- a maximum-Tanimoto spanning tree, so a perturbation graph exists and every
  edge is a small change with a known dG

What it does not do
-------------------
No docking, no FEP, no structure preparation. Output is a shortlist.

Usage
-----
    python find_adrb2_anchors.py

Writes adrb2_anchor_series.csv, adrb2_anchor_edges.csv, adrb2_anchor_summary.json.
Network access to www.ebi.ac.uk is required.
"""

from __future__ import annotations

import collections
import itertools
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdFMCS, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

OUT = Path(__file__).resolve().parent
BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL210"          # Homo sapiens beta-2 adrenergic receptor
MIN_MOLECULES = 8
MIN_TOP_SCAFFOLD_SHARE = 0.5
TREE_TANIMOTO = 0.35
KJ_PER_LOG = 1.364            # kcal/mol per log10 unit at 298 K


def fetch(path: str, **params) -> dict:
    url = f"{BASE}/{path}?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(
        url, headers={"Accept": "application/json", "User-Agent": "cursor-agent/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                return json.load(response)
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("unreachable")


def fetch_all_activities() -> list[dict]:
    rows: list[dict] = []
    params = dict(target_chembl_id=TARGET, standard_type="Ki", limit=1000, offset=0)
    total = None
    while True:
        page = fetch("activity", **params)
        if total is None:
            total = page["page_meta"]["total_count"]
            print(f"  Ki records for {TARGET}: {total}")
        for a in page["activities"]:
            rows.append({
                "activity_id": a.get("activity_id"),
                "molecule_chembl_id": a.get("molecule_chembl_id"),
                "standard_value": a.get("standard_value"),
                "standard_units": a.get("standard_units"),
                "standard_relation": a.get("standard_relation"),
                "pchembl_value": a.get("pchembl_value"),
                "assay_chembl_id": a.get("assay_chembl_id"),
                "document_chembl_id": a.get("document_chembl_id"),
                "assay_description": a.get("assay_description"),
            })
        params["offset"] += params["limit"]
        if params["offset"] >= total:
            break
        time.sleep(0.15)
    return rows


def fetch_smiles(ids: list[str]) -> dict[str, str]:
    cache_path = OUT / "adrb2_smiles_cache.json"
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    todo = [i for i in ids if i not in cache]
    for start in range(0, len(todo), 50):
        chunk = todo[start:start + 50]
        page = fetch("molecule", **{
            "molecule_chembl_id__in": ",".join(chunk),
            "only": "molecule_chembl_id,molecule_structures",
            "limit": 1000,
        })
        for m in page["molecules"]:
            structures = m.get("molecule_structures") or {}
            cache[m["molecule_chembl_id"]] = structures.get("canonical_smiles")
        time.sleep(0.2)
    cache_path.write_text(json.dumps(cache), encoding="utf-8")
    return cache


def stack_smiles(smiles: dict[str, str], ids: list[str]) -> dict[str, Chem.Mol]:
    mols = {}
    for mid in ids:
        mol = Chem.MolFromSmiles(smiles.get(mid) or "")
        if mol is not None:
            mols[mid] = mol
    return mols


def describe_series(mols: dict[str, Chem.Mol], pki: dict[str, float]) -> dict:
    values = np.array([pki[m] for m in mols], dtype=float)
    scaffolds = collections.Counter(
        MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) for m in mols.values())
    if not scaffolds or not scaffolds.most_common(1)[0][0]:
        return {}
    top_scaffold, top_count = scaffolds.most_common(1)[0]
    fingerprints = {m: AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
                    for m, mol in mols.items()}
    similarity = {}
    for left, right in itertools.combinations(sorted(mols), 2):
        similarity[(left, right)] = DataStructs.TanimotoSimilarity(
            fingerprints[left], fingerprints[right])

    inside = {sorted(mols)[0]}
    tree = []
    while len(inside) < len(mols):
        best = None
        for u in list(inside):
            for v in mols:
                if v in inside:
                    continue
                key = (u, v) if (u, v) in similarity else (v, u)
                value = similarity[key]
                if best is None or value > best[0]:
                    best = (value, u, v)
        if best is None or best[0] < TREE_TANIMOTO:
            break
        value, u, v = best
        inside.add(v)
        mcs = rdFMCS.FindMCS([mols[u], mols[v]], timeout=10, threshold=0.5,
                             atomCompare=rdFMCS.AtomCompare.CompareElements,
                             bondCompare=rdFMCS.BondCompare.CompareOrder)
        heavy_u = rdMolDescriptors.CalcNumHeavyAtoms(mols[u])
        heavy_v = rdMolDescriptors.CalcNumHeavyAtoms(mols[v])
        tree.append({
            "a": u, "b": v,
            "tanimoto": round(float(value), 3),
            "mcs_atoms": int(mcs.numAtoms),
            "perturbation_heavy_atoms": int(max(heavy_u, heavy_v) - mcs.numAtoms),
            "d_pki": round(abs(pki[u] - pki[v]), 3),
            "d_dg_kcal": round(abs(pki[u] - pki[v]) * KJ_PER_LOG, 3),
        })
    return {
        "top_scaffold": top_scaffold,
        "top_scaffold_share": round(top_count / len(mols), 3),
        "unique_scaffolds": len(scaffolds),
        "span_log": round(float(values.max() - values.min()), 3),
        "span_kcal": round(float(values.max() - values.min()) * KJ_PER_LOG, 3),
        "tree_connected": len(inside) == len(mols),
        "n_edges": len(tree),
        "max_perturbation_heavy_atoms": max((e["perturbation_heavy_atoms"] for e in tree), default=None),
        "max_edge_ddg_kcal": max((e["d_dg_kcal"] for e in tree), default=None),
        "tree": tree,
    }


def main() -> None:
    print("1. activities")
    rows = fetch_all_activities()
    usable = [r for r in rows
              if r["standard_relation"] == "="
              and r["standard_units"] == "nM"
              and r["pchembl_value"] is not None]
    print(f"  usable Ki records (relation '=', nM, pChEMBL present): {len(usable)}")

    grouped = collections.defaultdict(dict)
    for r in usable:
        grouped[(r["document_chembl_id"], r["assay_chembl_id"])][r["molecule_chembl_id"]] = \
            float(r["pchembl_value"])
    series = {key: mols for key, mols in grouped.items() if len(mols) >= MIN_MOLECULES}
    print(f"  single-assay series with >= {MIN_MOLECULES} molecules: {len(series)}")

    print("2. structures")
    ids = sorted({m for members in series.values() for m in members})
    smiles = fetch_smiles(ids)

    print("3. series geometry")
    summary_rows, edge_rows = [], []
    detail = {}
    for (document, assay), members in sorted(series.items()):
        mols = stack_smiles(smiles, list(members))
        if len(mols) < MIN_MOLECULES:
            continue
        info = describe_series(mols, {m: members[m] for m in mols})
        if not info:
            continue
        description = next((r["assay_description"] or "" for r in usable
                            if r["assay_chembl_id"] == assay), "")
        fep_ready = (
            info["top_scaffold_share"] >= MIN_TOP_SCAFFOLD_SHARE
            and info["tree_connected"]
            and (info["max_perturbation_heavy_atoms"] or 99) <= 10
            and info["span_kcal"] >= 1.5
        )
        summary_rows.append({
            "assay_chembl_id": assay,
            "document_chembl_id": document,
            "n_molecules": len(mols),
            "pki_min": round(min(members[m] for m in mols), 3),
            "pki_max": round(max(members[m] for m in mols), 3),
            "span_kcal": info["span_kcal"],
            "unique_scaffolds": info["unique_scaffolds"],
            "top_scaffold_share": info["top_scaffold_share"],
            "tree_connected": info["tree_connected"],
            "max_perturbation_heavy_atoms": info["max_perturbation_heavy_atoms"],
            "max_edge_ddg_kcal": info["max_edge_ddg_kcal"],
            "fep_ready": bool(fep_ready),
            "assay_description": description[:140],
        })
        for edge in info["tree"]:
            edge_rows.append({"assay_chembl_id": assay, **edge})
        detail[assay] = {"summary": summary_rows[-1], "tree": info["tree"],
                         "members": {m: {"pki": members[m], "smiles": Chem.MolToSmiles(mols[m])}
                                     for m in mols}}

    summary = pd.DataFrame(summary_rows).sort_values(
        ["fep_ready", "n_molecules"], ascending=[False, False])
    summary.to_csv(OUT / "adrb2_anchor_series.csv", index=False)
    pd.DataFrame(edge_rows).to_csv(OUT / "adrb2_anchor_edges.csv", index=False)
    (OUT / "adrb2_anchor_summary.json").write_text(json.dumps({
        "target": TARGET,
        "min_molecules": MIN_MOLECULES,
        "min_top_scaffold_share": MIN_TOP_SCAFFOLD_SHARE,
        "tree_tanimoto": TREE_TANIMOTO,
        "n_ki_records": len(rows),
        "n_usable": len(usable),
        "n_series": len(series),
        "n_fep_ready": int(summary["fep_ready"].sum()),
        "series": detail,
    }, indent=2), encoding="utf-8")

    print()
    print("FEP-ready series (share >= 0.5, connected, <=10 heavy atoms, span >= 1.5 kcal/mol):")
    ready = summary[summary["fep_ready"]]
    for _, row in ready.iterrows():
        print(f"  {row['assay_chembl_id']:>14s} n={int(row['n_molecules']):>3d} "
              f"span={row['span_kcal']:>5.2f}  max perturb={int(row['max_perturbation_heavy_atoms']):>2d} HAC  "
              f"max edge dG={row['max_edge_ddg_kcal']:>5.2f}")
    print()
    print(f"wrote {OUT / 'adrb2_anchor_series.csv'}")
    print(f"wrote {OUT / 'adrb2_anchor_edges.csv'}")
    print(f"wrote {OUT / 'adrb2_anchor_summary.json'}")


if __name__ == "__main__":
    main()
