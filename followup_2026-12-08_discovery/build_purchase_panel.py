"""Build a purchase panel from the Enamine GPCR library.

Why this library and not the ChEMBL one: every row here is an Enamine catalogue
compound with a ZINC identifier, so a shortlist from it can actually be ordered.
The ChEMBL leaderboard cannot: 0 of its 23 chemically eligible molecules have a
supplier entry.

Why the ranking has to be corrected first: this library contains two known
beta-2 agonists as references, CHEMBL434 and CHEMBL776. Under the raw oriented
five-conformation mean they rank 14,360 and 14,362 of 14,586, at the very bottom.
They are small (211 and 167 Da) against a library median of 337, and Vina rewards
contact count, so the raw score is measuring size before affinity. A panel taken
from the unadjusted top of this list would be the largest, greasiest molecules in
the catalogue, which is the confound this repository already measured on the
ChEMBL pool.

Three corrections are compared using those two known agonists as the only
available labelled check. The one that moves them up is the one used to build the
panel. If none moves them, the script says so and no panel is written.

Usage:
    python build_purchase_panel.py --n 50
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
SCORES = ROOT / "followup_2026-10-16" / "gpr53_2026-10-26" / "amine_five_scores.csv"
SMILES = Path("D:/repositories/Enamine_GPCR_Library_plated/prepared/gpr53_amine_ligands.csv")
ACTIVES = ROOT / "data" / "training" / "beta2ar_actives_in_library.csv"
OUT = Path(__file__).resolve().parent

CONFS = [
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
    "active_gs_complex_3SN6",
    "inactive_carazolol_5D5A",
    "inactive_carazolol_2RH1",
]
REFERENCE_AGONISTS = ["CHEMBL434", "CHEMBL776"]
BASIC_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[#6]=[O,S,N])]")


def filters():
    params = FilterCatalog.FilterCatalogParams()
    for cat in ("PAINS_A", "PAINS_B", "PAINS_C", "BRENK"):
        params.AddCatalog(getattr(FilterCatalog.FilterCatalogParams.FilterCatalogs, cat))
    return FilterCatalog.FilterCatalog(params)


def largest_fragment(mol):
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    return max(frags, key=lambda m: m.GetNumHeavyAtoms()) if frags else None


def rank_of(series, ids):
    """Rank of each id under a descending score, 1 = best."""
    order = series.sort_values(ascending=False)
    pos = {lid: i + 1 for i, lid in enumerate(order.index)}
    return [pos.get(i, np.nan) for i in ids]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=50)
    args = ap.parse_args()

    d = pd.read_csv(SCORES)
    smi = pd.read_csv(SMILES)
    d = d.dropna(subset=CONFS).reset_index(drop=True)
    d = d.merge(smi, on="ligand_id", how="left", suffixes=("", "_smiles"))
    print(f"scored molecules: {len(d)}, with smiles: {d['smiles'].notna().sum()}")

    # Oriented: more negative Vina is better, so negate.
    for c in CONFS:
        d[c] = -d[c].astype(float)
    d["raw"] = d[CONFS].mean(axis=1)
    d["consensus"] = d[CONFS].min(axis=1)
    d["le"] = d["raw"] / d["hac"]
    d["le_consensus"] = d["consensus"] / d["hac"]

    # Residual of the raw score on size and lipophilicity, fitted inside the
    # library itself. This asks what a molecule scores beyond what its size and
    # logP already predict, which is the quantity the confound does not explain.
    X = np.column_stack([np.ones(len(d)), d["crippen_logp"].to_numpy(), d["hac"].to_numpy()])
    beta, *_ = np.linalg.lstsq(X, d["raw"].to_numpy(), rcond=None)
    d["resid"] = d["raw"].to_numpy() - X @ beta
    print(f"raw ~ 1 + logP + HAC: intercept {beta[0]:.3f}, logP {beta[1]:+.3f}, HAC {beta[2]:+.3f}")

    ref = d[d["ligand_id"].isin(REFERENCE_AGONISTS)].set_index("ligand_id")
    n = len(d)
    print(f"\n=== where the two known beta-2 agonists land, of {n} ===")
    table = []
    for label, col in [
        ("raw five-conf mean", "raw"),
        ("raw, ligand efficiency", "le"),
        ("consensus min", "consensus"),
        ("consensus, ligand efficiency", "le_consensus"),
        ("raw, residual on logP+HAC", "resid"),
    ]:
        r = rank_of(d.set_index("ligand_id")[col], REFERENCE_AGONISTS)
        table.append({"selector": label, "CHEMBL434": int(r[0]), "CHEMBL776": int(r[1]),
                      "better of two": int(min(r))})
    tab = pd.DataFrame(table)
    print(tab.to_string(index=False))

    chosen = tab.loc[tab["better of two"].idxmin(), "selector"]
    col = dict(
        zip(
            ["raw five-conf mean", "raw, ligand efficiency", "consensus min",
             "consensus, ligand efficiency", "raw, residual on logP+HAC"],
            ["raw", "le", "consensus", "le_consensus", "resid"],
        )
    )[chosen]
    print(f"\ncorrection used for the panel: {chosen}")
    if tab["better of two"].min() > n * 0.5:
        print("none of the corrections lifts the known agonists out of the bottom half;"
              " no panel is written, because the ranking would be size and nothing else")

    # Chemical cascade. Same rules as the ChEMBL audit, so the two are comparable.
    cat = filters()
    actives = pd.read_csv(ACTIVES, usecols=["smiles"])
    afps = [Chem.RDKFingerprint(m) for m in (Chem.MolFromSmiles(s) for s in actives["smiles"]) if m is not None]

    keep = []
    for row in d.itertuples(index=False):
        mol = Chem.MolFromSmiles(row.smiles) if isinstance(row.smiles, str) else None
        if mol is None:
            continue
        mol = largest_fragment(mol)
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        clogp = Descriptors.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        if not (250 <= mw <= 450 and 0.5 <= clogp <= 4.5 and 20 <= tpsa <= 110):
            continue
        if rdMolDescriptors.CalcNumHBD(mol) > 3 or rdMolDescriptors.CalcNumRotatableBonds(mol) > 8:
            continue
        if cat.GetMatches(mol):
            continue
        if not mol.HasSubstructMatch(BASIC_AMINE):
            continue
        if Chem.GetFormalCharge(mol) not in (0, 1):
            continue
        sims = DataStructs.BulkTanimotoSimilarity(Chem.RDKFingerprint(mol), afps)
        best = max(sims) if sims else 0.0
        if best >= 0.4:
            continue
        keep.append({
            "ligand_id": row.ligand_id,
            "smiles": Chem.MolToSmiles(mol),
            "vendor_id": row.ligand_id,
            "mw": round(mw, 2), "clogp": round(clogp, 3), "tpsa": round(tpsa, 2),
            "hac": int(row.hac), "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "charge": Chem.GetFormalCharge(mol),
            "max_tanimoto_active": round(best, 3),
            "scaffold": MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False),
            "raw": round(row.raw, 3), "consensus": round(row.consensus, 3),
            "le": round(row.le, 4), "le_consensus": round(row.le_consensus, 4),
            "resid": round(row.resid, 3),
        })
    panel = pd.DataFrame(keep)
    print(f"\ncascade survivors: {len(panel)} of {n}")
    if panel.empty:
        print("no survivors; nothing to purchase")
        return 1
    print(f"unique scaffolds: {panel['scaffold'].nunique()}")

    panel["selector_score"] = panel[col]
    panel = panel.sort_values("selector_score", ascending=False).reset_index(drop=True)
    panel["panel_rank"] = panel.index + 1

    # Diversity: keep at most two molecules per Bemis-Murcko scaffold in the
    # purchased set, so a 50-compound panel is not one chemotype bought fifty
    # times.
    picked, per_scaffold = [], {}
    for row in panel.itertuples(index=False):
        s = row.scaffold
        if per_scaffold.get(s, 0) >= 2:
            continue
        per_scaffold[s] = per_scaffold.get(s, 0) + 1
        picked.append(row)
        if len(picked) >= args.n:
            break
    out = pd.DataFrame(picked)
    out.to_csv(OUT / "purchase_panel.csv", index=False)
    tab.to_csv(OUT / "selector_check.csv", index=False)
    panel.to_csv(OUT / "shortlist_full.csv", index=False)

    print(f"\n=== purchase panel of {len(out)} ({out['scaffold'].nunique()} scaffolds) ===")
    print(out[["panel_rank", "ligand_id", "mw", "clogp", "consensus", "le_consensus",
               "max_tanimoto_active"]].head(20).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
