"""Can the current leaderboard yield a discovery list?

The top 200 of the Stage-3 leaderboard are ChEMBL37 chemreps: compounds that
someone already made and deposited. A discovery claim needs a compound that is
(a) purchasable, (b) not already known against this target, and (c) clean enough
to assay. This script measures how many of the top 200 survive that stack, and
prints the count after each filter so the loss is visible rather than asserted.

Usage:
    python audit_discovery_readiness.py
"""

import json
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
TOP200 = ROOT / "results" / "review_top200" / "top200_chemical_review.csv"
LIBRARY = ROOT / "data" / "raw" / "chembl37_ligand_library_30000.csv"
OUT = Path(__file__).resolve().parent

# A basic amine is the pharmacophore anchor of every known beta2 agonist and
# antagonist: it ion-pairs with Asp113. A molecule without one cannot make the
# interaction the whole screen is built around, so it is not a discovery
# candidate for this pocket regardless of its docking score.
BASIC_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[#6]=[O,S,N])]")


def load_filters():
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_A)
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_B)
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_C)
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(params)


def annotate(mol):
    props = {
        "mw": Descriptors.MolWt(mol),
        "clogp": Descriptors.MolLogP(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "charge": Chem.GetFormalCharge(mol),
    }
    props["basic_amine"] = bool(mol.HasSubstructMatch(BASIC_AMINE))
    return props


def audit(df, label, catalog):
    rows = []
    for _, r in df.iterrows():
        mol = Chem.MolFromSmiles(r["smiles"])
        if mol is None:
            rows.append({"ligand_id": r["ligand_id"], "parse": False})
            continue
        rec = {"ligand_id": r["ligand_id"], "parse": True}
        rec.update(annotate(mol))
        hits = catalog.GetMatches(mol)
        rec["alerts"] = ";".join(sorted({h.GetDescription() for h in hits}))
        rec["n_alerts"] = len(hits)
        rows.append(rec)
    ann = pd.DataFrame(rows)

    ok = ann["parse"]
    steps = [("parsed", ok)]

    # Drug-like window. Tighter than Lipinski because a discovery list is meant
    # to be assayed, and the assay saturates or the compound precipitates outside
    # this band.
    win = (
        ann["mw"].between(250, 450)
        & ann["clogp"].between(0.5, 4.5)
        & ann["tpsa"].between(20, 110)
        & ann["hbd"].le(3)
        & ann["rotb"].le(8)
    )
    steps.append(("property window", ok & win))
    steps.append(("PAINS/Brenk clean", ok & win & ann["n_alerts"].eq(0)))
    steps.append(("basic amine", ok & win & ann["n_alerts"].eq(0) & ann["basic_amine"]))

    if "max_tanimoto_active" in df.columns:
        novel = df["max_tanimoto_active"].lt(0.4).to_numpy()
        steps.append(
            ("novel vs 206 actives", ok & win & ann["n_alerts"].eq(0) & ann["basic_amine"] & pd.Series(novel, index=ann.index))
        )

    final = steps[-1][1]
    ann["passes"] = final
    print(f"\n=== {label} (n={len(df)}) ===")
    prev = len(df)
    for name, mask in steps:
        n = int(mask.sum())
        print(f"  after {name:<26s} {n:>6d}   ({(n/prev*100):5.1f}% of previous, {n/len(df)*100:5.1f}% of set)")
        prev = n
    return ann


def main():
    catalog = load_filters()

    top = pd.read_csv(TOP200)
    ann_top = audit(top, "top 200 leaderboard", catalog)

    lib = pd.read_csv(LIBRARY)
    ann_lib = audit(lib, "full 30,000 library", catalog)

    print("\n=== what the surviving molecules actually look like (top 200) ===")
    keep = ann_top[ann_top["passes"]].merge(top[["ligand_id", "rank", "scaffold"]], on="ligand_id", how="left")
    if keep.empty:
        print("  none survive. The leaderboard cannot be turned into a purchase list.")
    else:
        print(keep[["rank", "ligand_id", "mw", "clogp", "tpsa", "n_alerts", "basic_amine"]].to_string(index=False))

    print("\n=== alert frequency in the top 200 ===")
    exploded = ann_top["alerts"].str.split(";").explode().dropna()
    exploded = exploded[exploded.ne("")]
    print(exploded.value_counts().head(15).to_string())

    ann_top.to_csv(OUT / "audit_top200.csv", index=False)
    ann_lib.to_csv(OUT / "audit_library.csv", index=False)

    summary = {
        "top200_n": int(len(top)),
        "top200_survive": int(ann_top["passes"].sum()),
        "library_n": int(len(lib)),
        "library_survive": int(ann_lib["passes"].sum()),
        "note": "ChEMBL37 chemreps are literature compounds; purchasability is not recorded anywhere in this library.",
    }
    (OUT / "audit_summary.json").write_text(json.dumps(summary, indent=2))
    print("\n" + json.dumps(summary, indent=2))


if __name__ == "__main__":
    sys.exit(main())
