"""Filter a vendor catalogue down to molecules worth docking.

The ChEMBL library cannot yield a purchase list: 0 of the 23 chemically eligible
leaderboard molecules are listed by any supplier. This script works on the other
kind of library, a vendor catalogue where every row already carries a catalogue
number.

Same filters as the leaderboard audit, so the two are comparable:

    property window -> PAINS/Brenk clean -> basic amine -> novel vs the 206 actives

The last filter matters most here. A vendor catalogue of bioactive compounds
contains known drugs, including known beta-2 ligands, so novelty against the
training actives is what separates a discovery candidate from a purchase of
something already published.

Salts are stripped by keeping the largest fragment, which is the same convention
the repository already uses for its own ligands.

Usage:
    python screen_vendor_catalogue.py --input vendor/molporte.src.txt --out vendor/candidates.csv
"""

import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
ACTIVES = ROOT / "data" / "training" / "beta2ar_actives_in_library.csv"
BASIC_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[#6]=[O,S,N])]")


def filters():
    params = FilterCatalog.FilterCatalogParams()
    for cat in ("PAINS_A", "PAINS_B", "PAINS_C", "BRENK"):
        params.AddCatalog(getattr(FilterCatalog.FilterCatalogParams.FilterCatalogs, cat))
    return FilterCatalog.FilterCatalog(params)


def largest_fragment(mol):
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if not frags:
        return None
    return max(frags, key=lambda m: m.GetNumHeavyAtoms())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-tanimoto", type=float, default=0.4)
    args = ap.parse_args()

    actives = pd.read_csv(ACTIVES, usecols=["smiles"])
    active_fps = []
    for smi in actives["smiles"]:
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            active_fps.append(Chem.RDKFingerprint(mol))
    print(f"reference actives with fingerprints: {len(active_fps)}")

    catalog = filters()
    rows = []
    n_read = n_parsed = 0

    with open(args.input, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or "\t" not in line:
                continue
            smi, vendor_id = line.split("\t", 1)
            n_read += 1
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            mol = largest_fragment(mol)
            if mol is None:
                continue
            n_parsed += 1

            mw = Descriptors.MolWt(mol)
            if not (250 <= mw <= 450):
                continue
            clogp = Descriptors.MolLogP(mol)
            if not (0.5 <= clogp <= 4.5):
                continue
            tpsa = rdMolDescriptors.CalcTPSA(mol)
            if not (20 <= tpsa <= 110):
                continue
            if rdMolDescriptors.CalcNumHBD(mol) > 3:
                continue
            if rdMolDescriptors.CalcNumRotatableBonds(mol) > 8:
                continue

            hits = catalog.GetMatches(mol)
            if len(hits) > 0:
                continue

            if not mol.HasSubstructMatch(BASIC_AMINE):
                continue

            # Charge matters because the amine has to be protonated to reach
            # Asp113, and a permanently charged molecule does not cross a
            # membrane. Keep neutral and single-positive only.
            charge = Chem.GetFormalCharge(mol)
            if charge not in (0, 1):
                continue

            fp = Chem.RDKFingerprint(mol)
            sims = DataStructs.BulkTanimotoSimilarity(fp, active_fps)
            best = max(sims) if sims else 0.0
            if best >= args.max_tanimoto:
                continue

            try:
                scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
            except Exception:
                scaffold = ""
            rows.append({
                "vendor_id": vendor_id,
                "smiles": Chem.MolToSmiles(mol),
                "mw": round(mw, 2),
                "clogp": round(clogp, 3),
                "tpsa": round(tpsa, 2),
                "hbd": rdMolDescriptors.CalcNumHBD(mol),
                "hba": rdMolDescriptors.CalcNumHBA(mol),
                "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
                "rings": rdMolDescriptors.CalcNumRings(mol),
                "charge": charge,
                "max_tanimoto_active": round(best, 3),
                "scaffold": scaffold,
            })

    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)
    print(f"read {n_read}, parsed {n_parsed}, surviving {len(out)}")
    print(f"unique scaffolds: {out['scaffold'].nunique() if len(out) else 0}")
    if len(out):
        print(out[["mw", "clogp", "tpsa", "rotb", "max_tanimoto_active"]].describe().round(2).to_string())


if __name__ == "__main__":
    main()
