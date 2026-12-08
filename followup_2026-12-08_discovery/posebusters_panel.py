"""PoseBusters on the purchase panel: are these poses physically possible at all?

Why this is a different question from the mechanism check
---------------------------------------------------------
`mechanism_cards.py` asks whether a pose is in the right binding mode: does it
reach Asp113, Ser203, Ser207. That only means something if the pose is a
physically realisable arrangement first. A pose with an atom pushed through another
atom, or a bond compressed to half its length, can satisfy three distance criteria
and still be meaningless.

PoseBusters answers the first question with a standard suite rather than this
repository's own geometry rules. The two are complementary and the panel has never
been run through the standard suite.

Construction note
-----------------
The ligand cannot be handed to PoseBusters straight from PDBQT: formal charges are
absent, so the protonated amine reads as a neutral four-bond nitrogen and nothing
sanitizes. `pose_geometry.pose_mol` transplants bond orders and charges from the
panel SMILES onto the pose coordinates, and refuses to proceed when the graph does
not match rather than guessing. On this panel all 250 poses parse and round-trip to
the source SMILES.

Usage:
    python posebusters_panel.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[0]
RECEPTORS = REPO / "data" / "processed" / "receptors"
POSESRC = Path("D:/repositories/Enamine_GPCR_Library_plated/docking/poses")

CONFS = [
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
    "active_gs_complex_3SN6",
    "inactive_carazolol_5D5A",
    "inactive_carazolol_2RH1",
]


def main() -> int:
    from posebusters import PoseBusters

    from pose_geometry import pose_mol

    panel = pd.read_csv(HERE / "purchase_panel.csv").set_index("ligand_id")
    buster = PoseBusters(config="dock")
    print(f"PoseBusters config: dock; {len(panel)} panel molecules x {len(CONFS)} conformations", flush=True)

    rows = []
    for conf in CONFS:
        rec = RECEPTORS / f"{conf}.pdb"
        if not rec.exists():
            print(f"receptor missing for {conf}; skipping that conformation", flush=True)
            continue
        src = POSESRC / conf
        if not src.exists():
            print(f"poses missing for {conf}; skipping", flush=True)
            continue

        n_conf = 0
        for lid, r in panel.iterrows():
            pose = src / f"{lid}.pdbqt"
            if not pose.exists():
                continue
            mol = pose_mol(pose, r["smiles"])
            if mol is None:
                rows.append({"ligand_id": lid, "conformation": conf,
                             "parsed": False, "all_pass": None, "failed": "graph_mismatch"})
                continue
            try:
                df = buster.bust(mol_pred=mol, mol_cond=rec, full_report=False)
            except Exception as exc:  # noqa: BLE001 - a failed test is data
                rows.append({"ligand_id": lid, "conformation": conf,
                             "parsed": False, "all_pass": None,
                             "failed": f"{type(exc).__name__}"})
                continue

            bools = df.select_dtypes(include="bool")
            if bools.empty:
                rows.append({"ligand_id": lid, "conformation": conf,
                             "parsed": True, "all_pass": None, "failed": "no_boolean_columns"})
                continue
            all_pass = bool(bools.all(axis=1).iloc[0])
            failed = [c for c in bools.columns if not bool(bools.iloc[0][c])]
            rows.append({"ligand_id": lid, "conformation": conf, "parsed": True,
                         "all_pass": all_pass, "failed": ";".join(failed)})
            n_conf += 1
        print(f"  {conf}: {n_conf} poses evaluated", flush=True)

    out = pd.DataFrame(rows)
    out.to_csv(HERE / "panel_posebusters.csv", index=False)

    evaluated = out[out["all_pass"].notna()]
    print("\n=== per pose ===")
    print(out.groupby("conformation")["all_pass"].agg(["sum", "count"]).to_string())
    print(f"\nposes evaluated: {len(evaluated)} of {len(out)}")
    print(f"pass every PoseBusters test: {int(evaluated['all_pass'].sum())}")

    per_lig = evaluated.groupby("ligand_id")["all_pass"].agg(
        poses_tested="count", poses_passing="sum").reset_index()
    per_lig["any_pass"] = per_lig["poses_passing"].gt(0)
    per_lig["all_pass"] = per_lig["poses_passing"].eq(per_lig["poses_tested"])
    print(f"\nligands with at least one physically valid pose: {int(per_lig['any_pass'].sum())} / {len(per_lig)}")
    print(f"ligands valid in all five:                       {int(per_lig['all_pass'].sum())}")

    star = out[out["ligand_id"] == "Z46204314"]
    if not star.empty:
        print("\n=== Z46204314, the molecule the claim is about ===")
        print(star.to_string(index=False))

    print("\n=== most common failing tests ===")
    exploded = out["failed"].fillna("").str.split(";").explode()
    exploded = exploded[exploded.ne("")]
    print(exploded.value_counts().head(12).to_string())

    per_lig.to_csv(HERE / "panel_posebusters_by_ligand.csv", index=False)

    # Merge the verdict back onto the panel so the HTML can carry it.
    merged = panel.reset_index().merge(per_lig, on="ligand_id", how="left")
    merged.to_csv(HERE / "purchase_panel_with_busters.csv", index=False)
    print(f"\nligands in panel with no evaluable pose: {int(merged['poses_tested'].isna().sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
