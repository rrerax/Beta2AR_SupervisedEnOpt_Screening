"""Mechanism summary for the purchase panel.

Score rank is the weak part of any docking shortlist. The part that can be
argued about is whether a molecule reaches the residues every known beta-2
agonist uses: the Asp113 ion pair, then Ser203 and Ser207, which between them
contact the two hydroxyls of a catechol or resorcinol head group.

For each panel molecule this reports, per conformation, whether it makes the
Asp113 pair, whether it reaches Ser203, whether it reaches Ser207, and whether
all three happen in the same pose. A molecule that reaches all three in one
conformation is a mechanistic hypothesis; one that reaches none is only a score.

The five poses per molecule already exist from the October screen, so this costs
no docking.

Usage:
    python mechanism_cards.py
"""

from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent
CONFS = [
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
    "active_gs_complex_3SN6",
    "inactive_carazolol_5D5A",
    "inactive_carazolol_2RH1",
]
SHORT = {
    "active_bi167107_4LDE": "4LDE",
    "active_hbi_4LDL": "4LDL",
    "active_gs_complex_3SN6": "3SN6",
    "inactive_carazolol_5D5A": "5D5A",
    "inactive_carazolol_2RH1": "2RH1",
}


def contacts(col, dist_col, cutoff=4.0):
    return (col > 0) & (dist_col <= cutoff)


def main():
    frames = []
    for conf in CONFS:
        path = OUT / f"panel_contacts_{conf}.csv"
        d = pd.read_csv(path)
        d["conformation"] = conf
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)

    # The +1000 numbering was resolved by the extractor; a row whose offset is
    # not 0 or 1000 means the residue was not found and must not be counted.
    bad = df["residue_offset"].isin([0, 1000]) == False
    if bad.any():
        raise SystemExit(f"{int(bad.sum())} rows have an unresolved residue offset; refusing to score them")

    df["asp113"] = contacts(df["n_ASP113"], df["d_ASP113"])
    df["ser203"] = df["p_SER203"].fillna(0).gt(0) | df["hb_SER203"].fillna(0).gt(0)
    df["ser207"] = df["p_SER207"].fillna(0).gt(0) | df["hb_SER207"].fillna(0).gt(0)
    df["asn312"] = df["p_ASN312"].fillna(0).gt(0) | df["hb_ASN312"].fillna(0).gt(0)
    df["triad"] = df["asp113"] & df["ser203"] & df["ser207"]
    df["pair"] = df["asp113"] & (df["ser203"] | df["ser207"])

    per = df.groupby("ligand").agg(
        n_confs=("conformation", "nunique"),
        confs_with_asp113=("asp113", "sum"),
        confs_with_ser203=("ser203", "sum"),
        confs_with_ser207=("ser207", "sum"),
        confs_with_asn312=("asn312", "sum"),
        confs_with_triad=("triad", "sum"),
        confs_with_pair=("pair", "sum"),
        mean_contacts=("total_contacts", "mean"),
        mean_buried=("buried_fraction", "mean"),
    ).reset_index()

    triad_confs = (
        df[df["triad"]].groupby("ligand")["conformation"].apply(lambda s: ";".join(SHORT[c] for c in s)).rename("triad_in")
    )
    per = per.merge(triad_confs, on="ligand", how="left")

    panel = pd.read_csv(OUT / "purchase_panel.csv")
    out = panel.merge(per, left_on="ligand_id", right_on="ligand", how="left")
    out = out.sort_values(
        ["confs_with_triad", "confs_with_pair", "confs_with_asp113", "selector_score"],
        ascending=[False, False, False, False],
    ).reset_index(drop=True)

    cols = ["panel_rank", "ligand_id", "mw", "clogp", "le_consensus",
            "confs_with_asp113", "confs_with_ser203", "confs_with_ser207",
            "confs_with_triad", "triad_in", "mean_contacts", "mean_buried"]
    print(f"=== panel of {len(out)}: mechanism summary ===")
    print(out[cols].to_string(index=False))

    print("\n=== counts ===")
    print(f"  make the Asp113 pair in all five conformations: {int(out['confs_with_asp113'].eq(5).sum())}")
    print(f"  reach Ser203 anywhere:                          {int(out['confs_with_ser203'].gt(0).sum())}")
    print(f"  reach Ser207 anywhere:                          {int(out['confs_with_ser207'].gt(0).sum())}")
    print(f"  make all three in one pose (triad):             {int(out['confs_with_triad'].gt(0).sum())}")
    print(f"  make at least Asp113 + one serine:              {int(out['confs_with_pair'].gt(0).sum())}")

    out.to_csv(OUT / "panel_mechanism.csv", index=False)
    df.to_csv(OUT / "panel_contacts_all.csv", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
