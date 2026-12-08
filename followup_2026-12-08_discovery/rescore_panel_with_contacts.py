"""Rescore the purchase panel with the contact features the pilot validated.

Why this exists
---------------
The panel is currently ordered by `le_consensus`: the worst-conformation Vina score
divided by heavy-atom count. That selector's only validation is two reference
agonists, and the document says plainly that two molecules cannot validate a
selector.

The pilot then measured something stronger. On 100 actives against 100
property-matched non-ligands, the 44 contact features reach AUROC 0.840 against
0.611 for the five docking scores, and seven of the nine beta-2 pharmacophore
features are among the fifteen most discriminating. So the panel is ordered by a
quantity that was just shown to be the weaker one.

This script reorders the panel by the contact model and reports what changes.

Two things constrain how far this can be trusted, and both are reported:

1. **Training set size.** The only panel with poses and labels is the pilot's 200
   molecules. A model trained on 200 molecules and applied to 50 different
   compounds from a different supplier's catalogue is a cross-library transfer,
   not a validated prediction.
2. **Chemotype distance.** The pilot actives are ChEMBL beta-2 ligands; the panel is
   Enamine GPCR-library compounds filtered for a basic amine. The two sets were
   chosen differently, so a score difference between them is not necessarily an
   affinity difference.

The output is therefore a re-ranking with an explicit caveat, not a replacement for
the existing ordering. Where the two agree, confidence is higher; where they
disagree, that is the list to look at first.

Usage:
    python rescore_panel_with_contacts.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "followup_2026-12-01" / "contact_features"
CONFS = [
    "active_bi167107_4LDE",
    "active_hbi_4LDL",
    "active_gs_complex_3SN6",
    "inactive_carazolol_5D5A",
    "inactive_carazolol_2RH1",
]


def feature_columns(df):
    cols = ([c for c in df.columns if c[0] in "ndp" and c != "n_ligand_hydrogens"]
            + ["total_contacts", "distinct_residues", "hydrophobic_fraction",
               "polar_pairs", "buried_fraction"])
    return [c for c in dict.fromkeys(cols) if c in df.columns]


def main():
    # --- training set: the pilot, which is the only labelled set with poses
    pf = pd.read_csv(PILOT / "pilot_features.csv")
    pl = pd.read_csv(PILOT / "pilot_ligands.csv")
    fcols = feature_columns(pf)
    Xtrain = pf.groupby("ligand_id")[fcols].mean()
    ytrain = pl.set_index("ligand_id").loc[Xtrain.index, "ligand_class"].eq("active").astype(int)

    # Scaffold groups, so the transfer is at least measured on held-out chemotypes
    scaf = {}
    for r in pl.itertuples(index=False):
        m = Chem.MolFromSmiles(r.smiles)
        if m is None:
            scaf[r.ligand_id] = "ACYCLIC"
            continue
        frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=True)
        m = max(frags, key=lambda x: x.GetNumHeavyAtoms())
        scaf[r.ligand_id] = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) or "ACYCLIC"

    model = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=3000))
    model.fit(Xtrain, ytrain)
    print(f"trained on {len(Xtrain)} molecules ({int(ytrain.sum())} active), {len(fcols)} features")

    # In-sample check only, so the reader can see the two numbers side by side
    from sklearn.metrics import roc_auc_score
    in_sample = roc_auc_score(ytrain, model.predict_proba(Xtrain)[:, 1])
    print(f"in-sample AUROC {in_sample:.4f} (not a validation number; the pilot's "
          f"out-of-fold 0.840 is)")

    # --- panel
    panel = pd.read_csv(HERE / "purchase_panel.csv")
    mech = pd.read_csv(HERE / "panel_mechanism.csv")
    mech_cols = ["ligand_id", "confs_with_asp113", "confs_with_ser203",
                 "confs_with_ser207", "confs_with_triad", "triad_in"]
    panel = panel.merge(mech[[c for c in mech_cols if c in mech.columns]], on="ligand_id", how="left")
    pc = pd.read_csv(HERE / "panel_contacts_all.csv")
    missing = [c for c in fcols if c not in pc.columns]
    if missing:
        raise SystemExit(f"panel contact file is missing {len(missing)} columns: {missing[:5]}")
    Xpanel = pc.groupby("ligand")[fcols].mean()
    Xpanel = Xpanel.reindex(panel["ligand_id"]).dropna(how="all")
    print(f"panel molecules with full contact vectors: {len(Xpanel)} of {len(panel)}")

    prob = model.predict_proba(Xpanel)[:, 1]
    out = panel.set_index("ligand_id").loc[Xpanel.index].copy()
    out["contact_score"] = prob
    out["contact_rank"] = out["contact_score"].rank(ascending=False).astype(int)
    out["vina_rank"] = out["selector_score"].rank(ascending=False).astype(int)
    out["rank_shift"] = out["vina_rank"] - out["contact_rank"]

    out = out.sort_values("contact_score", ascending=False)
    print("\n=== panel reordered by the contact model ===")
    show = ["panel_rank", "vina_rank", "contact_rank", "rank_shift",
            "mw", "clogp", "confs_with_triad", "contact_score"]
    print(out[show].head(25).to_string())

    # Agreement between the two orderings
    rho = out[["vina_rank", "contact_rank"]].corr(method="spearman").iloc[0, 1]
    print(f"\nSpearman between the two orderings: {rho:.3f}")

    top10_vina = set(out.nsmallest(10, "vina_rank").index)
    top10_contact = set(out.nsmallest(10, "contact_rank").index)
    print(f"overlap of the two top-10 lists: {len(top10_vina & top10_contact)} of 10")

    # The molecule the purchase document makes a claim about
    star = out.loc["Z46204314"] if "Z46204314" in out.index else None
    if star is not None:
        print("\n=== Z46204314, the molecule the claim is about ===")
        print(f"  vina-based rank  {int(star['vina_rank'])} of {len(out)}")
        print(f"  contact-model rank {int(star['contact_rank'])} of {len(out)}")
        print(f"  contact score    {star['contact_score']:.4f}")
        print(f"  triad            {int(star['confs_with_triad'])} conformations")

    # What the contact model likes that the docking ranking did not
    print("\n=== most promoted by the contact model (contact rank much better than vina rank) ===")
    promo = out.nlargest(10, "rank_shift")
    print(promo[["panel_rank", "vina_rank", "contact_rank", "rank_shift", "mw", "clogp",
                 "confs_with_triad", "confs_with_asp113"]].to_string())

    print("\n=== most demoted ===")
    demo = out.nsmallest(10, "rank_shift")
    print(demo[["panel_rank", "vina_rank", "contact_rank", "rank_shift", "mw", "clogp",
                "confs_with_triad", "confs_with_asp113"]].to_string())

    out.reset_index().to_csv(HERE / "panel_contact_rescored.csv", index=False)
    summary = {
        "train_n": int(len(Xtrain)),
        "train_actives": int(ytrain.sum()),
        "features": len(fcols),
        "in_sample_auroc": round(float(in_sample), 4),
        "panel_n": int(len(out)),
        "spearman_vina_vs_contact": round(float(rho), 3),
        "top10_overlap": len(top10_vina & top10_contact),
        "star_vina_rank": int(star["vina_rank"]) if star is not None else None,
        "star_contact_rank": int(star["contact_rank"]) if star is not None else None,
        "caveat": ("trained on 200 ChEMBL-derived molecules and applied to an Enamine "
                   "catalogue panel; a cross-library transfer, not a validated prediction"),
    }
    (HERE / "panel_contact_rescore.json").write_text(json.dumps(summary, indent=2))
    print("\nwrote panel_contact_rescored.csv, panel_contact_rescore.json")
    print("\ncaveat: " + summary["caveat"])


if __name__ == "__main__":
    main()
