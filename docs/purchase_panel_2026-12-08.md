# Purchase panel, 2026-12-08

A shortlist of 50 molecules that can be ordered, are not known β2-AR ligands,
and carry a mechanistic hypothesis each. This is the first artifact in this
repository that is a candidate list rather than a ranking metric.

## Why the library changed

The ChEMBL37 library cannot produce a purchase list. Of the 23 molecules in the
archived top 200 that pass the chemical filters, **0 are listed by any supplier**;
the check ran against PubChem's vendor record and was validated on aspirin and
propranolol first. All 30,000 library rows have `source = ChEMBL37_chemreps`:
they are compounds made for a paper, not catalogue stock.

The panel below comes from the **Enamine GPCR Library (plated, 53,440 compounds)**,
which the repository already holds and already docked against all five
conformations in October. Every row carries an Enamine catalogue number, and the
official catalogue record was joined back for all 50.

## The size problem, and the one correction that survives a check

The October amine screen ranked CHEMBL434 and CHEMBL776 — two known β2 agonists —
at **14,360 and 14,362 of 14,586**, the bottom of the list. They are 211 and 167
Da against a library median of 337, and Vina rewards contact count. The raw score
is measuring size before affinity, which is the same confound measured on the
ChEMBL pool in December.

Dividing the score by heavy-atom count (ligand efficiency) moves them:

| selector | CHEMBL434 | CHEMBL776 | better of the two |
|---|---:|---:|---:|
| raw five-conformation mean | 14,362 | 14,360 | 14,360 |
| raw, ligand efficiency | 39 | 38 | 38 |
| consensus (minimum across conformations) | 13,991 | 14,147 | 13,991 |
| **consensus, ligand efficiency** | **13** | **23** | **13** |
| raw, residual on logP + heavy atoms | 9,521 | 9,492 | 9,492 |

The panel is ranked by the fourth row.

**This check is weak and must be read as weak.** Two reference molecules cannot
validate a selector. Both are the smallest compounds in the library, so a
size-normalised score lifts them close to by construction: the test cannot
distinguish "ligand efficiency ranks affinity" from "ligand efficiency prefers
small molecules". It is a consistency check that rules out the opposite failure,
not evidence of skill.

## The chemical cascade

Same filters as the ChEMBL audit, so the numbers are comparable:

| filter | Enamine GPCR library |
|---|---:|
| scored against all five conformations | 14,586 |
| property window (MW 250–450, cLogP 0.5–4.5, TPSA 20–110) | — |
| PAINS/Brenk clean | — |
| one basic amine (Asp113 anchor) | — |
| net charge 0 or +1 | — |
| novel vs the 206 actives (Tanimoto < 0.4) | **1,713** |

1,713 survivors over 970 Bemis–Murcko scaffolds. The panel takes the top 50 under
the corrected score with **at most two molecules per scaffold**, giving 45
distinct scaffolds.

## Mechanism, from poses already on disk

Score rank is the weak part. The part that can be argued about is whether a
molecule reaches the residues every known β2 agonist uses: the Asp113 ion pair,
then Ser203 and Ser207.

### Every pose is physically valid

Before the contacts mean anything, the poses have to be physically realisable.
`mechanism_cards.py` asks whether a pose is in the right binding mode; a separate
question is whether it is a possible arrangement of atoms at all. A pose with a
bond compressed to half its length can satisfy three distance criteria and still
be meaningless.

PoseBusters (config `dock`) was run on all 250 poses with the receptor as the
conditioning molecule:

| result | count |
|---|---:|
| poses parsed and evaluated | **250 / 250** |
| pass every configured test | **250 / 250** |
| ligands valid in all five conformations | **50 / 50** |

Volume overlap with protein averages 0.004 and no pose produces a single
interpenetration. The concern that motivated this check — that ranking by ligand
efficiency would select small molecules that get crushed into the receptor by
Vina's soft potential — does not materialise on this panel.

Two notes on reading this. First, the check was verified to be sensitive rather
than vacuous: the same pose stretched threefold around its centroid fails five
tests (`bond_lengths`, `bond_angles`, `internal_energy`,
`minimum_distance_to_protein`, `volume_overlap_with_protein`). Second, a clean
sweep means these poses are legitimate arrangements of the molecules, **not** that
they are correct binding modes. PoseBusters cannot distinguish a right pose from a
wrong one; that is what the contact analysis below is for, and it is a weaker
instrument.

### The contacts

| finding | count |
|---|---:|
| make the Asp113 contact in all five conformations | 32 / 50 |
| reach Ser203 in any conformation | 15 / 50 |
| reach Ser207 in any conformation | 6 / 50 |
| **make all three in one pose** | **2 / 50** |
| make Asp113 plus at least one serine | 13 / 50 |

### The two that reproduce the canonical agonist mode

| catalogue ID | MW | cLogP | full triad in | note |
|---|---:|---:|---|---|
| **Z46204314** | 316.4 | 1.17 | **4LDE, 4LDL, 3SN6** | the triad appears in three of five receptor states, including two active-state structures; physically valid in all five |
| Z46173896 | 277.4 | 1.46 | 3SN6 | single state |

**Z46204314 is the claim this project can stand behind.** The isoprenaline mode in
deposited structures is Asp113 plus the two serines; this compound reproduces all
three, independently, in three conformations rather than one. That is not a
better AUROC, it is a specific testable structural statement about a molecule
that can be ordered.

Two caveats, both real: the triad is judged by 4 Å contact plus a polar-pair
proxy, not by measured hydrogen-bond geometry across all five states, and a pose
that satisfies three distance criteria can still be wrong about orientation.
## A transfer that was tried and rejected

The pilot's contact model was applied to this panel, on the reasoning that the
panel is ordered by a quantity the pilot showed to be the weaker one. **It failed,
and the panel keeps its docking-based ordering.**

The two orderings are almost unrelated: Spearman 0.104, top-10 overlap 2 of 10.
`Z46204314` — the molecule the claim rests on — falls from rank 13 to 45 of 50.
The cause is a distribution shift rather than a chemical disagreement:

| feature | model weight | pilot mean | panel mean | difference |
|---|---:|---:|---:|---:|
| `hydrophobic_fraction` | **+1.63** (largest) | 0.431 | 0.508 | +0.077 ≈ 1 SD |

The most heavily weighted feature is the one that shifts most between the two
libraries. The pilot's actives are ChEMBL β2 ligands; this panel is an Enamine GPCR
catalogue filtered for a basic amine and is systematically more hydrophobic. The
model learned "less hydrophobic contact means active", so it penalises the whole
panel and then ranks within it mostly by that penalty. For `Z46204314` the single
largest term is `hydrophobic_fraction` at −4.46 log-odds, larger than the entire
score gap.

**This does not weaken the triad analysis**, which is a geometric test against named
residues and uses no model. It does mean the contact result is a within-library
discrimination result: applying it elsewhere needs a model trained on the target
library's own scores, not a transfer. Full account in
`docs/pilot_result_2026-12-09.md`.

## What to buy and what to measure

| item | quantity | estimate |
|---|---|---|
| 50 compounds, 5–10 mg from the Enamine catalogue | 50 | $2,500–7,500 |
| β2-AR radioligand displacement, single concentration | 50 | $5,000–15,000 |
| **or** 10 compounds including Z46204314 | 10 | **$1,500–4,500** |

Assay note: a single concentration at 10 µM answers "does it compete", not "how
tight". At n = 10 no hit rate is estimable; the deliverable at that size is a
verdict on specific molecules.

## The claim, in testable form

> Z46204314, a purchasable Enamine compound with no recorded β2-AR activity,
> reproduces the canonical agonist triad (Asp113, Ser203, Ser207) in three of five
> β2-AR crystal conformations and is predicted to compete with a β2-AR
> radioligand at 10 µM.

Pass: ≥50% displacement at 10 µM, confirmed by an IC50.
Fail: no displacement, which falsifies the triad-as-predictor hypothesis on this
molecule and is informative about the whole ranking method.

## Files

| file | contents |
|---|---|
| `build_purchase_panel.py` | cascade, selector check, panel construction |
| `selector_check.csv` | the five selectors against the two reference agonists |
| `shortlist_full.csv` | all 1,713 survivors with scores |
| `purchase_panel.csv` | the 50, with scaffold and properties |
| `purchase_panel_final.csv` | the 50 joined to the official Enamine catalogue record |
| `mechanism_cards.py` | per-molecule contact summary over five conformations |
| `panel_mechanism.csv` | the mechanism table |
| `panel_contacts_*.csv` | 44-feature contact block per conformation |
| `pose_geometry.py` | PDBQT → sanitized mol by transplanting bond orders from the SMILES; refuses on graph mismatch |
| `posebusters_panel.py` | the physical-validity sweep; `panel_posebusters.csv`, `panel_posebusters_by_ligand.csv` |

## A logP detail that a reader will trip over

The panel table reports cLogP computed by RDKit on the **protonated** form, because
that is the species that was filtered and docked. The Enamine catalogue record
reports cLogP on the **neutral** form, which runs about 1.4 log units higher across
this panel (range −0.55 to +2.50, median +1.46). Both numbers are in
`purchase_panel_final.csv` as `clogp` and `ClogP`. Quoting the vendor value against
a window applied to RDKit values would be a mistake, so the two are labelled.

Vendor structure files are not committed: the ZINC/Enamine licence forbids
redistributing catalogue content.
