# Published beta2-AR series that FEP could be scored against

`followup_2026-10-16/README.md` says "a relative free-energy calculation was not
started" in five places. The reason recorded there is geometric: no ligand was
placed with the three orthosteric contacts in one pose. That reason is correct
and it is not the only one.

A relative free-energy calculation needs something the docking screen never
needed: **a series of measured affinities, from one assay, spanning more than
the experimental noise floor, with small structural changes and one binding
mode.** The question this folder answers is whether such a series exists for
ADRB2 in public data.

It does. Seven of them.

## What was queried

ChEMBL target `CHEMBL210` (*Homo sapiens* β2-adrenergic receptor), every
activity record with:

- `standard_type = Ki`
- `standard_relation = '='` (so no `>` or `<` censor values)
- `standard_units = nM`
- a `pchembl_value`

| Count | Value |
|---|---:|
| Ki records returned | 1,862 |
| Usable after the four filters | 796 |
| Single-assay series with ≥ 8 molecules | 31 |
| **FEP-ready after the geometry filters** | **7** |

Grouping is by `assay_chembl_id`, so "one series" means one assay in one paper.
No merging across papers.

## The filters for "FEP-ready"

Declared before looking at the shortlist, and deliberately loose:

| Filter | Value | Why |
|---|---|---|
| largest Bemis-Murcko scaffold share | ≥ 0.5 | a congeneric core, not a grab bag |
| maximum-Tanimoto spanning tree connected at | Tanimoto ≥ 0.35 | a perturbation graph must exist |
| largest perturbation on the tree | ≤ 10 heavy atoms | the range where FEP is validated |
| pKi span | ≥ 1.5 kcal/mol | must exceed the 0.4–0.7 kcal/mol noise floor |

## The seven

| Assay | n | span (kcal/mol) | scaffold share | max perturbation (HAC) | max edge ΔΔG |
|---|---:|---:|---:|---:|---:|
| **`CHEMBL1261323`** | **46** | **3.85** | 0.65 | **5** | 2.58 |
| **`CHEMBL905129`** | **26** | **3.57** | 0.69 | **4** | 2.59 |
| `CHEMBL888309` | 18 | 2.88 | 0.61 | 4 | 2.46 |
| `CHEMBL650854` | 11 | 5.67 | 0.91 | 8 | 5.67 |
| `CHEMBL652421` | 10 | 5.95 | 1.00 | 4 | 3.12 |
| `CHEMBL924393` | 8 | 2.32 | 0.62 | 5 | 1.47 |
| ~~`CHEMBL3887980`~~ | 25 | 3.23 | 0.72 | 4 | 2.01 |

**`CHEMBL3887980` is struck out on purpose.** The assay description reads
"Beta1-AR Binding Assay: Beta1-AR binding was done on rat cortical membrane",
even though the record sits under the β2 target. Its numbers are also identical
to `CHEMBL905129` molecule-for-molecule (CHEMBL228992 at 6.32 in both,
CHEMBL389390 at 4.56 in both), which is not what two different receptors give.
It is a curation defect, and it is the kind of record that silently poisons a
benchmark. Excluded.

The two that matter are `CHEMBL1261323` and `CHEMBL905129`. Both are connected,
both have every edge at 5 heavy atoms or fewer, and both span 3.6–3.9 kcal/mol,
which is five to nine times the noise floor.

## The finding that changes the FEP argument

The same compound appears in several assays. Its "Ki" is not one number.

| Compound | Assay | Radioligand | pKi |
|---|---|---|---:|
| CHEMBL434 | `CHEMBL3100637` | [³H]-(R,R′)-methoxyfenoterol, **agonist** | **8.61** |
| CHEMBL434 | `CHEMBL3100638` | [³H]-CGP-12177, **antagonist** | **6.72** |
| CHEMBL228992 | `CHEMBL3100637` | agonist | 8.39 |
| CHEMBL228992 | `CHEMBL905129` | antagonist | 6.33 |
| CHEMBL229476 | `CHEMBL3100637` | agonist | 6.74 |
| CHEMBL229476 | `CHEMBL905129` | antagonist | 5.43 |
| CHEMBL389390 | `CHEMBL3100637` | agonist | 5.47 |
| CHEMBL389390 | `CHEMBL905129` | antagonist | 4.56 |

`CHEMBL3100637` and `CHEMBL3100638` are two assays from the **same document**
(`CHEMBL3097992`). Same laboratory, same compounds, same day, two radioligands.

The shift is systematic, +0.9 to +2.1 log units, and it is pharmacology rather
than error: β2-AR exists in a G-protein-coupled high-affinity state and an
uncoupled low-affinity state, and an agonist radioligand selects the first while
an antagonist radioligand reports the second.

The consequence for FEP is not that FEP is wrong. It is that **the target
quantity is ambiguous**. A relative free-energy calculation is run against one
receptor conformation, which corresponds to one of those states. So:

- **Within one assay, ΔΔG is well defined** and FEP can be scored against it.
- **Across assays, absolute Ki is not well defined** for agonists, and a
  discrepancy of up to 2.8 kcal/mol is larger than FEP's entire reported error
  band of 1.1–1.7 kcal/mol.

This is a stronger version of the point the repo already makes about EC50. The
earlier note said EC50 and Ki are not interchangeable. The sharper statement is
that for β2 agonists even Ki is only comparable inside one assay with one
radioligand, and the series shortlist is built with exactly that rule.

## The user's regioisomers, and where they actually sit

`generation_2026-10-16/regioisomers.csv` enumerated six dihydroxy regioisomers
of `CC(C)NCC(O)c1ccccc1`. Against the series above:

| Regioisomer | Nearest series member | Perturbation | Has a measured Ki? |
|---|---|---:|---|
| ISO05 (3,4) = CHEMBL434 | itself in `CHEMBL3100637` | 0 HAC | **yes, pKi 8.61** |
| ISO06 (3,5) = CHEMBL776 | CHEMBL434, `CHEMBL3100637` | 1 HAC | no Ki anywhere in ADRB2 |
| ISO01 (2,3) | CHEMBL434 | 1 HAC | no |
| ISO02 (2,4) | CHEMBL434 | 1 HAC | no |
| ISO03 (2,5) | CHEMBL434 | 1 HAC | no |
| ISO04 (2,6) | CHEMBL434 | 2 HAC | no |

So the regioisomer set is one measured value plus five guesses. It cannot
validate FEP, because there is nothing to validate against. That does not
change.

What does change is that the regioisomer set is no longer the only door. A
series with 26 measured values at ≤4 heavy-atom perturbations is available, and
it does not require any new assay.

## What this folder does not do

- No docking, no FEP, no structure preparation. This is a data shortlist.
- No judgement on binding mode. A congeneric series can still bind in more than
  one orientation, and the pose gate in `followup_2026-10-16` has not passed for
  any ligand in this receptor. That is still the blocking prerequisite.
- No claim that `CHEMBL1261323` is the right choice. It is the largest and
  cleanest candidate under four declared filters; choosing between it and
  `CHEMBL905129` needs the pose question answered first, because
  `CHEMBL905129` compounds are phenylethanolamines and `CHEMBL1261323`
  compounds are aryloxypropanolamines with a thienopyrimidine head. Those are
  different poses, and only one of them resembles the ligand the repo already
  studied.

## Files

| File | Contents |
|---|---|
| `find_adrb2_anchors.py` | the whole query and analysis, re-runnable |
| `adrb2_anchor_series.csv` | 31 series with the four geometry columns |
| `adrb2_anchor_edges.csv` | every spanning-tree edge with perturbation and ΔΔG |
| `adrb2_anchor_summary.json` | full detail including per-series member lists |
| `adrb2_smiles_cache.json` | SMILES cache so a re-run does not re-query |

```bash
python find_adrb2_anchors.py
```
