# Contact fingerprints for the β2-AR orthosteric site

Written 8 December 2026. This folder turns a docked pose into a fixed-length
feature vector, so that the five-docking-score input can be replaced by something
that describes the interaction rather than the score.

## Why

The December analysis showed three things that together imply the current input
is exhausted:

- A three-descriptor model reaches AUROC 0.785–0.800 on the labelled pool, above
  every docking-based ranking.
- More model capacity makes it worse, not better: XGBoost depth 3 gives 0.584,
  depth 12 with 200 trees gives 0.557.
- The five docking scores correlate at 0.74–0.96 pairwise, which is about 1.2
  independent features.

So the ceiling is the input, not the learner. This folder changes the input.

## What it computes

Fourteen pocket residues are hard-coded by crystal number, not chosen by
geometry, so the feature list is identical across receptor files:

| Residue | Role in β2-AR binding |
|---|---|
| Asp113 | salt bridge to the ligand amine |
| Ser203, Ser204, Ser207 | hydroxyl hydrogen bonds |
| Asn312 | second-shell polar |
| Phe193, Phe290, Phe289 | aromatic cage |
| Val114, Ile309, Trp109, Tyr316, Tyr308 | hydrophobic pocket |

For each residue, three numbers:

1. number of ligand–receptor heavy-atom pairs within 4.0 Å
2. minimum heavy-atom distance
3. whether any polar-candidate pair exists (N/O/S both sides, ≤ 3.5 Å)

Plus five global numbers: total contacts within 4.0 Å, distinct residues
contacted, hydrophobic fraction of contacts, total polar-candidate pairs, and a
buried-atom proxy (contacted ligand heavy atoms / total).

**13 residues × 3 + 5 = 44 features.** Column names use the crystal number
(`n_ASP113`, `d_SER203`, `p_SER207`), never the file's own numbering.

A second block of 13 columns, prefixed `hb_`, uses real hydrogen coordinates and
the rule the project already uses elsewhere: H···acceptor ≤ 2.5 Å and
donor–H···acceptor ≥ 120°. These are reported separately because the 44-feature
block is the pre-declared set, and adding geometry-verified hydrogen bonds is a
different hypothesis.

## One finding worth knowing before using the hydrogen-bond block

**Vina's PDBQT output merges nonpolar hydrogens.** In the 1,005 poses available
here, the median ligand carries **one** hydrogen — the polar amine. The phenolic
hydroxyl hydrogens are gone.

Consequence: a ligand hydroxyl cannot be checked as a hydrogen-bond donor at all.
That is not a defect of this script; it is why the October analysis, and the
44-feature block here, must use a distance-only polar proxy for those contacts.

Receptor hydrogens are present, so receptor-donor → ligand-acceptor bonds *can*
be verified. The `hb_` block checks both directions and reports whichever holds.

## The residue numbering trap

The five receptor PDBQT files in this project do not share a numbering scheme:

| Receptor | Offset | Asp113 appears as |
|---|---:|---:|
| 2RH1, 5D5A, 3SN6 | +0 | 113 |
| 4LDE, 4LDL | +1000 | 1113 |

The parser detects the offset by checking which one resolves at least half the
pocket residues, and reports it. Feature columns are always named with the
crystal number, so a combined table has one column per residue, not two.

The same trap applies to coordinates: **each pose set is in its own receptor's
frame.** Scoring all five conformations against one receptor gives zero contacts
for three of them. Use the matching receptor per conformation.

## Validation performed

All 1,005 ex8 poses (201 ligands × 5 conformations) were scored, each against its
own receptor.

| Check | Result |
|---|---|
| Poses with any pocket contact | 1,005 / 1,005 |
| Median contacts per pose | 64–77 depending on conformation |
| Poses with ≥1 geometric H-bond | 506 / 1,005 |
| Asp113 contacted | 88% of poses |
| Ser203 contacted | 68% |
| Ser207 contacted | 48% |
| Ser204 contacted | 31% |

The Asp113 and Ser203/207 coverage is consistent with an orthosteric pose set,
and Ser204 being least contacted matches the known geometry (it is the least
exposed of the three serines).

A worked example on a single pose shows the difference between the two rules: for
ligand CHEMBL10118 on 4LDE, the polar-candidate rule flags 3 pairs
(Asp113 OD2 3.17 Å, Tyr316 OH 3.44 Å, Cys1191 O 3.48 Å) while the geometric rule
flags none, because no hydrogen sits within 2.5 Å at ≥120°. That is the
false-positive rate the distance-only proxy carries, and it is measurable now.

## What is still missing

A classifier needs both classes. The 201 posed ligands are the raw+ha top-200
plus CHEMBL776:

| Class | Posed here |
|---|---:|
| Actives from the labelled pool | **3** |
| DUD-E decoys | **0** |

So this folder can build and validate the feature code, and that is done. It
cannot fit a model. That needs decoy poses, which needs new docking.

## Usage

```bash
# one pose
python contact_features.py \
  --pose POSE.pdbqt --receptor RECEPTOR.pdbqt

# a whole conformation directory
python contact_features.py \
  --poses ROOT/poses_ex8/active_bi167107_4LDE \
  --receptor ROOT/receptors/active_bi167107_4LDE.pdbqt \
  --out feat_4LDE.csv
```

## Files

| File | Contents |
|---|---|
| `contact_features.py` | the extractor, single-pair and batch mode |
| `feat_<conformation>.csv` | 201 poses × 61 columns per conformation |
| `features_ex8_all.csv` | all 1,005 poses combined, 61 columns |
| `README.md` | this file |
