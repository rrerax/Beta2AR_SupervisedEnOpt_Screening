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

---

# Stage A: the pilot panel

Sections above describe the extractor, validated on the 1,005 poses that were
already on disk. Everything below is the new docking run that gives the features
something to be tested against.

## The panel

Two panels were drawn. The first was rejected.

| | Actives logP | Negatives logP | Gap |
|---|---:|---:|---:|
| cap-50 pool | 2.969 | 2.964 | −0.005 |
| **v1 draw** | 2.821 | 3.409 | **+0.588** |
| **v2 draw** | 3.034 | 3.036 | **+0.003** |

v1 drew 100 + 100 independently. The pool is well matched but the draw was not:
`check_panel_fairness.py` puts it at **p = 0.008** against 500 uniform redraws, and
the shift ran both ways at once. It was replaced before any comparison ran, because
a 0.59 logP gap is the same confound the December work identified, reversed, and
would make a negative result uninterpretable.

v2 draws one negative per active with logP within 0.15 and MW within 30 Da, using
the December greedy matcher with the caliper tightened: 196 of 198 actives found a
partner, 100 pairs kept, same seed. Full record in `AMENDMENT_2_2026-12-08.md`.

## Does the cap-50 recommendation hold up?

The December report recommended raising the negatives-per-active cap from 5 to 50
on the basis of AUROC alone. `cap_property_balance.py` asked the question that
recommendation skipped: what happens to the pool's property balance?

| Cap | Actives logP | Negatives logP | Gap | MW gap |
|---:|---:|---:|---:|---:|
| 5 | 2.991 | 2.965 | −0.026 | −1.0 |
| 10 | 2.981 | 2.955 | −0.026 | −5.5 |
| 20 | 2.981 | 2.958 | −0.023 | −6.9 |
| **50** | **2.969** | **2.964** | **−0.005** | −19.0 |

**The recommendation holds.** Widening the cap improves the logP match rather than
degrading it, and logP alone on the cap-50 pool scores AUROC 0.513, which is chance.
The one caveat is a widening MW gap (19 Da), which is small but is measured rather
than assumed.

## Docking

Settings copied from `configs/beta2ar_screen.yml`: exhaustiveness 4, num_modes 3,
seed 20260728, box centres from `receptor_manifest.csv`.

| Quantity | Value |
|---|---:|
| Panel | 100 actives + 100 matched negatives |
| Ligands × conformations | 200 × 5 = **1,000 runs** |
| Measured cost per run | **~108 s** |
| Observed rate | **~4 poses/minute** on 12 threads |
| Expected wall clock | **~4 h** |

Two cost estimates made earlier were both wrong (1–2 days, then 2.5 h); the
measurement is in `AMENDMENT_2026-12-08.md`.

## A preparation difference that limits what the pilot can claim

The smoke test compared 15 new scores against the stored matrix for the same
ligand and conformation:

| Quantity | Value |
|---|---:|
| Median absolute difference | **0.170 kcal/mol** |
| Fraction within 0.1 kcal/mol | 0.33 |
| Mean signed difference | +0.041 |

Identical settings and seed, so the difference is ligand preparation: this run uses
RDKit ETKDGv3 plus meeko, the original used the same embedding with an
OpenBabel-to-PDBQT route. **The pilot therefore compares feature sets within one
preparation and its absolute AUROC must not be compared with the December per-pool
AUROC.**

## Resilience

The pose directory vanished from disk once during this session; only processes were
killed and no deletion exists in the code. Two changes followed:

- `watch_features.py` extracts features incrementally while docking runs, so a lost
  pose directory no longer discards the results. Output: `pilot_features_live.csv`.
- Poses are untracked and gitignored: they are regenerable, and the finished set is
  1,000 files.

## Reproducing the pilot

```bash
# 1. draw the matched panel (done, on disk)
python draw_pilot_panel_v2.py

# 2. dock it; resumable, skips poses already on disk
python dock_pilot.py --cores 12 --panel pilot_ligands_v2.csv --scores-out pilot_scores_v2.csv

# 3. features (the watcher does this live; this is the final authoritative pass)
python extract_pilot_features.py

# 4. apply the pre-declared rule
python run_pilot_comparison.py --panel pilot_ligands_v2.csv \
    --features pilot_features.csv --scores pilot_scores_v2.csv
```

## Verifying the comparison before trusting it

`run_pilot_comparison.py --selftest` fabricates three panels whose structure is
known and checks that the pipeline recovers the expected verdict:

| Synthetic case | Expected | Recovered |
|---|---|---|
| contacts carry the signal | pass | **pass** |
| only descriptors carry it | fail_beats_docking_only | **fail_beats_docking_only** |
| pure noise | fail_all | **fail_all** |

Output in `pilot_selftest.json`. The rule and the metric plumbing are therefore
verified before any real datum exists.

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
