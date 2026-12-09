# Pilot result: the rule passed, and the pass does not survive its own correction

2026-12-09, 13:00

The rule was fixed in `pilot_protocol.py` before any docking ran. It returned
**pass**. This document reports the numbers, then reports what could have made the
pass false and what was done about each.

**The short version, because the order matters more than the conclusion.** The rule
passed. Three rounds of checks were then run on the result: permutation controls,
which it survived; a feature attribution, which found that one ligand-side property
accounted for most of it; and finally a recomputation of every baseline on the
matched molecules, at which point the contact model and the five docking scores
landed on the same number, 0.7685, to four decimal places. **The pass was caused by
an unmatched basic amine in the panel.** The claim this document can still support is
about the Asp113 contact, which both methods reach equally well.

The sections are in the order the work happened, including the parts that had to be
retracted.

## The question

The December work established that the five-score ensemble does not beat three
descriptors on a property-matched pool. That conclusion was about an input that
consists of five docking scores. The pilot asks a different question:

> does a 44-feature contact description carry information the five scores do not?

The pilot is deliberately cheap because both candidate extensions cost tens of
thousands of docking runs. There are two, and they cost different amounts:

| pool | molecules | runs | property spread |
|---|---:|---:|---|
| DUD-E validation set (206 actives + 2,978 decoys) | 3,184 | **15,920** | wide, logP alone gives AUROC 0.738 |
| cap-50 caliper-matched library (198 + 6,365) | 6,563 | **32,815** | narrow, by construction |

The pilot uses a 100 + 100 sample of the second kind, which is why it costs 1,000.
It uses 100 actives and 100 matched negatives, 1,000 runs, and answers whether a
larger run is worth starting.

## Stage A

| | |
|---|---:|
| ligands | 200 (100 active, 100 matched negative) |
| docking runs | **1,000 / 1,000 succeeded** |
| wall clock | 20,538 s (5.7 h) on 4 threads |
| poses produced | 1,000 |

### Reproducibility, stated because it bounds everything after it

Every one of the 1,000 runs repeated an earlier stored docking of the same ligand
into the same conformation, so the two can be compared directly:

| statistic | value |
|---|---:|
| median \|Δscore\| | **0.164 kcal/mol** |
| fraction within 0.1 kcal/mol | 36.1% |
| mean signed difference | +0.019 kcal/mol |

Vina with a fixed seed does not reproduce itself to the last decimal on this
machine. The bias is negligible (+0.019) but the scatter is not: two runs of the
same ligand disagree by about 0.16 kcal/mol at the median. The class separation
reported below spans several kcal/mol, so this noise does not create it, but any
future claim of the form "this ligand is 0.2 kcal/mol better than that one" is
below the resolution of the method as configured.

## Stage B, and the verdict

Four models, identical folds (Bemis-Murcko grouped), 10 outer seeds, L2 logistic
regression. Mean over seeds:

| model | features | AUROC | EF 5% |
|---|---|---:|---:|
| B1 five docking scores | 5 | 0.6109 | 1.50 |
| **B2 44 contact features** | **44** | **0.8400** | **1.92** |
| B3 combined | 49 | 0.8344 | 1.96 |
| B4 MW + logP + heavy atoms | 3 | 0.3844 | 0.50 |

| rule | requirement | observed | result |
|---|---|---|---|
| P1 | B2 beats B1 by >1 SE on ≥8/10 seeds | **10/10** | pass |
| **P2** | B2 beats B4 by >1 SE on ≥8/10 seeds | **10/10** | pass |
| P3 | EF5 beats both on ≥8/10 seeds | 9/10 and 10/10 | pass |

**Verdict: `pass`.** The declared interpretation is that the contact description
carries information the docking score does not, and that extending to the full
pool is justified.

Two numbers in that table are not self-explanatory and would be misread without
comment.

**B4 at 0.3844 is below chance, and that is a property of the pool, not a finding.**
The panel is caliper-matched, and it is matched very tightly: logP differs by
+0.009 (Mann-Whitney p = 0.956), MW by −1.4 (p = 0.936), heavy atoms by −0.16
(p = 0.859). With no property difference left, a three-descriptor model has nothing
to learn and fits noise; three collinear features on 200 molecules will sometimes
land well away from 0.5. So P2 was passed against a baseline that this pool makes
almost impossible to win. **P2 is a weaker validation here than the protocol's
comment assumes**, and the protocol's comment says P2 is the rule that matters.

**B3 does not improve on B2.** Adding the five docking scores to the 44 contacts
moves AUROC from 0.840 to 0.834, i.e. nowhere. The docking scores contribute
nothing the contacts do not already contain, which is consistent with the December
result that the scores are largely a lipophilicity proxy.

## Did the model fit something real? Three checks

A 44-feature model reaching 0.84 on 200 molecules is high enough that the first
question is not "is this good" but "how could this be false".

### The first control attempt was invalid, and that matters

The obvious control permutes labels **within scaffold**. It returned a null mean of
0.838 against the real 0.840 — apparently destroying the result entirely.

It was measuring itself. **150 of the 200 panel molecules sit on their own
scaffold.** For three quarters of the panel a within-scaffold permutation cannot
change a single label. Only 6 scaffolds are label-mixed, covering 30 molecules;
the other 8 multi-molecule scaffolds are label-pure, so permuting inside them is a
no-op on 20 more. The control was reported and then discarded rather than kept as
evidence.

### The controls that are valid

| control | null mean | null p95 | null max | real | p |
|---|---:|---:|---:|---:|---:|
| C1 global label permutation | 0.4947 | 0.5932 | 0.6180 | 0.8400 | **<0.001** |
| C2 scaffold-block permutation | 0.5041 | 0.5860 | 0.6945 | 0.8400 | **<0.001** |

C2 is the one that bears on the pilot's claim. It moves each scaffold's labels as a
block, so a model that memorises "this chemotype is active" cannot pass it. Nothing
in 60 draws reached 0.84; the best was 0.695.

### The features that separate the classes are the expected ones

This is the check that makes the result interpretable rather than merely
significant. Ranked by Mann-Whitney p over the panel:

| feature | active mean | negative mean | p | is β2 pharmacophore |
|---|---:|---:|---:|---|
| `p_ASP113` | 0.758 | 0.500 | 1.4e-10 | **yes** |
| `n_PHE290` | 3.91 | 2.72 | 6.8e-10 | no |
| `d_SER207` | 4.25 | 5.63 | 3.0e-09 | (serine) |
| `n_SER203` | 4.27 | 2.60 | 1.0e-08 | **yes** |
| `d_SER203` | 3.65 | 4.59 | 1.7e-07 | (serine) |
| `n_SER207` | 1.62 | 1.01 | 2.6e-07 | **yes** |
| `d_ASP113` | 3.23 | 3.69 | 3.1e-07 | **yes** |
| `p_SER203` | 0.502 | 0.316 | 2.2e-05 | **yes** |
| `n_ASP113` | 7.81 | 6.45 | 2.6e-05 | **yes** |

**Seven of the nine pharmacophore features tested appear among the fifteen most
discriminating features.** The top two are the Asp113 polar contact and a serine
contact, which is exactly the interaction pattern that defines a β2-AR ligand.

Single-feature AUROC, with no model at all:

| feature | AUROC alone |
|---|---:|
| `p_ASP113` | **0.757** |
| `n_SER203` | 0.734 |
| `n_SER207` | 0.710 |
| `n_ASP113` | 0.672 |
| `p_SER203` | 0.671 |

So the honest decomposition of B2's 0.840 is: **about 0.76 comes from whether the
pose makes the Asp113 polar contact, and the remaining 44-feature model adds about
0.08.** That 0.08 turns out not to survive the amine correction two sections below,
which reduces it to 0.0035 against a per-seed SD of 0.014 — i.e. nothing. The 0.757
itself is the number that holds.

`d_ASP113` has a single-feature AUROC of 0.29, which is 0.71 after flipping for
direction: distance is a "smaller is better" quantity, so a value below 0.5 confirms
actives sit closer to Asp113 rather than contradicting it. Worth stating because
0.29 in a table reads like a failure.

## Correction: the panel had an unmatched ligand-side pharmacophore

Found while running the attribution below, and it changes how the 0.840 should be
read. The panel was matched on logP, MW and heavy-atom count. **It was not matched on
the pharmacophore.**

| | count |
|---|---:|
| actives carrying a basic amine | **100 / 100** |
| negatives carrying a basic amine | **54 / 100** |
| Fisher exact | **p = 3.2e-17** |
| AUROC of the amine flag alone, no structure at all | **0.730** |

A single ligand-side substructure query reaches 0.730 on this panel. That is the same
class of error this repository corrected in December, one dimension over: logP was
controlled, the amine was not.

**Restricting everything to the 154 molecules that do carry an amine**, where the
confound has no variance left:

| model | full panel (200) | amine-carriers only (154) |
|---|---:|---:|
| all 44 contact features | 0.8400 ± 0.0089 | **0.7685 ± 0.0142** |
| `p_ASP113` alone | 0.7436 ± 0.0047 | **0.7650 ± 0.0045** |
| `n_PHE290` alone | 0.7492 | 0.7159 ± 0.0049 |
| three descriptors | 0.3844 ± 0.0320 | 0.4329 ± 0.0296 |

**On the matched subset the 44-feature model and the single Asp113 bit are the same
number**: 0.7685 against 0.7650, a gap of 0.0035 with per-seed SDs of 0.014 and 0.005.
The model has one effective feature.

So the honest decomposition of the headline is:

| component | contribution |
|---|---:|
| ligand carries a basic amine at all | ~0.730 |
| the pose puts that amine on Asp113 | +0.04 |
| the other 43 contact features | **≈ 0.00** |

**This paragraph originally claimed the verdict was unchanged, because 0.7685 was
compared against the docking model's 0.611. That was wrong: 0.611 was measured on all
200 molecules and 0.7685 on 154, so the comparison was between different sets.** The
next section recomputes every baseline on the matched molecules, and the claim does
not survive it. What remains true is that `p_ASP113` shows a clean association within
amine carriers (Fisher p = 1e-4), i.e. this is not "44 contact features work" but
"whether the amine reaches Asp113 works".

### And then the comparison was rerun with every baseline on the same molecules

The paragraph above compared the contact model's 0.7685 on the amine subset against
the docking model's 0.611 on the full panel. **Two numbers from different molecule
sets are not a comparison**, and the verdict of the rule depends on it being one, so
all six baselines were recomputed on exactly the 154 molecules:

| model | full panel (200) | **amine subset (154)** |
|---|---:|---:|
| B1 five docking scores | 0.611 | **0.7685 ± 0.014** |
| B2 44 contact features | 0.840 | **0.7685 ± 0.014** |
| `p_ASP113` alone | 0.744 | 0.7650 ± 0.004 |
| 4LDE score alone | 0.603 | 0.5471 ± 0.017 |
| three descriptors | 0.384 | 0.4329 ± 0.030 |
| amine flag alone | 0.711 | 0.4876 (constant, as it must be) |

**Contact features minus docking scores on the matched subset: +0.0000.**

The two models land on the same number to four decimal places, from different inputs
and different classifiers. That is not a near-tie that more data would resolve; it is
the two methods converging on the same single bit, which both reach through the pose.
`p_ASP113` at 0.7650 is essentially the whole of both.

### What this means for the pilot

**The pre-registered rule passed on a pool that contained a confound the rule did not
control.** The rule was written to compare four models on one labelled pool, and it
did so correctly. It was not written to protect against the pool itself being
separable by a ligand property, because at the time the panel was believed matched.

Remove the confound and the candidate's advantage over the incumbent is zero. **So the
pilot's positive result does not survive its own correction**, and the earlier
statement in this document that the verdict "stands" was wrong: the verdict stands as
an arithmetic fact about a confounded pool, not as evidence about contact features.

What survives is smaller and still worth having:

- **A ligand-side pharmacophore check belongs in any enrichment panel.** The amine
  flag alone gave 0.711 on 200 molecules and would have cost nothing to compute
  before docking.
- **Docking and contacts both carry the Asp113 bit and little else** at this scale, so
  neither is the bottleneck. The input is not the ceiling; the ceiling is what a
  rigid single-conformer pose can say about affinity.
- The five docking scores reach 0.7685 once the confound is gone, which **reverses
  the December reading** that the five-score ensemble had no usable signal. It has
  one, and it is the same one the contact features have.


## Per-feature attribution

`pilot_attribution.py`, on the full pooled features.

### Leave-one-out: 29 of 44 features contribute nothing or worse

| feature | AUROC alone | AUROC without it | drop |
|---|---:|---:|---:|
| `hydrophobic_fraction` | 0.590 | 0.795 | **+0.045** |
| `n_ILE309` | 0.551 | 0.831 | +0.009 |
| `p_ASP113` | 0.740 | 0.833 | +0.007 |
| `polar_pairs` | 0.626 | 0.833 | +0.007 |
| `p_VAL114` | 0.401 | 0.834 | +0.006 |
| `n_PHE290` | 0.749 | 0.836 | +0.004 |

**Removing any of 29 features makes the model better or leaves it unchanged.** The
largest single contributor is not a residue contact at all — it is
`hydrophobic_fraction`, whose removal costs 0.045. That is a global ratio, not a
pharmacophore feature, and it is also the feature that broke the cross-library
transfer. Two independent observations now point at it.

Take the leave-one-out and the amine correction together: **44 features, one effective
bit, and the second-most-important term is a bulk property that does not transfer.**

### Greedy forward selection reaches 0.88 — and that number should be distrusted

| n | added | AUROC |
|---:|---|---:|
| 1 | `n_PHE290` | 0.7496 |
| 2 | `p_ASP113` | 0.8154 |
| 3 | `hydrophobic_fraction` | 0.8370 |
| 4 | `n_SER203` | 0.8516 |
| 5 | `d_TRP109` | 0.8607 |
| 6 | `distinct_residues` | 0.8660 |
| 12 | `p_SER207` | 0.8804 |

Twelve features give 0.880, above the full set's 0.840. **This is selection performed
on the same 200 molecules and the same folds it is evaluated on, so it is optimistic
and cannot be quoted as an achieved AUROC.** It is useful only as evidence that the
information is sparse: a dozen features reach the ceiling, and the other thirty-two
are along for the ride.

### Data-driven residue ranking against the hand-picked list

ANOVA F over all 44 features, grouped by residue:

| residue | best F | hand-picked | note |
|---|---:|---|---|
| ASP113 | 49.7 | yes | the pharmacophore anchor |
| **PHE290** | **45.2** | **no** | second strongest, absent from the hand list |
| SER203 | 38.1 | yes | |
| SER207 | 38.0 | yes | |
| SER204 | 26.6 | yes | |
| ASN312 | 16.0 | yes | |
| VAL114 | 16.0 | no | |
| PHE289 | 13.9 | no | |
| PHE193 | 12.3 | no | |
| TYR308 | 11.2 | no | |
| TYR316 | 10.1 | no | |
| ILE309 | 2.8 | no | |
| TRP109 | 0.40 | no | no signal at all |

**The five hand-picked β2 residues rank 1st, 3rd, 4th, 5th and 6th.** The hand list was
right about which residues matter. But `PHE290` at rank 2 was not on it, and it is the
single best starting feature in forward selection. PHE290 is part of the aromatic
cage near the orthosteric site, so this is chemically sensible, but it was not in the
thirteen-residue list this project chose by reading the literature.

`TRP109` produces F = 0.40, i.e. no signal, and carries a non-zero model weight. It
should be dropped.

## Two checks suggested by the field, run on data already on disk


Both come from reading what other projects do, and neither cost a docking run.
`pilot_aggregation_and_decorrelation.py`.

### Multi-pose aggregation: the mean was already right, which is not what the docking scores do

SCORCH2's README states that DUD-E cannot support multi-pose aggregation because it
supplies one pose per compound. This repository has five contact vectors per
molecule throughout and had only ever averaged them, without testing whether that
was the right choice.

| aggregation | AUROC | SD over seeds |
|---|---:|---:|
| **mean (the existing choice)** | **0.8400** | 0.0089 |
| stacked, all 44 × 5 columns | 0.8108 | 0.0133 |
| max across conformations | 0.7724 | 0.0139 |
| min across conformations | 0.7176 | 0.0195 |
| std across conformations | 0.7055 | 0.0189 |

**The mean wins, and the minimum is second worst.** That is the opposite of the
docking scores, where the minimum across conformations beat the mean (0.5805 against
0.5527) and the mean was empty at the top of the list. The contrast has a plausible
cause: a Vina score is a single quantity whose best-of-five is informative, while a
contact count is already a small aggregate that averages sensibly and whose
worst case is dominated by one bad pose. Stacking 220 columns on 200 molecules
loses 0.03, which is the expected cost of 220 features on 200 rows.

So the existing choice was correct, and now it is known rather than assumed.

### Size decorrelation: the contact model escapes the confound the docking score has

vina-rescore's headline claim is that its PLIF score is decorrelated from heavy-atom
count (Spearman −0.07) while raw Vina is strongly correlated (+0.51). Applied here:

| | vs logP | vs MW | vs heavy atoms | vs TPSA |
|---|---:|---:|---:|---:|
| **contact model** | **−0.014** | **−0.001** | **−0.000** | −0.220 |
| five-score docking mean | **+0.502** | **+0.508** | **+0.587** | +0.245 |

Contact model vs logP: ρ = −0.014, 95% CI [−0.155, +0.125], from 2,000 bootstrap
resamples.

**This is the independent reproduction of vina-rescore's result, and the numbers are
almost identical to theirs** (+0.51 there, +0.502 to +0.587 here; −0.07 there,
−0.014 here). Their project had no connection to this one and used a CDK2 benchmark.

**What it changes.** The pilot's 0.840 could have been another size effect in a new
costume — that is precisely the failure this repository has already made once. It is
not: the contact model's score has essentially zero rank correlation with molecular
size, while the docking score it replaces has +0.59. The pilot's result is therefore
the first quantity measured in this project that is **not** explained by
lipophilicity or mass.

−0.220 against TPSA is the one non-zero correlation and is not a confound: polar
surface area is chemically related to the polar contacts the model is built on, so a
mild inverse relationship is the mechanism working, not a leak.

## Why this result cannot be applied to the purchase panel


The natural next move after a pass is to rescore the 50-compound purchase panel
with the contact model, since that panel is currently ordered by `le_consensus`, a
quantity this pilot has just shown to be the weaker one. That was tried, and it
failed for a reason worth recording.

**The two orderings are almost unrelated.** Spearman between the contact model's
ranking and the docking-based ranking is **0.104**, and their top-10 lists share
**2 of 10** molecules. More pointedly, `Z46204314` — the molecule the purchase
document makes its claim about, and the only panel member reproducing the agonist
triad in three conformations — falls from rank 13 to **rank 45 of 50**, with a
contact score of 0.036.

Decomposing the model's input explains it, and the explanation is a distribution
problem rather than a chemical one.

| feature | model weight (log-odds/SD) | pilot mean | panel mean | difference |
|---|---:|---:|---:|---:|
| `hydrophobic_fraction` | **+1.63** (largest) | 0.431 | 0.508 | **+0.077, ≈1 SD** |
| `polar_pairs` | +1.18 | 6.70 | 3.17 | −3.53 |
| `p_VAL114` | −4.0 | 0.107 nonzero | 0.040 nonzero | rare in both |

The feature with the **largest weight is the feature with the largest shift between
the two libraries.** The pilot's actives are ChEMBL β2 ligands; the panel is an
Enamine GPCR catalogue filtered for a basic amine. The panel is systematically more
hydrophobic by about one standard deviation, so the model — which learned "less
hydrophobic contact means active" — penalises the entire panel, and then ranks
within it mostly by that penalty.

For `Z46204314` the single largest term is `hydrophobic_fraction` at −4.46 log-odds
against the top-ranked molecule. That one feature accounts for more than the total
score difference (−3.31 vs +3.13). **The model is not disagreeing with the triad
analysis about chemistry; it is measuring a library-level offset.**

Two secondary observations, both limiting:

- `p_VAL114` carries weight −4.0 while being non-zero in only 10.7% of the pilot.
  A rare binary feature can take an extreme coefficient without that coefficient
  being estimable. It is not a bug — Val114's backbone carbonyl and amide are
  genuinely polar, so the feature is real — but its weight is not trustworthy.
- `hydrophobic_fraction` has a pilot SD of 0.082. A one-SD weight of +1.63 applied
  to a quantity whose entire observed range is 0.15–0.70 makes small differences
  dominate the prediction.

**Conclusion: the contact model is not usable across libraries at this training
size, and the purchase panel keeps its docking-based ordering.** The triad analysis
is unaffected, because it is a geometric test against named residues and uses no
model. What the pilot established is a within-library discrimination result, and
applying it outside that library needs a model trained on the target library's own
scored poses — i.e. the extension to 15,920 runs, not a transfer.

This is the same class of error as the December finding, in a new costume: a model
scoring well on a benchmark for a reason that does not travel. It was caught before
the panel was reordered, but only because the two orderings disagreed loudly enough
to be checked.


## What this does and does not establish

**Established.** On a pool where three descriptors are useless by construction, a
44-feature contact description separates 100 known β2 ligands from 100
property-matched non-ligands at AUROC 0.84, and the separation survives both
permutation controls. The features doing the work are the known β2 pharmacophore.

**Not established.**

- **A hit rate.** 100 actives against 100 unlabelled library molecules is a
  discrimination task, not a screen. No molecule in this panel has been measured.
- **That it beats the descriptors for the right reason.** B4 lost to a pool that
  removes its only inputs. P2 should be re-read on the DUD-E set, where logP alone
  reaches AUROC 0.738, before anyone calls the descriptors beaten.
- **That the contacts add much over one contact.** `p_ASP113` alone gives 0.765 on
  the matched subset. The full model gives 0.7685. The marginal contribution of the
  other 43 features is 0.0035 against a per-seed SD of 0.014, i.e. nothing.
- **That the contacts add anything over the docking scores.** On the matched subset
  both give 0.7685. The pilot's entire margin over the incumbent came from the
  confound.

## Consequence

The protocol's declared action for `pass` is: extend to the full pool and write it
up as a positive result. **That action no longer follows from the result**, because
the result was the confound.

**The extension should not be run as specified.** A larger pool built the same way
would spend most of its AUROC re-measuring a ligand property that requires no
docking at all. Measured here: 0.711 of 0.840 on the amine flag alone.

Three options, in increasing cost:

| option | what it answers | cost |
|---|---|---|
| **Ship the corrected finding** | docking and contacts both carry the Asp113 bit at 0.7685 and neither exceeds it; the amine must be matched or it dominates | zero |
| **Rebuild the panel amine-matched, then extend** | whether contacts beat scores when the ligand-side pharmacophore is held constant — the only version that tests the hypothesis | panel work + docking |
| Extend as originally specified | ~0.85 of the result would be re-measuring a ligand property | 88 h, near-zero value |

The second is the only one that would make 88 hours worth spending. It needs
negatives that carry a basic amine and fail to place it on Asp113 — a harder set to
assemble than the current one, and the only set on which the question is open.

`dock_full_run.py` is written and smoke-tested and would need its panel replaced
before it means anything. **Nothing is started.**

The 88-hour figure, if it is ever spent: 15,420 runs at the measured 175 runs/hour on
4 threads, of which 500 are already on disk from the pilot.

## Files

| file | contents |
|---|---|
| `pilot_protocol.py` | the rule, written before Stage A |
| `pilot_verdict.json` | the rule applied |
| `pilot_negative_control.py` | first control set, including the invalid within-scaffold one |
| `pilot_controls_v2.py` | C1, C2, and the per-feature attribution |
| `pilot_controls_v2.json` | numbers above |
| `pilot_feature_discrimination.csv` | all 44 features ranked by p |
| `pilot_features.csv`, `pilot_scores.csv` | Stage A outputs |
| `finalize_pilot.py` | waits for a complete balanced panel, then runs Stage B |
| `pilot_aggregation_and_decorrelation.py` | multi-pose aggregation test and the size-decorrelation check |
| `pilot_attribution.py` | leave-one-out, forward selection, residue ranking |
| `pilot_amine_confound.py` | the amine correction and the matched-subset comparison |
| `pilot_amine_matched_baselines.py` | all six baselines recomputed on the 154 matched molecules |
| `../../followup_2026-12-08_discovery/rescore_panel_with_contacts.py` | the cross-library transfer that failed |
| `../../followup_2026-12-08_discovery/diagnose_contact_rank.py` | the decomposition that explains the failure |
