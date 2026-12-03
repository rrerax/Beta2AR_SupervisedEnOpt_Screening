# Evaluable revision of the matched exam, 1 December 2026

This folder answers one question, records one correction, and documents one
measurement that changed the interpretation of the whole study.

**Question.** The 2026-10-22 exam stopped with `top1_percent_below_10_molecules`
for both pools. That is an arithmetic stop: ten molecules in the top 1% needs
1,000 molecules in the pool, and the pools held 178 and 702. So the exam never
tested the model. Does the pre-registered rule give a verdict once a pool is
large enough to carry it?

**Answer.** Yes, and the verdict is the same as the earlier stop suggested: the
five-score ensemble does not beat the 4LDE score alone. It now fails on 0 of 10
seeds in a pool that is evaluable under the unchanged rule.

## What changed, and what did not

Unchanged: calipers, negatives-per-active cap, the four methods, the XGBoost
hyperparameters, the pass rule, and `MIN_TOP1 = 10`.

Changed: one negative pool was added, `library_property_matched`. Its negatives
are the docked ChEMBL library non-actives matched on the same calipers without
the same-scaffold requirement. **No new docking was run.** Those molecules were
already in `results/tables/docking_scores.csv`.

The two original pools are recomputed unchanged and reproduce the 2026-10-22
counts (40/138/178 and 141/561/702), which is the regression check.

## Results

| Pool | actives | negs | molecules | top-1% slots | evaluable | gate |
|---|---:|---:|---:|---:|---|---|
| `same_chemotype_library` | 40 | 138 | 178 | 1 | no | not reached |
| `dude_property_matched` | 141 | 561 | 702 | 7 | no | not reached |
| `library_property_matched` | 203 | 993 | 1196 | 11 | **yes** | **fails** |

Ten seeds (42–51), mean ± sd across seeds:

| Method | AUROC | EF 1% | EF 5% | EF 10% |
|---|---:|---:|---:|---:|
| five_score ensemble (OOF) | 0.582 ± 0.011 | 1.97 | 1.39 | 1.36 |
| descriptor MW+logP+HA (OOF) | 0.421 ± 0.015 | 0.84 | 0.77 | 0.81 |
| **4LDE score alone** | **0.584** | 0.49 | 1.18 | 1.33 |
| oriented five-conformation mean | 0.553 | 0.00 | 0.59 | 1.18 |

Seed counts for the pass rule (five-score must beat *both* baselines by more
than one AUROC SE and have higher top-1% enrichment):

- beats the descriptor model: 8 of 10 seeds
- beats the 4LDE score alone: **0 of 10 seeds**
- beats both: **0 of 10 seeds**

Scaffold-cluster bootstrap, 2,000 resamples of whole Bemis-Murcko scaffolds
(secondary; the gate above stays the seed-count rule):

| Method | Bootstrap AUROC | 95% interval |
|---|---:|---|
| 4LDE score alone | 0.584 | 0.529 – 0.640 |
| five_score ensemble (seed 42) | 0.562 | 0.513 – 0.613 |
| oriented five-conformation mean | 0.553 | **0.499** – 0.608 |
| descriptor model (seed 42) | 0.431 | 0.383 – 0.482 |

The ensemble's interval contains the 4LDE point estimate and vice versa, so the
honest statement is that the two are indistinguishable and 4LDE is not worse.
The five-conformation mean's interval reaches 0.499: in this pool it cannot be
distinguished from chance.

## The one finding that survives, and it is not the one it looks like

`beats the descriptor model on 8 of 10 seeds` is not evidence of skill. In this
pool the descriptor model is *anti*-predictive: AUROC 0.421, below chance, while
raw logP alone is 0.507. Property matching made logP, MW and heavy-atom count
near-constant, and a 15-tree model fitted on three near-constant columns
generalises negatively. Beating a model that scores below chance is not a win.

What does survive is the comparison with a signal that still works in the same
pool. Raw single signals inside `library_property_matched` (n = 1196):

| Signal | AUROC |
|---|---:|
| 4LDE Vina score | 0.584 |
| 4LDL Vina score | 0.573 |
| 3SN6 Vina score | 0.563 |
| oriented five-conformation mean | 0.553 |
| logP | 0.507 |
| hac | 0.505 |
| 2RH1 Vina score | 0.504 |
| mw | 0.503 |

Two things are true at once, and the earlier writing held only the first:
1. **The property matching worked.** Raw logP drops to 0.507 and mw to 0.503,
   against Spearman 0.37–0.45 between score and logP in the unmatched library.
   The lipophilicity confound is genuinely removed inside the calipers.
2. **The docking score is not just logP.** With lipophilicity controlled, one
   structure (4LDE) still separates actives from matched non-actives at AUROC
   0.584, and the effect repeats on the DUD-E pool at 0.628 and on active-state
   4LDL. That is weak, but it is above chance in three independent pools.

So the repo's headline `the ranking follows logP` is too strong as written. The
ranking carries an independent but weak docking signal; lipophilicity inflates
it outside the calipers and stops mattering inside them.

The corresponding statement about the original pool is harsher and is measured in
`single_property_full_pool.py`: there, logP **alone** reaches AUROC 0.738 and
top-1% enrichment 1.94, against 0.719 and 1.94 for the five-conformation docking
mean. Outside the calipers, a docking score is doing no better than lipophilicity,
and no enrichment measured on that pool is attributable to docking. This is not a
contradiction — it is the same fact stated about two different pools, and it is
why the caliper-matched pools are the only ones that can answer the question.

## What still holds: one conformation is enough

The ensemble is the part that fails. Five-score ensemble 0.582 against 4LDE
alone 0.584. The five-conformation mean is *worse* than 4LDE alone (0.553
against 0.584), and both inactive-state structures are at chance (0.504, 0.518).
This reproduces `conformation_2026-10-29` at four times the pool size, now under
a rule that could have passed.

## Pool capacity: the resolution limit was a constant, not the data

`pool_capacity.py` measures how many property-matched negatives were already
docked. Per active, the median number of library molecules inside the calipers
is **281** (max 1,885); only two of 206 actives have none.

| Cap (`K_NEGATIVES`) | matched negatives | pool molecules | top-1% slots |
|---:|---:|---:|---:|
| 1 | 204 | 410 | 4 |
| 5 (as pre-registered) | 1,016 | 1,222 | 12 |
| 10 | 2,028 | 2,234 | 22 |
| 20 | 4,013 | 4,219 | 42 |
| 50 | 9,779 | 9,985 | 99 |

**New Vina runs needed at every row: zero.** The 2026-10-22 stop was caused by a
cap of five, not by a shortage of docked molecules: 29,815 library non-actives
were already docked and 96.7% of them were unused by the exam.

The same-scaffold pool is the exception, and it cannot be rescued this way:

| Cap | same-scaffold + caliper negatives | pool molecules | top-1% slots |
|---:|---:|---:|---:|
| 50 | 667 | 718 | 7 |

Only 51 of 206 actives have a same-scaffold library molecule inside the
calipers, and the total available is 667 regardless of cap. The pre-registered
primary pool tops out at 718 molecules and can never reach the rule. Reaching
1,000 there needs new library compounds sharing active scaffolds, which is the
one place where new docking is genuinely required — roughly 300 molecules times
five conformations.

## Files

| File | Contents |
|---|---|
| `run_exam_v2.py` | the exam, three pools, ten seeds, unchanged rule |
| `exam_decision_v2.json` | full decision record including every seed |
| `pool_capacity.py` | how much evaluable pool was already docked |
| `pool_capacity.csv`, `pool_capacity_same_scaffold.csv` | the cap tables above |
| `single_signal_baselines.py` | raw single-signal AUROC per pool |
| `single_signal_baselines.json` | the same, machine-readable |
| `single_property_full_pool.py` | single descriptors on the **whole** 206 / 2,978 pool — the benchmark-validity measurement |
| `single_property_full_pool.json` | the same, machine-readable |
| `reconcile_with_september.py` | reproduces the published Stage-3 baselines, then varies one thing at a time |
| `reconciliation.csv`, `reconciliation.json` | the four protocol variations |
| `figure9.py` | Figure 9 for the manuscript, drawn from the json files |
| `fig9_benchmark_validity.png`, `.svg` | 400 dpi and vector |
| `*_pairs.csv` | matched pairs for each pool |

## What the whole-pool measurement changed

`single_property_full_pool.py` scores the main validation pool with one property
at a time, no model and no docking score. Crippen logP reaches AUROC **0.738**
and top-1% enrichment **1.94**, against **0.719** and **1.94** for the
five-conformation docking mean, and a three-descriptor model reaches
**0.785–0.800**.

That does not overturn the verdict above; it explains it. The original pool could
not have attributed anything to docking, because lipophilicity alone supplied the
same separation for free. The caliper-matched pools are where the question can be
asked, and there the answer is that one conformation suffices.

## Limits

- A ChEMBL library non-active is unlabelled, not validated inactive. The
  `library_property_matched` pool is therefore weaker than an inactive set, and
  its AUROC is a ranking statement, not a hit rate. The same-chemotype pool in
  the original exam has the identical weakness.
- `library_property_matched` drops the scaffold constraint. That is what makes
  it large enough to be evaluable, and it is also why it is not a substitute for
  the pre-registered primary pool. It is a second, coarser read.
- The top-1% slot count of 11 is the smallest that satisfies the rule, so EF 1%
  remains high-variance: the five-score ensemble puts about four actives in the
  top 11 while 4LDE puts about one, even though their AUROCs are equal. Do not
  read EF 1% as stable at this pool size; EF 5% and EF 10% are the usable
  enrichment columns.
- No docking was started. No learned ranker was saved.
