# Two-stage plan: fix the benchmark, then change the input

Written 3 December 2026. Every number here was measured on this repository's
stored score matrix or read from a file that is in the repository. Where a step
requires new computation, the cost is stated.

This document is self-contained: it can be picked up later without re-reading the
December analyses.

---

## 0. Where things stand

The December analyses established four facts. The plan below follows from them.

| Fact | Value | Where it comes from |
|---|---|---|
| A single descriptor matches the docking ensemble on the labelled pool | logP 0.738 vs five-conformation mean 0.719 | `single_property_full_pool.json` |
| A three-descriptor model beats every docking method there | 0.785–0.800 | same |
| Inside a caliper-matched window, logP falls to chance | 0.507 | `single_signal_baselines.json` |
| In that window, one conformation ties the learned ensemble | 4LDE 0.584 vs 0.582, 0/10 seeds | `exam_decision_v2.json` |

The consequence: **the current pool cannot attribute anything to docking, and the
current five features carry about one feature's worth of independent information.**

Two numbers support the second half of that sentence:

```
pairwise correlation between the five docking scores:
    min 0.74, median 0.78, max 0.96
effective independent features: 1.2 of 5
```

And model capacity does not help. On the evaluable pool:

| Model | Parameters | AUROC |
|---|---:|---:|
| logistic regression | 6 | 0.5692 |
| XGBoost depth 3 | small | **0.5835** |
| XGBoost depth 6 (used in the paper) | medium | 0.5754 |
| XGBoost depth 12 | large | 0.5665 |
| XGBoost depth 12, 200 trees | largest | 0.5565 |

More capacity is worse. The ceiling is the input, not the architecture. This also
disposes of ResNet and Transformer as fixes: residual connections address
optimisation difficulty in very deep networks, and attention addresses long-range
dependence in sequences. Neither addresses five mutually correlated scalars
learned from 206 positives.

---

## 1. Stage 1 — Fix the benchmark (no docking required)

### Why

The December exam used at most five negatives per active, which produced 1,196
molecules and 11 top-1% slots. Eleven is the minimum the pre-registered rule
accepts, and at that size the enrichment estimate swings by a factor of two when
one molecule moves. The negatives were already docked; the cap was a design
constant, not a data limit.

### What was already measured

`pool_size_scaling.py` re-matches at caps of 5, 20 and 50 and scores each pool.
Result, seed 42, 4LDE score alone:

| Cap | Actives | Negatives | Molecules | top-1% slots | 4LDE AUROC | mean5 | logP | EF1% |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 (December) | 203 | 993 | 1,196 | 11 | 0.584 | 0.553 | 0.507 | 0.49 |
| 20 | 200 | 3,529 | 3,729 | 37 | 0.596 | 0.566 | 0.514 | 1.00 |
| **50** | **198** | **6,365** | **6,563** | **65** | **0.609** | **0.580** | **0.513** | **1.01** |

Output: `pool_size_scaling.csv`.

### What this means

1. **The December figure was an underestimate.** 0.584 at 11 slots becomes 0.609
   at 65 slots. The effect of pool size is larger than several effects discussed
   in the paper.
2. **The caliper works.** logP stays at chance across all three caps
   (0.507 / 0.514 / 0.513), so the property control is doing its job.
3. **Enrichment is still absent.** EF1% is 0.49, 1.00, 1.01 — a signal exists in
   the overall ranking but not at the head of the list, which is the only part a
   screen uses.

Item 3 is the sharpest result of the night and it is new. State it explicitly:
**the docking score carries information, and that information is in the wrong
place for screening.**

### Steps

| # | Action | Cost | Status |
|---|---|---|---|
| 1.1 | Add `cap=50` as the primary pool in `run_exam_v2.py` | 0 | measured, not yet adopted |
| 1.2 | Choose the cap before looking at enrichment, and record the choice | 0 | — |
| 1.3 | Report the pool's post-match property medians next to every metric | 0 | available |
| 1.4 | Report logP's AUROC on every pool as a standing baseline | 0 | done |
| 1.5 | Re-run the ten-seed exam at cap 50 | ~30 min CPU | — |

### Files to change

| File | Change |
|---|---|
| `followup_2026-12-01/exam_evaluable_2026-12-01/run_exam_v2.py` | `K_NEGATIVES = 50`; keep 5 as a sensitivity row |
| `exam_decision_v2.json` | regenerate; add the cap-scaling table |
| `manuscript/03_results.md` §3.9 | 0.584 → 0.609, with the reason for the change |
| `manuscript/06_tables.md` Table 4 Panel C | add cap 20 and cap 50 rows |
| `README.md` | record that EF1% ≈ 1 is a negative result, not a rounding artefact |

### Success criterion

Not a higher AUROC. The criterion is: **does the conclusion survive the change of
pool size?** If 4LDE still ties the ensemble and logP is still at chance at cap
50, the December conclusion is confirmed on solider ground. If the ordering flips,
that is more important than any single number and must be reported.

---

## 2. Stage 2 — Change the input (requires 15,920 docking runs)

### The blocking fact

The pose files no longer exist.

```
work/ directory            absent
*_vina_out.pdbqt on disk   0 files
examples/top_hit_poses/    201 files (top hits only)
```

Contact fingerprints cannot be computed from scores. Poses must be regenerated.

### Cost

| Item | Count |
|---|---:|
| Molecules needing scores | 206 actives + 2,978 decoys = 3,184 |
| × 5 conformations | **15,920 docking runs** |
| Comparison | this is exactly the Stage-5 ex8 re-dock, already run once |

Confirmation that this is tractable: `revalidation_ex8/` in this repository
performed 15,920 runs at exhaustiveness 8 with a recorded protocol.

### Feature design

The β2-AR orthosteric site has a documented residue set. Use it rather than
letting the geometry pick residues, because a fixed feature list makes the matrix
comparable across conformations.

| Residue | Role in β2-AR binding |
|---|---|
| Asp113 | salt bridge to the ligand amine; the defining interaction for agonists |
| Ser203, Ser204, Ser207 | hydrogen bonds to the catechol or resorcinol hydroxyls |
| Asn312 | polar contact, second shell |
| Phe193, Phe290 | aromatic cage |
| Val114, Ile309, Trp109, Tyr316 | hydrophobic pocket |

Per residue, three numbers:

```
1. number of ligand-receptor heavy-atom pairs within 4.0 Å
2. minimum heavy-atom distance
3. whether any polar pair exists (N/O/S on both sides, distance <= 3.5 Å)
```

13 residues × 3 = 39 features.

Plus five global features:

```
4. total heavy-atom contact pairs within 4.0 Å
5. number of distinct residues contacted
6. hydrophobic fraction of contacts
7. total polar-candidate pairs
8. buried-atom proxy: contacted ligand atoms / total ligand heavy atoms
```

**Total: 44 features.**

The threshold choices (4.0 Å, 3.5 Å, element set) must be fixed before the model
is fitted, and copied from `analyze_binding_contacts.py` so the two analyses
agree.

### Why 44 is the right size and not more

| | Value |
|---|---:|
| features | 44 |
| positive samples | 206 |
| positives per feature | 4.7 |
| practical rule | 5–10 per feature |

This sits at the boundary, so use regularisation: L2 logistic regression first,
then a shallow boosted model (depth 3) as a check. Do not start with a deep model
— Stage 0 measured that depth hurts.

If it overfits, reduce to the 13 residue-level aggregates (13 features) before
adding more molecules.

### Steps

| # | Action | Cost |
|---|---|---|
| 2.1 | Re-dock 3,184 ligands × 5 conformations, keep all poses | ~15,920 runs |
| 2.2 | Write `contact_features.py`: pose + receptor → 44 numbers | 1 day |
| 2.3 | Unit-check against `analyze_binding_contacts.py` on the 201 existing poses | half a day |
| 2.4 | Fit on the **cap-50 pool from Stage 1**, same seeds, same folds | hours |
| 2.5 | Compare 5 features against 44 features on that identical pool | hours |

### Success criteria, declared before running

| Outcome | Interpretation |
|---|---|
| 44 features clearly better (AUROC ≥ 0.70, EF1% ≥ 3) | input was the bottleneck; worth writing up as a positive result |
| 44 features about the same (0.60) | docking against rigid conformations has reached its ceiling; publishable as a negative result |
| 44 features worse | overfitting; reduce to 13 features and repeat before concluding anything |

All three outcomes are informative. The second is the one that answers "how far
can HTVS go", which is the question the repository has been circling.

### Do not skip Stage 1

If features are swapped before the pool is fixed, a gain cannot be attributed:

```
44 features on the confounded pool -> 0.65
   is that the new features, or logP again?
   unanswerable
```

The order is: fix pool -> confirm logP at chance -> swap features -> compare.

---

## 3. What not to do

| Idea | Why not |
|---|---|
| ResNet / residual connections | addresses gradient flow in very deep nets; measured capacity increase already hurts here |
| Transformer / attention | five unordered scalars, permutation-invariant; attention would learn a positional structure that does not exist |
| More docking exhaustiveness | already tested (ex4 vs ex8): confidence intervals overlap |
| More receptor conformations | already tested: one conformation ties the mean, mean is worse than one |
| FEP on the six regioisomers | one measured value, five blanks, total spread inside the experimental noise floor |
| Deeper XGBoost | measured: depth 12 with 200 trees is the worst model tested |

---

## 4. Summary table

| Stage | Action | Docking cost | Measured result | Files |
|---|---|---:|---|---|
| 1 | Cap 5 → 50 | **0** | 4LDE 0.584 → 0.609; logP 0.513; EF1% 1.01 | `pool_size_scaling.csv` |
| 2 | 5 → 44 contact features | **15,920 runs** | to be measured | `contact_features.py` (to write) |

Stage 1 is done in measurement and needs only adoption. Stage 2 needs poses back
on disk before anything can start.

---

## 5. Provenance

Every number in §0 and §1 is regenerated by a script in
`followup_2026-12-01/exam_evaluable_2026-12-01/`:

| Script | Produces |
|---|---|
| `single_property_full_pool.py` | §0 rows 1–2 |
| `single_signal_baselines.py` | §0 row 3, and the correlation matrix |
| `run_exam_v2.py` | §0 row 4, `exam_decision_v2.json` |
| `capacity_scaling.py` | the capacity table, `capacity_scaling.json` |
| `pool_size_scaling.py` | the cap table, `pool_size_scaling.csv` |

No docking was run to produce any of them.
