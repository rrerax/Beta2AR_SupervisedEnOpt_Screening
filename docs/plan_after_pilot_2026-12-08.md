# Plan after the pilot docking completes

Written 8 December 2026, while the pilot docking is at 545/1,000.
Ordered by dependency: each stage unblocks the next. Costs are stated.

---

## Stage 0 — finished or running

| Item | State |
|---|---|
| Contact-feature extractor | done, validated on 1,005 ex8 poses |
| Pilot panel v2 (logP gap 0.003) | done |
| Pilot protocol and pass rule | written before any metric |
| Comparison pipeline selftest | passes on all three fabricated cases |
| Cap property balance (cap 5 / 20 / 50) | measured: gap −0.026 / −0.023 / −0.005 |
| Pilot docking | **running**, 545/1,000, five conformations balanced at 109 each |

---

## Stage 1 — read the pilot verdict (no cost, ~10 min)

Runs automatically once docking ends:

```bash
python extract_pilot_features.py
python run_pilot_comparison.py
```

Produces `pilot_results.csv` (per seed, per model) and `pilot_verdict.json`.

**Do not interpret before reading the whole table.** The four possible verdicts and
what each means are already written in `pilot_protocol.py`; the point of fixing
them in advance is that the reading is not chosen after the fact.

The most likely outcome, given the December result that three descriptors reached
0.785–0.800 on the labelled pool, is `fail_beats_docking_only`: the 44 contact
features encode size and greasiness better than five docking scores do, and
therefore beat the docking baseline while losing to the descriptor baseline. That
is a real finding, not a null result — it would say the contact description is
still a property proxy.

---

## Stage 2 — write up the pilot honestly (no cost, ~2 hours)

Three documents, in this order:

1. **`RESULTS_section.md`** in `contact_features/`. The panel, the four models, the
   per-seed table, the verdict, and the limits. Every number traceable to a csv.
2. **Amendments already written** — three of them — get a single index line in the
   README so a reader does not have to discover them.
3. **Update the manuscript §3.7–3.9** only if the verdict is not `fail_all`.
   A pure negative does not change the paper's argument; it strengthens it.

**Do not** add the pilot to the manuscript as a positive result. At n = 200 with a
5% cutoff, the study cannot support an enrichment claim.

---

## Stage 3 — decide whether to scale (decision, no cost)

The pilot is 1,000 runs. The full comparison needs decoy poses for the whole
cap-50 pool.

| Scope | Runs | Wall clock at 4 threads |
|---|---:|---:|
| Pilot (this) | 1,000 | ~4 h |
| Actives only, all 198 | 990 | ~3.5 h |
| Full cap-50 pool | 32,815 | **~5 days** |

The full pool is 198 actives + 6,365 negatives = 6,563 ligands × 5. At 3.6 runs
per minute that is six days of continuous docking, plus 6,563 prepared ligands of
disk.

**Recommendation: do not run the full pool.** If the pilot passes, extend to 500
actives + 500 matched negatives (5,000 runs, ~9 h), which gives 100 top-5% slots
instead of 20. If the pilot fails, stop and write the negative result.

---

## Stage 4 — the experiment the pilot cannot answer (new work)

Whatever the pilot says, it compares feature sets on **rigid-receptor docking**. The
December work already located the ceiling in the pose, not the learner. Two
independent routes follow, and they are not alternatives to each other:

### 4a. Better scoring, same poses
**GNINA** replaces Vina's empirical score with a 3D-CNN over a voxelised complex
(23.5 Å cube, 0.5 Å resolution, 28 atom-type channels). Its `--cnn_scoring rescore`
mode is the cheap one: Vina samples, the CNN re-ranks.

| Requirement | Status |
|---|---|
| Pretrained models | provided, no training needed |
| GPU | GTX 1660 Ti, 6 GB — sufficient |
| Install | conda + CUDA, ~half a day |
| Cost | 15,920 runs for the full labelled set, same as the ex8 re-dock |

**This is the only route in this plan that could raise accuracy without solving the
pose problem**, because the CNN sees the whole interaction rather than a fitted
scalar.

### 4b. Better poses
The blocker recorded in October: 20 Vina modes on 4LDE, none satisfying the
three-contact rule. Nothing in the pilot changes that.

| Route | Cost | Note |
|---|---|---|
| Restrained MD + rebuilt water network | 2–3 weeks | the route named in `docs/fep_handoff.md` |
| Longer MD with the ligand restrained | cheaper, weaker | tests stability, not exploration |
| Cryo-EM or new crystal | not available | would settle it outright |

---

## Stage 5 — the free-energy question, still blocked

`docs/fep_handoff.md` lists five prerequisites. Two are now satisfiable from public
data (a published congeneric series with a pure-Ki spread of 3.6–3.9 kcal/mol).
The blocker is unchanged: no pose that passes the geometric gate, so no RBFE can be
scored against a pose assumption that holds.

**Do not start RBFE before Stage 4b.** A calculation on an unverified pose returns a
precise number with a small error bar and no way to detect that it is wrong.

---

## Ordering, in one table

| # | Task | Depends on | Cost | Blocking? |
|---|---|---|---|---|
| 1 | Read pilot verdict | docking finishes | 10 min | — |
| 2 | Write `RESULTS_section.md` | 1 | 2 h | — |
| 3 | Decide scale or stop | 1 | — | — |
| 4a | GNINA rescoring | GPU + conda | ~1 day setup, 15,920 runs | no |
| 4b | Pose via restrained MD | — | 2–3 weeks | **yes, blocks 5** |
| 5 | RBFE pilot | 4b + a published series | 8–12 weeks | blocked |

---

## What not to do next

| Tempting | Why not |
|---|---|
| Train a 3D-CNN here | needs 10⁴–10⁶ complexes; the pilot has 200 |
| Add more docking exhaustiveness | measured twice: no change |
| Add more receptor conformations | measured: one ties the mean, the mean is worse |
| Deeper XGBoost | measured: depth 12 with 200 trees is the worst model tested |
| Run RBFE on the six regioisomers | one measured value, five blanks, spread inside the noise floor |
| Scale the pilot to the full pool first | six days of docking to answer a question 1,000 runs can answer |

---

## The one-line version

**Read the verdict, write it up whatever it says, then choose between better
scoring (GNINA, one day) and better poses (MD, three weeks).** The second is the
only one that unblocks free energy, and it has been blocked since October.
