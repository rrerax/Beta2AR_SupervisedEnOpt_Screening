# Calibration record, 1 December 2026

What was claimed earlier in this work, and what the runs in
`followup_2026-12-01/` did to each claim. Written after the runs, not before, so
that the entries that were wrong stay visible.

Verdict legend: **held** — the number or claim survived; **corrected** — right
direction, wrong magnitude or wrong target; **refuted** — wrong as stated;
**new** — not predicted at all.

---

## A. Claims about the docking gate

### A1. "The gate cannot pass at any model quality; it needs 1,000 molecules and the pools hold 178 and 702."

**Held.** `exam_decision_v2.json` reproduces the two pools exactly: 40/138/178
and 141/561/702, with top-1% slots of 1 and 7 against a pre-registered minimum
of 10. The 2026-10-22 stop was arithmetic.

### A2. "Expanding the pool needs roughly 1,650 Vina runs."

**Corrected, in both directions at once.**

The unrestricted property-matched pool needed **zero** new runs.
`pool_capacity.py` measures the per-active count of already-docked library
molecules inside the calipers: median **281**, maximum 1,885. At the
pre-registered cap of five negatives per active that is 1,016 negatives, and
9,779 at a cap of 50 — all already in `results/tables/docking_scores.csv`.

The estimate was not wrong because the arithmetic was wrong. It was wrong
because it assumed the DUD-E decoys were the only negative source, when 29,815
library non-actives were already docked and the exam was using 3.3% of them.

Ironically the 1,650 figure lands close to the genuinely required number for the
*pre-registered same-scaffold pool*: that pool has only 51 actives with any
same-scaffold caliper match and a total of 667 available negatives, so reaching
1,000 molecules needs about 300 new ligands × five conformations ≈ 1,500 runs.
Right number, wrong pool.

### A3. "The cheap line is 8–11 person-weeks."

**Refuted.** The runnable part of it took one session. The estimate treated new
docking as the expensive item and it was free. What actually cost time was
installing numpy/pandas/scipy/scikit-learn/xgboost/rdkit (absent from both
Python installs) and writing the exam.

### A4. "The five-score ensemble adds nothing; one conformation is enough."

**Held, and now under a rule that could have passed.** In
`library_property_matched` (n = 1196, top-1% = 11, evaluable): five-score
ensemble AUROC **0.582 ± 0.011**, 4LDE alone **0.584**. The ensemble beats 4LDE
on **0 of 10 seeds**. This reproduces `conformation_2026-10-29` at four times
the pool size.

### A5. "One structure (4LDE) matches or beats the five-conformation mean."

**Held, and stronger than predicted.** The five-conformation mean is *worse*
than 4LDE alone: **0.553 against 0.584**. Both inactive-state structures are at
chance: 2RH1 **0.504**, 5D5A **0.518**. In the DUD-E pool the ordering repeats:
4LDL 0.640, 4LDE 0.628, five-conformation mean 0.615.

---

## B. Claims about what the docking score measures

### B1. "Vina's score is largely just lipophilicity; the ranking follows logP."

**Refuted as stated.** This is the biggest correction of the night.

Property matching worked. Inside the calipers, raw single signals give:

| Signal | AUROC in `library_property_matched` |
|---|---:|
| 4LDE Vina score | **0.584** |
| 4LDL Vina score | 0.573 |
| 3SN6 Vina score | 0.563 |
| **logP** | **0.507** |
| hac | 0.505 |
| mw | 0.503 |

logP drops to chance while the docking score does not. So the score is not a
lipophilicity proxy: with lipophilicity controlled it still separates actives
from matched non-actives at 0.58, and the effect repeats in the DUD-E pool
(0.628) and on a second active-state structure.

What is true is weaker: lipophilicity *inflates* the score outside the calipers
(Spearman 0.37–0.45), and inside them it stops mattering. "The ranking follows
logP" should become "the ranking is inflated by logP outside the matched window
and carries a weak independent signal inside it."

### B2. "Docking sits at the 0.29–0.35 correlation level of Glide SP and MM-GB/SA."

**Corrected.** Those are Pearson R on congeneric series in a different study.
Here the comparable quantity is AUROC on a classification pool, and AUROC 0.58
is not "no signal". The honest statement is: weak but real, roughly the effect
size you would get from a classifier with AUC 0.58, which is below useful
ranking and above chance.

### B3. "The descriptor model (MW + logP + heavy atoms) is a meaningful baseline."

**Refuted inside the matched window.** The descriptor model scores **0.421**,
below chance, while raw logP alone scores 0.507. Fifteen trees at depth six on
three near-constant columns generalise negatively.

This hollows out the gate's own wording: the five-score ensemble "beats the
descriptor model on 8 of 10 seeds", but beating a below-chance model is not
skill. The only informative comparison in the gate is against 4LDE, and that is
lost 10 times out of 10.

The descriptor baseline is still meaningful *outside* the calipers, where
properties vary. Property matching removed the thing the baseline was there to
control for.

### B4. "The measured signal has a noise floor of 0.4–0.7 kcal/mol that no method can beat."

**Held**, and it acquires a second, larger floor — see C2.

### B5. "Beating the five-conformation mean at the top of the list is the value supervised reranking adds."

**Refuted, and this is the largest of the corrections.** The comparison was never
attributable.

On the main validation pool (206 actives / 2,978 DUD-E decoys), scoring with one
property and no model gives:

| Signal | AUROC | EF1% |
|---|---:|---:|
| Crippen logP | **0.738** | **1.94** |
| docking mean, five conformations | **0.719** | **1.94** |
| H-bond donors | 0.643 | 3.40 |
| heavy-atom count | 0.579 | 0.00 |
| molecular weight | 0.538 | 0.00 |

The mean's enrichment of 1.94 is exactly what logP alone achieves, so "the model
doubles EF1% against the mean, 3.9 against 1.9" measured how two rankings split a
shared lipophilicity gradient. The actives have median logP 3.00 and the decoys
1.91, so DUD-E did not match lipophilicity on this target.

A three-descriptor model reaches 0.785 (3-fold, seed 42), 0.790 ± 0.009 (3-fold,
ten seeds) and 0.800 ± 0.005 (5-fold, ten seeds) — above every docking-based
ranking on the same pool, including the per-heavy-atom model.

This also re-reads B3. The descriptor model scoring 0.421 was measured inside the
calipers, where properties are near-constant and the model generalises
negatively. Outside the calipers the same three columns reach 0.80. Both numbers
are correct and they describe opposite ends of the same confound.

---

## C. Claims about FEP

### C1. "FEP is blocked by the absence of measured anchors; only 1 of the 6 regioisomers has a number."

**Corrected on scope, held on the specific case.** True of the six enumerated
regioisomers. False as a claim about the project: `find_adrb2_anchors.py` finds
**7 FEP-ready published series**, of which two are strong:

| Assay | n | span | max perturbation |
|---|---:|---:|---:|
| `CHEMBL1261323` | 46 | 3.85 kcal/mol | 5 heavy atoms |
| `CHEMBL905129` | 26 | 3.57 kcal/mol | 4 heavy atoms |

The anchor problem was solvable by changing which series to test, which is what
was recommended but had not been checked. It is now checked with counts.

### C2. "Even Ki is not interchangeable with EC50."

**Held, and sharpened considerably.** New finding: the same compound's Ki
changes with the radioligand used.

| Compound | Agonist radioligand | Antagonist radioligand | Δ |
|---|---:|---:|---:|
| CHEMBL434 | 8.61 | 6.72 | 2.58 kcal/mol |
| CHEMBL228992 | 8.39 | 6.33 | 2.81 kcal/mol |
| CHEMBL229476 | 6.74 | 5.43 | 1.79 kcal/mol |
| CHEMBL389390 | 5.47 | 4.56 | 1.24 kcal/mol |

CHEMBL434's two values come from **two assays in one document**. The shift is
receptor-state pharmacology, and it is larger than FEP's entire error band. So
the defensible FEP target is ΔΔG inside one assay with one radioligand, and any
benchmark that pools assays is measuring assay definition.

### C3. "The effect size is below the noise floor, so no method could be validated."

**Refuted as a general claim, held for the regioisomers.** The six regioisomers
span 0.546 kcal/mol of Vina score against a 0.4–0.7 noise floor — unverifiable.
`CHEMBL905129` spans 3.57 kcal/mol — verifiable, signal-to-noise 5–9.

### C4. "Six-compound FEP sampling costs 3–4.5 weeks of compute, 21–31 days for replicates."

**Held.** Re-derived from the machine's own benchmark:

```
days per edge = 90 ns / 69.13 ns per day = 1.30
6-compound pilot, 7 edges, 1 replicate = 9.1 days
                                       2 replicates = 18 days
                                       3 replicates = 27 days
```

The earlier 21–31 day band for replicates was right. The single-replicate pilot
is cheaper than stated, at 9 days.

### C5. "The pose gate is the real blocker, not the anchor."

**Held, and unchanged by anything found tonight.** 20 Vina modes on 4LDE, none
passing. The 3SN6 serine pair built by rule rather than from a crystal. The
hydrogens actually written to file put Ser203 at 4.161 Å and 17.2°.

Nothing in the new data touches this. It remains Gate A of
`docs/fep_handoff.md`.

### C6. "Do not run FEP on the six regioisomers."

**Held, with one addition.** The regioisomer set stays a bad test set: one
measured value, five blanks, and a total spread inside the noise band.

Addition: `CHEMBL434` — one of the six — is a member of `CHEMBL3100637` at pKi
8.61, and the other five are 1–2 heavy-atom perturbations away from it. So the
regioisomer question is *one* measured value plus a perturbation map. If
`CHEMBL776` ever gets measured in the same assay, the question becomes
answerable for two of six. It has zero Ki records in ADRB2 today.

---

## D. Findings that were not predicted

### D1. The same-scaffold pool cannot be rescued at any cap.

The pre-registered primary pool tops out at **718 molecules / 7 top-1% slots**
even with 50 negatives per active, because only 51 actives have any
same-scaffold molecule inside the calipers and 667 such negatives exist in
total. This pool can never satisfy its own rule without new docking. Any future
pre-registration that requires same-scaffold matching needs a library sized for
it up front.

### D2. A declared filter produced a false positive.

`CHEMBL3887980` passed all four geometry filters (n = 25, share 0.72, 4 heavy
atoms, span 3.23) and is wrong: its description reads "Beta1-AR Binding Assay:
Beta1-AR binding was done on rat cortical membrane", and its values match
`CHEMBL905129` compound for compound. Automated congenericity filters caught
geometry and missed metadata. The shortlist is not a benchmark until each entry
is read.

### D3. The gate's two criteria disagree on which method wins.

At the top 1% (11 slots), the five-score ensemble places about four actives
while 4LDE places about one — EF 1% of 1.97 against 0.49 — yet their AUROCs are
equal at 0.582 and 0.584. Eleven slots is too few for EF 1% to be stable. EF 5%
and EF 10% are the usable enrichment columns at this pool size, and AUROC is the
usable discrimination column.

### D4. Most of the evaluable pool was already on disk.

The exam used 1,016 matched negatives at the pre-registered cap of five per
active, out of 9,779 available at a cap of 50 — about 90% of the usable pool was
unused. Of the 29,815 docked library non-actives, 3.3% were touched.

---

## E. Net effect on the headline

Before tonight the repository's conclusion was: the learned ranker fails, and
the ranking follows logP.

After tonight:

1. The learned ranker fails, now on an evaluable rule, 0 of 10 seeds against the
   only baseline that still works. **Unchanged.**
2. One conformation is enough. **Unchanged, and stronger.**
3. The ranking does **not** follow logP once logP is controlled. **Changed.**
4. There is a measured series FEP could be scored on. **Changed.**
5. FEP's real prerequisite is the pose gate, which has not moved. **Unchanged.**
6. The main validation pool is separable by logP alone, so its enrichment numbers
   are not attributable to docking. **New**, and it moves the paper's centre of
   gravity from learned reranking to benchmark validity.

## F. What this record is for

Items B5 and C2 are the two that would have been embarrassing to publish: one
says a headline comparison had no signal to compare, the other says a literature
potency is ambiguous at the same order of magnitude as the effects being
measured. Both were found by asking a cheaper question than the paper had been
asking — score the pool with one property, and read the assay before trusting the
number.
