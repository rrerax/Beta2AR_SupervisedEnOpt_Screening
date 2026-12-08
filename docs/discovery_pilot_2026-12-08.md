# A result this project can accept, and can walk out of

2026-12-08

## 0. The line being crossed

Everything in this repository so far has been triage work: it asks whether a
ranking is better than another ranking. Discovery asks a different question:

> are these specific molecules, that I can buy and that nobody has assayed
> against β2, predicted to bind, and what is the cheapest way to be wrong?

A triage result is a number. A discovery result is a shortlist with a
falsifiable claim attached and a price tag. The two are not the same deliverable
and the second one does not follow from the first.

## 1. What "acceptable" means, stated before the work

Four criteria. A candidate that misses any one of them is not a discovery
candidate, whatever its score.

1. **Buyable.** A catalogue number exists at a supplier. A molecule nobody sells
   cannot be assayed by this project at all.
2. **Untested against β2.** Not present in ChEMBL as a β2-AR ligand. If it is
   already known, ordering it produces no new information.
3. **Chemically credible.** PAINS/Brenk clean, drug-like window, and carrying
   the basic amine that every known β2 ligand uses to reach Asp113.
4. **Falsifiable at a stated price.** One named assay, one concentration, one
   pass rule, and a known cost. If the test cannot be described in three
   sentences, the claim is not ready.

## 2. What the current leaderboard can do, measured

The archived top 200 was run through criteria 1–3. Loss is reported at every
step rather than at the end, because the step where it collapses is the finding.

| filter | top 200 | full 30,000 library |
|---|---:|---:|
| parsed | 200 | 30,000 |
| property window (MW 250–450, cLogP 0.5–4.5, TPSA 20–110, HBD ≤ 3) | 70 | 12,525 |
| PAINS/Brenk clean | 45 | 7,317 |
| has a basic amine | 23 | 3,668 |
| novel vs the 206 actives (Tanimoto < 0.4) | 23 | — |
| **purchasable** | **0 / 23** | **0 / 3,664 resolved** |

Method note: the top-200 alert count is 90/200 PAINS or Brenk flagged, matching
the existing chemical review exactly, so this audit agrees with the October one.

**The collapse is at purchasability, and it is total.** All 23 survivors were
checked against PubChem's chemical-vendor record; 22 return no vendor section
and 1 returns the section with a false flag. The method was checked first on
aspirin and propranolol, which return true, so a zero here is a real zero rather
than a broken parser.

The full-library sweep extends it: of the 3,668 cascade survivors, **3,664 were
resolved and none has a supplier** (2,894 return no vendor section, 770 return it
with a false flag). The remaining 4 are network errors, not negative results — a
failed lookup is not evidence of anything, so they are counted separately rather
than folded into the zero. The defensible statement is "0 of 3,664, with 4
outstanding", and 4 cannot change the conclusion.

The cause is structural, not a mistake in the screen: `source` is
`ChEMBL37_chemreps` for all 30,000 rows. These are compounds someone already
made for a paper, not catalogue stock. The repository has said this before —
the top 200 "is an archived table, not a purchase list" — and this audit is the
measurement behind that sentence.

**Consequence.** No amount of further scoring, feature engineering, or model
capacity will turn this library into a discovery list. The blocker is upstream
of the model.

## 3. A selector the ensemble actually earns

This is the one new positive measurement, and it is small.

The repository's standing conclusion is that averaging the five conformations
does not beat 4LDE alone. That conclusion is about the **mean**. A mean lets one
very good conformation carry four poor ones. A consensus rule does not, and it
had not been tested.

Regression check first: the published baselines are reproduced exactly on the
same pool (203 actives / 993 negatives), which is what makes the new rows
readable.

| selector | AUROC | EF 1% | EF 5% | EF 10% | actives in top 20 | in top 50 |
|---|---:|---:|---:|---:|---:|---:|
| oriented five-conf mean (published) | 0.5527 | 0.00 | 0.59 | 1.18 | 1 | 5 |
| 4LDE alone (published best single) | 0.5835 | 0.49 | 1.18 | 1.33 | 2 | 10 |
| **consensus: minimum across the five** | **0.5805** | **0.98** | **1.47** | **1.47** | 2 | **13** |
| consensus: worst percentile rank | 0.5805 | 0.00 | 0.88 | 1.03 | 1 | 7 |
| consensus: count of conformations in top 5% | 0.4996 | 0.00 | 0.79 | 1.08 | 1 | 7 |

Paired bootstrap, 2,000 resamples over molecules:

- ΔAUROC against 4LDE alone: **−0.003, 95% CI [−0.024, +0.018]**. A tie.
- Δ actives in the top 50: **+2.9, 95% CI [−4.0, +10.0]**, P(>0) = 0.76.

So the honest reading is: **the ensemble does not make the ranking better, it
makes the list better-shaped.** The min-across-conformations rule ties 4LDE on
AUROC and is directionally better at list size 50, without reaching significance
at 203 actives. That is a hypothesis worth carrying forward, not a result.

**Two practical readings, both load-bearing for discovery:**

1. **The very top of the list is not enriched.** 2 actives in the top 20 is 10%,
   against a 17% base rate in this pool. Every selector examined is worse than
   chance at the top 20 and better than chance by the top 50. A "take the top 5"
   purchase list is therefore the worst possible size to buy.
2. **Enrichment lives at list size ≈ 50.** That is also the realistic size of an
   assay panel, so it is the size worth designing for.

## 4. The three changes that turn this into discovery

| | now | for discovery | why |
|---|---|---|---|
| library | ChEMBL37 chemreps (literature compounds) | vendor catalogue, in stock | purchasability is 0% now |
| selector | oriented five-conf mean | consensus min across conformations | the mean is empty at the top; the min is the only one that reaches EF 1.5 at 50 |
| read-out | AUROC on a curated pool | one binding assay on a purchased panel | the only thing that can move a claim from "ranked" to "binds" |

Only the first change is expensive. It is also the only one that cannot be
substituted away.

## 5. What the pilot would actually cost

A candidate panel of 50, screened once:

| item | quantity | unit | total |
|---|---|---|---|
| compounds, 5–10 mg from a catalogue house | 50 | ~$50–150 | $2,500–7,500 |
| β2-AR radioligand displacement, single concentration | 50 | ~$100–300 | $5,000–15,000 |
| **total** | | | **~$8,000–22,000** |

A smaller version, which is what "playful" should mean here:

| item | quantity | total |
|---|---|---|
| 10 compounds | 10 | ~$500–1,500 |
| single-concentration screen at 10 µM | 10 | ~$1,000–3,000 |
| **total** | | **~$1,500–4,500** |

At n = 10 a hit rate cannot be estimated, but a **specific molecule can be shown
to bind or not bind**. That is the difference between this project and everyone
comparing AUROCs: one of them produced a molecule that was put in a well.

## 6. The claim, written as it would be tested

> Of 50 purchasable, PAINS-clean, β2-novel molecules ranked by worst-conformation
> consensus, the top 50 are predicted to contain β2 binders at above the 0.5%
> rate of a random library, with the leading candidates engaging the Asp113
> ion pair and the Ser203/Ser207 hydrogen-bond triad.

Two things this claim deliberately does not say: how many, and how tight.
Neither is estimable at this sample size, and claiming either would repeat the
error this repository already corrected once.

## 7. What was measured tonight

- `audit_discovery_readiness.py` — the filter cascade above; `audit_top200.csv`,
  `audit_library.csv`.
- `check_purchasable.py` — PubChem vendor check, validated on aspirin and
  propranolol; 0/23 on the leaderboard survivors, 0 of 3,664 resolved on the
  full-library sweep.
- `retry_failed_purchasable.py` — refetched the 1,291 lookups PubChem dropped
  under load, over POST at low concurrency. 1,287 returned a verdict; 4 came back
  as network errors and are recorded as outstanding rather than as negatives.
- `consensus_selector.py` — the five selectors, with the published baselines
  reproducing exactly; `consensus_selector.csv`.

## 8. The decision this leaves open

Three defensible places to stop, in order of cost:

1. **Stop at the mechanism result.** Write up "the ensemble's payoff is at list
   size 50, not at the top, and the mean was the wrong way to use it". Zero
   further cost. Still a methods paper, not discovery.
2. **Stop at the shortlist.** Swap in a vendor catalogue, run the cascade, ship
   50 purchasable compounds with prediction cards and the price in section 5.
   Costs compute time only. This is the largest result obtainable without money.
3. **Buy ten and test them.** The only version where the word discovery is
   literally true.
