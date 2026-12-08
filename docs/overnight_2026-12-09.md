# 2026-12-09 overnight: what was produced, and what needs a decision

Written 03:00. One decision needed, at the end.

## Three artifacts, independent of each other

| artifact | what it is | record |
|---|---|---|
| **Pilot verdict: pass** | 44 contact features beat five docking scores and three descriptors on the pre-registered rule | `docs/pilot_result_2026-12-09.md` |
| **A purchase panel** | 50 orderable Enamine compounds, 45 scaffolds, one with a testable structural claim | `docs/purchase_panel_2026-12-08.md`, `.html` |
| **A transfer that failed** | the contact model cannot be moved from the pilot library to the panel | `docs/pilot_result_2026-12-09.md`, §"Why this result cannot be applied" |

Any one of these can fail without affecting the other two.

## 1. The pilot passed

| model | AUROC | EF 5% |
|---|---:|---:|
| B1 five docking scores | 0.611 | 1.50 |
| **B2 44 contact features** | **0.840** | **1.92** |
| B3 combined | 0.834 | 1.96 |
| B4 MW + logP + heavy atoms | 0.384 | 0.50 |

10 of 10 seeds on both P1 and P2. 1,000 of 1,000 docking runs succeeded in 5.7 h.

**Three qualifications, all in the document:**

- **B4's 0.384 is the pool, not a finding.** Properties are matched to within 0.009 logP units (p = 0.956), so a descriptor model has nothing to learn. P2 was passed against a baseline this pool makes almost impossible to win.
- **About 0.76 of the 0.840 is one feature.** `p_ASP113` alone gives 0.757. The other 43 features add 0.08.
- **The controls needed a correction first.** Within-scaffold permutation appeared to destroy the result (null 0.838 vs real 0.840) but was measuring itself — 150 of 200 molecules sit on their own scaffold. The valid controls reject the null: global max 0.618, scaffold-block max 0.695.

**What makes it believable rather than merely significant:** seven of the nine β2 pharmacophore features tested are among the fifteen most discriminating, and the top ones are the known determinants — Asp113 polar contact (p = 1.4e-10), Ser203 (1.0e-08), Ser207 (2.6e-07).

## 2. The purchase panel

0 of 23 chemically eligible ChEMBL leaderboard molecules are purchasable, so the library was swapped for the Enamine GPCR catalogue already in the repository. 14,586 docked → 1,713 pass the cascade → 50 chosen at ≤2 per scaffold.

**`Z46204314`** (316.4 Da, cLogP 1.17, catalogue stock) reproduces the full agonist triad — Asp113, Ser203, Ser207 — in **three of five** receptor conformations. Poses already on disk, zero new docking.

All 250 panel poses pass PoseBusters, verified sensitive by stretching one pose threefold (five tests fail). The concern that ligand-efficiency ranking would select small molecules crushed into the pocket did not materialise.

## 3. The transfer that failed

Rescoring the panel with the contact model produced a ranking with Spearman **0.104** against the docking order, and dropped the triad molecule from rank 13 to **45 of 50**.

Cause: the model's largest weight (+1.63) sits on `hydrophobic_fraction`, which is also the feature that shifts most between the libraries — pilot mean 0.431, panel mean 0.508, about one SD. The model learned "less hydrophobic means active" and the panel is systematically more hydrophobic, so it penalises the whole panel and ranks within it by that penalty.

**The panel keeps its docking-based ordering.** The triad analysis is unaffected — it is a geometric test, not a model.

This is the December error in a new costume, caught before it changed anything.

## 4. Two smaller records

- **Docking is not reproducible to the last decimal.** Repeated runs of the same ligand differ by 0.164 kcal/mol at the median, only 36% within 0.1. Any future claim that one ligand outscores another by 0.2 kcal/mol is below the resolution of the method.
- **The 15,920 figure belongs to the DUD-E set**, not to the cap-50 library pool (32,815). The distinction decides what to run next.

## 5. The one decision

**Extend to the DUD-E validation set?**

| | |
|---|---|
| input | 3,184 ligands × 5 conformations |
| runs needed | **15,420** (500 already on disk from the pilot) |
| time at 4 threads | **~88 h (3.7 d)** |
| cost | zero money, days of machine time |
| script | `dock_full_run.py`, written and smoke-tested, **not started** |
| what it buys | the only pool where beating the descriptors means anything, since logP alone reaches 0.738 there |

If yes, one command starts it and it resumes after any interruption.

## 6. Still running

Nothing. The PubChem refetch finished at 04:00: of the 1,291 lookups that dropped
under load, 1,287 returned a verdict and 4 came back as network errors. The
full-library result is therefore **0 purchasable out of 3,664 resolved**, with 4
outstanding — the sweep is complete and the zero is not an artefact of the outage.

GitHub is in sync; the intermittent `github.com:443` resets between 01:00 and 03:00
cleared.
