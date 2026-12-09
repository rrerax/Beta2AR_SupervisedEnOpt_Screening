# 2026-12-09 overnight: what was produced, and what needs a decision

Written 03:00. One decision needed, at the end.

## Three artifacts, independent of each other

| artifact | what it is | record |
|---|---|---|
| **Pilot verdict: pass** | 44 contact features beat five docking scores and three descriptors on the pre-registered rule | `docs/pilot_result_2026-12-09.md` |
| **A purchase panel** | 50 orderable Enamine compounds, 45 scaffolds, one with a testable structural claim | `docs/purchase_panel_2026-12-08.md`, `.html` |
| **A transfer that failed** | the contact model cannot be moved from the pilot library to the panel | `docs/pilot_result_2026-12-09.md`, §"Why this result cannot be applied" |

Any one of these can fail without affecting the other two.

## 1. The pilot passed, with one effective feature

| model | AUROC | EF 5% |
|---|---:|---:|
| B1 five docking scores | 0.611 | 1.50 |
| **B2 44 contact features** | **0.840** | **1.92** |
| B3 combined | 0.834 | 1.96 |
| B4 MW + logP + heavy atoms | 0.384 | 0.50 |

10 of 10 seeds on both P1 and P2. 1,000 of 1,000 docking runs succeeded in 5.7 h.

**Then attribution found two things that change the reading, not the verdict.**

**The panel was not matched on the pharmacophore.** All 100 actives carry a basic amine, only 54 of 100 negatives do (Fisher p = 3e-17), so the amine flag alone gives AUROC 0.730. Restricted to the 154 amine carriers: 44 features **0.7685**, `p_ASP113` alone **0.7650**. Gap 0.0035, inside the noise. Decomposition: 0.730 from having an amine, +0.04 from placing it on Asp113, ≈0.00 from everything else.

**Leave-one-out agrees**: removing any of 29 of 44 features helps or does nothing. The largest contributor is not a contact but `hydrophobic_fraction` (−0.045) — also the feature that broke the cross-library transfer.

**The hand list is validated but incomplete**: ANOVA puts ASP113 first, then **PHE290**, which was never hand-picked and is the best starting feature. TRP109 has no signal.

**Consequence: the extension needs a different panel, not a bigger one.** A bigger pool would spend most of its AUROC re-measuring a ligand property that needs no docking. Negatives must carry an amine and fail to place it on Asp113.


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

**Do not run the extension as specified.** Attribution showed it would spend most of its AUROC re-measuring a ligand property.

| option | what it answers | cost |
|---|---|---|
| **Ship the single-feature finding** | "whether the amine reaches Asp113" predicts at 0.765 within amine carriers, and 43 other features add nothing | zero |
| **Rebuild the panel amine-matched, then extend** | the contact hypothesis on a pool that can actually test it | panel work + docking |
| Extend as originally specified | ~0.73 of the result would be a ligand property, no docking required | 88 h, low value |

The middle option is the one worth 88 hours. It needs negatives that carry a basic amine and fail to place it on Asp113 — a harder set to assemble, and the only version that tests contacts rather than pharmacology.

`dock_full_run.py` is written and smoke-tested, and would need its panel replaced before it means anything. Nothing is started.

## 6. Still running

Nothing. All background work is complete.

GitHub is in sync; the intermittent `github.com:443` resets between 01:00 and 03:00
cleared.
