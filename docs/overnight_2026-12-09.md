# 2026-12-09 overnight: what was produced, and what needs a decision

Written 03:00. One decision needed, at the end.

## Three artifacts, independent of each other

| artifact | what it is | record |
|---|---|---|
| **Pilot verdict: pass** | 44 contact features beat five docking scores and three descriptors on the pre-registered rule | `docs/pilot_result_2026-12-09.md` |
| **A purchase panel** | 50 orderable Enamine compounds, 45 scaffolds, one with a testable structural claim | `docs/purchase_panel_2026-12-08.md`, `.html` |
| **A transfer that failed** | the contact model cannot be moved from the pilot library to the panel | `docs/pilot_result_2026-12-09.md`, §"Why this result cannot be applied" |

Any one of these can fail without affecting the other two.

## 1. The pilot passed, and the pass was the confound

| model | full panel (200) | **amine-matched (154)** |
|---|---:|---:|
| B1 five docking scores | 0.611 | **0.7685** |
| B2 44 contact features | 0.840 | **0.7685** |
| `p_ASP113` alone | 0.744 | 0.7650 |
| three descriptors | 0.384 | 0.4329 |
| amine flag alone | **0.711** | — |

10 of 10 seeds on both P1 and P2, 1,000 of 1,000 docking runs. Then the panel turned out to be unmatched on the pharmacophore: **all 100 actives carry a basic amine, 54 of 100 negatives do** (Fisher p = 3e-17). On the 154 molecules that all carry one, contacts and docking scores land on **the same number, 0.7685, to four decimals.**

**Contact minus docking: +0.0000.** The pilot's entire margin was the confound.

**What survives:** `p_ASP113` is real within amine carriers (Fisher p = 1e-4) and is essentially all of both models' 0.7685. Removing any of 29 of 44 features helps or does nothing. The hand list is validated on five of six residues, with PHE290 second overall and never hand-picked. TRP109 has no signal.

**One reversal worth keeping:** the five docking scores reach 0.7685 once the confound is gone, up from 0.611. The December reading that they carried nothing was measured on a confounded pool too.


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
| **Ship the corrected finding** | docking and contacts both carry the Asp113 bit at 0.7685 and neither exceeds it; the amine must be matched or it dominates | zero |
| **Rebuild the panel amine-matched, then extend** | whether contacts beat scores when the ligand-side pharmacophore is held constant — the only version that tests the hypothesis | panel work + docking |
| Extend as originally specified | ~0.85 of the result would be re-measuring a ligand property | 88 h, near-zero value |

The middle option is the only one worth 88 hours. It needs negatives that carry a basic amine and fail to place it on Asp113.

`dock_full_run.py` is written and smoke-tested, and would need its panel replaced before it means anything. Nothing is started.

## 6. Still running

Nothing. All background work is complete.

GitHub is in sync; the intermittent `github.com:443` resets between 01:00 and 03:00
cleared.
