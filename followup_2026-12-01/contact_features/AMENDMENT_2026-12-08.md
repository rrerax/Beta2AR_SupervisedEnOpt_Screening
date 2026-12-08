# Amendment 1 to the pilot protocol, 8 December 2026

Written while the docking in Stage A is still running, and before any metric from
this pilot has been computed. It records a throughput measurement that invalidates
a cost estimate in the original protocol.

## What the original protocol assumed

`pilot_protocol.py` states:

> *"200 ligands x 5 conformations = 1,000 docking runs, which is about 1-2 days on
> the hardware measured in the turkey MD work ... so 1,000 runs is a few hours."*

That sentence mixed two different bottlenecks: membrane MD throughput was quoted
(69 ns/day) as if it constrained docking. It does not.

## What was measured

A three-ligand smoke test (15 runs, 6 threads) completed in 270 s, giving
**about 108 s per Vina run** on this machine for these boxes. The boxes are
23.5–27.6 Å on a side against receptors of 4,259 heavy atoms, at exhaustiveness 4,
with ligands of up to ten rotatable bonds.

Arithmetic on the measured value:

```
1,000 runs / 12 threads x 108 s = 9,000 s = 150 minutes
```

So Stage A as originally sized is **2.5 hours of wall clock**, not "a few hours"
in the loose sense, and it cannot finish inside the session that started it.

## What is not changed

- The panel draw: 100 actives and 100 matched negatives, seed 20261208, from the
  cap-50 caliper-matched pool. That is already written and committed.
- The four models, the ten outer seeds, the five folds, and the pass rule. None of
  them depend on how long the docking takes.
- The ligand preparation and docking settings, which were copied from
  `configs/beta2ar_screen.yml` so the new scores are comparable with the stored
  matrix.

## What is added

**Run in progress, to be resumed rather than restarted.** `dock_pilot.py` writes
each pose as it completes, so re-running it skips nothing but also loses nothing:
the surviving poses stay on disk and the score table is written at the end.

If the full 1,000 runs are not completed, the comparison must not be run on a
partial panel. A panel missing some ligands or some conformations breaks the
per-ligand score vector, and the resulting AUROC would describe a different pool
than the one that was declared.

## Recorded correction to the cost model

| Claim | Status |
|---|---|
| 108 s per run | **measured**, three ligands, six threads |
| 1,000 runs in 1–2 days | **overestimated**; 2.5 h on twelve threads |
| Membrane MD throughput predicts docking throughput | **wrong**, they are unrelated bottlenecks |
| Panel draw is fixed | unchanged |
| Pass rule is fixed | unchanged |

## Reproduction of the stored matrix

The smoke test also compared the 15 new scores against the stored matrix for the
same ligand and conformation:

| Quantity | Value |
|---|---:|
| Overlapping runs | 15 |
| Median absolute difference | **0.170 kcal/mol** |
| Fraction within 0.1 kcal/mol | 0.33 |
| Mean signed difference | +0.041 |

The settings and seed are identical to the original run, so the difference is
ligand preparation: this pilot uses RDKit ETKDGv3 plus meeko, while the original
used the same embedding but an OpenBabel-to-PDBQT route with Gasteiger charges.

**Consequence for the pilot:** the new scores are a different scoring realisation,
not a reproduction. This is acceptable for comparing feature *sets* on the same
poses, because every model sees the same new scores. It does mean the pilot's
absolute AUROC must not be compared with the stored-matrix AUROC from December.
That comparison would confound the feature set with the preparation pipeline.

This is recorded before the numbers are seen.
