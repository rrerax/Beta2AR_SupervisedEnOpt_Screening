# FEP handoff: what has to be true before a relative free-energy calculation is worth starting

Written 1 December 2026, after the runs in `followup_2026-12-01/`. Every number
below is either measured on this machine or taken from a cited source. Where a
number is an estimate, it says so and shows the arithmetic.

## 1. The five prerequisites

A relative binding free-energy calculation (FEP ΔΔG) answers exactly one
question: *within one congeneric series, in one binding mode, how much does
binding change when substituent A becomes substituent B.* It is not a screening
method and it does not replace docking. Five things have to be true before it
returns anything interpretable.

| # | Prerequisite | Why | Status |
|---|---|---|---|
| 1 | **One binding mode for the whole series** | the thermodynamic cycle assumes A and B are perturbed inside the same pose; a wrong pose still produces a number, and cycle closure will not flag it | **FAILING** |
| 2 | **A measured series from one assay** | FEP returns relative values; the values need an anchor and a spread larger than the noise floor | **now satisfiable** |
| 3 | **Perturbations within the validated range** | beyond ~10 heavy atoms the free-energy estimator stops converging | satisfiable |
| 4 | **Credible protonation and water network** | for GPCRs, omitting crystallographic waters has been reported to break FEP outright | **not attempted** |
| 5 | **Compute** | 90 ns per perturbation pair in a membrane system | **marginal** |

Only #2 and #3 went from red to green this week. #1 is still the blocker, and it
is the same blocker the docking repository already recorded.

## 2. What changed on 1 December

### #2 is no longer the blocker

`fep_anchors_2026-12-01/` finds seven published β2-AR series that meet four
declared geometry filters. The two usable ones:

| Assay | n | pKi span | Max perturbation | Max edge ΔΔG |
|---|---:|---:|---:|---:|
| `CHEMBL1261323` | 46 | 3.85 kcal/mol | 5 heavy atoms | 2.58 kcal/mol |
| `CHEMBL905129` | 26 | 3.57 kcal/mol | 4 heavy atoms | 2.59 kcal/mol |

A span of 3.6–3.9 kcal/mol against an experimental noise floor of 0.4–0.7
kcal/mol gives a signal-to-noise of 5–9. That is enough to *validate* a method.
The six-enumerated-regioisomer set is not: it has one measured value
(CHEMBL434, pKi 8.61) and five blanks, over a total Vina spread of 0.546
kcal/mol, which is inside the noise band.

### The earlier objection about the noise floor was too broad

The claim "the effect size is below the noise floor, so no method can be
validated" is true of the six regioisomers and false of `CHEMBL905129`. The
mistake was treating the six regioisomers as the only available test set.

### A new objection appeared, and it is sharper

The same compound's Ki differs between assays:

| Compound | Agonist radioligand | Antagonist radioligand | Δ |
|---|---:|---:|---:|
| CHEMBL434 | 8.61 | 6.72 | **1.89 log = 2.58 kcal/mol** |
| CHEMBL228992 | 8.39 | 6.33 | 2.06 log = 2.81 kcal/mol |
| CHEMBL229476 | 6.74 | 5.43 | 1.31 log = 1.79 kcal/mol |
| CHEMBL389390 | 5.47 | 4.56 | 0.91 log = 1.24 kcal/mol |

The first two rows come from **two assays in one document** (`CHEMBL3097992`).

So for β2 agonists, absolute Ki is a function of which receptor state the
radioligand selects, and the spread between states exceeds FEP's whole reported
error. This does not invalidate FEP, but it does mean **the only defensible
target is ΔΔG inside a single assay**, and it means any benchmark that pools
assays is measuring assay definition, not method skill.

## 3. What the compute actually is

Measured on this machine, from `md_runs/2y03_isoprenaline/run_plan.json`:

| Quantity | Measured value |
|---|---|
| GPU | NVIDIA GeForce GTX 1660 Ti, 6 GB, compute 7.5 |
| CPU / RAM | i7-9750H, 6c/12t, 31.9 GB |
| Membrane system size | 73,823 atoms (β1-AR + POPC + TIP3P) |
| **Throughput** | **69.13 ns/day** |
| Verified force field stack | amber14 ff14SB + lipid17 + tip3p + openff-2.2.1 + GNN-AM1BCC charges |
| Free disk | C: 138 GB, **D: 35.4 GB**, E: 362.5 GB |

At 90 ns per perturbation pair:

```
days per edge  = 90 / 69.13 = 1.30
```

| Scope | Edges (incl. closure) | 1 replicate | 2 replicates |
|---|---:|---:|---:|
| 6-compound pilot | 7 | **9 days** | 18 days |
| 10-compound subset | 12 | 16 days | 31 days |
| `CHEMBL905129` full (26) | 33 | 43 days | 86 days |
| `CHEMBL1261323` full (46) | 57 | 74 days | 148 days |

The full series are not worth attempting. **A 6-compound pilot is 9 days of
wall clock on one card**, and that is the only sensible entry point.

`D:` cannot hold the output. Write to `E:`.

## 4. Software cost

Not installed: no conda, no GROMACS, no PLUMED, no OpenMM on either Python. The
existing membrane runs used OpenMM from somewhere that is no longer on PATH.

| Step | Effort | Note |
|---|---|---|
| WSL2 + CUDA passthrough | 1–2 days | OpenFE/perses do not support native Windows |
| conda + openfe + openmm + openff | 1 day | |
| First toy system through the pipeline | 1–2 days | the alanine dipeptide experience in `md_runs/diala_wtmetad` transfers |
| **Alternative:** hand-rolled alchemical FEP on OpenMM | 2–3 weeks | the repo already uses `CustomCVForce` for metadynamics, so this is feasible, but the softcore and lambda schedule are where it goes wrong. Not recommended as a first attempt. |

## 5. Go / no-go gates

Run these in order. Stop at the first failure.

### Gate A — pose. Do not skip this.

A single ligand, one receptor, three orthosteric contacts held simultaneously
under the rule already in the repo: H···acceptor ≤ 2.5 Å, donor–H···acceptor
≥ 120°.

Current state: **failed**. 20 Vina modes on 4LDE, none pass
(`pose_gate_2026-10-17`). The 3SN6 serine pair was built by the rule rather than
taken from a crystal, and the hydrogens actually written to
`3sn6_orciprenaline.pdb` put the Ser203 contact at 4.161 Å and 17.2°
(`followup_2026-10-16/README.md`).

Suggested route, and it is not more docking: take the best Vina mode, rebuild
the water network in the orthosteric pocket, and relax with restrained MD. The
pose question is a sampling question and docking has already been pushed to its
limit here.

### Gate B — one series, one assay, one radioligand

Pick `CHEMBL905129` or `CHEMBL1261323`. Confirm from the source paper that the
assay used one radioligand throughout. Do not mix `CHEMBL3100637` and
`CHEMBL3100638`.

### Gate C — 6-compound pilot

Choose six compounds from the chosen series that span at least 2.5 log units and
whose pairwise perturbations stay under 6 heavy atoms. Score them blind, then
unseal.

Pass criterion, declared before running: **RMSE ≤ 1.5 kcal/mol and Spearman
ρ ≥ 0.6 on the pilot pairs.** FEP's published envelope is 1.1 kcal/mol
(retrospective, soluble proteins) to 1.67 kcal/mol (prospective, real projects),
so 1.5 is the honest bar for a first membrane attempt.

If the pilot fails, the conclusion is about *this* receptor and *this* pose, not
about FEP, and it is publishable either way.

## 6. The trap to avoid

Do not run FEP on the six enumerated regioisomers.

They will produce five ΔΔG values with small error bars, and nothing will
contradict them, because five of the six have no measured affinity at all. A
result that cannot be wrong is not a result. The regioisomer set is a good
*design*, and a bad *test set*.

## 7. Ordered next actions

| Order | Action | Effort | Blocks |
|---|---|---|---|
| 1 | Gate A: pose via restrained MD + rebuilt water network | 2–3 weeks | everything |
| 2 | Read the source paper for the chosen assay, confirm one radioligand | half a day | Gate B |
| 3 | WSL2 + openfe environment, one toy system end to end | 3–5 days | Gate C |
| 4 | Six-compound blind pilot | 9 days wall clock | the verdict |
| 5 | Only if the pilot passes: extend to 10–12 compounds | 16 days | |

Total to a defensible verdict: **about 5–6 weeks**, of which 9 days is compute.

## 8. What this document does not claim

- It does not claim FEP is the right next step. Gate A has been failing for two
  weeks across five separate attempts, and that is evidence about the receptor
  pocket, not about FEP.
- It does not claim the pilot will pass. Membrane proteins are the hard case: a
  226-pair, 8-GPCR benchmark reports overall R² 0.61 and RMSE 0.94 kcal/mol,
  but per-target R² from 0.14 to 0.84. β2 could land anywhere in that range.
- It does not claim the earlier cost estimate was right. It was wrong by orders
  of magnitude in one direction and accidentally close in another; see
  `docs/calibration_2026-12-01.md`.
