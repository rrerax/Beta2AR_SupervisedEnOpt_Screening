# Project Index

This index lists the files needed to review or rerun the β2-AR supervised EnOpt screening project.

Conclusion: after logP is controlled, the five-score model does not stably beat molecular weight, logP, and heavy-atom count. If a docking score must be given, use the oriented five-conformation mean. That mean follows logP and misses the classic phenylethanolamines.

**Revision, 9 December 2026, second pass — one effective feature, and an unmatched pharmacophore.** Attribution and a confound check changed what the pilot's number means, not whether it passed. Record: `docs/pilot_result_2026-12-09.md`.

1. **The panel was not matched on the pharmacophore.** All 100 actives carry a basic amine; only 54 of 100 negatives do (Fisher p = 3e-17), so the amine flag alone reaches AUROC 0.730 with no structure. Restricted to the 154 amine carriers, the 44-feature model gives **0.7685** and `p_ASP113` alone gives **0.7650** — a gap of 0.0035 inside the noise. The honest decomposition is 0.730 from having an amine, +0.04 from placing it on Asp113, ≈0.00 from the other 43 features.
2. **Leave-one-out: removing any of 29 of the 44 features helps or does nothing.** The largest contributor is not a contact at all but `hydrophobic_fraction` (−0.045), which is also the feature that broke the cross-library transfer.
3. **The hand-picked residue list is validated but incomplete.** ANOVA ranks ASP113 first as expected, and PHE290 second — PHE290 was never on the hand list and is the best single starting feature. TRP109 returns no signal while carrying weight.
4. **Consequence for the extension: it needs a different panel, not a bigger one.** A larger pool would spend most of its AUROC re-measuring a ligand property that requires no docking. Negatives must be matched on the pharmacophore — molecules that carry an amine and fail to place it on Asp113.

The pre-registered verdict stands: 0.7685 still beats the five docking scores at 0.611 and three descriptors at 0.433 on the matched subset.

**Revision, 9 December 2026, first pass — the pilot result.** The pre-registered pilot ran to completion: 1,000 of 1,000 docking runs, then the four-model comparison against a rule fixed on 8 December before any pose existed. **Verdict: pass.** The 44-feature contact description reaches AUROC **0.840** against **0.611** for the five docking scores and **0.384** for three descriptors, beating both on 10 of 10 seeds. Two independent checks were then run: the mean was already the correct aggregation across conformations, and the contact model's score is decorrelated from logP (ρ = −0.014) where the docking score is not (+0.502). See the second pass above for what the attribution did to the interpretation.

**Revision, 1 December 2026.** The matched exam was rerun with the pre-registered rule unchanged, in a pool large enough to carry it. Record: `followup_2026-12-01/exam_evaluable_2026-12-01`. Four results:

1. The five-score ensemble still fails, now on an evaluable top-1% count (11 molecules, minimum 10). It beats the 4LDE score alone on **0 of 10 seeds** (AUROC 0.582 against 0.584). One conformation is enough.
2. The descriptor model is **below chance** in the matched pool (AUROC 0.421), so "beats the descriptor model" is not evidence of skill. The informative comparison is against 4LDE, and that is lost.
3. The phrase "the mean follows logP" is **too strong**. Inside the calipers raw logP falls to AUROC 0.507, i.e. chance, while the 4LDE score holds 0.584. The score is inflated by lipophilicity outside the matched window and carries a weak independent signal inside it.
4. **The original validation pool cannot attribute anything to docking.** Measured after the other three: on the 206 / 2,978 pool, Crippen logP alone reaches AUROC **0.738** and top-1% enrichment **1.94**, against **0.719** and **1.94** for the five-conformation docking mean, and a three-descriptor model reaches 0.785–0.800. The pool is separable by lipophilicity, so the earlier "doubles top-1% enrichment" was arithmetically right and attributively empty.

Full accounting, including every claim that did not survive, is in `docs/calibration_2026-12-01.md`.

The five-score ranker is not trained again. Equilibration and free energy are not started from the current Ser203–Ser207 pose or from `popc_3sn6_deposit_min.pdb`. The heavy-atom top 200 listed below is an archived table, not a purchase list. Numbers such as AUROC 0.696 and 0.751 are the record from before the logP window. They are not this conclusion.

The matched exam was run on 22 October 2026 and did not pass. Same-scaffold library negatives cover 40 actives and 138 negatives, and the property-matched DUD-E pool covers 141 actives and 561 decoys. Both top 1% counts are below the pre-registered minimum of 10, so representation docking was not started. The record is `followup_2026-10-16/exam_2026-10-22`. Without a property, PAINS, and purchasability filter before docking, plus a small prospective assay of rule-passing molecules together with property-matched negatives, this repository supports a method boundary, not an activity list.

On 1 December 2026 the same exam was rerun in `followup_2026-12-01/exam_evaluable_2026-12-01` with every constant unchanged and one additional negative pool, `library_property_matched`, built from library non-actives that were already docked. That pool is evaluable (203 actives, 993 negatives, top-1% of 11) and the rule now returns a verdict instead of an arithmetic stop. See the revision note above. The pre-registered same-scaffold pool still cannot be evaluable at any cap: only 51 actives have a same-scaffold caliper match and 667 such negatives exist in total, so it tops out at 718 molecules.

**Defect fixed, 3 December 2026.** The Stage-2 consensus baselines in `docs/final_run_summary.md` were computed with the Vina score orientation inverted, so they were reported below chance (0.4133 for the mean, 0.4667 for the best) when the correct values are **0.5867** and **0.5333**. The two pairs sum to one, which is the signature of a pure sign flip. `scripts/06_train_supervised_enopt.py` is fixed, and `followup_2026-12-01/exam_evaluable_2026-12-01/recompute_stage2_baselines.py` rewrote the two baseline rows in `results/supervised_enopt/enopt_supervised_metrics.csv`. The learned model was unaffected (XGBoost infers the sign), and Stage 3 onward already used the negated form, so no later result changes. The practical effect is that the Stage-2 margin is 0.08 rather than 0.25, which weakens Stage 2 further rather than rescuing it.

On 26 October 2026 the same Vina protocol was repeated with basic aliphatic amines protonated at pH 7.4. CHEMBL776 ranks 14,360 and CHEMBL434 ranks 14,362 of 14,586. The oriented five-conformation mean still follows Crippen logP (Spearman 0.445). The neutral-amine input does not account for that back rank. No model was trained. The public score table is `followup_2026-10-16/gpr53_2026-10-26/amine_five_scores.csv`, and the read is `followup_2026-10-16/gpr53_2026-10-26/amine_screen_read.json`. Supplier structures stay outside this repository. The five receptor files are `data/raw/receptors` and `data/processed/receptors`.

Allowing Ser203 and Ser207 to move during Vina search on 3SN6 does not give CHEMBL434 or CHEMBL776 all three hydrogen bonds in one pose. Twelve property-matched library molecules were the negatives. The calipers were not widened. The record is `followup_2026-10-16/flex_ser203_207_2026-10-26`.

Scoring the manual three-contact orciprenaline pose, without a new search, gives −4.376 kcal/mol. The best-energy flex modes of the same two drugs score −6.702 and −7.109 on the same call. Their phenolic oxygens reach the serines, and the hydrogens do not. Deposited 2Y03 isoprenaline has all three hydrogen bonds and misses the 2.6 Å line by 0.032 Å at the benzylic oxygen. The record is `followup_2026-10-16/verify_2026-10-26`.

## Start Here

- `README.md` — current conclusion, decision record, earlier unmatched archive, and reproduction commands.
- `notebooks/beta2ar_ensemble_screening_analysis.ipynb` — analysis notebook for the completed screen.
- `docs/final_run_summary.md` — concise final run summary and result counts.
- `docs/method_notes.md` — method rationale and interpretation notes.
- `docs/preprint_outline.md` — preprint outline bridging the β2-AR mainline with the FtsZ case study.
- `docs/calibration_2026-12-01.md` — every claim made in this line of work, marked held / corrected / refuted after the 1 December runs.
- `docs/pilot_result_2026-12-09.md` — **the first positive result, and its three qualifications.** The 44 contact features pass the pre-registered rule at AUROC 0.840, the controls that were needed to believe it, the correction that invalidated the first control attempt, and why the extension should run on the DUD-E set rather than on another matched pool.
- `docs/purchase_panel_2026-12-08.md` — **the candidate list, as opposed to a ranking metric.** Fifty orderable Enamine GPCR compounds that pass the chemical cascade, are novel against the 206 actives, and carry a per-molecule contact hypothesis over the five conformations; two reproduce the canonical agonist triad, and `Z46204314` does so in three receptor states. All 250 poses pass PoseBusters. Includes the size correction that moves two known β2 agonists from the bottom of the library to the top 0.3%, and states why that check is weak. Rendered as `docs/purchase_panel_2026-12-08.html`.
- `docs/discovery_pilot_2026-12-08.md` — the four criteria a discovery result has to meet, the measured reason the ChEMBL library cannot meet them (0 of 23 chemically eligible leaderboard molecules are purchasable), and the three places the work can stop.
- `docs/fep_handoff.md` — what has to be true before a relative free-energy calculation is worth starting, with the measured compute cost of this machine.
- `followup_2026-12-01/exam_evaluable_2026-12-01/README.md` — the evaluable exam: same rule, larger pool, verdict instead of an arithmetic stop.
- `docs/plan_fix_benchmark_then_features_2026-12-03.md` — **the forward plan.** Two stages: fix the benchmark at zero docking cost (cap 5 → 50 raises 4LDE from 0.584 to 0.609 while logP stays at chance), then replace the five docking scores with 44 contact features (15,920 docking runs). Also lists six approaches already measured and rejected, so they are not retried.
- `followup_2026-12-01/exam_evaluable_2026-12-01/pool_size_scaling.py` — the cap-scaling measurement behind the plan's Stage 1.
- `followup_2026-12-01/exam_evaluable_2026-12-01/capacity_scaling.py` — model capacity versus signal. Depth 12 with 200 trees is the worst model tested; the ceiling is the input, not the architecture.
- `followup_2026-12-01/exam_evaluable_2026-12-01/single_property_full_pool.py` — single descriptors on the whole 206 / 2,978 pool. On this pool logP alone reaches AUROC 0.738 and EF1% 1.94, matching the five-conformation docking mean exactly.
- `followup_2026-12-01/exam_evaluable_2026-12-01/reconcile_with_september.py` — reproduces the published Stage-3 model-free baselines, then varies the pool and the fold protocol one at a time.
- `followup_2026-12-01/exam_evaluable_2026-12-01/figure9.py` — Figure 9 of the manuscript, drawn from the json outputs.
- `followup_2026-12-01/fep_anchors_2026-12-01/README.md` — seven published β2-AR series a free-energy calculation could be scored against, and the assay-state ambiguity that limits them.

## Main Results

- `results/tables/docking_scores.csv` — all completed docking scores (149,325 rows).
- `results/tables/enopt_style_score_matrix.csv` — ligand-level ensemble matrix (29,865 rows).
- `results/tables/enopt_style_top_hits.csv` — archived top 200 table, not a purchase list.
- `results/tables/conformation_weights.csv` — receptor conformation weights used in ranking.
- `results/figures/enopt_weighted_top_hits.png` — top-hit weighted score figure.
- `results/figures/score_distributions.png` — docking score distributions across receptor conformations.
- `results/supervised_enopt/enopt_model.pkl` — trained supervised EnOpt model (XGBoost).
- `results/supervised_enopt/enopt_model_card.json` — model card: training data, features, validation metrics.
- `results/supervised_enopt/enopt_supervised_metrics.csv` — OOF AUROC and enrichment metrics.
- `results/supervised_enopt/enopt_supervised_ranking.csv` — full 30,000-compound re-ranked leaderboard.
- `results/supervised_enopt/enopt_report_card.html` — visual report card (raw vs supervised EnOpt).
- `results/supervised_enopt_decoy/` — Stage-3 DUD-E-decoy-validated model, metrics (with 95% CI), re-ranked leaderboard, and comparison figure.
- `results/tables/docking_scores_decoy_set.csv` — DUD-E decoy + expanded-active docking scores (15,790 rows).
- `results/retrospective_top200/` — Stage-4a ChEMBL retrospective: whole-library documented-active flags, top-200 lookup, reports.
- `results/review_top200/` — Stage-4a top-200 chemical review (clusters, scaffolds, novelty, PAINS flags).
- `results/feature_experiment_heavy_atom/` — Stage-4c per-heavy-atom archive. The 0.696 and 0.751 figures predate the logP window and are not the conclusion.
- `results/ex8_validation/` — Stage-5 exhaustiveness-8 re-dock of the DUD-E validation set (15,920 rows) + clean-label OOF eval report.
- `results/ex8_rerank/` — Stage-5 ex4-vs-ex8 ranking-robustness analysis of the raw+ha top-200 shortlist (+ CHEMBL776).
- `results/review_top200_ha/` — chemical review of the raw+ha leaderboard top-200 (clusters, scaffolds, novelty, PAINS flags).


## Input and Metadata

- `data/raw/chembl37_ligand_library_30000.csv` — input ligand library.
- `results/tables/ligand_manifest.csv` — ligand preparation status table.
- `results/tables/receptor_manifest.csv` — receptor preparation metadata.
- `configs/beta2ar_screen.yml` — workflow parameters.
- `configs/decoy_screen.yml` — DUD-E decoy docking workflow parameters.
- `data/training/beta2ar_actives_in_library.csv` — 48 known β2-AR actives used as positive labels.
- `data/training/dude_decoys_for_dock.csv` — 3,000 DUD-E decoys for negative-control screening.
- `data/training/beta2ar_actives_expand_docked.csv` — 158 newly docked ChEMBL literature actives (Stage-3 positive expansion).
- `docs/decoy_validation_notes.md` — Stage-3 decoy validation write-up.
- `docs/stage4_retrospective_and_heavy_atom_notes.md` — Stage-4 write-up: ChEMBL retrospective limits, top-200 review, per-heavy-atom experiment.
- `docs/ex8_revalidation_note.md` — Stage-5 write-up: ex8 validation-set re-dock and shortlist ranking robustness.
- `configs/validation_redock.yml` — ex8 validation docking config (exhaustiveness 8, num_modes 20).
- `data/training/validation_redock_ligands.csv` — merged ex8 validation ligand set (206 actives + 2,978 decoys).
- `revalidation_ex8/` — rerun scripts for the ex8 validation job (run_stage5_redock.sh, make_validation_inputs.py, eval_ex8.py).

## Scripts

- `scripts/make_ligand_library.py` — build the input ligand library.
- `scripts/01_check_inputs.py` — validate project inputs.
- `scripts/02_fetch_receptors.py` — fetch and prepare receptor structures.
- `scripts/03_prepare_ligands.py` — prepare ligand structures.
- `scripts/04_run_vina.py` — run batch AutoDock Vina docking.
- `scripts/05_analyze_enopt.py` — build the ensemble matrix, weights, ranking table, and figures.
- `scripts/06_train_supervised_enopt.py` — train the supervised EnOpt model and produce the re-ranked leaderboard (Stage 2).
- `scripts/07_train_validated_enopt.py` — train the DUD-E-decoy-validated EnOpt model (Stage 3).
- `scripts/08_retrospective_top200.py` — Stage-4a ChEMBL retrospective (top-200; `--only-full` whole-library rank test).
- `scripts/09_review_top200.py` — Stage-4a top-200 chemical review (clusters/scaffolds/PAINS).
  (accepts `--ranking` / `--rank-col` so any leaderboard can be reviewed, e.g. the raw+ha one).
- `scripts/10_feature_heavy_atom_experiment.py` — Stage-4c per-heavy-atom feature experiment.
- `scripts/11_ex4_ex8_rerank.py` — Stage-5 ex4-vs-ex8 ranking-robustness analysis (raw+ha top-200 shortlist).
- `scripts/run_smoke_test.sh` — quick validation run.
- `scripts/run_pipeline.sh` — full pipeline entry point.
- `followup_2026-10-16/exam_2026-10-22/exam_matched.py` — 22 October matched, scaffold-held-out exam. The decision is `exam_decision.json` in that folder. The gate did not pass, and the script does not save a model.
