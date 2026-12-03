# Final Run Summary

This file records the early screen. It is not the current conclusion. The 22 October 2026 matched exam did not pass, the learned ranker stays unused, and the top 200 below is an archived table. See `followup_2026-10-16/README.md`.

## Run Scope

- Target: β2-adrenergic receptor (β2-AR / ADRB2)
- Ligand library: 30,000 ChEMBL37 records
- Receptor conformations: 5
- Prepared ligands used for docking: 29,865
- Docking score rows generated: 149,325
- Final ranked output: top 200 compounds

## Ligand Preparation Status

- `ready`: 29,865
- `pdbqt_failed`: 109
- `embed_failed`: 20
- `prep_timeout`: 6

## Ensemble Weights

| conformation_id         |   weight |
|:------------------------|---------:|
| active_bi167107_4LDE    |   0.198  |
| active_gs_complex_3SN6  |   0.1943 |
| active_hbi_4LDL         |   0.2018 |
| inactive_carazolol_2RH1 |   0.2031 |
| inactive_carazolol_5D5A |   0.2028 |

## Supervised EnOpt Model

- Training: 48 known β2-AR actives (positives) vs 29,817 assumed negatives; features are the five per-conformation docking scores.
- Model: XGBoost, 3-fold stratified cross-validation, out-of-fold predictions.
- OOF AUROC: 0.6647 (vs 0.5867 for ensemble mean and 0.5333 for ensemble best).

> **Correction, 3 December 2026.** This file previously recorded 0.4133 and
> 0.4667 for the two baselines. Those values were computed with the score
> orientation inverted: Vina scores are negative-is-better, but `roc_auc_score`
> and `enrichment_factor` both rank higher-is-better. The two baselines were
> therefore ranked worst-first, which is why they came out below chance. The
> correctly oriented values are **0.5867** (mean) and **0.5333** (best), and
> `scripts/06_train_supervised_enopt.py` is fixed accordingly. The model itself
> was unaffected, because XGBoost learns the sign from the data.
>
> What this changes: the Stage-2 advantage of the learned model over the mean
> was reported as 0.665 against 0.413, and is actually 0.665 against 0.587. The
> model still led, but by 0.08 rather than 0.25. Every conclusion drawn in the
> later stages used the DUD-E pool, was unaffected by this bug, and does not
> change.
- Known actives median rank: top 39% → top 22.6%.
- Deliverables: `results/supervised_enopt/`.
- Next: dock 3,000 DUD-E decoys (`configs/decoy_screen.yml`) as an external negative-control validation.
## Top 10 Ranked Compounds

|   rank | ligand_id     |   weighted_score |   best_score |   mean_score |   score_sd |   n_conf |
|-------:|:--------------|-----------------:|-------------:|-------------:|-----------:|---------:|
|      1 | CHEMBL3311247 |          -13.164 |       -14.48 |      -13.146 |      1.249 |        5 |
|      2 | CHEMBL16965   |          -12.896 |       -13.35 |      -12.888 |      0.553 |        5 |
|      3 | CHEMBL36113   |          -12.787 |       -13.71 |      -12.772 |      1.06  |        5 |
|      4 | CHEMBL4436402 |          -12.754 |       -13.65 |      -12.738 |      1.065 |        5 |
|      5 | CHEMBL33607   |          -12.721 |       -13.48 |      -12.706 |      1.007 |        5 |
|      6 | CHEMBL12018   |          -12.641 |       -13.91 |      -12.628 |      1.023 |        5 |
|      7 | CHEMBL12143   |          -12.63  |       -13.25 |      -12.62  |      0.687 |        5 |
|      8 | CHEMBL26449   |          -12.616 |       -13.43 |      -12.604 |      0.951 |        5 |
|      9 | CHEMBL11778   |          -12.571 |       -13.33 |      -12.558 |      1.055 |        5 |
|     10 | CHEMBL21788   |          -12.564 |       -13.67 |      -12.55  |      1.013 |        5 |

## Output Files

- `results/tables/docking_scores.csv`
- `results/tables/enopt_style_score_matrix.csv`
- `results/tables/enopt_style_top_hits.csv`
- `results/tables/conformation_weights.csv`
- `results/tables/ligand_manifest.csv`
- `results/tables/receptor_manifest.csv`
- `results/figures/enopt_weighted_top_hits.png`
- `results/figures/score_distributions.png`
- `results/supervised_enopt/enopt_model.pkl`
- `results/supervised_enopt/enopt_supervised_ranking.csv`
- `results/supervised_enopt/enopt_report_card.html`

## Interpretation

The complete run satisfies the planned workflow: β2-AR receptor preparation, 30,000-compound ligand processing, five-conformation docking, ensemble score integration, supervised EnOpt model training (OOF AUROC 0.6647; actives median rank 39% → 22.6%), re-ranked leaderboard, result tables, figures, and reproducible scripts. The results are suitable for a computational portfolio project and should be described as virtual screening prioritization rather than experimentally confirmed activity.

> **Superseded, 3 December 2026.** The sentence above calls this a virtual
> screening prioritisation. That framing no longer holds, and the reason is not
> the Stage-2 defect noted earlier in this file. The December analyses
> (`followup_2026-12-01`) tested the validation pool itself, and found that a
> single molecular descriptor reproduces the whole docking ensemble: Crippen
> logP reaches AUROC 0.738 against 0.719 for the five-conformation mean, and a
> three-descriptor model reaches 0.785–0.800. Because the library was never
> matched to the actives on physicochemical properties, the pool cannot
> attribute its separation to docking. This file stays as the record of the
> first run. Read it as the design that the December work tests, not as its
> conclusion.
