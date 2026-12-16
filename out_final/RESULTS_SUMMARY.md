# Final analysis results (final_analysis.R, seed 5103)

All numbers from `out_final/`. Nested CV: outer stratified 5-fold x 3 repeats (15 test folds), inner stratified 3-fold picks tuning by PR-AUC. 320 pulsars, 3,933 blazars, 2,423 unassociated. Random baseline PR-AUC 0.075.

## Main results (mean over 15 outer folds, sd in brackets)
| Model | PR-AUC | ROC-AUC | Brier | Recall@0.5 | Precision@0.5 |
|---|---|---|---|---|---|
| Random forest (best) | 0.930 (0.024) | 0.988 | 0.017 | 0.789 | 0.924 |
| SVM radial | 0.927 (0.022) | 0.985 | 0.016 | 0.818 | 0.921 |
| XGBoost* | 0.926 (0.020) | 0.989 | 0.017 | 0.798 | 0.889 |
| Logistic | 0.923 (0.024) | 0.986 | 0.017 | 0.815 | 0.887 |
| Elastic net | 0.922 (0.025) | 0.985 | 0.017 | 0.804 | 0.895 |
| MARS | 0.920 (0.020) | 0.983 | 0.017 | 0.808 | 0.912 |

*XGBoost ran via Python xgboost in the cloud (see cloud_run_notes). Constant-prediction Brier = 0.070.
All models within 0.01 PR-AUC, well inside one sd. Tuning gave almost no gain over the draft (RF 0.931 untuned).

Most-chosen settings (tuning_choice_counts.csv): EN alpha 0.75 or 1. MARS degree 1, nprune 10 (11/15). RF mtry 2, min.node.size 1 or 5. SVM gamma 0.01, cost 1 or 10. XGB depth 3-4, eta 0.03, 200 rounds. Final RF on all data: mtry 2, min.node.size 1.

## Preprocessing change
Missing flag kept only if >= 1% missing in training data. Only `NA_log_LP_SigCurv` survives (9.1%). PCA rerun: PC1 26.1%, PC2 19.2%, PC3 12.0%.

## Robustness (PR-AUC, RF / Logistic)
| Check | Pulsars | Blazars | Baseline | RF | Logistic |
|---|---|---|---|---|---|
| Main | 320 | 3,933 | 0.075 | 0.930 | 0.923 |
| (a) No brightness vars | 320 | 3,933 | 0.075 | 0.918 | 0.915 |
| (b) No BCU | 320 | 2,310 | 0.122 | 0.979 | 0.976 |
| (c) No flagged sources | 247 | 3,149 | 0.073 | 0.958 | 0.958 |
| (d) Equal class weights | 320 | 3,933 | 0.075 | 0.926 | 0.905 |

Reading: dropping brightness costs only ~0.01, so the model does not lean mainly on brightness. Removing BCUs helps most: BCUs are the hardest negatives. Class weights do not help (Logistic recall rises to 0.95 but precision falls to 0.62).

## Permutation importance (RF, drop in PR-AUC)
log_LP_SigCurv 0.053, LP_beta 0.046, FracVar 0.040, log_Flux1000 0.038, HR56 0.031, log_VarIndex 0.029, then log_EnergyFlux 0.014, log_Signif 0.012. Curvature and variability lead.
Note: Logistic shows a huge drop for log_Flux1000 (0.77). This is a collinearity artefact (three brightness variables with large opposing coefficients), not real importance.

## Missed pulsars
At 0.5: 67 of 320 missed, 20 blazars wrongly flagged (confusion_best.csv).
At the follow-up cut-off: 36 missed. Missed vs found: 78% vs 53% MSPs, 47% vs 20% with catalog quality flags, median LP_beta 0.23 vs 0.40, median log curvature significance 0.45 vs 0.98, median log significance 0.83 vs 1.44, median |GLAT| 12 vs 6 deg. Missed pulsars are mostly faint, weakly curved MSPs at higher latitude, which look like blazars.

## Follow-up cut-off
Lowest score with out-of-fold precision >= 0.80: cut-off 0.217, recall 0.888 (284/320), 355 labelled sources selected, 71 blazars above it.
Capacity (top N of labelled ranking): top 25, 50, 100 all pulsars (precision 1.00). Top 200: 195 pulsars (0.975), recall 0.61.

## Calibration
Low and high bins match well. Between 0.3 and 0.7 observed pulsar fraction is higher than predicted (e.g. 0.5-0.6 bin: 0.56 predicted, 0.80 observed, n = 30), so RF is under-confident in the middle.

## Unassociated sources
Final RF scores 2,423 sources. 619 pass the cut-off. OOD flag (Mahalanobis > 99th pct of labelled, 64.1): 76 flagged in total, 31 of them above the cut-off. So 588 unflagged candidates. Top 10 unflagged in top10_unflagged.csv (scores 0.96-0.99), full list in candidates.csv.
Caution: unassociated sources are fainter and less variable (shift_unassoc.csv), so the real hit rate will be below 0.80.

## Figures (PNG, 300 dpi, fixed colours blazar #1f77b4, pulsar #d62728, unassociated grey50)
fig1_counts, fig2_densities, fig3_curv_var, fig4_correlation, fig5_latitude, fig6_pca, fig7_pr, fig8_calibration, fig9_importance, fig10_capacity, fig11_unassoc_scores.
