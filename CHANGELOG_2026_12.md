# Changes (December 2026)

Self-audit of the replication code. None of these changes alter the coefficient estimates or the paper's conclusions.

1. `7_analyze_conflict_data_replication.r`, line 41. The test set was built from the training rows (`filter(war.data.training, ...)`), so every out-of-sample fit statistic was computed in sample. This affected the bootstrapped AUC comparison, the confusion tables, the latent factor predictions and `model_output/conflict_model_fits.Rda`, which `14_data_visualization_tables_replication.R` uses for the ROC and PR figures. It now filters `war.data.testing`. The split itself (seed 1, 75/25) is unchanged, and the models are still fit on the training rows only.
2. `7_analyze_conflict_data_replication.r`, line 107. The fatal-vs-all-MID logit summary clustered on `nameb` instead of `dyad`. It now uses the same four-way clustering (year, dyad, ccode1, ccode2) as every other model. This line only prints a summary, so no exported table changes.
3. Environment. Table 2 requires lme4 1.1-32 and Matrix 1.5-4. Current lme4 fails with "Downdated VtV".
4. Table 3 (documentation only). The fixed-effects standard errors in the published table were not transcribed from the clustered output. `extract.fixest()` in `14_data_visualization_tables_replication.R` already reports the four-way clustered standard errors, so the code is unchanged.
