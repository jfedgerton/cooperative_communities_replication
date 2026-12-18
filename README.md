# Replication code: Cooperative communities in the international system

Jared Edgerton. 2024. "Cooperative communities in the international system: Networked cooperation of similar states." *The Journal of Politics*. https://doi.org/10.1086/729945

This repository holds the most up-to-date version of the replication code. I self-audited the replication files in December 2026 and fixed a few small bugs. None of them change the paper's coefficient estimates or conclusions. See `CHANGELOG_2026_12.md` for details.

## Data

The input data (about 1.2 GB) are too large for GitHub. They are in the journal's replication archive linked from the article's supplementary material. Place them in `data/` and `edgerton_2023_local_data/` as described in `readme.txt`.

## Running the code

Run `master_file_replication_v2.r`, which calls scripts 1 to 15 in order. `readme.txt` describes each script and the data sources.

## Environment

The original results were produced with R 4.2.2 on Windows (see `session_info.txt`). Table 2 needs lme4 1.1-32 and Matrix 1.5-4. Current lme4 versions fail with "Downdated VtV". Because the project uses unsupervised learning, some results are sensitive to the operating system and package versions.

## Notes on published results

- Table 2 reproduces from this code. All five exposure coefficients match the published values. Two standard errors differ by 0.02 because of numerical differences when lme4 falls back to an approximate variance-covariance matrix.
- Table 3. The standard errors reported for the fixed-effects models in the published table were not transcribed from the clustered output. This code reports four-way clustered standard errors (year, dyad, and both country codes). The coefficients and their directions are unchanged.
- Out-of-sample fit. The published AUC comparison and the ROC and precision-recall figures were computed on the training rows because of a bug in the test-set construction (fixed here). The regression estimates are unaffected. Corrected fit statistics come from rerunning scripts 7 and 14.
