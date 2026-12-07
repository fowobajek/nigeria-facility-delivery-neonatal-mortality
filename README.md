# Facility delivery and neonatal mortality in Nigeria

This repository contains the R code for an adjusted comparison of neonatal mortality under the observed odds of facility delivery and under a doubling of those odds. Each of the 2008, 2013, 2018 and 2024 Nigeria Demographic and Health Surveys (DHS) contributes one quarter of the standardisation weight. The cohort includes 45,927 most-recent live births from deliveries in the preceding 24 months, with 1,500 neonatal deaths. The comparison describes an observed-data association. Unmeasured complications and referral severity limit causal interpretation.

## Analyses and study results

| Analysis | Reported risk difference per 1,000 eligible live births (95% interval) | Estimation |
|---|---:|---|
| Prespecified primary | +0.697 (+0.231 to +1.305) | Cross-fitted boosted-tree and spline ridge ensemble, with 1,000 stratified PSU bootstrap refits |
| Post hoc benchmark | +1.210 (+0.594 to +1.827) | Two full-cohort spline logistic regressions, with joint stratified PSU Taylor linearisation |

For a birth with estimated facility probability `e`, doubling the conditional odds gives `q = 2e/(1+e)`. The contrast averages `(q − e) × (m1 − m0)`, where `m1` and `m0` are estimated risks in facility and nonfacility settings. The scripts multiply the average by 1,000. Both estimators use the same eligibility rules, outcome, survey design and target mixture. The benchmark was specified after the primary estimates were available.

Secondary modules cover subgroup contrasts, overlap and support restrictions, alternative adjustment sets, recall and follow-up restrictions, model diagnostics and exploratory allocation rules. The multiple-imputation sensitivity yielded 20 point estimates. Its nested bootstrap was interrupted, and the study reports no multiple-imputation confidence interval.

## Required inputs

Obtain approved access to the three Nigeria DHS recodes for each survey, extract the SPSS files, and keep them on your own secure storage. Set `DHS_DATA_DIR` to their common parent directory. The reader searches subdirectories and requires one copy of each filename, ignoring case. Data access is managed by [The DHS Program](https://dhsprogram.com/data/Access-Instructions.cfm).

| Survey | Birth recode | Individual women's recode | Children's recode |
|---|---|---|---|
| 2008 | NGBR53FL.SAV | NGIR53FL.SAV | NGKR53FL.SAV |
| 2013 | NGBR6AFL.SAV | NGIR6AFL.SAV | NGKR6AFL.SAV |
| 2018 | NGBR7BFL.SAV | NGIR7BFL.SAV | NGKR7BFL.SAV |
| 2024 | NGBR8BFL.SAV | NGIR8BFL.SAV | NGKR8BFL.SAV |

The full secondary run also uses the survey-matched DHS subnational boundary archives, one per survey, with filenames starting `Nigeria YYYY DHS` and ending `.zip`. Set `DHS_BOUNDARY_DIR` to that directory. The primary numerical estimates and benchmark can be obtained without boundary archives. If this variable is empty, the primary stage records unavailable geographic output in `implementation_scope.csv`.

## Environment and execution

Use R with `data.table`, `haven`, `tidyselect`, `ggplot2`, `Matrix`, `glmnet`, `xgboost`, `knitr`, `filelock`, `mice`, `nnet`, `rpart`, `ranger` and `xml2`. Map rendering also requires `sf`, and diagram rendering uses Graphviz `dot` on the system path. The historical full-run session recorded R 4.6.1 and data.table 1.18.6.1. Learner or package changes can affect numerical results. Use a fresh clone on a secure workstation with space for licensed row-level caches and bootstrap checkpoints. Run commands from the repository root, and let each command finish before starting the next one.

```sh
export DHS_DATA_DIR=/secure/path/to/extracted-recodes
export ML_CORES=3
export ML_PROFILE=full
Rscript --vanilla run.R check
Rscript --vanilla run.R prepare
Rscript --vanilla run.R primary
Rscript --vanilla run.R benchmark
```

`check` loads the code and tests the weighting, primary functional, delivery coding, survey resampling and benchmark derivatives using fixed synthetic inputs. It needs only `data.table`, `haven` and `ggplot2`. `prepare` reads the licensed recodes, builds the linked birth histories and checks the four survey-specific cohort and event counts. `primary` runs the primary and shared secondary refits. `benchmark` validates the saved primary signature and requires all 1,000 primary refits before fitting its two regressions. Read `output/full/sap7/Table_primary_contrast.csv` and `output/full/sap7/post_hoc_gcomp/Table_primary_and_benchmark.csv` for the resulting estimates.

For the remaining secondary analyses, run the following after preparation. This can take substantially longer than the primary analysis. Compatible bootstrap checkpoints are reused. The full runner records each module in `implementation_scope.csv`. Exit status 2 means that at least one secondary module remains incomplete. The imputation command can resume compatible work after an interruption.

```sh
export DHS_BOUNDARY_DIR=/secure/path/to/boundary-archives
Rscript --vanilla run.R all
# To resume the imputation sensitivity separately if needed
Rscript --vanilla run.R imputation
```

`ML_PROFILE=integration` reduces model and bootstrap budgets for workflow checks. Its intervals have no inferential interpretation. The benchmark requires the `full` profile. The historical seed is 20261117. Keep `cache/` and `output/` private. They can contain survey records, linked identifiers, predictions and fitted objects.

The release retains the study's primary estimator, design and checkpoint safeguards and the post hoc benchmark code. Its input reader selects the four study rounds from the larger research pipeline. The standalone runner adds the option of stopping after the primary and shared secondary refits. Release checks used source comparisons, R parsing and synthetic calculations. No model was refitted or licensed input cache rebuilt for this release.
