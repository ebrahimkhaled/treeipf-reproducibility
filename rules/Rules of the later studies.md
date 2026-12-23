# Rules of the later studies (written 22 December 2026, before the first main run)

This copy leaves out remarks on how the work was organised (names of working notes, permission for downloads). Nothing else was changed. Each later part carries its own date.

Script: `code/23_bdm_studies.R`; additions to the library: `code/21_bdm_lib.R`; checks: `code/22_bdm_checks.R`.
All results go into the paper or Additional file 1, good or bad. No study is rerun with other settings after its results are seen. If a bug is found, the fix is written here and the whole study is rerun.

## Two changes to the method for many predictors
Reason: a pilot and an exploration (about 60 cohorts, seeds 5,000,000 to 6,999,999, not used for any cohort of a study) showed that with 25 or more predictors the box between the outer splits holds almost no patients, and most grid points get almost no weight.

1. **Region.** The region is defined as before. New: if it holds less than 20% of the rebuilt mass, the bounds of the predictor with the smallest split-routed mass are dropped, one predictor at a time, until it holds at least 50%. The trigger of 20% was chosen so that the earlier studies keep their results; count and report how many earlier fits fall below it.
2. **Refined grid.** After a first fit, a second grid is drawn from the product of the rebuilt marginals (90%) and the plain design (10%), and the weights are fitted again. The number of refinements (1 or 2) is fixed below from the exploration.

Earlier Studies 1 to 8, the audits and the stroke trial keep the plain grid and the old region rule.

## Studies
| Name | Cohorts | What is new | Main measures |
|---|---|---|---|
| many | p = 5, 12, 25, 50, 100; n = 1,500; rho = 0.4; linear and logistic; 200 cohorts, the first 100 with 30 bootstrap refits | XGBoost files (settings of Study 7), X1 to X12 as in Study 5, further predictors without effect in blocks of four (correlation 0.5) | bias and coverage of X1 to X4 with and without bootstrap; ensemble part of the bias; Type I error and share never split over the null predictors; mass inside the region (old and new rule); effective grid size; rebuilt correlation of X1 and X2 |
| libs | the 200 Study 7 cohorts, four file types: XGBoost, LightGBM (new), scikit-learn, ranger | bootstrap with 30 refits by the same library and settings | coverage and bias of X1 to X4, Type I error of X5, before and after |
| rivals | the 3,600 Study 1 cohorts, same ensembles (checked against the stored fits) | (a) mixture of leaf boxes; (b) "Table 1" design: independent predictors with the cohort's true means and SDs; (c) partial dependence by recursion, slope over the split range | bias, RMSE, SE/SD, coverage, Type I error |
| margboot | Study 1, rho = 0.7, n = 600 and 1,500, 100 cohorts each. Only rho = 0.7, because the joint and the marginal law differ only when predictors are correlated | product of the rebuilt marginals with its own bootstrap (draws from the product law) | coverage of X1 to X4 against TreeIPF + bootstrap (Study 6, same cohorts) |
| hard | rare outcome (Study 5) and rho = 0.9 (n = 600, 1,500; both outcomes), 100 cohorts each | bootstrap as in Study 6 | coverage before and after |
| missing | 100 Study 7 cohorts per outcome | XGBoost trained with 20% of the values of X1, X2, X3 and X5 missing at random; same cohort without missing values as control | bias, coverage, cohort size, rebuilt correlation |

Further runs (script 24): stroke trial from XGBoost files in all 12 countries, with bootstrap; disclosure extras: leaves with fewer than 5 and 10 patients, default files of XGBoost, LightGBM and scikit-learn, and a simple attack on files without counts (predictor mean guessed by the mean of its split thresholds); cohort size from the mean root count over all trees; grid noise on PhysioNet with the plain and the refined grid.

## Fixed in advance
- A coefficient counts as not covered and not rejected when its predictor was never split (as in the paper).
- Bootstrap intervals: estimate minus bias, plus or minus 1.96 times the larger of the bootstrap and the model-based SE.
- "Median coverage" is the median over settings and the four predictors with an effect; the lowest value is always given beside it.
- Replicates that fail with an error are counted and reported.

## Choices made from the exploration
- Number of refinements: 3, for every p, in the main fit (M = 5,000) and in the bootstrap fits (M = 2,500). Reason: with p = 50 (logistic, 3 cohorts) the effective grid size went from 109 (none) to 349, 930 and 1,344 (1, 2, 3), the fit to the leaf shares improved from 0.016 to 0.0006, and the grid noise fell from 0.26 to 0.11 of the SE; bias did not change. With 5 or 12 predictors one refinement already gives most of the gain.
- Stroke trial from XGBoost files (added 23:15, before the run): if fewer than 10 of the 30 refits split a predictor in a country, no correction is applied there; the uncorrected estimate and its model-based SE enter the pooling. The number of such country-by-predictor pairs is reported. A predictor never split in a country's file has no estimate, and that country is left out for that predictor.
- Added 23:15, before the run: the three new rivals are also run on the 50 Pima and 50 PhysioNet files of the clinical audits (ten designs averaged on PhysioNet, as for the other methods there).
- Seen in the smoke test on one Pima file (so not blind): default library files disclose more than the shallow files of the old grid, and the split thresholds alone give the means fairly well. The full runs use the settings written above without change.

## Model files published by other groups (rules written 23 December 2026, before any file was downloaded or opened)
Exactly the files below are downloaded. No other file is fetched.

| Short name | Source | Files | Published reference for the comparison |
|---|---|---|---|
| COVID-19, South Africa | PLOS Digit Health 2023, e0000309, supplement s016 | XGBoost binary, 403,453 bytes | training n = 282,051; Table 1 (305,564 patients, before incomplete cases were removed) |
| ICU mortality (CLIF) | GitHub Common-Longitudinal-ICU-data-Format/CLIF-proof-of-concept | `lgbm_model_20240628-092136.txt` | training n = 17,139 admissions |
| Heart failure (ECG-AI) | GitHub akbilgic/ECG-AI_Heart_Failure_Prediction | five `HF_LGBM*_year.txt` | 80% of 14,613 with five-fold cross-validation, so about 9,352 per file; Table 1 by outcome |
| COVID-19 tests, Israel | GitHub nshomron/covidpred | two LightGBM text files; one zip with the public test records | 51,831 people split 4:1, bagging 0.8; the records are public, so means and correlations can be checked |
| Diabetes, China | GitHub drjaber2000/incident-diabetes-prediction | `xgboost_model.json`, `logistic_3y.json` | n = 148,283; logistic regression with the same 13 predictors (no journal paper) |
| Liver nodules | GitHub TaouliLab/LiverNoduleRadiomics | two XGBoost `model.json`, two `manifest.json` | 365 lesions; Table 1 (all 375 patients) |
| Lung nodules | Zenodo 23911322 | `single_lgb.pkl`, `lr_coefficients.json`, `table1_baseline.csv`, `train_data.xlsx` | n = 1,810; training rows public |

1. Every file is reported, also the ones that cannot be read or do not agree.
2. **Safety.** Each source has its own folder under `data/public_models/`. The pickle is never unpickled: the LightGBM text model is cut out of its bytes. No code from the repositories is run.
3. **Cohort size.** Root count divided by the row-subsampling fraction (from the file if it is stored, else from the paper or repository). XGBoost: first root cover / [tau p0 (1 - p0)]; LightGBM: mean over all roots. "Agrees" means within 1% of the published training size when no rows are subsampled, within 3% with subsampling.
4. **Predictor means.** TreeIPF with M = 5,000, three refinements, relaxed region, ten grids averaged. A continuous predictor agrees when the rebuilt mean is within 0.1 published SD of the published mean, a yes/no predictor when it is within 5 percentage points. Reported: number compared, number that agree, largest difference. Predictors that the model never splits have no rebuilt mean and are listed. If the published table describes another group than the training set, this is said.
5. **Correlations** only where the patient records are public (Israel, lung nodules): Pearson r between true and rebuilt pairwise correlations of the predictors that the model uses.
6. **Coefficients** only where a logistic regression with the same predictors on the same people is published (diabetes, lung nodules): number of equal signs, concordance on standardised coefficients, before correction and, if the training settings are known, after a bootstrap with 30 refits.
7. Case weights, missing-value branches, categorical splits and unknown settings are recorded for every file.
8. Only cohort-level numbers are computed. Nothing is said about a single person.
9. No file is redistributed with the paper; the text gives the addresses and check sums.

## Corrections after a check of the code (23 December 2026, 01:20)
No estimate, standard error or coverage of the finished studies was wrong. Changed:
- LightGBM files get one seed per cohort (before: the same seed, so all files had the same root counts). Done before `libs` started.
- `margboot`: the bias is now measured on the product design from which the bootstrap cohorts are drawn. The whole study is run again; the first version is kept in `results/reps/old_margboot_first_version/`.
- Script 24: workers load the right script; patients per leaf of ranger are different patients; the stored fit used for the check of the PhysioNet files is the ten-grid one.
- Summaries: mass inside the region under the old rule is the strict one, also when the full grid was used; the error of the rebuilt means is taken over split predictors only.
- Disclosure table: both columns for the means use the same predictors.

## Gene-expression example (written 23 December 2026, 01:25, before any value was downloaded)
Reason: an example with biological data was wanted, and Pima is an old teaching set. Protocol, fixed now:

- **Data.** METABRIC breast tumours, cBioPortal study `brca_metabric`: expression profile `brca_metabric_mrna` (log2 intensity) of the 16 cancer genes of the 21-gene recurrence score (MKI67, AURKA, BIRC5, CCNB1, MYBL2, GRB7, ERBB2, ESR1, PGR, BCL2, SCUBE2, MMP11, CTSV, GSTM1, CD68, BAG1); clinical fields RFS_MONTHS, RFS_STATUS and ER status. A gene that is absent is dropped and named.
- **Outcome.** Relapse at or before 60 months (1) against relapse-free follow-up beyond 60 months (0). Excluded, with counts: no expression, status or time missing, censored at or before 60 months. If either class has fewer than 160 patients, 120 months is used instead.
- **File.** XGBoost, settings of Study 7 (logistic), 50 files with different seeds for the cross-validation split, the row subsampling and the grid.
- **Methods.** TreeIPF with M = 5,000, three refinements and the relaxed region, before and after a bootstrap with 30 refits (M = 2,500); Marg-IPF; Table 1 design; Unif-rootn; Naive-Unif; recursion partial dependence; reference: logistic regression on the patient data. The ensemble on the real predictor values separates the shrinkage of the model from the error of the rebuilding.
- **Reported whatever the result.** Patient flow; cohort size read from the file; rebuilt means, SDs and all 120 correlations against the true ones; for every method: signs in agreement, concordance on standardised coefficients, difference in units of the full-data SE, number of full-data estimates inside the interval, SE ratio (medians over the 50 files); split-routed and co-split mass; genes never split.
- **Secondary, in Additional file 1.** ER-positive tumours only, same analysis with 20 files.
- **Place in the paper.** If the analysis runs, it replaces Pima in the main text whatever its result; Pima moves to Additional file 1 unchanged.

**Correction, 23 December, 04:45.** The South African file was made with the exact split search of XGBoost (splits halfway between values). The reader took all XGBoost files as histogram files, so the four-level consciousness score was treated as continuous (rebuilt mean 0.55; published 0.11). The reader now recognises both conventions from the file. Only this file is affected; it was analysed again. Its 17 inputs are not named in the publication: only the seven numeric ones, which their split ranges identify, are compared.

## Additions after an internal review on 23 December 2026 (written before these runs)

- **Diabetes, coefficients.** Item 6 of the rules for the published files names two files for the check of coefficients. Only the lung nodules had been done. The diabetes check is now run as planned: published logistic regression with the same 13 predictors on the same 148,283 people (log odds ratios; SEs from the published 95% intervals); signs, concordance of coefficients times the rebuilt SD, number of published estimates inside the interval; before correction (ten grids) and after 30 refits with the settings in the authors' script (359 trees, depth 3, learning rate 0.03, rows 0.8, columns 0.8, minimum cover 5). Reported whatever the result.
- **Disclosure grid, reading rule.** The files with default settings and the published files were read with the refined grid, the grid of depths and leaf sizes with the plain grid, so the two sets could not be compared. The same 165 files are read again with the refined grid (M = 5,000, three refinements). The new numbers replace the old ones in the text, the figure and the tables; the old file stays in the archive (`bdm_small_leaves.csv`, plain grid; `bdm_small_leaves_refined.csv`, refined grid).
- **PhysioNet with the recommended settings (written 23 Dec, 05:45, before the runs).** The audit of PhysioNet had used ten plain grids. A pilot of this review (10 of the 50 files, three refined grids) showed that the two signs reported so far (creatinine, temperature) depend on the grid. The audit is therefore run again with the settings that the paper recommends, and the new numbers replace the old ones as the main result, whatever they are; the plain-grid numbers stay in the supplement.
  - *own*: the same 50 ensembles (same seeds; the first plain grid must reproduce the stored estimate), ten refined grids (M = 5,000, three refinements, relaxation rule), averaged, variance across grids added as before. Methods on the same grids: TreeIPF, Marg-IPF, Unif-rootn, Naive-Unif, PD, ALE; the working model fitted to the ensemble at the real values. Leaf-box mixture, table design and recursion do not use the rebuilt distribution and are kept.
  - *xgb*: 50 XGBoost files (settings of Study 7, seeds 9960001 to 9960050), same reading, and the bootstrap with 30 refits (M = 2,500). Methods: TreeIPF with and without bootstrap, Marg-IPF, table design, uniform designs, recursion, the model at the real values.
  - Reported for every method: concordance, signs (all ten, and creatinine and temperature one by one), distance in full-data SEs, full-data estimates inside, SE ratio; cohort size, means, correlations.
- **Table design with its own bootstrap (`tableboot`).** Same 400 cohorts and files as `margboot` (rho = 0.7, n = 600 and 1500, both outcomes, 100 cohorts each). Bootstrap cohorts are drawn from the design (independent normal or binary predictors with the cohort's means and SDs), the model is refitted 30 times, every refit is read with the same design points. Compared with TreeIPF + bootstrap and Marg-IPF + bootstrap: bias, RMSE, coverage, Type I error.
- **Thresholds of the relaxation rule (`thresholds`).** Trigger 10%, 20%, 30% and target 40%, 50%, 60% (nine combinations) on the 50 METABRIC files and on the first 50 cohorts of each outcome of Study 9 with 50 predictors; one refined fit per file, then nine projections. Reported: concordance (genes), bias, RMSE and coverage before correction (Study 9). The rule of the paper (20%, 50%) is not changed afterwards.
