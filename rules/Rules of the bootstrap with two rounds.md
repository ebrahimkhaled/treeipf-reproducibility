# Rules of the bootstrap with two rounds and of the last studies (written 25 December 2026, 10:05, before the main runs)

Reason: an internal review of the paper. The labels A1 to A6, B and D are its points. This copy leaves out remarks on how the work was organised. Nothing else was changed.
Scripts: `code/40_rev_boot_lib.R`, `42_rev_lib.R`, `41_rev_pilot.R`, `43_rev_node_values.R`, `44_rev_studies.R`, `45_rev_sklearn_worker.py`.
All results go into the paper or Additional file 1, good or bad. No study is run again with other settings after its results are seen.
If a bug is found, the fix is written here and the whole study is run again.

## 1. Bootstrap correction (review point A5)

Reason: with one round (estimate minus bootstrap bias) the coverage of X1 and X2 stayed at 0.61 to 0.77 for a binary outcome and rho = 0.7.
Theory (Additional file 1, Section S1): one round leaves the square of the shrinkage, two rounds the cube.

**Pilot** (`41_rev_pilot.R`, seeds 7,101,001 and up, 11 settings, up to 24 cohorts each; not reported as evidence). Compared:
- `add`: one round, estimate minus bias (the present method);
- `hyb`: one round, estimate divided by the share that survives retraining (limited to 0.5 to 1); subtraction if the refits move away from zero;
- `A2`: two rounds, both by subtraction; the second round draws cohorts from the model with the coefficients of the first round;
- `H2`: two rounds, the first by division.
SE of the corrected estimate: (a) max(model-based SE, bootstrap SE of the last round x f), (b) max(model-based SE, bootstrap SE of the last round) x f, with f = |corrected / uncorrected| limited to 1 to 2.

**Choice, fixed now.** The correction with the lowest mean RMSE over the 44 coefficients with an effect; if a one-round correction is within 3% of the best, the one-round correction is taken.
SE rule (a) or (b): the one whose mean coverage over the 44 coefficients is closer to 0.95. The rejection rate of X5 must stay at or below 10% in the pooled pilot; if not, the other rule.
The choice is written below with date and time and is not changed after the main runs.
Amendment, 10:12, after 47 pilot cohorts and before any main run: if the two corrections with two rounds are within 3% of each other,
`A2` is taken, because it has one rule for both rounds and follows the theory. The pilot stops at 12 cohorts per setting.

**Main runs with the chosen correction**
- `round2`: the ten settings of Study 6, the rare outcome and the four settings with rho = 0.9 (100 cohorts each). The cohorts are those of the paper; their first round is kept, the second round gets new seeds (seed + 5,500,000).
- `libs2` (Study 7, 800 cohorts), `many2` (Study 9, 1,000 cohorts), `marg2` (Marg-IPF and baseline-table design with the same two rounds, 800).
- `leak` (new): X5 has no effect but a correlation of 0.7 with X1; both outcomes, n = 600 and 1,500, 100 cohorts each. Question: does shrinkage leak into a correlated null predictor, and does the correction remove it?
- Real data: PhysioNet (50 XGBoost files), METABRIC, stroke trial (both kinds of files), lung nodules, diabetes: same rounds, same rule. The number of refits that must split a predictor stays at 10 of 30.
Reported as before: median and lowest coverage over the coefficients with an effect, median relative bias, RMSE against one round and against no correction, Type I error of X5. The results with one round stay in Additional file 1.

## 2. Class weights (A1)
`weights`: rare outcome of Study 5 (n = 1,500, about 10% events), weight = patients without / with event, 100 cohorts for each of LightGBM (`scale_pos_weight`), XGBoost (`scale_pos_weight`) and scikit-learn
(`class_weight = "balanced"`); settings of Study 7; number of rounds by five-fold cross-validation with the AUC as criterion (the usual choice with weights), at least 15.
Every file is read twice: as it is, and with the weight undone (weight from the file for the two boosting libraries, from the recipe and the event share for scikit-learn).
Amendment, 10:07, before the main run (tried on one test cohort and on the two published files): a model with few rounds has moved its log odds by less than log w, so for the boosting
libraries the constant is chosen such that the mean risk over the rebuilt distribution equals the share of events, not as log w. The corrected estimates use the undone file; the refits use the same weight.
Reported: cohort size, mean risk against the event share, bias, ratio of mean SE to empirical SD, coverage before and after correction, Type I error.
Published files (`47_rev_published_weights.R`): the starting value of a boosted model is the log odds of the share of events; for every file that has one, the number of events that it implies is compared with the published number.
The two COVID-19 test files were trained with `is_unbalance`; their mean risk is reported beside the share of events in the file.
No new published file is added.

## 3. Files with default training settings (part B of the review: "unknown")
`default`: 100 cohorts of Study 7 for each library and outcome, trained with the defaults of the library (100 rounds for boosting). TreeIPF with M = 5,000 and three refinements; refits M = 2,500, one refinement.
Residual variance for boosting files with a continuous outcome: five-fold validation error. Reported as for Study 7.

## 4. Which correlations come back (part D)
`markov`: hand-made depth-two boosted files (200 trees, n = 3,000), true correlation of X2 and X3 about 0.82; share of trees that split on both along one path 0, 10%, 25%, 50%, 100%; 50 cohorts each. Reported: mean rebuilt correlation.

## 5. Node values (A4)
`43_rev_node_values.R`: files of PhysioNet and Pima for XGBoost, LightGBM and scikit-learn, and the published diabetes file: error of the node shares computed from the node values, cohort size from the gain, rebuilt means and correlations with and without the counts.

## 6. Ties in the bootstrap cohorts (A5, second part)
First 25 cohorts of the four settings of Study 6 with n = 1,500 and a correct working model: first round with and without moving every drawn patient at random inside its knot interval (which changes no leaf share). Reported: mean and largest change of the corrected estimate in units of its SE.
The same once for the diabetes file (148,186 patients).

## Choice after the pilot (25 December 2026, 10:44, before any main run)
132 cohorts, 12 per setting, none failed. Mean RMSE over the 44 coefficients with an effect: no correction 0.210, `add` 0.143, `hyb` 0.138, `A2` 0.131, `H2` 0.128; regression on the patient data inside the region 0.119.
The best one-round correction is 8% above the best, so two rounds are taken. `A2` is within 3% of `H2`, so **`A2`** is taken (two rounds, both by subtraction).
SE rule: mean coverage 0.904 with (a) and 0.952 with (b), so **(b)** is taken: max(model-based SE, bootstrap SE of the second round) x f, f = |corrected / uncorrected| limited to 1 to 2.
Rejection rate of X5: 0% in the nine settings where X5 is independent, 3 of 22 in the two settings where it is correlated with X1, with every correction. The study `leak` (400 cohorts) will show how large this is; it is reported whatever it gives.

## Amendment, 25 December 2026, 20:25 (before the run)
`wrong2`: the part of Study 8 with wrong training settings in the bootstrap (50 cohorts, binary outcome: subsampling taken as 1, leaf penalty taken as 0, half the number of trees, and the correct settings) is repeated with two rounds of 30 refits,
because the paper now recommends two rounds. Reported as before: relative bias and coverage of the corrected estimates, whatever they are.
`leak_parts` (`50_rev_leak_parts.R`): no new cohorts, only the split of the estimate for X1 and X5 into the part that is in the model and the part that TreeIPF adds.

## Notes during the runs (25 December 2026, 23:55)
- `weights` and `libs2`, scikit-learn: the small Python process that trains the forests died in 16 replicates because the memory of the computer was full. These replicates had too few refits in the second round, and in seven of them the first forest
  was read from an old file. The exchange was rewritten (a folder for each process, a new process if no answer comes) and the 16 replicates were run again with the same seeds. The other replicates were checked: the first forest of all 100
  cohorts with class weights was trained once more directly and gave the stored estimates, and eight complete replicates were repeated and compared. The only rounded numbers that changed are those for files with ignored class weights in scikit-learn (median SE/SD 0.76, before 0.77; median coverage 0.545).
- `43_rev_node_values.R` was extended after the first results: cohort size of LightGBM files (splits of the two children of the root) and of classification forests (shares of events as ratios of whole numbers), and the nine published LightGBM files.
- Ties: the correction changes by 0.15 SE at most (mean over 25 cohorts), so the simple version stays.

## Amendment, 26 December 2026, 02:15 (written before the run)
Reason: the second round of the internal review notes that the two closest methods had their own bootstrap only at a correlation of 0.7.
`corr04` (`51_rev_corr04.R`): the same comparison at a correlation of 0.4. First 100 cohorts of Study 1 with n = 600 and 1,500, both outcomes; TreeIPF, Marg-IPF and the baseline-table method on the same cohorts,
two rounds of 30 refits, the same rule for the SE. Reported as at 0.7 (coverage and bias of X1 and X2, RMSE against TreeIPF, rejection rate of X5), whatever the result.
The rule for the SE (factor f) is not changed: it was fixed before the main runs. The text says that it makes the intervals wider than needed, most for predictors without an effect.
