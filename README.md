# Reproduction materials: regression coefficients and cohort statistics from shared tree-ensemble files

Code, simulation results and data preparation for the paper *TreeIPF: regression coefficients and cohort statistics from shared tree-ensemble files without patient data*.

TreeIPF reads a tree-ensemble model file that keeps the number of training patients in every node. From these counts it rebuilds the joint distribution of the predictors by iterative proportional fitting. It then fits a linear or logistic regression to the predictions of the ensemble, inside the region covered by the splits, and takes the cohort size from the root of the trees. A parametric bootstrap that trains the ensemble again, in two rounds, corrects the shrinkage of the coefficients. The same functions show what a file discloses about its training cohort.

For routine use there is an R package, `tree2glm`: https://github.com/ebrahimkhaled/tree2glm (version 0.3.0: https://doi.org/10.5281/zenodo.25708788). This archive holds the scripts that produced the numbers, tables and figures of the paper.

## Contents

```
code/
  00_tree_ipf_lib.R              TreeIPF functions and readers (rpart, XGBoost, scikit-learn, ranger)
  21_bdm_lib.R                   additions: refined grid, region rule, LightGBM reader, comparison methods,
                                 bootstrap with any refit
  22_bdm_checks.R                quick checks of these functions (about one minute)
  prepare_data.py                builds data/*.parquet from the raw stroke trial and PhysioNet downloads
  get_metabric.py                downloads the gene-expression data from cBioPortal
  get_public_models.py           downloads the published model files and compares the check sums

  01_run_simulations.R           Studies 1 to 5, and Study 1 at a correlation of 0.9 (task set 9)
  07_run_bootstrap.R             Study 6, bootstrap correction with 30 refits
  07b_bootstrap_more_draws.R     Study 6 with 200 refits, and the residual variance of every refit
  08_real_libraries.R            Study 7, files of XGBoost, scikit-learn and ranger
  13_hyperparameters.R           Study 8, tuning of the shared model
  23_bdm_studies.R               Study 9 (many); Study 7 with bootstrap and LightGBM (libs) and with missing
                                 values (missing); further comparison methods (rivals); their own bootstrap
                                 (margboot, tableboot); a rare outcome and a correlation of 0.9 (hard)
  12_, 12b_, 15_ to 18_, 34_     checks: tail rule, number of updates, grid size, number of refits, residual
                                 variance, co-split mass, thresholds of the region rule

  02_run_clinical_studies.R      Pima, first analysis of PhysioNet, stroke trial with own boosting code
  19_, 19b_                      PhysioNet with ten plain grids
  33_bdm_physionet.R             PhysioNet with refined grids (numbers of the article)
  31_bdm_metabric.R              gene expression, METABRIC
  24_bdm_real_data.R             stroke trial with XGBoost files, default files of the libraries, small leaves,
                                 cohort size, grid noise, further comparison methods
  09_privacy_leakage.R           disclosure: depth and minimum leaf size
  30_, 30b_                      model files published by other groups
  29_bdm_timing.R                computing times

  40_rev_boot_lib.R              bootstrap correction in rounds
  42_rev_lib.R                   class weights undone, counts from node values, co-split mass of every pair
  41_rev_pilot.R                 pilot for the choice of the correction (own seeds)
  44_rev_studies.R               second round for Studies 6 to 9 and for the comparison methods; class weights,
                                 default settings, correlated null predictor, common paths, wrong settings
  45_rev_sklearn_worker.py       trains the scikit-learn forests for 44
  46_rev_real.R                  second round for the real data and the published files; tied patients
  43_rev_node_values.R           counts computed again from node values and gains
  47_rev_published_weights.R     number of events from the starting values of the published files
  49_rev_toy.R, 50_rev_leak_parts.R   worked example of Figure 1; estimate of the correlated null predictor in parts
  51_rev_corr04.R                comparison with the two closest methods, each with its own bootstrap, at a
                                 correlation of 0.4
  48_rev_collect.R               summaries of all these runs

  10_, 26_                       performance measures with Monte Carlo SEs
  11_, 27_, 27b_, 36_            tables; 36 brings the names of the methods in line with the article
  35_bdm_figures_modern.R        Figures 2 to 7; 35b_overview_figure.R draws Figure 1
  14_, 32_                       Additional file 2 (workbook)
data/      analysis files, sources, licences and exclusion counts (DATA_README.md)
results/   summary files; replicates.zip and replicates_later_studies.zip hold one file per replicate;
           one_round/ keeps the summaries of the first version of the bootstrap (one round)
figures/   the seven figures of the article
rules/     the rules of the later studies, written before the runs
```

`bdm` in a file name marks the later studies and `rev` the last ones, with two rounds of the bootstrap. In the summary files `TreeIPF + bootstrap` stands for two rounds. The code uses the short names of the working period. The article calls them as follows: `Oracle`, full-data regression; `Oracle-interior`, full-data regression inside the region; `glm`, full-data regression of the clinical data; `Unif-rootn`, Unif-size; `Table 1 design`, baseline-table method. The README sheet of Additional file 2 has the full list.

## Tables and figures from the stored results

Unzip `results/replicates.zip` and `results/replicates_later_studies.zip` into `results/reps/`. Run everything from the top folder of the archive (or set the environment variable `TREEIPF_ROOT` to it). This takes a few minutes.

```
Rscript code/10_summarise_results.R
Rscript code/26_bdm_summaries.R
Rscript code/31_bdm_metabric.R collect
Rscript code/33_bdm_physionet.R collect
Rscript code/48_rev_collect.R S6,hard,libs,many,marg,leak,weights,default,markov,wrong,metabric,physio,ist,ties
Rscript code/11_make_tables.R
Rscript code/27_bdm_tables.R
Rscript code/27b_rev_tables.R
python  code/36_bdm_names.py
Rscript code/35_bdm_figures_modern.R
python  code/32_bdm_additional_file_2.py
```

The LaTeX tables are written to `tables/`, the figures to `figures/` and the workbook to the top folder.

## Full run

The number after the study is the number of worker processes. Every replicate is saved as soon as it is finished, and a second run skips what exists. Seeds are fixed in the scripts. The full set takes several days on one desktop computer.

```
python  code/prepare_data.py <folder with the raw stroke trial and PhysioNet files>
Rscript code/22_bdm_checks.R

Rscript code/01_run_simulations.R 1,2,3,4,5 8
Rscript code/01_run_simulations.R 9 8
Rscript code/07_run_bootstrap.R 8 30 100
Rscript code/07b_bootstrap_more_draws.R 8 200 100
Rscript code/07b_bootstrap_more_draws.R 8 30 100 gaussian_linear
Rscript code/08_real_libraries.R 8
Rscript code/13_hyperparameters.R 8
Rscript code/12_checks.R 2
Rscript code/02_run_clinical_studies.R 8
Rscript code/19_physionet_ten_grids.R 8
Rscript code/19b_physionet_inside_mass.R 8
Rscript code/09_privacy_leakage.R 8
Rscript code/15_bootstrap_size.R
Rscript code/15b_sigma2_bootstrap.R
Rscript code/16_pair_diagnostic.R 8
Rscript code/16b_interaction_depth.R 8
Rscript code/17_grid_size_check.R 8
Rscript code/17b_grid_physionet_followup.R 8
Rscript code/18_rho09_summary.R

Rscript code/23_bdm_studies.R many,libs,rivals,margboot,tableboot,hard,missing 8
Rscript code/24_bdm_real_data.R ist,default,small,smallref,nhat,noise,audit 8
Rscript code/33_bdm_physionet.R own 8
Rscript code/33_bdm_physionet.R xgb 8
python  code/get_metabric.py
Rscript code/31_bdm_metabric.R prep
Rscript code/31_bdm_metabric.R run 8
Rscript code/34_bdm_thresholds.R 8
Rscript code/29_bdm_timing.R

python  code/get_public_models.py
Rscript code/30_bdm_public_files.R 1
Rscript code/30b_bdm_public_compare.R rows,means
Rscript code/30b_bdm_public_compare.R coef 4 diagnosis
Rscript code/30b_bdm_public_compare.R dcoef 4

Rscript code/41_rev_pilot.R 8 12
Rscript code/44_rev_studies.R round2,libs2,many2,marg2,weights,leak,default,markov,wrong2 8
Rscript code/46_rev_real.R physio,metabric,istxgb,istown,lung,diabetes,ties 8
Rscript code/43_rev_node_values.R physio
Rscript code/43_rev_node_values.R pima
Rscript code/43_rev_node_values.R diabetes
Rscript code/43_rev_node_values.R published
Rscript code/47_rev_published_weights.R
Rscript code/49_rev_toy.R
Rscript code/50_rev_leak_parts.R 4
Rscript code/51_rev_corr04.R run 8
Rscript code/51_rev_corr04.R collect
```

`Rscript code/48_rev_collect.R coef` joins the results for the lung nodule and the diabetes file. It needs the stored fits of these files, so it runs only after `30_bdm_public_files.R`.

Then the commands of the section above. Versions: R 4.4.1 with rpart 4.1.23, data.table, Matrix, MASS, metafor 4.8-0, arrow, jsonlite, readxl, xgboost 3.2.1.1, lightgbm 4.7.0, ranger 0.18.0, ggplot2, patchwork and ggrepel; Python 3.13 with scikit-learn 1.8.0, pandas, pyarrow and openpyxl.

## Published model files

The 13 model files of other groups are not part of the archive. `data/public_models/sources.csv` gives the address, the licence and the publication of every file, and `SHA256SUMS.txt` the check sums of the files that we used. Also left out are the stored fits of these files, because they contain the trees, and the rebuilt means of predictors for which the owners published no number. `30_bdm_public_files.R` makes both again from the downloaded files.

## Data

- International Stroke Trial database (version 2), University of Edinburgh DataShare, https://doi.org/10.7488/ds/104, Open Data Commons Attribution License. Please cite Sandercock et al. (2011), Trials 12:101.
- PhysioNet/Computing in Cardiology Challenge 2012, https://physionet.org/content/challenge-2012/1.0.0/, Open Data Commons Attribution License. Please cite Silva et al. (2012) and Goldberger et al. (2000), Circulation 101:e215-e220.
- METABRIC, cBioPortal study `brca_metabric`, Open Database License; downloaded by a script and not included. Please cite Curtis et al. (2012), Nature 486:346-352, Rueda et al. (2019), Nature 567:399-404, and Cerami et al. (2012), Cancer Discovery 2:401-404.
- Pima Indians diabetes data from the R package `MASS` (Smith et al., 1988).

## Licence

Code: MIT (see LICENSE). The data keep their original licences.
