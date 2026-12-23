# builds Additional file 2: every summary result of the paper in one workbook
# usage: python 14_additional_file_2.py
import os
import pandas as pd

root = os.environ.get("TREEIPF_ROOT", ".")
res = os.path.join(root, "results")
out = os.path.join(root, "Additional file 2.xlsx")

sheets = [
    ("sim_S1_performance", "Study 1: all methods, settings and coefficients"),
    ("sim_S1_decomposition", "Study 1: ensemble and reconstruction parts of the bias"),
    ("sim_S1_info", "Study 1: rebuilt correlation, trees, mass inside region, divergence"),
    ("sim_S1_splits", "Study 1: splits and split-routed mass per predictor"),
    ("sim_S2_performance", "Study 2: tree depth"),
    ("sim_S2_info", "Study 2: information per setting"),
    ("sim_S3_performance", "Study 3: trimming budget"),
    ("sim_S4_performance", "Study 4: power"),
    ("sim_S5_performance", "Study 5: nonlinear, rare events, p = 12"),
    ("sim_S5_splits", "Study 5: splits per predictor"),
    ("sim_S6_bootstrap", "Study 6: parametric bootstrap"),
    ("sim_S7_libraries", "Study 7: XGBoost, scikit-learn and ranger files"),
    ("sim_S7_library_info", "Study 7: cohort size and residual variance read from the files"),
    ("sim_S8_tuning", "Study 8: other tunings of the shared ensemble"),
    ("sim_S8_wrong_hyper", "Study 8: bootstrap with wrong hyperparameters"),
    ("checks_sigma2", "Checks: residual variance"),
    ("checks_pad", "Checks: tail rule (pad)"),
    ("checks_intercept", "Checks: intercept and tail rule"),
    ("checks_grid", "Checks: grid Monte Carlo error"),
    ("checks_pad_physionet", "Checks: tail rule on PhysioNet"),
    ("clinical_audit_summary", "Clinical audits: concordance and agreement per method"),
    ("clinical_audit_terms", "Clinical audits: per predictor over 50 runs"),
    ("clinical_moments_summary", "Clinical audits: rebuilt means and SDs"),
    ("clinical_correlation_summary", "Clinical audits: rebuilt correlations"),
    ("clinical_audit_coefficients", "Clinical audits: every run and method"),
    ("physionet_details", "PhysioNet: temperature and ventilation details"),
    ("physionet_alpha_sensitivity", "PhysioNet: trimming budget 0.02 vs 0.05"),
    ("physionet_ten_grids", "PhysioNet audit: ten-grid estimates per run (mean, SE, SD across grids)"),
    ("physionet_xgboost", "PhysioNet: XGBoost JSON file (ten grids)"),
    ("physionet_inside_mass", "PhysioNet: share of the rebuilt mass inside the fitting region"),
    ("ist_top12_countries", "IST: the 12 countries"),
    ("ist_country_estimates", "IST: country-level estimates"),
    ("ist_meta_analysis", "IST: all meta-analyses"),
    ("ist_meta_regression", "IST: meta-regression on model type"),
    ("privacy_leakage", "Disclosure study: every run"),
    ("sim_S1_rho09_performance", "Study 1 at rho = 0.9: all methods and coefficients"),
    ("sim_S1_rho09_decomposition", "Study 1 at rho = 0.9: ensemble and reconstruction parts of the bias"),
    ("sim_S1_rho09_info", "Study 1 at rho = 0.9: rebuilt correlation and information per setting"),
    ("sim_S1_rho09_compare", "Study 1: rho = 0.9 next to rho = 0.7"),
    ("pair_diagnostic_sim", "Co-split mass and share of correlation rebuilt, simulation (Table S17)"),
    ("pair_diagnostic_clinical", "Co-split mass and share of correlation rebuilt, Pima and PhysioNet"),
    ("pair_diagnostic_sim_depth", "Interaction depth against co-split mass, simulation"),
    ("pair_diagnostic_clinical_depth", "Interaction depth against co-split mass, Pima and PhysioNet"),
    ("checks_grid_size", "Grid size M: bias and variance across grids, simulation (Table S18)"),
    ("checks_grid_size_physionet", "Grid size M: variance across grids, PhysioNet (Table S19)"),
    ("sim_S6_bootstrap_by_B", "Study 6: 30, 50, 100 and 200 bootstrap draws (Table S20)"),
    ("sim_S6_bootstrap_by_B_headline", "Study 6: headline results by number of bootstrap draws"),
    ("sim_S6_bootstrap_mc_error", "Study 6: Monte Carlo error of the bootstrap within a cohort"),
    ("sim_S6_sigma2_inflation", "Residual variance: inflation seen in the bootstrap draws"),
    ("sim_S6_sigma2_correction", "Residual variance: bootstrap-corrected estimate"),
    ("sim_S6_sigma2_coverage", "Residual variance: coverage with the corrected estimate"),
]

readme = []
with pd.ExcelWriter(out, engine="openpyxl") as xw:
    for name, desc in sheets:
        f = os.path.join(res, name + ".csv")
        if not os.path.exists(f):
            continue
        d = pd.read_csv(f)
        sheet = name[:31]
        d.to_excel(xw, sheet_name=sheet, index=False)
        readme.append({"sheet": sheet, "content": desc, "rows": len(d)})
    pd.DataFrame(readme).to_excel(xw, sheet_name="README", index=False)
print("wrote", out, len(readme), "sheets")

# put the README sheet first
from openpyxl import load_workbook
wb = load_workbook(out)
wb.move_sheet("README", offset=-(len(wb.sheetnames) - 1))
wb.save(out)
