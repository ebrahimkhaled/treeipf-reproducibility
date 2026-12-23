# Additional file 2: every summary result in one workbook
# (the sheets of script 14 plus the new studies)
# usage: python 32_bdm_additional_file_2.py
import ast
import os
import re

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
res = os.path.join(root, "results")
out = os.path.join(root, "Additional file 2.xlsx")

# sheets of the earlier version, read from script 14 without running it
src = open(os.path.join(here, "14_additional_file_2.py"), encoding="utf-8").read()
old = ast.literal_eval(re.search(r"^sheets = (\[.*?^\])", src, re.S | re.M).group(1))
# table numbers in the old descriptions belong to the old supplement
old = [(n, re.sub(r"\s*\((?:co-split[^)]*, )?Table S\d+\)", "", d)) for n, d in old]
old = [(n, d.replace("Clinical audits:", "Clinical datasets:").replace("PhysioNet audit:", "PhysioNet:")) for n, d in old]

# "Table 1 design" in the result files is the baseline-table method of the article
new = [
    ("bdm_rivals_performance", "Study 1: leaf-box mixture, baseline-table method (named Table 1 design here), PD by recursion"),
    ("bdm_rivals_info", "Study 1: correlation in the leaf-box mixture and in the rebuilt distribution"),
    ("bdm_margboot_performance", "Study 6: Marg-IPF with its own bootstrap, next to TreeIPF"),
    ("bdm_tableboot_performance", "Study 6: baseline-table method (named Table 1 design here) with its own bootstrap"),
    ("bdm_hard_performance", "Study 6: bootstrap for a rare outcome and at rho = 0.9"),
    ("bdm_libs_performance", "Study 7: files of four libraries, with and without bootstrap"),
    ("bdm_libs_info", "Study 7: cohort size, correlation and residual variance read from the files"),
    ("bdm_missing_performance", "Study 7: XGBoost with 20% missing predictor values"),
    ("bdm_missing_info", "Study 7: cohort size and correlation with missing values"),
    ("bdm_many_performance", "Study 9: 5 to 100 predictors, all methods and coefficients"),
    ("bdm_many_info", "Study 9: region, effective number of grid points, time"),
    ("bdm_many_null", "Study 9: Type I error averaged over the predictors without effect"),
    ("bdm_thresholds", "Thresholds of the relaxation rule: METABRIC and Study 9 with 50 predictors"),
    ("bdm_clinical_methods", "PhysioNet (refined grids) and Pima: agreement of all methods with the full-data regression"),
    ("bdm_physio_coef", "PhysioNet, refined grids: every file, method and predictor (own = own boosting code, xgb = XGBoost)"),
    ("bdm_physio_mom", "PhysioNet, refined grids: true and rebuilt means and SDs"),
    ("bdm_physio_cors", "PhysioNet, refined grids: true and rebuilt correlations"),
    ("bdm_physio_meta", "PhysioNet, refined grids: every file"),
    ("bdm_cosplit_kept", "Share of the true correlation rebuilt, by co-split mass, all data with known correlations"),
    ("bdm_audit_rivals", "PhysioNet and Pima: further comparison methods, every run"),
    ("bdm_metabric_flow", "METABRIC: number of tumours at each step"),
    ("bdm_metabric_methods", "METABRIC: agreement per method"),
    ("bdm_metabric_meta", "METABRIC: every file"),
    ("bdm_metabric_coef", "METABRIC: every file, method and gene"),
    ("bdm_metabric_mom", "METABRIC: true and rebuilt means and SDs"),
    ("bdm_metabric_cors", "METABRIC: true and rebuilt correlations, co-split mass"),
    ("bdm_ist_xgb_countries", "Stroke trial: country-level estimates from XGBoost files"),
    ("bdm_ist_xgb_meta", "Stroke trial: meta-analyses of XGBoost files"),
    ("bdm_ist_meta_regression", "Stroke trial: meta-regression on the source of the estimates, both splits"),
    ("bdm_public_table", "Published files: overview"),
    ("bdm_public_summary", "Published files: content of every file and fit"),
    ("bdm_public_compare", "Published files: published and rebuilt means, one row per predictor"),
    ("bdm_public_cor", "Published files with public records: true and rebuilt correlations"),
    ("bdm_public_rows_means", "Published files with public records: true and rebuilt means"),
    ("bdm_public_coef_lung", "Lung nodules: coefficients from the public rows and from the file"),
    ("bdm_public_coef_diabetes", "Diabetes: published logistic regression and coefficients from the file"),
    ("bdm_default_files", "Disclosure: files with default library settings"),
    ("bdm_small_leaves_refined", "Disclosure: small leaves, means and correlations for every file (refined grid)"),
    ("bdm_small_leaves", "Disclosure: the same files read with the plain grid (first version)"),
    ("bdm_nhat", "Disclosure: cohort size read from the files of each library"),
    ("bdm_grid_noise", "Grid: variation between grids on PhysioNet, plain and refined"),
    ("bdm_timing", "Computing times"),
]

# the result files keep the names used in the code
names = [
    ("Table 1 design", "baseline-table method"),
    ("Oracle", "full-data regression on the patient data"),
    ("glm", "full-data regression (clinical data)"),
    ("Oracle-interior", "full-data regression inside the region"),
    ("Ensemble on true X", "working model fitted to the ensemble's predictions at the real predictor values (model part of the error)"),
    ("TreeIPF-Bag", "TreeIPF on the bagged ensemble"),
    ("TreeIPF alpha=...", "TreeIPF with this trimming budget"),
    ("TreeIPF vs full target", "TreeIPF, judged against the full-range coefficient"),
    ("TreeIPF, plain grid, strict region", "TreeIPF without grid refinement and without the relaxation rule"),
    ("A:distribution|region|scaling", "variant of the ablation"),
    ("   uniform, marginal, joint", "uniform inputs, product of the rebuilt marginals, rebuilt joint distribution"),
    ("   trim, full", "regression inside the region, regression on the full grid"),
    ("   rootn, grid", "SEs from the cohort size, SEs from the number of grid points"),
    ("A:joint|trim|rootn", "TreeIPF"),
    ("A:marginal|trim|rootn", "Marg-IPF"),
    ("Unif-rootn", "Unif-size (uniform inputs, SEs from the cohort size)"),
    ("A:uniform|trim|rootn", "Unif-size"),
    ("A:uniform|full|grid", "Naive-Unif"),
    ("covers as counts", "XGBoost covers used without the Hessian weighting"),
]

readme, missing = [], []
with pd.ExcelWriter(out, engine="openpyxl") as xw:
    for name, desc in old + new:
        f = os.path.join(res, name + ".csv")
        if not os.path.exists(f):
            missing.append(name)
            continue
        d = pd.read_csv(f)
        sheet = name[:31]
        assert sheet not in [r["sheet"] for r in readme], sheet
        d.to_excel(xw, sheet_name=sheet, index=False)
        readme.append({"sheet": sheet, "content": desc, "rows": len(d)})
    n_sheets = len(readme)
    rows = readme + [{}, {"sheet": "sheet names", "content": "every sheet has the name of its result file in the archive"}]
    rows += [{}, {"sheet": "name in the column 'method'", "content": "meaning in the article"}]
    rows += [{"sheet": a, "content": b} for a, b in names]
    pd.DataFrame(rows, dtype=object).to_excel(xw, sheet_name="README", index=False)

wb = load_workbook(out)
wb.move_sheet("README", offset=-(len(wb.sheetnames) - 1))
wb.active = 0
for ws in wb.worksheets:
    ws.sheet_view.tabSelected = ws.title == "README"
    ws.freeze_panes = "A2"
    for c in ws[1]:
        c.font = Font(bold=True)
        ws.column_dimensions[get_column_letter(c.column)].width = max(9, min(28, len(str(c.value)) + 3))
wb["README"].column_dimensions["A"].width = 34
wb["README"].column_dimensions["B"].width = 90
wb.save(out)
print("wrote", os.path.basename(out), n_sheets, "sheets | not found:", missing)
