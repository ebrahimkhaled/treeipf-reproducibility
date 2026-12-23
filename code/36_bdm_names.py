# Names of methods and outcomes in the tables of Additional file 1 as in the article.
# Run after 11_make_tables.R and 27_bdm_tables.R; running it again changes nothing.
# usage: python 36_bdm_names.py
import glob
import os
import re

ms = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
article = {"tab_rivals.tex", "tab_libs_boot.tex"}                 # tables of the article, edited by hand
old_only = {"tab_study1.tex", "tab_public.tex", "tab_default.tex", "tab_libs.tex", "tab_ist.tex"}   # not in the files any more

names = [
    (r"Oracle\\inside", r"Full data\\inside"),
    (r"Oracle", "Full data"),
    (r"Unif-\\rootn", r"Unif-\\size"),
    (r"Unif-rootn", "Unif-size"),
    (r"Baseline-table design", "Baseline-table method"),
    (r"baseline-table design", "baseline-table method"),
    (r"Table design", "Table method"),
    (r"(table design)", "(table method)"),
    (r"Rebuilding part", "Reconstruction part"),
    (r"rebuilding part", "reconstruction part"),
    (r"linear outcome", "continuous outcome"),
    (r"Linear outcome:", "Continuous outcome:"),
    (r"logistic outcome", "binary outcome"),
    (r"uniform designs", "methods with uniform inputs"),
]


def rename(text, pairs=names):
    for a, b in pairs:
        text = text.replace(a, b)
    return text


changed = 0
for f in sorted(glob.glob(os.path.join(ms, "tables", "*.tex"))):
    if os.path.basename(f) in article | old_only:
        continue
    s = open(f, encoding="utf-8").read()
    t = rename(s)
    # the column that holds "Linear" and "Logistic" names the working model
    if re.search(r"(?m)^(Linear|Logistic) &", t):
        t = re.sub(r"(?m)^Outcome &", "Model &", t)
    if t != s:
        open(f, "w", encoding="utf-8", newline="\n").write(t)
        changed += 1
print("tables changed:", changed)
