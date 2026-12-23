# retrain a scikit-learn forest on every bootstrap cohort in a folder (settings of
# sklearn_export.py) and write what a shared file holds: splits, leaf values, node counts
#
# usage: python sklearn_boot.py <folder with *.csv> <regression|classification> <seed>
# reads and deletes b_001.csv, b_002.csv, ...; writes b_001.json, ...

import json
import os
import sys

import numpy as np
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

from sklearn_export import tree_dict

folder, task, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
common = dict(n_estimators=200, max_features=0.5, min_samples_leaf=10, bootstrap=True, n_jobs=1)
for k, f in enumerate(sorted(f for f in os.listdir(folder) if f.endswith(".csv"))):
    path = os.path.join(folder, f)
    with open(path) as h:
        names = [c.strip('"') for c in h.readline().strip().split(",")]
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    X, y = d[:, :-1], d[:, -1]
    os.remove(path)
    if task == "classification":
        rf = RandomForestClassifier(random_state=seed + k, **common).fit(X, y.astype(int))
    else:
        rf = RandomForestRegressor(random_state=seed + k, **common).fit(X, y)
    out = {"task": task, "feature_names": names[:-1], "max_features": 0.5, "max_samples": None,
           "min_samples_leaf": 10, "trees": [tree_dict(e, task) for e in rf.estimators_]}
    with open(path.replace(".csv", ".json"), "w") as h:
        json.dump(out, h)
