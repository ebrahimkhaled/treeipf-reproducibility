# one scikit-learn random forest with default settings, saved as json (see sklearn_export.py)
# usage: python sklearn_default.py <csv with columns X..., y> <json>
import json
import sys

import numpy as np
from sklearn.ensemble import RandomForestClassifier

from sklearn_export import tree_dict

with open(sys.argv[1]) as h:
    names = [c.strip('"') for c in h.readline().strip().split(",")]
d = np.loadtxt(sys.argv[1], delimiter=",", skiprows=1)
rf = RandomForestClassifier(random_state=77, n_jobs=2).fit(d[:, :-1], d[:, -1].astype(int))
with open(sys.argv[2], "w") as h:
    json.dump({"task": "classification", "feature_names": names[:-1], "max_features": None, "max_samples": None,
               "trees": [tree_dict(e, "classification") for e in rf.estimators_]}, h)
