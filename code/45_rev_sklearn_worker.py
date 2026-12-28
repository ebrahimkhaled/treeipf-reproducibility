# trains one scikit-learn forest per input line and writes its trees as json (used by 44_rev_studies.R)
# requests come line by line on the standard input, or as files request.txt in the folder given as argument
# line: csv path, json path, regression|classification, seed, study7|default, none|balanced  (tab separated)
# study7: settings of sklearn_export.py; default: the defaults of the library
import json
import os
import sys
import time

import numpy as np
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

from sklearn_export import tree_dict

def requests():
    if len(sys.argv) < 2:
        yield from sys.stdin
        return
    box, last = sys.argv[1], time.time()
    req = os.path.join(box, "request.txt")
    while time.time() - last < 900 and os.path.isdir(box) and not os.path.exists(os.path.join(box, "stop")):
        if os.path.exists(req):
            with open(req) as h:
                line = h.read()
            os.remove(req)
            yield line
            last = time.time()
        else:
            time.sleep(0.005)


for line in requests():
    line = line.rstrip("\r\n")
    if not line:
        continue
    src, dst, task, seed, settings, weight = line.split("\t")
    with open(src) as h:
        names = [c.strip('"') for c in h.readline().strip().split(",")]
    d = np.loadtxt(src, delimiter=",", skiprows=1)
    X, y = d[:, :-1], d[:, -1]
    par = dict(random_state=int(seed), n_jobs=1)
    if settings == "study7":
        par.update(n_estimators=200, max_features=0.5, min_samples_leaf=10)
    if task == "classification":
        if weight == "balanced":
            par["class_weight"] = "balanced"
        rf = RandomForestClassifier(**par).fit(X, y.astype(int))
    else:
        rf = RandomForestRegressor(**par).fit(X, y)
    out = {"task": task, "feature_names": names[:-1], "max_features": None, "max_samples": None,
           "min_samples_leaf": None, "trees": [tree_dict(e, task) for e in rf.estimators_]}
    with open(dst, "w") as h:
        json.dump(out, h)
    with open(dst + ".ok", "w") as h:
        h.write("ok")
