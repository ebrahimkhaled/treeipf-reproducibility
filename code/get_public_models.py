# downloads the model files that other groups published and compares them with the check sums of the files we used
#
# usage: python code/get_public_models.py [folder]        default: data/public_models
# addresses, licences and publications: data/public_models/sources.csv
# The files are data: nothing in them is run, and the pickle of the lung nodule source is never loaded
# (30_bdm_public_files.R cuts the LightGBM text out of its bytes).
import csv
import hashlib
import os
import ssl
import subprocess
import sys
import urllib.request

try:                                    # the certificate list of Python packages, if it is installed
    import certifi
    CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    CTX = ssl.create_default_context()

here = os.path.dirname(os.path.abspath(__file__))
home = os.path.join(here, "..", "data", "public_models")
out = sys.argv[1] if len(sys.argv) > 1 else home

with open(os.path.join(home, "SHA256SUMS.txt"), encoding="utf-8") as h:
    sums = {name.lstrip("*"): s for s, name in (line.split() for line in h if line.strip())}

bad = 0
with open(os.path.join(home, "sources.csv"), encoding="utf-8", newline="") as h:
    for r in csv.DictReader(h):
        name = r["folder"] + "/" + r["file"]
        path = os.path.join(out, r["folder"], r["file"])
        os.makedirs(os.path.dirname(path), exist_ok=True)
        if not os.path.exists(path):
            q = urllib.request.Request(r["address"], headers={"User-Agent": "treeipf-archive-script"})
            with urllib.request.urlopen(q, timeout=120, context=CTX) as u, open(path, "wb") as f:
                f.write(u.read())
        with open(path, "rb") as f:
            same = hashlib.sha256(f.read()).hexdigest() == sums[name]
        bad += not same
        print("ok       " if same else "DIFFERENT", name)
if bad:
    print(bad, "file(s) differ from the ones we used: the source has changed, and the results may change with it")

# the South African model is in the old binary format of XGBoost
subprocess.run([sys.executable, "-I", os.path.join(here, "xgb_binary_to_json.py"),
                os.path.join(out, "covid_za", "pdig.0000309.s016.model"), os.path.join(out, "covid_za", "model.json")], check=True)
