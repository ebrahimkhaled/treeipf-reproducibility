# downloads the METABRIC data of the gene-expression example from the cBioPortal web API
# (study brca_metabric, Open Database License): expression of 16 genes and four clinical fields
#
# usage: python code/get_metabric.py [folder]             default: data/metabric
# then:  Rscript code/31_bdm_metabric.R prep              writes metabric_panel.csv (1,835 tumours, 495 relapses)
import json
import os
import ssl
import sys
import urllib.request

try:                                    # the certificate list of Python packages, if it is installed
    import certifi
    CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    CTX = ssl.create_default_context()

API = "https://www.cbioportal.org/api"
GENES = ("MKI67 AURKA BIRC5 CCNB1 MYBL2 GRB7 ERBB2 ESR1 PGR BCL2 SCUBE2 MMP11 CTSV GSTM1 CD68 BAG1").split()
CLINICAL = [("RFS_MONTHS", "PATIENT"), ("RFS_STATUS", "PATIENT"), ("ER_IHC", "PATIENT"), ("ER_STATUS", "SAMPLE")]

here = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "data", "metabric")
os.makedirs(out, exist_ok=True)


def ask(path, body=None):
    head = {"Accept": "application/json", "Content-Type": "application/json", "User-Agent": "treeipf-archive-script"}
    q = urllib.request.Request(API + path, headers=head, data=json.dumps(body).encode() if body else None)
    with urllib.request.urlopen(q, timeout=120, context=CTX) as u:
        return json.load(u)


def save(name, x):
    with open(os.path.join(out, name), "w", encoding="utf-8") as h:
        json.dump(x, h)


genes = {g: ask("/genes/" + g)["entrezGeneId"] for g in sorted(GENES)}
save("genes.json", genes)
x = ask("/molecular-profiles/brca_metabric_mrna/molecular-data/fetch?projection=SUMMARY",
        {"entrezGeneIds": list(genes.values()), "sampleListId": "brca_metabric_mrna"})
save("expression.json", x)
print("expression values:", len(x))
for field, kind in CLINICAL:
    x = ask(f"/studies/brca_metabric/clinical-data?clinicalDataType={kind}&attributeId={field}&projection=SUMMARY&pageSize=100000")
    save(field + ".json", x)
    print(field + ":", len(x))
