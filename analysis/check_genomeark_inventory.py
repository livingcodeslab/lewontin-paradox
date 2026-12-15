"""Read public object names and sizes for the GenomeArk snapshot in this study.
Run from the project root. No AWS credentials or bulk PAF downloads required.
Optional --example streams a single public file to check SHA-256.
"""
import csv, hashlib, subprocess, sys
from urllib.parse import urlencode
from xml.etree import ElementTree as ET
from pathlib import Path
host = "https://genomeark.s3.amazonaws.com/"
stem = "working/staging/all_vs_all_alignments/pri_alt/"
def inventory(prefix):
    params = {"list-type": "2", "prefix": stem+prefix+"/", "max-keys": 1000}
    out = {}
    while True:
        b = subprocess.check_output(["curl","--fail","--silent","--show-error","--retry","2",host+"?"+urlencode(params,safe="/")])
        root = ET.fromstring(b)
        for entry in root.findall("{*}Contents"):
            name = entry.findtext("{*}Key").removeprefix(params["prefix"])
            out[name] = int(entry.findtext("{*}Size"))
        if root.findtext("{*}IsTruncated") != "true":
            return out
        params["continuation-token"] = root.findtext("{*}NextContinuationToken")
        assert params["continuation-token"]

def rows(file):
    with open(file) as f:
        return list(csv.DictReader(f, delimiter="\t"))

producer = {x["file"] for x in rows("docs/upstream-alignment-record/pairs.tsv")}
lab = {x["raw_filename"]:x for x in rows("results/vgp500/v1/alignment_manifest.tsv")}
assert len(producer)==1056 and len(lab)==1053
def check(prefix):
    remote = inventory(prefix)
    keys = {k for k in remote if k.endswith(".paf.gz")}
    diff = [(k, int(lab[k]["raw_bytes"]), remote[k]) for k in sorted(keys & lab.keys())
            if remote[k]!=int(lab[k]["raw_bytes"])]
    print(prefix, len(remote),"objects",len(keys),"PAFs",len(producer&keys),"producer filenames",
          len(lab.keys()&keys),"study filenames",len(lab.keys()&keys)-len(diff),"same size")
    print("Size discrepancies (filename, frozen, public)",diff[:20])
    print("Absent study filenames",sorted(lab.keys()-keys)[:20])
    print("Producer-only filenames present",sorted((producer-lab.keys()) & keys))
    print("Unlisted by producer",sorted(set(remote)-producer)[:8])
    assert set(lab)==keys and not diff, "GenomeArk raw inventory has changed"
    if "--example" in sys.argv:
        k = "GCA_008658365.1_vs_GCA_008658355.1.paf.gz"
        blob = subprocess.check_output(["curl","--silent","--show-error","--fail",host+stem+prefix+"/"+k])
        sha = hashlib.sha256(blob).hexdigest()
        assert sha == lab[k]["raw_sha256"]
        print("SHA-256 matches",k,sha)

check("raw")
