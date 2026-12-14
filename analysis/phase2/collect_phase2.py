#!/usr/bin/env python3
"""Aggregate completed phase2 direction files without rerunning alignments."""
from pathlib import Path
from collections import defaultdict
import argparse
import csv
from summarize2 import (read_blocks, read_qc, entries_for_rows,
                        bootstrap_key, write_tsv, histogram_rows)

def table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("run_dir", type=Path)
p.add_argument("--bootstrap", type=int, default=200)
a = p.parse_args()
by_pair = {x["pair"]: x["species"] for x in
           table(Path("results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv"))}
rows, qc = [], []
for path in sorted(a.run_dir.glob("GCA_*.tsv")):
    pair, direction = path.stem.rsplit(".", 1)
    rows.extend(read_blocks(path, pair, direction))
    qc.extend(read_qc(path, pair, direction, by_pair[pair]))
entries, blocks = entries_for_rows(rows, by_pair)
write_tsv(entries, a.run_dir / "phase2_entries.tsv")

response_keys = [
    "species","cat","model","n_sites","n_complete","lin_all_n",
    "complete_frac","lin_frac","sign_meanB","sign_meanAbs","sign_meanB2",
    "sign_rms","sat_meanAbs","sat_meanB2","sat_rms",
    "lin_meanAbs","lin_meanB2","lin_rms","lin_complete_meanAbs",
    "lin_complete_meanB2","lin_complete_rms","null_sign_meanB2",
    "null_sat_meanB2","null_lin_meanB2","sign_B2_minus_null",
    "lin_B2_minus_null","ws_sign_opposes_single","ws_linear_opposes_single",
    "null_ws_sign_opposes_single","null_ws_linear_opposes_single",
]
response_rows = [{k: r.get(k) for k in response_keys} for r in entries]
write_tsv(response_rows, a.run_dir / "phase2_response_summary.tsv")
write_tsv(histogram_rows(entries, "sign"), a.run_dir / "phase2_sign_hist.tsv")
write_tsv(histogram_rows(entries, "sat"), a.run_dir / "phase2_sat_hist.tsv")
write_tsv(histogram_rows(entries, "lin_all"), a.run_dir / "phase2_linear_hist.tsv")
retention = {}
for r in qc:
    key = (r["species"], r["cat"], r["component"])
    d = retention.setdefault(key, {"species": r["species"], "cat": r["cat"],
                                       "component": r["component"],
                                       "attempts": 0, "valid": 0})
    d["attempts"] += r["attempts"]
    d["valid"] += r["valid"]
out = []
for (species, cat, comp), r in sorted(retention.items()):
    r = dict(r)
    r["retention"] = r["valid"] / r["attempts"] if r["attempts"] else None
    out.append(r)
write_tsv(out, a.run_dir / "phase2_retention.tsv")
if a.bootstrap:
    write_tsv(bootstrap_key(blocks, a.bootstrap),
              a.run_dir / "phase2_bootstrap.tsv")
print("Wrote", a.run_dir / "phase2_entries.tsv")
