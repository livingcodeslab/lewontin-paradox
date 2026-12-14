#!/usr/bin/env python3
"""Run the phase2 probe on existing PAFs/core masks and aggregate entries.

No realignment or network access. Raw direction files contain per-genomic-
block sufficient statistics; compact entry summaries and block bootstrap
intervals are written separately.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess as sp
import time

from summarize2 import (read_counts, read_qc, read_blocks, entries_for_rows,
                        bootstrap_key, write_tsv, histogram_rows)

BASE = Path(__file__).resolve().parent
BINARY = Path(os.environ.get("PHASE2_BIN", BASE / "bin/phase2"))
V = Path("results/vgp500/v1")

def table(file):
    with file.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def resolve(acc):
    text = sp.check_output(
        ["bash", "-c", 'source analysis/fasta_paths.sh && find_asm "$1"', "phase2", acc],
        text=True).strip()
    path = Path(text)
    if not path.is_file():
        raise FileNotFoundError(path)
    for suffix in ([".fai", ".gzi"] if path.suffix == ".gz" else [".fai"]):
        if not Path(text + suffix).is_file():
            raise FileNotFoundError("Missing existing index " + text + suffix)
    return path

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pair-root", type=Path,
                   default=Path(os.getenv("PAIR_ROOT", "/moosefs/erikg/vgp/pri_alt/results/pairs")))
    p.add_argument("--mask-dir", type=Path,
                   default=Path(os.getenv("MASK_DIR", str(V / "tract_work/core_masks"))))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--pairs", nargs="+", help="Exact pair IDs; defaults to parents.ids")
    p.add_argument("--run", action="store_true")
    p.add_argument("--raw-only", action="store_true",
                   help="produce direction files only; collect separately")
    p.add_argument("--resume", action="store_true",
                   help="reuse validated output files and retry failures")
    p.add_argument("--retries", type=int, default=3,
                   help="retries per direction after transient I/O errors")
    p.add_argument("--jobs", default=2, type=int)
    p.add_argument("--reps", default=8, type=int)
    p.add_argument("--seed", default=1729, type=int)
    p.add_argument("--null-block", default=20, type=int,
                   help="W/S variants per local sign-permutation block")
    p.add_argument("--block-size", default=5000000, type=int)
    p.add_argument("--edge", default=0, type=int,
                   help="Linear-statistic margin from a contiguous run edge")
    p.add_argument("--bootstrap", default=200, type=int)
    a = p.parse_args()
    if not 2 <= a.reps <= 64 or a.jobs < 1:
        p.error("invalid jobs or reps")
    inventory = {x["acc_a"] + "__" + x["acc_b"]: x
                 for x in table(V / "pair_inventory_species.tsv")}
    known = {(x["pair"], x["dir"]): x for x in
             table(V / "swdef_audit/tract_opportunity_by_direction.tsv")}
    by_pair = {x["pair"]: x["species"] for x in
               table(V / "swdef_audit/tract_opportunity_by_pair.tsv")}
    default_ids = V / "phase_pilot/parents.ids"
    selected = list(dict.fromkeys(a.pairs if a.pairs else
                    (default_ids.read_text().split() if default_ids.is_file() else [])))
    if not selected:
        p.error("no pairs selected")
    for pair in selected:
        row = inventory[pair]
        print(pair, row["org_a"], row["type_a"], row["type_b"], sep="\t", flush=True)
    if not a.run:
        return
    inputs = []
    for pair in selected:
        root = a.pair_root / pair
        record = json.loads((root / ".complete.json").read_text())["per_direction"]
        if set(record) != {d for pid, d in known if pid == pair}:
            raise ValueError("Direction set changed for " + pair)
        for direction, expected in sorted(record.items()):
            paf = root / (pair + "." + direction + ".1to1.paf.gz")
            with gzip.open(paf, "rt") as fh:
                fields = next(line.split("\t") for line in fh
                              if line.strip() and not line.startswith("#"))
            q, t = [re.match(r"^(GC[AF]_\d+\.\d+)", fields[k]).group(1)
                    for k in (0, 5)]
            if set(pair.split("__")) != {q, t}:
                raise ValueError("Unexpected sample IDs " + str(paf))
            mask = a.mask_dir / (q + "_vs_" + t + ".core.bed")
            if not mask.is_file() or not mask.stat().st_size:
                raise FileNotFoundError(mask)
            inputs.append((pair, direction, expected, paf, resolve(q), resolve(t), mask))
    a.out.mkdir(exist_ok=a.resume, parents=True)
    def execute(job):
        pair, direction, expected, paf, q, t, mask = job
        name = pair + "." + direction
        out = a.out / (name + ".tsv")
        if a.resume and out.is_file() and out.stat().st_size:
            return pair, direction, out
        seed = int.from_bytes(
            hashlib.sha256((name + "/" + str(a.seed)).encode()).digest()[:8], "big")
        tmp = a.out / (name + ".partial")
        start = time.monotonic()
        for attempt in range(a.retries + 1):
            try:
                with tmp.open("w") as fw:
                    sp.run([BINARY, paf, q, t, "20", "8000000", "target",
                            mask, "1000000"],
                           env=dict(os.environ, PHASE_REPS=str(a.reps),
                                    PHASE_SEED=str(seed),
                                    PHASE_NULL_BLOCK=str(a.null_block),
                                    PHASE_BLOCK_SIZE=str(a.block_size),
                                    PHASE_EDGE_BP=str(a.edge)),
                           stdout=fw, check=True)
                counts = read_counts(tmp)
                for key in ("matches", "mismatches", "target_cols"):
                    if counts[key] != int(expected[key]):
                        raise ValueError(name + " failed " + key)
                row = known[pair, direction]
                for key, field in (("con_sites", "n"),
                                   ("core_con_sites", "core_n")):
                    exp = 0 if row[field] in ("NA", "") else int(row[field])
                    if counts[key] != exp:
                        raise ValueError(name + " failed " + key)
                tmp.rename(out)
                break
            except Exception:
                tmp.unlink(missing_ok=True)
                if attempt >= a.retries:
                    raise
                time.sleep(5 * (attempt + 1))
        elapsed = round(time.monotonic() - start, 2)
        print("Validated", name, "seconds", elapsed, flush=True)
        return pair, direction, out
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        done = list(ex.map(execute, inputs))
    if a.raw_only:
        print("Wrote raw directions", len(done), flush=True)
        return
    all_rows = []
    qc_rows = []
    for pair, direction, path in done:
        all_rows.extend(read_blocks(path, pair, direction))
        qc_rows.extend(read_qc(path, pair, direction, by_pair[pair]))
    entries, blocks = entries_for_rows(all_rows, by_pair)
    write_tsv(entries, a.out / "phase2_entries.tsv")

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
    write_tsv(response_rows, a.out / "phase2_response_summary.tsv")
    # Pool QC by entry, category and tract component.
    retention = {}
    for r in qc_rows:
        key = (r["species"], r["cat"], r["component"])
        d = retention.setdefault(key, {"species": r["species"], "cat": r["cat"],
                                       "component": r["component"],
                                       "attempts": 0, "valid": 0})
        d["attempts"] += r["attempts"]
        d["valid"] += r["valid"]
    retention_rows = []
    for (species, cat, comp), r in sorted(retention.items()):
        r = dict(r)
        r["retention"] = r["valid"] / r["attempts"] if r["attempts"] else None
        retention_rows.append(r)
    write_tsv(retention_rows, a.out / "phase2_retention.tsv")
    write_tsv(histogram_rows(entries, "sign"), a.out / "phase2_sign_hist.tsv")
    write_tsv(histogram_rows(entries, "sat"), a.out / "phase2_sat_hist.tsv")
    write_tsv(histogram_rows(entries, "lin_all"), a.out / "phase2_linear_hist.tsv")
    if a.bootstrap:
        write_tsv(bootstrap_key(blocks, a.bootstrap), a.out / "phase2_bootstrap.tsv")
    print("Wrote", a.out / "phase2_entries.tsv")

if __name__ == "__main__":
    main()
