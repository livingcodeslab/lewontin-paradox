#!/usr/bin/env python3
"""Build a direction-level provenance manifest for the two PAF branches.

The inventory lists the synchronized source-wave directions. Per-pair
`.complete.json` records identify the exact one-to-one derivatives and
their source checksums. Legacy SweepGA and current window/mask files are
linked by the same raw direction stem. Missing directions are retained in
the manifest with their processing status rather than silently dropped.
"""
import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd


def sha256_file(path, chunk=8 * 1024 * 1024):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inventory", type=Path,
                    default=Path("results/vgp500/v1/pair_inventory_species.tsv"))
    ap.add_argument("--raw-root", type=Path,
                    default=Path("/moosefs/erikg/vgp/pri_alt/raw"))
    ap.add_argument("--exact-root", type=Path,
                    default=Path("/moosefs/erikg/vgp/pri_alt/results/pairs"))
    ap.add_argument("--sweepga-root", type=Path,
                    default=Path("/moosefs/erikg/vgp/pri_alt/results/pairs_swdef"))
    ap.add_argument("--legacy-windows", type=Path,
                    default=Path("/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1"))
    ap.add_argument("--current-work", type=Path,
                    default=Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1/tract_work"))
    ap.add_argument("--summary", type=Path,
                    default=Path("results/vgp500/v1/summary.tsv"))
    ap.add_argument("--upstream", type=Path,
                    default=Path("docs/upstream-alignment-record/pairs.tsv"))
    ap.add_argument("--out", type=Path,
                    default=Path("results/vgp500/v1/alignment_manifest.tsv"))
    ap.add_argument("--hash-missing", action="store_true",
                    help="hash raw directions absent from .complete.json")
    args = ap.parse_args()

    inv = pd.read_csv(args.inventory, sep="\t", dtype=str)
    upstream = {}
    if args.upstream.is_file():
        up = pd.read_csv(args.upstream, sep="\t", dtype=str)
        for _, u in up.iterrows():
            upstream[u["file"].replace(".paf.gz", "")] = u
    failures = {}
    summary = pd.read_csv(args.summary, sep="\t", dtype=str)
    for pair, g in summary.groupby("pair_id"):
        failed = g[g.direction_coverage == "FAIL"]
        if failed.empty:
            continue
        values = []
        for column in g.columns:
            if column in ("pair_id", "direction_coverage"):
                continue
            values.extend(failed[column].dropna().astype(str))
        messages = sorted({v for v in values if v and v != "FAIL"})
        if messages:
            failures[pair] = " | ".join(messages)

    rows = []
    for _, item in inv.iterrows():
        pair = f"{item.acc_a}__{item.acc_b}"
        raw_names = item.files.split(";")
        complete = {}
        complete_path = args.exact_root / pair / ".complete.json"
        if complete_path.is_file():
            record = json.loads(complete_path.read_text())
            for direction, values in record.get("per_direction", {}).items():
                complete[Path(values["input_path"]).name] = (direction, values)
        for raw_name in raw_names:
            raw_path = args.raw_root / raw_name
            stem = raw_name[:-7] if raw_name.endswith(".paf.gz") else raw_name
            direction, values = complete.get(raw_name, (None, None))
            exact_name = f"{pair}.{direction}.1to1.paf.gz" if direction else ""
            exact_path = (args.exact_root / pair / exact_name
                          if direction else None)
            sweepga = args.sweepga_root / f"{stem}.paf"
            legacy = args.legacy_windows / f"{stem}.win"
            current_window = args.current_work / "windows" / f"{stem}.win"
            current_mask = args.current_work / "core_masks" / f"{stem}.core.bed"
            if direction:
                status = "usable_exact_1to1"
            elif not raw_path.exists():
                status = "missing_from_raw_directory"
            else:
                status = "excluded_from_processed_tables"
            sha = values.get("input_sha256", "") if values else ""
            if not sha and args.hash_missing and raw_path.is_file():
                sha = sha256_file(raw_path)
            rows.append({
                "pair": pair,
                "species": item.org_a,
                "acc_a": item.acc_a,
                "acc_b": item.acc_b,
                "assembly_a": item.asm_a,
                "assembly_b": item.asm_b,
                "raw_direction": stem,
                "raw_filename": raw_name,
                "raw_s3_uri": "s3://genomeark/working/staging/all_vs_all_alignments/pri_alt/raw/" + raw_name,
                "raw_present": raw_path.is_file(),
                "raw_bytes": raw_path.stat().st_size if raw_path.is_file() else "",
                "raw_sha256": sha,
                "upstream_listed": stem in upstream,
                "upstream_filtered_bytes": (
                    upstream[stem]["filtered_bytes"]
                    if stem in upstream else ""),
                "exact_direction": direction or "",
                "exact_paf_path": str(exact_path) if exact_path else "",
                "exact_present": bool(exact_path and exact_path.is_file()),
                "processing_status": status,
                "failure_or_exclusion": failures.get(pair, "") if status == "excluded_from_processed_tables" else "",
                "sweepga_paf_path": str(sweepga),
                "sweepga_present": sweepga.is_file(),
                "legacy_window_path": str(legacy),
                "legacy_window_present": legacy.is_file(),
                "current_window_path": str(current_window),
                "current_window_present": current_window.is_file(),
                "current_mask_path": str(current_mask),
                "current_mask_present": current_mask.is_file(),
            })
    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    counts = out.processing_status.value_counts().to_dict()
    print("wrote", args.out, len(out), "directions", counts)
    print("exact", int(out.exact_present.sum()),
          "legacy windows", int(out.legacy_window_present.sum()),
          "current windows", int(out.current_window_present.sum()),
          "current masks", int(out.current_mask_present.sum()))
    if upstream:
        missing = sorted(set(upstream) - set(out.raw_direction))
        print("upstream directions", len(upstream),
              "| synchronized", int(out.upstream_listed.sum()),
              "| upstream-only", len(missing))
        for name in missing:
            print("   upstream-only:", name, "->",
                  upstream[name]["organism"])


if __name__ == "__main__":
    main()
