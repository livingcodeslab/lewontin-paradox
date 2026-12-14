#!/usr/bin/env python3
"""Aggregate model/provider/month metadata from pi session JSONL files.

Only explicit model, provider and timestamp fields are read. Message
content is never parsed or emitted. Use this to check the tool-use record
without publishing prompts, transcripts, session identifiers or logs.
"""
import argparse
import collections
import datetime as dt
import json
from pathlib import Path


def month(value):
    if isinstance(value, str) and len(value) >= 7:
        return value[:7]
    if isinstance(value, (int, float)):
        try:
            seconds = value / 1000 if value > 1e12 else value
            return dt.datetime.fromtimestamp(
                seconds, dt.timezone.utc).strftime("%Y-%m")
        except (OverflowError, OSError, ValueError):
            return None
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("directories", nargs="+", type=Path)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    sessions = {}
    for directory in args.directories:
        for path in directory.glob("*.jsonl"):
            sessions[path] = set()
            with path.open(errors="ignore") as handle:
                for line in handle:
                    try:
                        record = json.loads(line)
                    except (json.JSONDecodeError, UnicodeDecodeError):
                        continue
                    if not isinstance(record, dict):
                        continue
                    model = (record.get("model") or record.get("modelId")
                             or record.get("model_id"))
                    provider = (record.get("provider")
                                or record.get("providerName"))
                    if not model or not provider:
                        continue
                    stamp = (record.get("timestamp") or record.get("time")
                             or record.get("created_at"))
                    sessions[path].add((str(model), str(provider),
                                        month(stamp)))
    counts = collections.Counter()
    for values in sessions.values():
        for model, provider, mon in values:
            counts[model, provider, mon] += 1
    rows = [{"model": model, "provider": provider, "month": mon or "",
             "sessions": n}
            for (model, provider, mon), n in sorted(counts.items())]
    if args.out:
        import pandas as pd
        pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    else:
        for row in rows:
            print(row)


if __name__ == "__main__":
    main()
