#!/usr/bin/env python3
"""Tally token usage from pi session JSONL traces without emitting content.

Canonical session records and subagent transcript mirrors can contain the same
assistant response. Responses are therefore deduplicated by responseId.
Transcript records are read last so that their canonical session file provides
the source-file identity. Only explicit model/provider/usage fields are read.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import json
from pathlib import Path

FIELDS = ("input", "output", "cacheRead", "cacheWrite", "reasoning", "totalTokens")


def is_transcript(path: Path) -> bool:
    return "subagent-artifacts" in path.parts and path.name.endswith("_transcript.jsonl")


def records(paths: list[Path]):
    ordered = sorted(paths, key=lambda p: (is_transcript(p), str(p)))
    seen: set[str] = set()
    for path in ordered:
        transcript = is_transcript(path)
        try:
            handle = path.open(errors="ignore")
        except OSError:
            continue
        with handle:
            for line in handle:
                try:
                    obj = json.loads(line)
                except (json.JSONDecodeError, UnicodeDecodeError):
                    continue
                if not isinstance(obj, dict):
                    continue
                message = obj.get("message") if isinstance(obj.get("message"), dict) else {}
                if transcript:
                    if obj.get("role") != "assistant" and message.get("role") != "assistant":
                        continue
                    usage = message.get("usage") if isinstance(message.get("usage"), dict) else obj.get("usage")
                    model = message.get("model") or obj.get("model")
                    provider = message.get("provider") or obj.get("provider")
                    response_id = message.get("responseId") or obj.get("responseId")
                else:
                    if message.get("role") != "assistant":
                        continue
                    usage = message.get("usage")
                    model = message.get("model") or obj.get("modelId") or obj.get("model")
                    provider = message.get("provider") or obj.get("provider")
                    response_id = message.get("responseId")
                if not isinstance(usage, dict):
                    continue
                numeric = {key: float(usage.get(key, 0) or 0) for key in FIELDS}
                if numeric["totalTokens"] <= 0:
                    continue
                if response_id:
                    if response_id in seen:
                        continue
                    seen.add(response_id)
                cost = usage.get("cost", 0)
                if isinstance(cost, dict):
                    cost = cost.get("total", 0) or 0
                yield {
                    "file": path,
                    "model": str(model or "unknown"),
                    "provider": str(provider or "unknown"),
                    "timestamp": str(obj.get("timestamp") or ""),
                    "response_id": response_id,
                    "cost": float(cost or 0),
                    **numeric,
                }


def family(model: str) -> str:
    if "deepseek" in model:
        return "DeepSeek-V4.1-Flash"
    if model == "ergo":
        return "Amazon Ergo"
    if model.startswith("glm-5.3"):
        return "GLM-5.3 family"
    if model in {"glm-5.2-nvfp4", "z-ai/glm-5.2"}:
        return "GLM-5.2 family"
    if model in {"gpt-6.3-astra", "gpt-6.2-sol", "gpt-6.2-astra"}:
        return {"gpt-6.3-astra": "GPT-6.3 Astra", "gpt-6.2-sol": "GPT-6.2 Sol", "gpt-6.2-astra": "GPT-6.2 Astra"}[model]
    if model == "muse-spark-open":
        return "Muse-Spark-Open"
    return model


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("session_dirs", nargs="+", type=Path)
    ap.add_argument("--out-markdown", type=Path)
    ap.add_argument("--out-tsv", type=Path)
    args = ap.parse_args()
    paths = sorted({p for root in args.session_dirs for p in root.rglob("*.jsonl")})
    recs = list(records(paths))
    totals = {key: sum(r[key] for r in recs) for key in FIELDS}
    cost = sum(r["cost"] for r in recs)
    snap = dt.datetime.now(dt.timezone.utc).replace(microsecond=0)

    by_model: dict[tuple[str, str], dict] = {}
    sessions_by_model: dict[tuple[str, str], set[Path]] = collections.defaultdict(set)
    for r in recs:
        key = (r["provider"], r["model"])
        d = by_model.setdefault(key, collections.defaultdict(float))
        for k in FIELDS:
            d[k] += r[k]
        d["calls"] += 1
        d["cost"] += r["cost"]
        sessions_by_model[key].add(r["file"])
    by_family: dict[str, dict] = {}
    sessions_by_family: dict[str, set[Path]] = collections.defaultdict(set)
    for r in recs:
        key = family(r["model"])
        d = by_family.setdefault(key, collections.defaultdict(float))
        for k in FIELDS:
            d[k] += r[k]
        d["calls"] += 1
        d["cost"] += r["cost"]
        sessions_by_family[key].add(r["file"])

    lines = [
        "# Agentic session trace inventory and token usage",
        "",
        f"Snapshot: `{snap.isoformat().replace('+00:00', 'Z')}`",
        "",
        "This report counts explicit provider `usage` records in pi session JSONL traces. "
        "It reads no prompt or message content. Canonical sessions and subagent transcript "
        "mirrors are deduplicated by `responseId`; rows with zero reported tokens are ignored. "
        "`reasoning` is reported as logged and is not added to `totalTokens`.",
        "",
        f"- Assistant responses: **{len(recs):,}**",
        f"- Session files with usage: **{len({r['file'] for r in recs}):,}**",
        f"- Date range: **{min(r['timestamp'] for r in recs)}** to **{max(r['timestamp'] for r in recs)}**",
        f"- Total tokens: **{int(totals['totalTokens']):,}**",
        f"- Input: **{int(totals['input']):,}**; output: **{int(totals['output']):,}**; "
        f"cache read: **{int(totals['cacheRead']):,}**; cache write: **{int(totals['cacheWrite']):,}**",
        f"- Reasoning (as logged): **{int(totals['reasoning']):,}**",
        f"- Recorded provider cost: **${cost:,.2f}**",
        "",
        "## By model",
        "",
        "| Provider | Model | Calls | Sessions | Input | Output | Cache read | Cache write | Reasoning | Total tokens | Share |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for (provider, model), d in sorted(by_model.items(), key=lambda kv: -kv[1]["totalTokens"]):
        lines.append(
            f"| {provider} | `{model}` | {int(d['calls']):,} | {len(sessions_by_model[(provider, model)]):,} | "
            f"{int(d['input']):,} | {int(d['output']):,} | {int(d['cacheRead']):,} | {int(d['cacheWrite']):,} | "
            f"{int(d['reasoning']):,} | {int(d['totalTokens']):,} | {100*d['totalTokens']/totals['totalTokens']:.2f}% |"
        )
    lines += [
        "",
        "## Grouped by model family",
        "",
        "| Model | Calls | Sessions | Total tokens | Share |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, d in sorted(by_family.items(), key=lambda kv: -kv[1]["totalTokens"]):
        lines.append(
            f"| {name} | {int(d['calls']):,} | {len(sessions_by_family[name]):,} | "
            f"{int(d['totalTokens']):,} | {100*d['totalTokens']/totals['totalTokens']:.2f}% |"
        )
    lines += [
        "",
        "Notes: provider/model labels are exact session metadata. Sessions may switch models, "
        "so per-model session counts are not additive. The snapshot includes the local Lewontin "
        "pi session directory and the two Lewontin session directories copied from "
        "`erik@puppost`.",
        "",
    ]
    markdown = "\n".join(lines)
    if args.out_markdown:
        args.out_markdown.write_text(markdown)
    else:
        print(markdown)
    if args.out_tsv:
        rows = ["provider\tmodel\tcalls\tsessions\tinput\toutput\tcacheRead\tcacheWrite\treasoning\ttotalTokens\tcost"]
        for (provider, model), d in sorted(by_model.items(), key=lambda kv: -kv[1]["totalTokens"]):
            rows.append("\t".join([
                provider, model, str(int(d["calls"])), str(len(sessions_by_model[(provider, model)]))
            ] + [str(int(d[k])) for k in FIELDS] + [f"{d['cost']:.6f}"]))
        args.out_tsv.write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
