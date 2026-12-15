#!/usr/bin/env python3
"""Deterministic fidelity checks for a compressed manuscript unit."""
from __future__ import annotations
import argparse, json, re, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from slice import extract, count_words, FIG_RE

NUM_RE = re.compile(r"(?<![A-Za-z0-9_.])\d+(?:\.\d+)?%?")
KEY_RE = re.compile(r"@([A-Za-z][A-Za-z0-9_:-]*)")
CITE_RE = re.compile(r"#cite\(<([^>]+)>")
LABEL_RE = re.compile(r"<([A-Za-z][A-Za-z0-9_:-]*)>")


def nums(text: str):
    # Exclude figure blocks so untouched captions do not dominate
    text = FIG_RE.sub(" ", text)
    return sorted(NUM_RE.findall(text))


def report(original: str, candidate: str, unit: str) -> dict:
    a = extract(original, unit)
    b = extract(candidate, unit)
    na, nb = nums(a), nums(b)
    from collections import Counter
    ca, cb = Counter(na), Counter(nb)
    keys_a = set(KEY_RE.findall(a)) | set(CITE_RE.findall(a))
    keys_b = set(KEY_RE.findall(b)) | set(CITE_RE.findall(b))
    labels_a = set(LABEL_RE.findall(a))
    labels_b = set(LABEL_RE.findall(b))
    out = {
        "unit": unit,
        "words_original": count_words(a),
        "words_candidate": count_words(b),
        "numbers_missing": sorted((ca - cb).elements()),
        "numbers_added": sorted((cb - ca).elements()),
        "citation_keys_missing": sorted(keys_a - keys_b),
        "citation_keys_added": sorted(keys_b - keys_a),
        "labels_missing": sorted(labels_a - labels_b),
        "labels_added": sorted(labels_b - labels_a),
        "spaced_em_dash": (" — " in b) or ("---" in b),
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--original", type=Path, required=True)
    ap.add_argument("--candidate", type=Path, required=True)
    ap.add_argument("--unit", required=True)
    args = ap.parse_args()
    print(json.dumps(report(args.original.read_text(), args.candidate.read_text(), args.unit),
                     indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
