#!/usr/bin/env python3
"""Slice manuscript.typ into the compression editing units and count prose words."""
from __future__ import annotations
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
UNITS = [
    ("intro", "= Introduction", "= How does heterozygosity vary with abundance?", 470),
    ("empirical", "= How does heterozygosity vary with abundance?", "= What can a single-site bias explain?", 550),
    ("single_site", "= What can a single-site bias explain?", "= How can a preference for G or C affect the transmission of A or T?", 650),
    ("physical_model", "= How can a preference for G or C affect the transmission of A or T?",
     "= Can biased transmission affect neighbouring variants?", 800),
    ("linked", "= Can biased transmission affect neighbouring variants?",
     "\n= Discussion", 950),
    ("discussion", "= Discussion", "\n= Methods", 570),
    ("methods", "= Methods", "\n= Funding,", 950),
]

FIG_RE = re.compile(r"#figure\(.*?\) <[^>]+>", re.S)
COMMENT_RE = re.compile(r"//[^\n]*")
CMD_ARG_RE = re.compile(r"#[A-Za-z][A-Za-z0-9_-]*\([^()]*(?:\([^()]*\)[^()]*)*\)")
CMD_RE = re.compile(r"#[A-Za-z][A-Za-z0-9_-]*")
MATH_RE = re.compile(r"\$[^$]*\$")
TOKEN_RE = re.compile(r"[A-Za-z][A-Za-z’'\-]*")


def extract(text: str, unit: str) -> str:
    for name, start_marker, end_marker, _target in UNITS:
        if name != unit:
            continue
        i = text.index(start_marker)
        j = text.index(end_marker, i)
        return text[i:j].rstrip() + "\n"
    raise KeyError(unit)


def prose_only(text: str) -> str:
    text = COMMENT_RE.sub(" ", text)
    text = FIG_RE.sub(" ", text)
    text = re.sub(r"#pagebreak\([^)]*\)", " ", text)
    text = CMD_ARG_RE.sub(" ", text)
    text = CMD_RE.sub(" ", text)
    text = MATH_RE.sub(" ", text)
    text = re.sub(r"[*_=<>\[\]{}()`|\\]", " ", text)
    return text


def count_words(text: str) -> int:
    return len(TOKEN_RE.findall(prose_only(text)))


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=None,
                    help="optional directory to write each unit as <unit>.typ")
    args = ap.parse_args()
    source = ROOT / ("manuscript-content.typ" if (ROOT / "manuscript-content.typ").exists() else "manuscript.typ")
    text = source.read_text()
    for name, _start, _end, target in UNITS:
        unit = extract(text, name)
        print(f"{name:14s} words={count_words(unit):5d} target={target:4d} chars={len(unit):6d}")
        if args.out:
            args.out.mkdir(parents=True, exist_ok=True)
            (args.out / f"{name}.typ").write_text(unit)


if __name__ == "__main__":
    main()
