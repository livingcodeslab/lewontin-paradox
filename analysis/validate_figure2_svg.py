#!/usr/bin/env python3
"""Validate sequence/strand invariants in the editable Figure 2 source.

Checks are on the separate panel SVGs; the full composite is checked for
panel labels. This guards the physical claims against accidental edits to
the vector source. No image processing is involved.
"""
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "docs/figure2-draft"
OUT = ROOT / "results/vgp500/v1/swdef_audit/figure2_svg_validation.txt"
COMP = str.maketrans("ATGC", "TACG")

def text_items(name):
    root = ET.parse(D / name).getroot()
    out = {}
    for e in root.iter():
        if e.tag.endswith("text"):
            text = "".join(e.itertext()).strip()
            if text and "x" in e.attrib and "y" in e.attrib:
                out[(round(float(e.attrib["x"]), 1),
                     round(float(e.attrib["y"]), 1))] = text
    return out

def seq(items, xs, y):
    return "".join(items[(round(x, 1), y)] for x in xs)

lines = []
def check(condition, message):
    if not condition:
        raise AssertionError(message)
    lines.append("PASS: " + message)

b = text_items("B-Donor-GC-and-D-loop-stability.svg")
lower_x = [37.4, 46.7, 56.1, 65.4, 74.7, 84.0, 93.4, 102.7, 112.0,
           121.3, 130.7, 140.0]
higher_x = [221.7, 231.0, 240.3, 249.7, 259.0, 268.3, 277.6, 286.9,
            296.3, 305.6, 314.9, 324.3]
for label, xs in (("lower", lower_x), ("higher", higher_x)):
    top = seq(b, xs, 88.8)
    bottom = seq(b, xs, 107.8)
    check(len(top) == len(bottom) == 12, f"{label} donor shows both 12-base strands")
    check(bottom == top.translate(COMP),
          f"{label} donor base pairs are complementary")

lower9 = seq(b, lower_x[3:12], 88.8)
higher9 = seq(b, higher_x[3:12], 88.8)
check(lower9 == "CTACTGTAA", "lower copied segment is CTACTGTAA")
check(higher9 == "CTGCAGCAA", "higher copied segment is CTGCAGCAA")
check(sum(c in "GC" for c in lower9) == 3, "lower copied segment has three G/C bases")
check(sum(c in "GC" for c in higher9) == 5, "higher copied segment has five G/C bases")
check(lower9[4] + higher9[4] == "TA", "central passenger is an A/T polymorphism")

c = text_items("C-Linked-alleles.svg")
examples = [
    ("original", [103.5, 127.6, 151.7], "ATT", "GAC", "A"),
    ("reversed", [245.2, 269.3, 293.4], "AAT", "GTC", "T"),
    ("GC-count tie", [403.9, 428.0, 452.1], "ATC", "GAT", "A"),
]
for name, xs, lower, higher, passenger in examples:
    check(seq(c, xs, 56.2) == lower, f"{name}: lower-GC haplotype is {lower}")
    check(seq(c, xs, 79.3) == higher, f"{name}: higher-GC haplotype is {higher}")
    expected = {"A", "T"}
    check(set(lower[1] + higher[1]) == expected,
          f"{name}: central passenger has the intended GC class")
    check(passenger in higher, f"{name}: favored passenger is on the higher-GC tract")
check(sum(x in "GC" for x in "ATC") ==
      sum(x in "GC" for x in "GAT") == 1,
      "ATC and GAT have equal GC counts")
check("ATG" not in (D / "C-Linked-alleles.svg").read_text(),
      "the separate ATG/GCT example is retained in prose, not repeated in Figure 2C")

def group_items(name, group_id):
    root = ET.parse(D / name).getroot()
    for e in root.iter():
        if e.tag.endswith("g") and e.attrib.get("id") == group_id:
            out = {}
            for child in e.iter():
                if child.tag.endswith("text"):
                    text = "".join(child.itertext()).strip()
                    if text and "x" in child.attrib and "y" in child.attrib:
                        out[(round(float(child.attrib["x"]), 1),
                             round(float(child.attrib["y"]), 1))] = text
            return out
    raise AssertionError("missing group " + group_id)

full = (D / "Figure-2.svg").read_text()
for label in ("A</text>", "B</text>", "C</text>",
              "Predicted D-loop survival", "Passenger phase reversed"):
    check(label in full, f"composite SVG contains {label}")
full_third = group_items("Figure-2.svg", "C-example-GC-count-tie")
check(seq(full_third, [403.9, 428.0, 452.1], 56.2) == "ATC",
      "composite third example shows ATC")
check(seq(full_third, [403.9, 428.0, 452.1], 79.3) == "GAT",
      "composite third example shows GAT")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(lines) + "\n")
print("\n".join(lines))
