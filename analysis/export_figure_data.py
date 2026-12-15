#!/usr/bin/env python3
"""One tidy per-species table for every figure (single source of truth).

All plotting scripts -- R/ggplot2 from now on -- read this instead of
re-deriving strata from the raw compartment and census tables, so a figure
can never disagree with another figure about a species' value.

Output: results/vgp500/v1/swdef_audit/figure_data_species.tsv
Columns: species, species_short, clade, nc, mass_g, pi_total, pi_ch, pi_co,
         ratio_core, f_core, f_fringe, f_junk, flag, has_census, has_mass
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DS = ROOT / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES = ROOT / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
FLAGS = ROOT / "results/vgp500/v1/swdef_audit/species_survey_protocol.tsv"
OUT = ROOT / "results/vgp500/v1/swdef_audit/figure_data_species.tsv"
MASS_CORR = ROOT / "results/vgp500/v1/mass_range_corrections.tsv"

def parse_mass_g(v):
    """Scalar mass or 'lo-hi' range in grams -> midpoint; NaN if unusable."""
    s = str(v).strip()
    m = re.fullmatch(r"([\d.]+)-([\d.]+)", s)
    if m:
        x = (float(m.group(1)) + float(m.group(2))) / 2
    else:
        try:
            x = float(s)
        except ValueError:
            return np.nan
    return x if np.isfinite(x) and x > 0 else np.nan

def key_of(s):
    w = "".join(c for c in s.lower().replace("(", " ").replace(")", "")
                if c.isalnum() or c == " ").split()
    return "_".join(w[:2])

ds = pd.read_csv(DS, sep="\t", dtype=str)
ds = ds[ds.species != "?"].copy()
ds["k2"] = ds.species.map(key_of)
ds["nc"] = pd.to_numeric(ds.nc_value, errors="coerce")
lu = ds.drop_duplicates("k2").set_index("k2")

r = pd.read_csv(RATES, sep="\t")
r["k2"] = r.species.map(key_of)
r = r[r.k2.isin(lu.index)].copy()

pi_core = pd.to_numeric(r.pi_core, errors="coerce")
ratio_core = pd.to_numeric(r.ratio_core, errors="coerce")
pi_co = pi_core / (1 + ratio_core)
out = pd.DataFrame({
    "species": r.species.values,
    "clade_raw": lu.loc[r.k2, "class"].values,
    "nc": pd.to_numeric(lu.loc[r.k2, "nc_value"], errors="coerce").values,
    "mass_g": lu.loc[r.k2, "body_mass_g"].map(parse_mass_g)
              .fillna(lu.loc[r.k2, "myhrvold_body_mass_g"].map(parse_mass_g))
              .values,
    "pi_total": pi_core.values,
    "pi_co": pi_co.values,
})
# Unit corrections established in mass_range_corrections.tsv (mg rows
# and one decimal-shift row); the factor is stored with the evidence.
corr = pd.read_csv(MASS_CORR, sep="\t")
factor = dict(zip(corr.species.map(key_of), corr.unit_factor))
out["mass_g"] = out.mass_g / out.species.map(key_of).map(factor).fillna(1.0)
out["pi_ch"] = out.pi_total - out.pi_co
out["ratio_core"] = ratio_core.values
for c in ["f_core", "f_fringe", "f_junk", "pi_core", "pi_fringe", "pi_junk",
          "ts_core", "ts_fringe", "ts_junk", "n_win", "aligned"]:
    out[c] = pd.to_numeric(r[c], errors="coerce").values
out["Ne_gc"] = out.pi_co / (4 * 1e-8)

fl = pd.read_csv(FLAGS, sep="\t")
fl["k2"] = fl.species.map(key_of)
fm = fl.drop_duplicates("k2").set_index("k2").flag.to_dict()
out["flag"] = r.k2.map(fm).fillna(0).astype(int).values

# one clade label, fixed for the whole paper
POOL = {"actinopterygii": "Fish", "teleostei": "Fish", "chondrostei": "Fish",
        "holostei": "Fish", "actinopteri": "Fish", "elasmobranchii": "Fish",
        "holocephali": "Fish", "myxini": "Fish", "petromyzonti": "Fish",
        "mammalia": "Mammals", "aves": "Birds", "reptilia": "Reptiles",
        "squamata": "Reptiles", "testudines": "Reptiles", "amphibia": "Amphibians"}
out["clade"] = out.clade_raw.str.lower().map(POOL).fillna("Other")
out["species_short"] = (out.species.str.split().str[0] + " " +
                        out.species.str.split().str[1].fillna(""))
out["has_census"] = out.nc.notna()
out["has_mass"] = out.mass_g.notna()
out = out[out.pi_total.notna() & (out.pi_total > 0)]
out = out.sort_values("nc", na_position="last")
cols = ["species", "species_short", "clade", "clade_raw", "nc", "mass_g",
        "Ne_gc", "pi_total", "pi_ch", "pi_co", "ratio_core",
        "pi_core", "pi_fringe", "pi_junk", "ts_core", "ts_fringe", "ts_junk",
        "f_core", "f_fringe", "f_junk", "n_win", "aligned",
        "flag", "has_census", "has_mass"]
out[cols].to_csv(OUT, sep="\t", index=False, float_format="%.10g")
print(f"wrote {OUT}: {len(out)} species; "
      f"{out.has_census.sum()} with census; {out.has_mass.sum()} with mass")
print(out.clade.value_counts().to_string())
