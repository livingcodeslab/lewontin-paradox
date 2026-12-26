#!/usr/bin/env python3
"""Stage 1 target-delimitation analysis for the plateau dialectic.

Reproduces the archived component quantile slopes, records a frozen analysis
design, and compares an unbounded growth model with a saturating transform
Y/(1+Y/A) under clade and census-source holdouts. All outputs are written under
analysis/plateau_target/. No manuscript/supplement files are changed.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog, minimize
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
V = ROOT / "results/vgp500/v1"
AUDIT = V / "swdef_audit"
OUT = ROOT / "analysis" / "plateau_target"
OUT.mkdir(parents=True, exist_ok=True)

QUANTILES = np.array([0.10, 0.25, 0.50, 0.75, 0.90, 0.95])
Z = norm.ppf(QUANTILES)
COMPONENTS = ("pi_total", "pi_ch", "pi_co")
NC_MIN = 1e4
NC_HIGH = 1e7
CENSUS_UNCERTAINTY = {
    "Spea bombifrons": {
        "point": 550000.0,
        "low": 100000.0,
        "high": 1000000.0,
        "interval_type": "NatureServe categorical band",
        "source": "nc_master.tsv:4495; manuscript-content.typ:169-177",
        "qualification": "NatureServe global population-size class 100,000-1,000,000; point is midpoint; source notes total may exceed 1,000,000",
    },
    "Electrona antarctica": {
        "point": 8.83e12,
        "low": 6.46e12,
        "high": 12.32e12,
        "interval_type": "reported 95% CI",
        "source": "nc_master.tsv:1292; manuscript-content.typ:169-177",
        "qualification": "Yang et al. 2026 model-based Southern Ocean estimate; 95% CI",
    },
}
ADDITIONAL_CENSUS_INTERVALS = {
    "Anniella stebbinsi": {
        "point": 55000.0, "low": 10000.0, "high": 100000.0,
        "interval_type": "NatureServe categorical band",
        "source": "nc_master.tsv:184",
        "qualification": "NatureServe band 10,000-100,000; not a point estimate",
    },
    "Antrozous pallidus": {
        "point": 550000.0, "low": 100000.0, "high": 1000000.0,
        "interval_type": "NatureServe categorical band",
        "source": "nc_master.tsv:218",
        "qualification": "NatureServe band 100,000-1,000,000; not a point estimate",
    },
    "Ascaphus truei": {
        "point": 505000.0, "low": 10000.0, "high": 1000000.0,
        "interval_type": "NatureServe categorical band",
        "source": "nc_master.tsv:305",
        "qualification": "NatureServe band 10,000-1,000,000; not a point estimate",
    },
    "Corynorhinus townsendii": {
        "point": 100000.0, "low": 10000.0, "high": 1000000.0,
        "interval_type": "NatureServe categorical band",
        "source": "nc_master.tsv:777",
        "qualification": "NatureServe wide band 10,000-1,000,000; source says likely exceeds 100,000",
    },
    "Rhineura floridana": {
        "point": 505000.0, "low": 10000.0, "high": 1000000.0,
        "interval_type": "NatureServe categorical band",
        "source": "nc_master.tsv:4077",
        "qualification": "NatureServe order-of-magnitude class 10,000-1,000,000; no point estimate",
    },
    "Protomyctophum bolini": {
        "point": 1.03e12, "low": 0.75e12, "high": 1.43e12,
        "interval_type": "reported 95% CI",
        "source": "nc_master.tsv:3829 (Yang et al. 2026)",
        "qualification": "Model-based Southern Ocean estimate; 95% CI",
    },
    "Sciurus carolinensis": {
        "point": 2700000.0, "low": 1340000.0, "high": 3790000.0,
        "interval_type": "reported 95% CI",
        "source": "nc_master.tsv:4294 (Mathews et al. 2018)",
        "qualification": "Britain-only estimate; 95% CI",
    },
    "Sciurus vulgaris": {
        "point": 287000.0, "low": 218000.0, "high": 553000.0,
        "interval_type": "reported 95% CI",
        "source": "nc_master.tsv:4314 (Mathews et al. 2018)",
        "qualification": "Britain-only estimate; 95% CI",
    },
    "Sorex araneus": {
        "point": 21100000.0, "low": 6520000.0, "high": 58500000.0,
        "interval_type": "reported 95% CI",
        "source": "nc_master.tsv:4417 (Mathews et al. 2018)",
        "qualification": "Britain-only estimate; 95% CI",
    },
    "Astur gentilis": {
        "point": 1000000.0, "low": 1000000.0, "high": 2499999.0,
        "interval_type": "BirdLife population range",
        "source": "nc_master.tsv:311",
        "qualification": "BirdLife factsheet 1,000,000-2,499,999 mature individuals; source also notes contradictory preliminary estimate",
    },
    "Calonectris borealis": {
        "point": 505500.0, "low": 504000.0, "high": 507000.0,
        "interval_type": "BirdLife population range",
        "source": "nc_master.tsv:512",
        "qualification": "BirdLife/IUCN factsheet 504,000-507,000 mature individuals",
    },
    "Coloeus monedula": {
        "point": 61999999.5, "low": 39000000.0, "high": 84999999.0,
        "interval_type": "BirdLife population range",
        "source": "nc_master.tsv:758",
        "qualification": "BirdLife factsheet 39,000,000-84,999,999 mature individuals",
    },
    "Falco cherrug": {
        "point": 21000.0, "low": 12200.0, "high": 29800.0,
        "interval_type": "IUCN population range",
        "source": "nc_master.tsv:1469",
        "qualification": "IUCN 2021 mature individuals 12,200-29,800",
    },
    "Falco rusticolus": {
        "point": 33950.0, "low": 12600.0, "high": 55300.0,
        "interval_type": "IUCN population range",
        "source": "nc_master.tsv:1473",
        "qualification": "IUCN 2021 mature individuals 12,600-55,300",
    },
    "Leucopleurus acutus": {
        "point": 225000.0, "low": 150000.0, "high": 300000.0,
        "interval_type": "IUCN population range",
        "source": "nc_master.tsv:2161",
        "qualification": "IUCN rough North Atlantic estimate 150,000-300,000; recorded as bounds only",
    },
    "Pan paniscus": {
        "point": 15000.0, "low": 15000.0, "high": 20000.0,
        "interval_type": "IUCN population range",
        "source": "nc_master.tsv:3344",
        "qualification": "IUCN population section gives minimum 15,000-20,000; point is lower endpoint",
    },
    "Caretta caretta": {
        "point": 51500.0, "low": 36000.0, "high": 67000.0,
        "interval_type": "derived IUCN range",
        "source": "nc_master.tsv:549 (VKM 2021 quoting Casale & Tucker 2017)",
        "qualification": "Derived from ~200,000 clutches/year divided by 3-5.5 clutches/female; point is midpoint; source note is truncated at ~36000-6700",
    },
    "Eretmochelys imbricata": {
        "point": 20000.0, "low": 15000.0, "high": 25000.0,
        "interval_type": "IUCN annual nesting-female minimum range",
        "source": "nc_master.tsv:1403",
        "qualification": "IUCN says annual global nesting population had a minimum of 15,000-25,000 hawksbills; annual nesting-female figure, not total population; point is midpoint",
    },
    "Emys orbicularis": {
        "point": 41600.0, "low": 41600.0, "high": 138000.0,
        "interval_type": "EU Habitats Directive regional range",
        "source": "nc_master.tsv:1336 (EU Habitats Directive Article 17; IUCN provides trend only)",
        "qualification": "EU-27 regional, not global; source gives >41,600-138,000; point is regional lower bound; IUCN 2024 Europe assessment gives trend only",
    },
}
EXCLUDED_INTERVAL_CANDIDATES = [
    ("Acipenser ruthenus", "acipenser_ruthenus", "nc_master.tsv:26", "only survey-year range 1986-1993, no abundance interval"),
    ("Cyclopterus lumpus", "cyclopterus_lumpus", "nc_master.tsv:1074", "annual mean 53M and maximum 132M across 1980-2012, not a two-sided interval"),
    ("Gymnoscopelus braueri", "gymnoscopelus_braueri", "nc_master.tsv:1697", "latitude/depth/survey-year ranges only; no abundance interval in committed note"),
    ("Lampetra fluviatilis", "lampetra_fluviatilis", "nc_master.tsv:2017", "percent-decline range 20-35%; abundance statement is one-sided lower bound"),
    ("Lycodopsis pacificus", "lycodopsis_pacificus", "nc_master.tsv:2227", "two annual estimates (11.8M in 2002, 22.8M in 2005), not an uncertainty interval"),
    ("Pipistrellus nathusii", "pipistrellus_nathusii", "nc_master.tsv:3653", "alleged 10,000-500,000 range explicitly unverified; Greenspoon interval already included"),
    ("Sternotherus odoratus", "sternotherus_odoratus", "nc_master.tsv:4542", "local density range 24-700, not total census interval"),
    ("Tadarida brasiliensis", "tadarida_brasiliensis", "nc_master.tsv:4659", "sum of 4M censused plus 5M projected, not an interval"),
    ("Coregonus lavaretus", "coregonus_lavaretus", "nc_master.tsv:772", "one-sided Red List threshold <10,000; no upper bound"),
    ("Callithrix jacchus", "callithrix_jacchus", "nc_master.tsv:473", "one-sided lower bound >10,000; no upper bound"),
    ("Gasterosteus aculeatus", "gasterosteus_aculeatus", "nc_master.tsv:1522", "one-sided lower bound >1,000,000; no upper bound"),
    ("Osmerus mordax", "osmerus_mordax", "nc_master.tsv:3288", "one-sided lower bound >1,000,000; no upper bound"),
    ("Orcinus orca", "orcinus_orca", "nc_master.tsv:3265", "one-sided lower bound at least 50,000; no upper bound"),
    ("Tursiops truncatus", "tursiops_truncatus", "nc_master.tsv:4896", "one-sided lower bound at least 750,000; no upper bound"),
]

def quantile_fit_intercept_slope(x: np.ndarray, y: np.ndarray, q: float) -> np.ndarray:
    """Linear quantile regression y ~ a + b*x, matching edge_sensitivity.py."""
    design = np.vstack((np.ones_like(x), x))
    fit = linprog(-y, A_eq=design, b_eq=[0, 0], bounds=(q - 1, q), method="highs")
    assert fit.success, fit.message
    return -fit.eqlin.marginals  # intercept, slope (slope == -y dual)


def quantile_slope_centered(x: np.ndarray, y: np.ndarray, q: float) -> float:
    """Slope for y ~ a + b*x, with caller choosing x."""
    return float(quantile_fit_intercept_slope(x, y, q)[1])


def reproduce_slopes() -> pd.DataFrame:
    """Reproduce results/.../edge_sensitivity/component_slopes.tsv."""
    f = pd.read_csv(AUDIT / "figure_data_species.tsv", sep="\t")
    c = pd.read_csv(AUDIT / "current_core_mask_species_summary.tsv", sep="\t")
    f = f.loc[f.has_census].copy()
    d = f.merge(c[["species", "pi_core", "ratio_core"]], on="species",
                suffixes=("", "_new"), validate="one_to_one")
    assert (len(f), len(d)) == (275, 274)
    h = f[f.nc >= 1e4]
    assert (len(h), int((h.flag == 0).sum()), int((h.nc >= 1e7).sum())) == (256, 181, 109)
    assert len(d[d.nc >= 1e4]) == 255
    matched = d.loc[d.nc >= 1e4].copy()
    matched["pi_total_new"] = matched.pi_core_new
    matched["pi_co_new"] = matched.pi_core_new / (1 + matched.ratio_core_new)
    matched["pi_ch_new"] = matched.pi_core_new - matched.pi_co_new
    rows = []
    for label, g, suffix in [
        ("primary", h, ""),
        ("screened", h[h.flag == 0], ""),
        ("matched_primary", matched, ""),
        ("matched_alternate", matched, "_new"),
        ("high_census", h[h.nc >= 1e7], ""),
    ]:
        for col in COMPONENTS:
            for q in (0.5, 0.9, 0.95, 0.99):
                rows.append(dict(sample=label, n=len(g), component=col, quantile=q,
                                 slope=quantile_slope_centered(
                                     np.log10(g.nc.to_numpy()),
                                     np.log10(g[col + suffix].to_numpy()), q)))
    got = pd.DataFrame(rows)
    archived = pd.read_csv(AUDIT / "edge_sensitivity" / "component_slopes.tsv", sep="\t")
    m = archived.merge(got, on=["sample", "n", "component", "quantile"],
                       suffixes=("_archived", "_reproduced"), validate="one_to_one")
    assert len(m) == len(archived) == len(got)
    m["abs_error"] = np.abs(m.slope_archived - m.slope_reproduced)
    assert m.abs_error.max() < 1e-7, m.abs_error.max()
    return m.sort_values(["sample", "component", "quantile"])


def key_of(s: str) -> str:
    w = "".join(c for c in str(s).lower().replace("(", " ").replace(")", "")
                if c.isalnum() or c == " ").split()
    return "_".join(w[:2])


def parse_nc_master_sources() -> pd.DataFrame:
    """Recover the census source record from the malformed nc_master.tsv.

    The committed file was written with whitespace-joined second fields rather
    than six tab-separated fields. A row has species<TAB>value source ...; we
    keep value, first source token and an optional year, then match on
    genus_species and exact value in load_primary().
    """
    rows = []
    for line in (V / "nc_master.tsv").read_text().splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        toks = parts[1].split()
        if len(toks) < 2:
            continue
        try:
            val = float(toks[0])
        except ValueError:
            continue
        year = None
        for t in toks[2:]:
            if re.fullmatch(r"(19|20)\d{2}", t):
                year = int(t)
                break
        rows.append(dict(key=key_of(parts[0]), nc_master=val,
                         census_source=toks[1], census_year=year))
    return pd.DataFrame(rows).drop_duplicates(["key", "nc_master", "census_source"])


def source_group(s: str) -> str:
    if s == "bird_Callaghan2021":
        return "Bird Callaghan2021"
    if "Greenspoon" in s:
        return "Greenspoon models"
    if s == "IUCN":
        return "IUCN"
    if s in {"RAM", "NOAA", "NAMMCO"}:
        return "Marine stock assessments (RAM/NOAA/NAMMCO)"
    if s in {"NatureServe", "BirdLife"}:
        return "NatureServe/BirdLife"
    return "Other/misc (incl. FAO and other)"


def load_primary() -> pd.DataFrame:
    f = pd.read_csv(AUDIT / "figure_data_species.tsv", sep="\t")
    ds = pd.read_csv(AUDIT / "analysis_dataset_swdef.tsv", sep="\t")
    dsk = ds.assign(key=ds.species.map(key_of)).drop_duplicates("key").set_index("key")
    g = f.loc[f.has_census & (f.nc >= NC_MIN)].copy()
    g = g[(g[list(COMPONENTS)] > 0).all(axis=1)].copy()
    g["key"] = g.species.map(key_of)
    g["has_buffalo"] = g.key.map(dsk.buffalo_log10Nc.notna()).astype(bool)
    src = parse_nc_master_sources()
    m = g.merge(src, on="key", how="left")
    # Match parsed master records to survey census values by genus/species and
    # numeric value. Some values differ only at the 10th significant digit;
    # record exact versus tolerance matches explicitly.
    m["source_matches"] = np.isclose(m.nc, m.nc_master, rtol=1e-6, atol=1e-6)
    m["source_exact_match"] = np.isclose(m.nc, m.nc_master, rtol=0.0, atol=0.0)
    assert m.source_matches.all(), "missing census source match"
    assert m.census_source.notna().all(), "missing census source label"
    g = m.copy()
    g["census_source_group"] = g.census_source.fillna("unmatched").map(source_group)
    assert len(g) == 256, len(g)
    assert int((g.flag == 0).sum()) == 181
    assert int(g.has_buffalo.sum()) == 26
    assert int((g.nc >= NC_HIGH).sum()) == 109
    assert (g.census_source_group != "unmatched").all()
    return g.reset_index(drop=True)


def qhat_log(x: np.ndarray, params: np.ndarray, z: np.ndarray = Z) -> np.ndarray:
    """Location + positive log-linear spread, log10 outcome scale."""
    a, b, log_s0, log_s1 = params
    mu = a + b * x
    sigma = np.exp(log_s0 + log_s1 * x)
    return mu[:, None] + sigma[:, None] * z[None, :]


def pinball_loss(y: np.ndarray, qhat: np.ndarray, qs: np.ndarray) -> float:
    e = y[:, None] - qhat
    return float(np.mean(np.where(e >= 0, qs[None, :] * e,
                                  (qs[None, :] - 1) * e)))


def _obj_log(params: np.ndarray, x: np.ndarray, y: np.ndarray) -> float:
    return pinball_loss(y, qhat_log(x, params), QUANTILES)


def fit_growth(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Fit a linear-location, positive log-linear-spread quantile model."""
    # Starting values: median and q90 straight quantile fits.
    a0, b0 = quantile_fit_intercept_slope(x, y, 0.5)
    a9, b9 = quantile_fit_intercept_slope(x, y, 0.9)
    s0 = max((a9 - a0) / norm.ppf(0.9), 0.05)
    s1 = (b9 - b0) / norm.ppf(0.9)
    starts = [
        np.array([a0, b0, np.log(s0), float(np.clip(s1, -0.5, 0.5))]),
        np.array([a0, b0, np.log(max(np.std(y - (a0 + b0 * x)), 0.05)), 0.0]),
    ]
    best = None
    bounds = [(None, None), (None, None), (-10, 5), (-1, 1)]
    for start in starts:
        candidates = []
        for method in ("L-BFGS-B", "Powell", "Nelder-Mead"):
            try:
                if method == "L-BFGS-B":
                    opt = minimize(_obj_log, start, args=(x, y), method=method,
                                   bounds=bounds, options={"maxiter": 2000, "ftol": 1e-12})
                elif method == "Powell":
                    opt = minimize(_obj_log, start, args=(x, y), method=method,
                                   bounds=bounds, options={"maxiter": 2000, "ftol": 1e-12})
                else:
                    opt = minimize(_obj_log, start, args=(x, y), method=method,
                                   options={"maxiter": 4000, "xatol": 1e-8, "fatol": 1e-12})
                if np.isfinite(opt.fun) and np.all(np.isfinite(opt.x)):
                    candidates.append(opt)
            except Exception:
                pass
        if candidates:
            opt = min(candidates, key=lambda z: z.fun)
            if best is None or opt.fun < best.fun:
                best = opt
    assert best is not None, "growth-model optimization failed"
    return best.x


def predict_raw(x: np.ndarray, params: np.ndarray) -> np.ndarray:
    """Predicted quantiles on original heterozygosity scale."""
    return 10.0 ** qhat_log(x, params)


def y_original(y_log: np.ndarray) -> np.ndarray:
    return 10.0 ** y_log


def fit_cap_A(x_train: np.ndarray, y_train_log: np.ndarray, params: np.ndarray) -> dict:
    """Learn A on training taxa for Y/(1+Y/A), with A=inf included as growth."""
    y = y_original(y_train_log)
    base = predict_raw(x_train, params)
    base_loss = pinball_loss(y, base, QUANTILES)
    max_y = float(y.max())
    # Allow a no-cap endpoint far above the observed range; a cap is only
    # reported as effective if it improves the training pinball loss.
    lo_val = max_y * 1.000001
    hi_val = max(1.0, max_y * 1.0e4)
    lo, hi = np.log(lo_val), np.log(hi_val)
    def loss_logA(logA: float) -> float:
        A = np.exp(logA)
        cap = base / (1.0 + base / A)
        return pinball_loss(y, cap, QUANTILES)
    from scipy.optimize import minimize_scalar
    opt = minimize_scalar(loss_logA, bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-12})
    A_hat = float(np.exp(opt.x)) if opt.success else float("inf")
    cap_loss = float(opt.fun) if opt.success else base_loss
    at_upper = bool(np.isfinite(A_hat) and abs(np.log(A_hat) - hi) < 1e-6)
    if at_upper or cap_loss >= base_loss - 1e-14:
        A_hat = float("inf")
        cap_loss = base_loss
    return {
        "A": A_hat,
        "base_loss": base_loss,
        "cap_loss": cap_loss,
        "improved": bool(cap_loss + 1e-14 < base_loss),
        "A_at_upper": at_upper,
    }


def apply_cap(base_raw: np.ndarray, A: float) -> np.ndarray:
    if not np.isfinite(A):
        return base_raw
    return base_raw / (1.0 + base_raw / A)


def build_census_intervals(g: pd.DataFrame) -> pd.DataFrame:
    """Build all documented census intervals for primary taxa."""
    rows = []
    gr = pd.read_csv(V / "greenspoon_full.csv")
    gr["key"] = gr.binomial.map(key_of)
    for _, sp in g.iterrows():
        sub = gr[gr.key == sp.key]
        sub = sub[np.isclose(sp.nc, sub.estimated_population, rtol=1e-6, atol=1e-6)]
        if len(sub):
            r = sub.iloc[0]
            rows.append(dict(
                species=sp.species, key=sp.key, point=float(sp.nc),
                low=float(r.estimated_population_2pt5),
                high=float(r.estimated_population_97pt5),
                interval_type="Greenspoon 2.5-97.5% population bounds",
                source="results/vgp500/v1/greenspoon_full.csv",
                qualification="Greenspoon et al. 2023 model posterior bounds; matched by genus/species and point value within tolerance",
            ))
    assert len(rows) == 68, len(rows)
    existing = {r["key"] for r in rows}
    for name, rec in {**CENSUS_UNCERTAINTY, **ADDITIONAL_CENSUS_INTERVALS}.items():
        sub = g[g.species_short == name]
        assert len(sub) == 1, name
        sp = sub.iloc[0]
        assert np.isclose(sp.nc, rec["point"]), (name, sp.nc, rec["point"])
        assert sp.species not in {r["species"] for r in rows}, name
        rows.append(dict(
            species=sp.species, key=sp.key, point=float(sp.nc),
            low=float(rec["low"]), high=float(rec["high"]),
            interval_type=rec["interval_type"], source=rec["source"],
            qualification=rec.get("qualification", ""),
        ))
    out = pd.DataFrame(rows)
    # 68 Greenspoon observations + 2 flagship intervals + 19 additional
    # documented intervals = 89 interval rows, all species-unique.
    assert len(out) == 89 and out.species.is_unique, (len(out), out.species.nunique())
    return out


def interval_membership(g: pd.DataFrame, intervals: pd.DataFrame,
                         cutoffs=(1e4, 1e5, 1e6, 1e7)) -> pd.DataFrame:
    """Report sample membership at interval endpoints and cutoff crossings."""
    rows = []
    imap = intervals.set_index("species")
    base = g.set_index("species").copy()
    for cutoff in cutoffs:
        for endpoint in ("point", "low", "high"):
            values = base.nc.copy()
            if endpoint != "point":
                for species, rec in imap.iterrows():
                    if species in values.index:
                        values.loc[species] = rec[endpoint]
            n_sample = int((values >= cutoff).sum())
            n_change = int(((values >= cutoff) != (base.nc >= cutoff)).sum())
            crossing = intervals[(intervals.low < cutoff) & (intervals.high >= cutoff)]
            gcross = crossing[crossing.source.str.contains("greenspoon_full.csv", na=False)]
            excluded = crossing[crossing.point >= cutoff].species.tolist() if endpoint == "low" else []
            entered = crossing[crossing.point < cutoff].species.tolist() if endpoint == "high" else []
            rows.append(dict(
                cutoff=cutoff, endpoint=endpoint, n_sample=n_sample,
                n_change_from_point=n_change,
                n_crossing_intervals=len(crossing),
                n_crossing_greenspoon=len(gcross),
                crossing_species=";".join(crossing.species.tolist()),
                greenspoon_crossing_species=";".join(gcross.species.tolist()),
                excluded_species_if_low=";".join(excluded),
                entered_species_if_high=";".join(entered),
            ))
    return pd.DataFrame(rows)


def census_interval_sensitivity(g: pd.DataFrame, intervals: pd.DataFrame) -> pd.DataFrame:
    """Refit full primary sample with all documented intervals at low/high endpoints."""
    rows = []
    for endpoint in ("point", "low", "high"):
        gg = g.copy()
        if endpoint != "point":
            for _, rec in intervals.iterrows():
                gg.loc[gg.species == rec.species, "nc"] = rec[endpoint]
        x = np.log10(gg.nc.to_numpy()) - 7.0
        for comp in COMPONENTS:
            y_log = np.log10(gg[comp].to_numpy(dtype=float))
            params = fit_growth(x, y_log)
            model = fit_cap_A(x, y_log, params)
            y = y_original(y_log)
            base = predict_raw(x, params)
            cap = apply_cap(base, model["A"])
            rows.append(dict(
                endpoint=endpoint, component=comp,
                location_slope=float(params[1]),
                spread_ln_slope=float(params[3]),
                A_hat=model["A"],
                q90_loss_growth=pinball_loss(y, base[:, 4:5], np.array([0.90])),
                q90_loss_cap=pinball_loss(y, cap[:, 4:5], np.array([0.90])),
                q95_loss_growth=pinball_loss(y, base[:, 5:6], np.array([0.95])),
                q95_loss_cap=pinball_loss(y, cap[:, 5:6], np.array([0.95])),
            ))
    return pd.DataFrame(rows)


def census_uncertainty_sensitivity(g: pd.DataFrame) -> pd.DataFrame:
    """Refit the growth model over the known flagship census intervals."""
    rows = []
    spea = CENSUS_UNCERTAINTY["Spea bombifrons"]
    elec = CENSUS_UNCERTAINTY["Electrona antarctica"]
    for spea_nc in (spea["low"], spea["point"], spea["high"]):
        for elec_nc in (elec["low"], elec["point"], elec["high"]):
            gg = g.copy()
            gg.loc[gg.species_short == "Spea bombifrons", "nc"] = spea_nc
            gg.loc[gg.species_short == "Electrona antarctica", "nc"] = elec_nc
            x = np.log10(gg.nc.to_numpy()) - 7.0
            x_raw = np.log10(gg.nc.to_numpy())
            for comp in COMPONENTS:
                y_log = np.log10(gg[comp].to_numpy(dtype=float))
                params = fit_growth(x, y_log)
                model = fit_cap_A(x, y_log, params)
                y = y_original(y_log)
                base = predict_raw(x, params)
                cap = apply_cap(base, model["A"])
                qslopes = {q: quantile_slope_centered(x_raw, y_log, q)
                           for q in (0.50, 0.90, 0.95, 0.99)}
                rows.append(dict(
                    spea_nc=spea_nc, electrona_nc=elec_nc, component=comp,
                    location_slope=float(params[1]),
                    spread_ln_slope=float(params[3]),
                    A_hat=model["A"],
                    q50_slope=qslopes[0.50], q90_slope=qslopes[0.90],
                    q95_slope=qslopes[0.95], q99_slope=qslopes[0.99],
                    q90_loss_growth=pinball_loss(y, base[:, 4:5], np.array([0.90])),
                    q90_loss_cap=pinball_loss(y, cap[:, 4:5], np.array([0.90])),
                    q95_loss_growth=pinball_loss(y, base[:, 5:6], np.array([0.95])),
                    q95_loss_cap=pinball_loss(y, cap[:, 5:6], np.array([0.95])),
                ))
    return pd.DataFrame(rows)


def evaluate_holdout(train: pd.DataFrame, test: pd.DataFrame, label: str,
                     heldout_group: str) -> list[dict]:
    rows = []
    x_train = np.log10(train.nc.to_numpy()) - 7.0
    x_test = np.log10(test.nc.to_numpy()) - 7.0
    train_nc_max = float(train.nc.max())
    test_nc_max = float(test.nc.max())
    n_test_above_train_max = int((test.nc.to_numpy() > train_nc_max).sum())
    extrapolates = bool(n_test_above_train_max > 0)
    for comp in COMPONENTS:
        y_train_log = np.log10(train[comp].to_numpy(dtype=float))
        y_test_log = np.log10(test[comp].to_numpy(dtype=float))
        params = fit_growth(x_train, y_train_log)
        model = fit_cap_A(x_train, y_train_log, params)
        base_test = predict_raw(x_test, params)
        cap_test = apply_cap(base_test, model["A"])
        y_test = y_original(y_test_log)
        test_response_max = float(y_test.max())
        for q, qi in ((0.90, 4), (0.95, 5)):
            for mname, qhat in (("growth", base_test), ("cap", cap_test)):
                # Score the corresponding quantile column only.
                col = qhat[:, qi:qi + 1]
                loss = pinball_loss(y_test, col, np.array([q]))
                exceed = float(np.mean(y_test > qhat[:, qi]))
                cover = float(np.mean(y_test <= qhat[:, qi]))
                rows.append(dict(
                    split=label, heldout_group=heldout_group, component=comp,
                    n_train=len(train), n_test=len(test), quantile=q, model=mname,
                    pinball_loss=loss, coverage=cover, exceedance=exceed,
                    nominal_exceedance=1.0 - q,
                    A_hat=(model["A"] if mname == "cap" else float("inf")),
                    A_at_upper=model["A_at_upper"],
                    location_slope=float(params[1]),
                    spread_ln_slope=float(params[3]),
                    train_nc_max=train_nc_max, test_nc_max=test_nc_max,
                    n_test_above_train_max=n_test_above_train_max,
                    test_extrapolates=extrapolates,
                    test_response_max=test_response_max,
                ))
    return rows


def main() -> None:
    g = load_primary()
    intervals = build_census_intervals(g)
    intervals.to_csv(OUT / "census_intervals.tsv", sep="\t", index=False)
    membership = interval_membership(g, intervals)
    membership.to_csv(OUT / "census_interval_membership.tsv", sep="\t", index=False)
    excl = pd.DataFrame(EXCLUDED_INTERVAL_CANDIDATES,
                        columns=["species", "key", "source_line", "reason"])
    excl.to_csv(OUT / "census_interval_exclusions.tsv", sep="\t", index=False)
    source_map = g[["species", "census_source", "census_source_group"]].copy()
    source_map.to_csv(OUT / "census_source_mapping.tsv", sep="\t", index=False)
    # Freeze the complete design before any model fitting.
    design = {
        "stage": "dialectic-2026-12-26-stage-1",
        "source_table": "results/vgp500/v1/swdef_audit/figure_data_species.tsv",
        "census_source_flag": "nc_master.tsv source token; matched by genus_species and numeric census value (203/256 exact, 256/256 within rtol=1e-6, atol=1e-6)",
        "primary_definition": "has_census and nc >= 1e4 and all three pi components > 0",
        "n_primary": int(len(g)),
        "n_screened": int((g.flag == 0).sum()),
        "n_high_census_1e7": int((g.nc >= NC_HIGH).sum()),
        "n_buffalo_source": int(g.has_buffalo.sum()),
        "n_census_source_exact_matches": int(g.source_exact_match.sum()),
        "n_census_source_tolerance_matches": int(g.source_matches.sum()),
        "census_source_groups": g.census_source_group.value_counts().to_dict(),
        "census_source_note": "Marine stock assessments contains RAM, NOAA and NAMMCO only; FAO (domestic horse livestock census) is in Other/misc; exact mapping in census_source_mapping.tsv.",
        "census_uncertainty": {
            "n_intervals": int(len(intervals)),
            "n_greenspoon_intervals": 68,
            "n_explicit_intervals": int(len(intervals) - 68),
            "inclusion_rule": "Include a primary taxon when the committed source supplies a finite lower and upper abundance bound for the same point estimate (including 95% CIs, NatureServe categorical bands and matched Greenspoon bounds). Include qualified regional/derived or non-total ranges with their source qualification preserved; do not silently turn one-sided bounds into intervals.",
            "exclusion_rule": "Exclude one-sided lower bounds or Red List thresholds (exceeds/at least/threshold), time-series means/maxima, ranges for other quantities (e.g. local density, percent decline, latitude, survey year), unverified secondhand ranges, and rows whose visible note lacks an abundance interval. Evaluated exclusions are listed in census_interval_exclusions.tsv.",
            "greenspoon_cutoff_crossings": {str(int(r.cutoff)): int(r.n_crossing_greenspoon)
                for _, r in membership[membership.endpoint == "point"].iterrows()},
            "additional_species": sorted(ADDITIONAL_CENSUS_INTERVALS),
            "flagship_3x3": CENSUS_UNCERTAINTY,
            "greenspoon_source": "results/vgp500/v1/greenspoon_full.csv: estimated_population_2pt5 / estimated_population_97pt5",
            "additional_sources": ADDITIONAL_CENSUS_INTERVALS,
            "exclusion_table": "analysis/plateau_target/census_interval_exclusions.tsv",
            "primary_treatment": "Primary sample membership and all primary fits use point estimates; no observations are excluded because an interval crosses a cutoff.",
            "endpoint_treatment": "Endpoint sensitivity uses all 89 documented intervals simultaneously at their low and high values (census_interval_sensitivity.tsv); flagship 3x3 grid is reported separately in census_uncertainty_sensitivity.tsv.",
            "cutoff_membership_treatment": "At each cutoff, sample membership under low/point/high endpoints and crossing/excluded/entered interval taxa are reported in census_interval_membership.tsv. Cutoffs themselves are not treated as census uncertainty intervals.",
            "interval_table": "analysis/plateau_target/census_intervals.tsv",
        },
        "mask_specification": {
            "legacy_mask": {
                "table": "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv",
                "source": "analysis/two_compartment.R from 1 Mb windows of pairs_swdef (legacy 1 Mb census; 511 species; 275 census-bearing taxa after joins)",
                "population": "275 census-bearing survey rows; primary analysis uses 256 with Nc >= 1e4 (181 screened, 109 with Nc >= 1e7); figure_data_species.tsv joins this table",
                "response_definition": "pi_total = legacy pi_core; pi_co = pi_core / (1 + ratio_core); pi_ch = pi_total - pi_co; all per aligned core site including matches",
            },
            "current_paf_mask": {
                "table": "results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv",
                "source": "analysis/run_tract_windows.sh + analysis/core_mask.py on exact one-to-one PAFs; analysis/validate_core_masks.py validates the classifier on legacy windows, while analysis/compare_core_masks.py performs the current-PAF versus legacy comparison (all 510 shared species differ in pi_core estimates; core heterozygosity rank correlation 0.96)",
                "population": "514 current-summary species; 274 of 275 census-bearing rows matched (Sternotherus odoratus absent); 255 of 256 primary rows matched; current-PAF alternate components reconstructed as pi_total_new = pi_core_new, pi_co_new = pi_core_new / (1 + ratio_core_new), pi_ch_new = pi_total_new - pi_co_new",
                "role": "sensitivity/matched_alternate only; not the response used in primary growth/cap fits",
            },
            "note": "The 1 Mb legacy census is not the mask set for tract/phase analyses (see docs/alignment-provenance.md; analysis/TRACT_PIPELINE.md); primary growth/cap responses come from the legacy mask, matched_alternate is a sensitivity using the current-PAF mask.",
        },
        "quantile_grid": QUANTILES.tolist(),
        "growth_model": {
            "outcome": "log10 heterozygosity",
            "location": "mu = a + b*(log10(nc)-7)",
            "spread": "sigma = exp(c + d*(log10(nc)-7)) > 0",
            "quantile": "Q_tau = mu + sigma*Phi^{-1}(tau)",
            "fit": "pinball loss over quantile grid on training taxa",
        },
        "cap_model": "Q_tau^cap = Q_tau^growth / (1 + Q_tau^growth / A), A learned on training taxa",
        "holdouts": {
            "clade_leave_one_out": ["Birds", "Mammals", "Fish", "Reptiles"],
            "source_split": ["leave-one-source-group-out for groups with n >= 10"],
            "quality_split": ["screened_flag0", "flagged_flag1"],
            "census_threshold_holdouts": ["nc>=1e6", "nc>=1e7"],
        },
        "cutoffs": [1e4, 1e5, 1e6, 1e7],
        "extrapolation_groups": ["per-holdout flag test_extrapolates when any test census exceeds the training maximum; Amphibians (n=2) are not held out"],
    }
    with open(OUT / "frozen_design.json", "w") as fh:
        json.dump(design, fh, indent=2)

    # Verification and all model fitting occur after the design is frozen.
    repro = reproduce_slopes()
    repro.to_csv(OUT / "reproduction_component_slopes.tsv", sep="\t", index=False)
    max_err = float(repro.abs_error.max())
    print(f"reproduced {len(repro)} archived component slopes; max abs error {max_err:.3e}")
    unc = census_uncertainty_sensitivity(g)
    unc.to_csv(OUT / "census_uncertainty_sensitivity.tsv", sep="\t", index=False)
    endsens = census_interval_sensitivity(g, intervals)
    endsens.to_csv(OUT / "census_interval_sensitivity.tsv", sep="\t", index=False)

    # Holdouts: whole clades with >=10 taxa.
    rows = []
    for clade in ["Birds", "Mammals", "Fish", "Reptiles"]:
        test = g[g.clade == clade]
        train = g[g.clade != clade]
        rows += evaluate_holdout(train, test, "clade_holdout", clade)
    # Census-source groups recovered from nc_master.tsv (leave-one-group-out).
    source_counts = g.census_source_group.value_counts()
    source_groups = [s for s, n in source_counts.items() if n >= 10]
    for label in source_groups:
        test = g[g.census_source_group == label]
        train = g[g.census_source_group != label]
        rows += evaluate_holdout(train, test, "source_holdout", label)
    # Quality / ascertainment split.
    for label, mask in [("screened_flag0", g.flag == 0),
                        ("flagged_flag1", g.flag == 1)]:
        test = g[mask]
        train = g[~mask]
        rows += evaluate_holdout(train, test, "quality_holdout", label)
    # Census-interval holdouts: train below a cutoff, test above it.
    for label, cutoff in [("nc_ge_1e6", 1e6), ("nc_ge_1e7", 1e7)]:
        test = g[g.nc >= cutoff]
        train = g[g.nc < cutoff]
        rows += evaluate_holdout(train, test, "census_holdout", label)
    hold = pd.DataFrame(rows)
    hold.to_csv(OUT / "holdout_model_scores.tsv", sep="\t", index=False)

    # Full-sample fits at the primary cutoff and cutoff sensitivity (in-sample).
    full_rows = []
    for cutoff in [1e4, 1e5, 1e6, 1e7]:
        gg = g[g.nc >= cutoff].copy()
        x = np.log10(gg.nc.to_numpy()) - 7.0
        for comp in COMPONENTS:
            y_log = np.log10(gg[comp].to_numpy(dtype=float))
            params = fit_growth(x, y_log)
            model = fit_cap_A(x, y_log, params)
            y = y_original(y_log)
            base = predict_raw(x, params)
            cap = apply_cap(base, model["A"])
            for q, qi in ((0.50, 2), (0.90, 4), (0.95, 5), (0.99, 5)):
                if q == 0.99:
                    # q99 not in the grid; compute at q99 from formula directly.
                    mu = params[0] + params[1] * x
                    sig = np.exp(params[2] + params[3] * x)
                    qbase = (10.0 ** (mu + sig * norm.ppf(0.99)))[:, None]
                    qcap = apply_cap(qbase, model["A"])
                    loss_b = pinball_loss(y, qbase, np.array([0.99]))
                    loss_c = pinball_loss(y, qcap, np.array([0.99]))
                    exc_b = float(np.mean(y > qbase[:, 0]))
                    exc_c = float(np.mean(y > qcap[:, 0]))
                else:
                    loss_b = pinball_loss(y, base[:, qi:qi + 1], np.array([q]))
                    loss_c = pinball_loss(y, cap[:, qi:qi + 1], np.array([q]))
                    exc_b = float(np.mean(y > base[:, qi]))
                    exc_c = float(np.mean(y > cap[:, qi]))
                full_rows.append(dict(cutoff=cutoff, n=len(gg), component=comp,
                                      quantile=q, base_loss=loss_b, cap_loss=loss_c,
                                      base_exceedance=exc_b, cap_exceedance=exc_c,
                                      A_hat=model["A"],
                                      location_slope=float(params[1]),
                                      spread_ln_slope=float(params[3]),
                                      A_at_upper=model["A_at_upper"]))
    full = pd.DataFrame(full_rows)
    full.to_csv(OUT / "cutoff_sensitivity.tsv", sep="\t", index=False)

    # Summarise holdout direction: cap minus growth loss for q90/q95.
    summary = (hold.pivot_table(index=["split", "heldout_group", "component", "quantile"],
                                columns="model", values="pinball_loss")
               .reset_index())
    summary["cap_minus_growth"] = summary["cap"] - summary["growth"]
    summary["cap_better"] = summary["cap_minus_growth"] < -1e-15
    summary["cap_worse"] = summary["cap_minus_growth"] > 1e-15
    summary["tie"] = ~(summary["cap_better"] | summary["cap_worse"])
    summary.to_csv(OUT / "holdout_direction.tsv", sep="\t", index=False)
    summary["relative_delta"] = summary["cap_minus_growth"] / summary["growth"]
    agg = (summary.groupby(["split", "quantile"])
           .agg(mean_relative_loss_change=("relative_delta", "mean"),
                min_relative_loss_change=("relative_delta", "min"),
                max_relative_loss_change=("relative_delta", "max"),
                n_cap_better=("cap_better", "sum"),
                n_cap_worse=("cap_worse", "sum"),
                n_ties=("tie", "sum"),
                n=("cap_better", "size"))
           .reset_index())
    agg.to_csv(OUT / "holdout_summary.tsv", sep="\t", index=False)
    # One row per fitted model (not one per quantile) for cap scale reporting.
    fits = (hold[hold.model == "cap"][[
        "split", "heldout_group", "component", "n_train", "n_test",
        "A_hat", "A_at_upper", "location_slope", "spread_ln_slope",
        "train_nc_max", "test_nc_max", "n_test_above_train_max",
        "test_extrapolates", "test_response_max"
    ]].drop_duplicates()
        .reset_index(drop=True))
    fits["A_over_test_max"] = fits["A_hat"] / fits["test_response_max"]
    fits.to_csv(OUT / "cap_fit_summary.tsv", sep="\t", index=False)
    extrap = (hold.groupby(["split", "heldout_group"])
              .agg(n_train=("n_train", "first"), n_test=("n_test", "first"),
                   train_nc_max=("train_nc_max", "first"),
                   test_nc_max=("test_nc_max", "first"),
                   n_test_above_train_max=("n_test_above_train_max", "first"),
                   test_extrapolates=("test_extrapolates", "first"))
              .reset_index())
    extrap.to_csv(OUT / "holdout_extrapolation.tsv", sep="\t", index=False)
    cal = (hold.groupby(["split", "quantile", "model"])
           .agg(mean_pinball_loss=("pinball_loss", "mean"),
                mean_coverage=("coverage", "mean"),
                mean_exceedance=("exceedance", "mean"),
                n=("coverage", "size"))
           .reset_index())
    wrows = []
    for keys, d in hold.groupby(["split", "quantile", "model"]):
        weights = d.n_test.to_numpy()
        wrows.append(dict(
            split=keys[0], quantile=keys[1], model=keys[2],
            weighted_coverage=float(np.average(d.coverage, weights=weights)),
            weighted_exceedance=float(np.average(d.exceedance, weights=weights)),
        ))
    cal = cal.merge(pd.DataFrame(wrows), on=["split", "quantile", "model"], validate="one_to_one")
    cal.to_csv(OUT / "calibration_summary.tsv", sep="\t", index=False)

    print("\nHoldout cap-vs-growth summary:")
    print(summary.groupby(["split", "quantile"])["cap_better"].agg(["sum", "count"]).to_string())
    print("\nHoldout summary rows:")
    print(summary[["split", "heldout_group", "component", "quantile", "cap_minus_growth", "cap_better"]].to_string(index=False))
    print("\nFull-sample cutoff sensitivity (q90/q95 cap minus growth):")
    print(full[full["quantile"].isin([0.9, 0.95])][
        ["cutoff", "n", "component", "quantile", "base_loss", "cap_loss", "A_hat", "A_at_upper"]
    ].to_string(index=False))
    print(f"\nwrote outputs to {OUT}")


if __name__ == "__main__":
    main()
