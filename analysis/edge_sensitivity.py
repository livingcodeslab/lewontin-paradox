#!/usr/bin/env python3
"""Independent checks on the empirical upper edge.

Conditional quantile regressions of log10 core heterozygosity on log10 census
size with free intercepts (no asymptote), leave-one-out sensitivity for the
99th percentile, half-decade maximum/q90 slopes, alignment-set height fits,
and the proxy-Ne crossover sensitivity. These are diagnostics, not estimates
of a hard endpoint.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog, minimize_scalar

ROOT = Path(__file__).resolve().parent.parent
V = ROOT / "results/vgp500/v1"
AUDIT = V / "swdef_audit"
OUT = AUDIT / "edge_sensitivity"
OUT.mkdir(parents=True, exist_ok=True)

f = pd.read_csv(AUDIT / "figure_data_species.tsv", sep="\t")
c = pd.read_csv(AUDIT / "current_core_mask_species_summary.tsv", sep="\t")
f = f.loc[f.has_census].copy()
d = f.merge(c[["species", "pi_core", "ratio_core"]], on="species",
            suffixes=("", "_new"), validate="one_to_one")
assert (len(f), len(d)) == (275, 274)

def slope(g, q, var="pi_core"):
    x = np.log10(g.nc.to_numpy())
    y = np.log10(g[var].to_numpy())
    fit = linprog(-y, A_eq=np.vstack((np.ones_like(x), x)), b_eq=[0, 0],
                  bounds=(q - 1, q), method="highs")
    assert fit.success, fit.message
    return -fit.eqlin.marginals[1]

rows = []
h = f[f.nc >= 1e4]
assert (len(h), int((h.flag == 0).sum()), int((h.nc >= 1e7).sum())) == (256, 181, 109)
assert len(d[d.nc >= 1e4]) == 255
for label, g, var in [
    ("all", h, "pi_core"),
    ("screened", h[h.flag == 0], "pi_core"),
    ("matched_legacy", d[d.nc >= 1e4], "pi_core"),
    ("matched_current", d[d.nc >= 1e4], "pi_core_new"),
    ("Nc>=1e7", h[h.nc >= 1e7], "pi_core"),
]:
    for q in (.5, .9, .95, .975, .99):
        rows.append(dict(sample=label, n=len(g), quantile=q,
                         slope=slope(g, q, var)))
slopes = pd.DataFrame(rows)
slopes.to_csv(OUT / "quantile_slopes.tsv", sep="\t", index=False)

loo = pd.DataFrame({
    "species": [h.loc[i, "species"] for i in h.index],
    "species_short": [h.loc[i, "species_short"] for i in h.index],
    "slope": [slope(h.drop(i), .99) for i in h.index],
})
loo.to_csv(OUT / "leave_one_out_q99.tsv", sep="\t", index=False)

# Component-specific upper edges. Keep the original total-only files intact.
matched = d.loc[d.nc >= 1e4].copy()
matched["pi_total_new"] = matched.pi_core_new
matched["pi_co_new"] = matched.pi_core_new / (1 + matched.ratio_core_new)
matched["pi_ch_new"] = matched.pi_core_new - matched.pi_co_new
component_rows = []
for label, g, suffix in [
    ("primary", h, ""), ("screened", h[h.flag == 0], ""),
    ("matched_primary", matched, ""), ("matched_alternate", matched, "_new"),
    ("high_census", h[h.nc >= 1e7], ""),
]:
    for col in ("pi_total", "pi_ch", "pi_co"):
        for q in (.5, .9, .95, .99):
            component_rows.append(dict(sample=label, n=len(g), component=col,
                                       quantile=q, slope=slope(g, q, col + suffix)))
pd.DataFrame(component_rows).to_csv(OUT / "component_slopes.tsv", sep="\t", index=False)
component_loo = pd.DataFrame({
    "omitted_species": h.species.to_numpy(),
    "q99_slope": [slope(h.drop(i), .99, "pi_co") for i in h.index],
})
component_loo.to_csv(OUT / "component_conserving_loo.tsv", sep="\t", index=False)
high_pi = f.loc[f.pi_total >= .01, ["species", "pi_total", "pi_ch", "pi_co"]].copy()
high_pi["ws_share"] = high_pi.pi_ch / high_pi.pi_total
high_pi.to_csv(OUT / "component_high_diversity.tsv", sep="\t", index=False)

def bin_details(nc, pi, sample):
    a = pd.DataFrame({"x": np.log10(nc), "y": np.log10(pi)}).dropna()
    b = a.groupby(np.ceil(2 * a.x)).agg(
        x=("x", "mean"), n=("x", "size"),
        q90=("y", lambda y: y.quantile(.9)), mx=("y", "max"))
    b = b[b.n >= 4]
    b.insert(0, "sample", sample)
    b["bin"] = b.index
    return b.reset_index(drop=True)

def bin_slopes(detail):
    return len(detail), int(detail.n.sum()), {
        "q90": np.polyfit(detail.x, detail.q90, 1, w=np.sqrt(detail.n))[0],
        "max": np.polyfit(detail.x, detail.mx, 1, w=np.sqrt(detail.n))[0],
    }

bin_frames = []
bins = []
for label, nc, pi in [
    ("original_whole_alignment", pd.read_csv(
        V / "dataset/analysis_dataset_primary_swdef.tsv", sep="\t").nc_value,
     pd.read_csv(V / "dataset/analysis_dataset_primary_swdef.tsv", sep="\t").pi_snv),
]:
    detail = bin_details(nc, pi, label)
    bin_frames.append(detail)
    nb, ns, sl = bin_slopes(detail)
    bins.append(dict(sample=label, bins=nb, species=ns, **sl))
g = h[(h.flag == 0) & (h.nc > 1e4)]
detail = bin_details(g.nc, g.pi_core, "screened_core_strict_above_1e4")
assert int(detail.n.sum()) == 167
bin_frames.append(detail)
nb, ns, sl = bin_slopes(detail)
assert (nb, ns) == (10, 167)
bins.append(dict(sample="screened_core_strict_above_1e4", bins=nb, species=ns, **sl))
pd.DataFrame(bins).to_csv(OUT / "half_decade_bin_slopes.tsv", sep="\t", index=False)
pd.concat(bin_frames).to_csv(OUT / "half_decade_bins.tsv", sep="\t", index=False)

threshold_rows = []
for sample, base in (("all", f), ("screened", f[f.flag == 0])):
    for cutoff in (0, 1e3, 1e4, 1e5, 1e6, 1e7):
        g = base[base.nc >= cutoff]
        for q in (.5, .9, .99):
            threshold_rows.append(dict(sample=sample, cutoff=cutoff, n=len(g),
                                       quantile=q, slope=slope(g, q, "pi_core")))
pd.DataFrame(threshold_rows).to_csv(OUT / "threshold_sensitivity.tsv",
                                        sep="\t", index=False)

def height(nc, y):
    def loss(log_ud):
        r = y - 4 * nc * 1e-8 / (1 + 4 * nc * np.exp(log_ud))
        return np.log10(nc) @ np.maximum(.99 * r, -.01 * r)
    opt = minimize_scalar(loss, bounds=np.log([1e-13, 1e-3]),
                          method="bounded", options={"xatol": 1e-12})
    assert opt.success
    return 1e-8 / np.exp(opt.x)

fits = []
for suffix in ("", "_new"):
    y = d["pi_core" + suffix].to_numpy()
    ch = y - y / (1 + d["ratio_core" + suffix].to_numpy())
    fits.append(dict(dataset="legacy" if suffix == "" else "current",
                     n=len(d), total_A=height(d.nc.to_numpy(), y),
                     ws_A=height(d.nc.to_numpy(), ch),
                     total_max=y.max(), ws_max=ch.max()))
pd.DataFrame(fits).to_csv(OUT / "alignment_height_fits.tsv", sep="\t", index=False)

# Flagship census uncertainty and a leave-one-out jackknife of the total
# upper-scale fit. The toad census is a category midpoint, not an exact count.
flagship = []
for scenario, spea_nc in (("category_low", 100000),
                          ("reported_midpoint", 550000),
                          ("category_high", 1000000)):
    z = f.copy()
    z.loc[z.species_short == "Spea bombifrons", "nc"] = spea_nc
    flagship.append(dict(scenario=scenario, spea_nc=spea_nc, n=len(z),
                         q99_n=int((z.nc >= 1e4).sum()),
                         A=height(z.nc.to_numpy(), z.pi_total.to_numpy()),
                         q99_slope=slope(z[z.nc >= 1e4], .99, "pi_core")))
z = f[~f.species_short.isin(["Spea bombifrons", "Electrona antarctica"])]
flagship.append(dict(scenario="both_flagships_removed", spea_nc=np.nan,
                     n=len(z), q99_n=int((z.nc >= 1e4).sum()),
                     A=height(z.nc.to_numpy(), z.pi_total.to_numpy()),
                     q99_slope=slope(z[z.nc >= 1e4], .99, "pi_core")))
flagship = pd.DataFrame(flagship)
flagship.to_csv(OUT / "flagship_census_sensitivity.tsv", sep="\t", index=False)

jack = []
for sp in f.species:
    z = f[f.species != sp]
    jack.append(dict(omitted_species=sp, n=len(z),
                     A=height(z.nc.to_numpy(), z.pi_total.to_numpy())))
jack = pd.DataFrame(jack)
jack.to_csv(OUT / "upper_scale_jackknife.tsv", sep="\t", index=False)

s = f[f.flag == 0]
cross = []
for mu_co in (1e-8, 2e-9):
    for ud in (7.875e-6 * .178, 8.2e-7):
        ne_vals = s.pi_co / (4 * mu_co)
        cross.append(dict(mu_co=mu_co, u_delta=ud, crossover=1 / (4 * ud),
                          n_at_or_above=int((ne_vals >= 1 / (4 * ud)).sum()),
                          max_Ne=ne_vals.max()))
pd.DataFrame(cross).to_csv(OUT / "crossover_sensitivity.tsv", sep="\t", index=False)

with open(OUT / "summary.txt", "w") as fh:
    fh.write(slopes.to_string(index=False) + "\n\n")
    fh.write("Leave-one-out q99 min/max:\n" + str(loo.slope.min()) + " " + str(loo.slope.max()) + "\n")
    fh.write("Largest q99 leave-one-out slopes:\n" + loo.nlargest(4, "slope").to_string(index=False) + "\n\n")
    fh.write(pd.DataFrame(bins).to_string(index=False) + "\n\n")
    fh.write(pd.DataFrame(fits).to_string(index=False) + "\n\n")
    fh.write(pd.DataFrame(cross).to_string(index=False) + "\n\n")
    fh.write("Flagship census sensitivity and two-flagship omission:\n")
    fh.write(flagship.to_string(index=False) + "\n")
    fh.write("Leave-one-out upper-scale jackknife summary:\n")
    fh.write(jack.A.describe().to_string() + "\n")
print(slopes.to_string(index=False))
print("\nLeave-one-out q99 min/max:", loo.slope.min(), loo.slope.max())
print(loo.nlargest(4, "slope").to_string(index=False))
print("\n", pd.DataFrame(bins).to_string(index=False))
print("\n", pd.DataFrame(fits).to_string(index=False))
print("\n", pd.DataFrame(cross).to_string(index=False))
print("\n", flagship.to_string(index=False))
print("\nLeave-one-out upper-scale jackknife:\n", jack.A.describe())
