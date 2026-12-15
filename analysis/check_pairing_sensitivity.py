"""Sensitivity of the upper edge to assembly pairing, using frozen entries only.

Run from the repository root with Python and SciPy. A name match is a proxy for
specimen identity. A single pair per survey label avoids averaging across
multiple assembly pairings. Neither criterion is a phase quality measure.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog, minimize_scalar

V = Path("results/vgp500/v1")
up = pd.read_table("docs/upstream-alignment-record/pairs.tsv")
m = pd.read_table(V / "alignment_manifest.tsv")
assert m.raw_filename.is_unique and up.file.is_unique
p = up[up.main_accession == up.query_accession].copy()
assert len(p) == 528 and (p.alt_accession == p.target_accession).all()
assert p.groupby("main_accession").alt_accession.nunique().value_counts().to_dict() == {1:506, 2:8, 3:2}
# Same leading ToLID convention as find_alt_haplotypes.py in the upstream record.
pat = r"^([a-z]{1,3}(?:[A-Z][a-z]{2,4}){2}\d+)"
main_id = p.main_assembly.str.extract(pat, expand=False)
alt_id = p.alt_assembly.str.extract(pat, expand=False)
p["matched"] = main_id.eq(alt_id) & main_id.notna() & alt_id.notna()
assert p.matched.sum() == 493
assert not (main_id.notna() & alt_id.notna() & ~p.matched).any()
p["pair"] = ["__".join(sorted(pair)) for pair in zip(p.main_accession,p.alt_accession)]
# The raw manifest still says '?' for 11 pairs. Use the QC labels for the survey.
qc = pd.read_table(V / "pi_per_pair_qc.tsv").rename(columns={"pair_id":"pair"})
assert set(qc.pair)==set(m.pair)
pairs = qc[["pair","species"]].merge(p, on="pair", how="left", validate="1:1")
assert len(pairs) == 527 and pairs.matched.notna().all()
summ = pairs.groupby("species").agg(matched=("matched","all"), n_pairs=("pair","size"))
assert len(summ) == 515
assert pairs.loc[pairs.species == "?", "organism"].tolist() == ["Callospermophilus lateralis"]
f = pd.read_table(V / "swdef_audit/figure_data_species.tsv")
f = f.loc[f.has_census].join(summ, on="species", validate="1:1")
assert len(f) == 275 and f.n_pairs.notna().all()
print("Identity of '?' in upstream pairs.tsv",pairs.loc[pairs.species == "?", ["pair","organism"]].to_dict("records"))
print("Synced pairs with matching IDs", int(pairs.matched.sum()))
print("Census rows without dual IDs",sum(~f.matched),"with multiple pairs",sum(f.n_pairs>1))

# Same dual quantile regression and nonlinear height objective as edge_sensitivity.py.
def slope(g,q):
    x = np.log10(g.nc.to_numpy())
    y = np.log10(g.pi_core.to_numpy())
    result = linprog(-y,A_eq=np.vstack((np.ones_like(x), x)), b_eq=[0,0],
                     bounds=(q-1,q),method="highs")
    assert result.success
    return -result.eqlin.marginals[1]

def height(g):
    nc, y = g.nc.to_numpy(), g.pi_core.to_numpy()
    def loss(t):
        err = y - 4 * nc * 1e-8 / (1 + 4 * nc * np.exp(t))
        return np.log10(nc) @ np.maximum(.99 * err, -.01 * err)
    fit = minimize_scalar(loss,bounds=np.log([1e-13,1e-3]),method="bounded",
                          options={"xatol":1e-12})
    assert fit.success
    return 1e-8/np.exp(fit.x)

print("set n A n>=10^4 q50 q90 q99 n>=10^7 q50 q99")
for name,g in [("all",f), ("matching",f[f.matched]),
               ("one-pair",f[f.n_pairs==1]), ("both",f[f.matched & (f.n_pairs==1)])]:
    a = g[g.nc>=1e4]
    b = g[g.nc>=1e7]
    print(name,len(g),height(g),len(a),*[slope(a,q) for q in (.5,.9,.99)],
          len(b),*[slope(b,q) for q in (.5,.99)])
assert len(g)==251 and len(a)==233 and len(b)==100
assert round(height(g),5)==.01497 and round(slope(a,.99),3)==.003
assert round(slope(b,.99),3)==.095 and round(slope(a,.50),3)==.117
print(f.nlargest(12,"pi_core")[["species_short","pi_core","nc","matched","n_pairs"]].to_string(index=False))
h = V / "phase2_pilot/reinforcement"
d = pd.read_table(h/"reinforcement_bootstrap_directions.tsv")
d = d[(d.assembly_class=="hap125") & (d.model=="human_2comp") & (d.eligibility=="all")]
e = pd.read_table(h/"reinforcement_entries.tsv")
e = e[(e.assembly_class=="haplotype_labelled") & (e.model=="human_2comp") & (e.eligibility=="all")]
z = d[["species","pair"]].drop_duplicates().merge(e[["species","delta"]],on="species",validate="1:1")
z = z.join(summ,on="species",validate="1:1")
assert len(z)==125 and z.n_pairs.notna().all()
for label,g in [("all",z),("both",z[z.matched & (z.n_pairs==1)])]:
    print("Reinforcement",label,int((g.delta>0).sum()),"/",len(g),g.delta.median())

assert len(g)==117 and (g.delta>0).sum()==105 and round(g.delta.median(),5)==.00878
