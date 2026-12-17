#!/usr/bin/env python3
"""Rebuild both Typst proofs and check the submitted figures against the frozen tables.

Run at the repository root after the R scripts. No access to lab storage is needed.
Counts are regression targets for the 990c19c analysis freeze. On a new data
freeze inspect differences before updating these expectations.
"""
import argparse
from pathlib import Path
import re
import ast
import fitz
import numpy as np
import pandas as pd
import typst

ROOT = Path("results/vgp500/v1")
FIG = ROOT / "figs"
HAP = ROOT / "phase2_pilot/hap125"
REINF = ROOT / "phase2_pilot/reinforcement"


def tsv(path):
    return pd.read_csv(path, sep="\t", keep_default_na=True)


def check_style():
    # \s includes newlines. A soft wrap immediately after an em dash
    # can introduce a real space in Typst, even when the line looks tidy.
    for path in ("manuscript.typ","manuscript-content.typ","supplement.typ","supplement-content.typ","submission-refs.typ","combined.typ","cover-letter.md"):
        s = Path(path).read_text()
        issues = [(s.count("\n",0,m.start())+1, repr(s[max(0,m.start()-18):m.end()+18]))
                  for m in re.finditer(r"(?<=\s)—|—(?=\s)|(?<!-)---(?!-)",s)]
        assert not issues, (path,issues)
    print("PASS  Closed em dashes including soft wraps")


def validate_tables():
    check_style()
    inv = tsv(ROOT/"pair_inventory_species.tsv")
    assert len(inv)==527 and inv.n_dir.sum()==1053
    # Producer inventory vs synchronized input: the three missing
    # directions are one unsynchronized pair plus one reverse direction.
    up = tsv(Path("docs/upstream-alignment-record/pairs.tsv"))
    assert len(up)==1056 and up.main_accession.nunique()==516
    man = tsv(ROOT/"alignment_manifest.tsv")
    assert len(man)==1053 and int(man.upstream_listed.sum())==1053
    synced = set(man.raw_direction)
    only = set(up.file.str.replace(r"\.paf\.gz$","",regex=True)) - synced
    assert len(only)==3, only
    assert {o for o in only if "0447049" in o} == {
        "GCA_044704965.1_vs_GCF_044704955.1",
        "GCF_044704955.1_vs_GCA_044704965.1"}
    assert "GCF_029289425.2_vs_GCA_028858825.2" in only
    # Count distinct alternates once, not once per alignment direction.
    assert up.groupby("main_accession").alt_accession.nunique().value_counts().to_dict() == {1:506, 2:8, 3:2}
    assert man.raw_filename.is_unique and up.file.is_unique
    assert set(man.raw_filename).issubset(set(up.file))
    assert man.pair.nunique()==527
    rep = tsv(ROOT/"swdef_audit/sweepga_v020_reproduction.tsv")
    assert rep.stem.is_unique and set(rep.stem)==set(man.raw_direction)
    assert rep[["hash_new","hash_old","n_new","n_old"]].notna().all().all()
    assert (rep.n_new>0).all() and (rep.n_new==rep.n_old).all()
    assert (rep.hash_new==rep.hash_old).all()
    # Both processed branches start with the synchronized files.
    assert int(man.exact_present.sum())==1050
    assert int(man.legacy_window_present.sum())==1045
    assert int(man.current_window_present.sum())==1050
    tr = tsv(ROOT/"swdef_audit/tract_opportunity_by_direction.tsv")
    assert len(tr)==1050 and tr.pair.nunique()==527
    primary=tsv(ROOT/"dataset/analysis_dataset_primary_swdef.tsv")
    survey=tsv(ROOT/"swdef_audit/species_survey_protocol.tsv")
    old=tsv(ROOT/"analysis_dataset_primary.tsv")[["species","pi_snv"]].rename(columns={"pi_snv":"prior"})
    a=primary.merge(survey,how="left",on="species",validate="1:1").merge(
        old,how="left",on="species",validate="1:1")
    # Range masses enter at their midpoint; documented unit errors are
    # divided by the recorded factor (mass_range_corrections.tsv).
    def parse_mass(v):
        t=str(v).strip()
        m=re.fullmatch(r"([\d.]+)-([\d.]+)",t)
        if m: return (float(m.group(1))+float(m.group(2)))/2
        try:
            x=float(t); return x if np.isfinite(x) and x>0 else np.nan
        except ValueError: return np.nan
    corr=tsv(ROOT/"mass_range_corrections.tsv")
    assert len(corr)==16 and (corr.unit_factor>0).all()
    def mkey(s):
        w=str(s).lower().replace("("," ").replace(")"," ").split()
        return " ".join(w[:2])
    fac={mkey(k):float(v) for k,v in zip(corr.species,corr.unit_factor)}
    mass=(a.body_mass_g.map(parse_mass).fillna(a.myhrvold_body_mass_g.map(parse_mass))
          / a.species.map(lambda s: fac.get(mkey(s),1.0)))
    a["basis"]=np.where(a.flag.isna(),"prior",np.where(a.flag==True,"core","whole"))
    np.testing.assert_allclose(a.pi_snv,
        np.select([a.basis=="core",a.basis=="whole"],[a.pi_c,a.pi_g],default=a.prior),
        rtol=0,atol=1e-12)
    m=a.loc[(mass>0)&(a.pi_snv>0)]
    assert m.basis.value_counts().to_dict()==dict(whole=332,core=98,prior=4)
    assert (mass.loc[m.index]<100).sum()==162
    cf = a.assign(mass=mass,key=a.species.map(mkey))
    joined = corr.assign(key=corr.species.map(mkey)).merge(cf[["key","mass"]],on="key",how="left")
    assert len(joined)==16
    np.testing.assert_allclose(joined.mass,joined.corrected_midpoint_g,rtol=0,atol=1e-8)
    c=a.loc[(a.nc_value>0)&(a.pi_snv>0)].copy()
    c["bin"]=np.ceil(2*np.log10(c.nc_value))
    c=c.groupby("bin").filter(lambda z:len(z)>=4)
    assert c.basis.value_counts().to_dict()==dict(whole=185,core=81,prior=4)
    q=c.groupby("bin").agg(x=("nc_value",lambda x:np.log10(x).mean()),
                            y=("pi_snv",lambda y:np.log10(y).quantile(.9)),n=("species","size"))
    assert len(q)==14 and np.isclose(np.polyfit(q.x,q.y,1,w=np.sqrt(q.n))[0],.06553562697)
    print("PASS  Survey sources, direction counts and 90th percentile slope")
    qc = tsv(ROOT / "pi_per_pair_qc.tsv")
    vals = qc.loc[qc.direction_coverage == "both", "direction_discrepancy_snv"].astype(float)
    assert len(qc) == 527 and len(vals) == 523 and vals.notna().all()
    assert round(100 * vals.median(), 2) == 2.92
    d = tsv(ROOT / "swdef_audit/figure_data_species.tsv")
    dc = d[d.has_census]
    assert len(dc) == 275
    a = tsv(ROOT / "swdef_audit/fig01_curve.tsv").iloc[0]
    predicted = 4*a.mu*dc.nc/(1+4*a.mu*dc.nc/a.A)
    assert sum(dc.pi_total > predicted) == 39 and round(a.A, 5) == .01497
    assert (dc.nc >= 1e4).sum() == 256 and (dc.nc >= 1e7).sum() == 109
    assert (dc.pi_ch > .0071).sum() == 23
    assert (dc.pi_ch > 4e-8*dc.nc).sum() == 33
    for name, pct in (("Coilia mystus", 1.954), ("Nannobrachium achirus", 1.757)):
        r = d.loc[d.species_short == name].iloc[0]
        assert not r.has_census and round(r.pi_total*100, 3) == pct
    opp = tsv(ROOT / "swdef_audit/phase/both_flanks_by_entry.tsv")
    assert len(opp) == 514
    assert tuple(opp[["any_ws","ref_any","both_sides","ref_both"]].median().round(3)) == (
        .490, .240, .213, .088)
    # Use the combined A/T and C/G numerator and denominator within each entry.
    e = tsv(HAP / "phase2_entries.tsv")
    e = e[e.model == "human_2comp"]
    gc = e[e.cat.isin([0, 1])].groupby("species").sum(numeric_only=True)
    assert len(gc) == 125
    assert round((gc.sign_sumB2 / gc.n_complete).median(), 4) == .1004
    assert round((gc.null_sign_sumB2 / gc.n_complete).median(), 4) == .0999
    ws = e.loc[e.cat == 2].set_index("species")
    assert len(ws) == ws.index.nunique() == 125
    for response, positive in (("sign",51), ("linear",44)):
        col = "ws_" + response + "_opposes_single"
        assert (ws[col] > ws["null_" + col]).sum() == positive
    entries = tsv(REINF / "reinforcement_entries.tsv")
    entries = entries[(entries.model == "human_2comp") &
                      (entries.assembly_class == "haplotype_labelled")]
    dirs = tsv(REINF / "reinforcement_bootstrap_directions.tsv")
    dirs = dirs[dirs.model == "human_2comp"]
    assert not dirs.duplicated(["assembly_class","pair","direction","eligibility"]).any()
    assert (dirs.replicates == 1000).all() and (dirs.ci_low <= dirs.ci_high).all()
    for elig, col, npos in (("all","lin",112), ("complete","lin_complete",113)):
        ve = entries[entries.eligibility == elig].set_index("species")
        assert ve.index.is_unique and set(ve.index) == set(ws.index)
        observed = ws["null_" + col + "_meanB"] - ws[col + "_meanB"]
        np.testing.assert_allclose(ve.delta.loc[ws.index], observed, atol=1e-12, rtol=0)
        assert int((observed > 0).sum()) == npos
    expected = {("hap125","all"):(101,5,19), ("hap125","complete"):(97,5,23),
                ("pseudo","all"):(255,11,35), ("pseudo","complete"):(234,22,45),
                ("other","all"):(79,7,9), ("other","complete"):(75,4,16)}
    for key, v in dirs.groupby(["assembly_class","eligibility"]):
        bounds = v.groupby("pair").agg(lo=("ci_low","min"),hi=("ci_high","max"))
        pos = int((bounds.lo > 0).sum())
        neg = int((bounds.hi < 0).sum())
        result = (pos, neg, len(bounds)-pos-neg)
        assert result == expected.pop(key), (key,result)
        print("By interval sign", key, result)
    assert not expected
    # Restrict to the same pair measured in both query orientations.
    gd = dirs[(dirs.assembly_class == "hap125") & (dirs.eligibility == "all")]
    both = gd[gd.pair.isin(qc.loc[qc.direction_coverage == "both","pair_id"])]
    assert both.pair.nunique() == both.species.nunique() == 123
    assert (both.groupby("pair").direction.nunique() == 2).all()
    v = entries[(entries.eligibility == "all") & entries.species.isin(both.species)]
    assert len(v) == 123 and (v.delta > 0).sum() == 110
    assert round(v.delta.median(),5) == .00901
    z = both.groupby("pair").agg(lo=("ci_low","min"),hi=("ci_high","max"))
    assert (z.lo > 0).sum() == 99 and (z.hi < 0).sum() == 5
    print("PASS  Reciprocal-only reinforcement, 110/123 positive, 99/5/19 intervals")
    # Exercise legacy parsers without importing modules with top-level pipeline actions.
    for f in ["analysis/vgp500_figures.py", "analysis/vgp500_p1.py"]:
        nodes = ast.parse(Path(f).read_text()).body
        chosen = [n for n in nodes if (isinstance(n, ast.FunctionDef) and n.name == "parse_mass")
                  or (isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "MASS_RE")]
        env = {"re": re}
        exec(compile(ast.Module(body=chosen, type_ignores=[]), f, "exec"), env)
        assert env["parse_mass"]("3.88E+07") == 38800000
        assert env["parse_mass"]("14-23.1") == 18.55
    print("PASS  Summary tables and mass parsing")


def check_figures():
    must = {
        "fig01_plateau": ("Spea bombifrons","Electrona antarctica","Fitted asymptote"),
        "fig03_ceiling_quantile_fit": ("Neutral","upper fit 1.22%","0.71%"),
        "fig4_phase": ("Random spacing","At least one","on each side"),
        "fig05_exposure": ("112/125 positive","113/125 positive","local permutation",
                           "Neighbouring GC reinforcement","Complete sites"),
        "fig_s_upper_edge": ("97.5%","99%","90%"),
        "fig_s_single_site_diagnostics": ("95%","99%"),
        "figS_reinforcement": ("112 / 125 positive","279 / 301 positive","82 / 91 positive",
                              "Complete-site sensitivity"),
        "figS_exposure_length": ("mean-matched","2% long","short only"),
        "fig07_conversion": ("Pairwise GC asymmetry",),
    }
    for name, words in must.items():
        with fitz.open(FIG / (name+".pdf")) as f:
            pg = f[0]
            assert len(f)==1 and abs(pg.rect.width - 180*72/25.4) < 1.2
            txt = " ".join(pg.get_text().split())
            for w in words:
                assert w in txt, (name, w)
            for x0,y0,x1,y1,string,*_ in pg.get_text("words"):
                assert min(x0,y0,pg.rect.width-x1,pg.rect.height-y1)>-1.5, (name,string)
            if name == "fig_s_upper_edge":
                # The five labels in B must be separately searchable and disjoint.
                boxes = [pg.search_for(t)[0] for t in ("50%","90%","95%","97.5%","99%")]
                assert all(a.x1 < b.x0 for a,b in zip(boxes,boxes[1:])), boxes
            if name == "figS_reinforcement":
                labels = pg.search_for("0.02")
                assert len(labels) >= 3
                assert len({round(r.x0) for r in labels}) >= 3
    print("PASS  Key figure labels, widths and tick spacing")


def compile_proof(name, prefix, nf, nt, target, out):
    src = Path(name+".typ")
    src_text = src.read_text()
    content = Path(name+"-content.typ")
    if content.exists():
        src_text += content.read_text()
    paths = re.findall(r'image\("([^"]+)"',src_text)
    assert len(paths) == nf and len(set(paths)) == nf
    assert all(Path(p).is_file() and p.endswith(".pdf") for p in paths)
    blob,warnings = typst.compile_with_warnings(str(src))
    assert not warnings, warnings
    (out/(name+".pdf")).write_bytes(blob)
    doc = fitz.open(stream=blob, filetype="pdf")
    content = []
    for page in doc:
        text = " ".join(page.get_text().split())
        assert "\ufffd" not in text and text.endswith(prefix+str(page.number+1))
        assert not page.get_images(full=True), (name, page.number+1, "raster")
        assert len(text.split())>10, (name,page.number+1,"check page break")
        for x0,y0,x1,y1,word,*_ in page.get_text("words"):
            assert 60 <= x0 < x1 <= page.rect.width-60, (name,page.number+1,word)
        content.append(text)
        if re.search(r"(?:Figure|Table) "+prefix+r"\d+:", text):
            page.get_pixmap(matrix=fitz.Matrix(1.2,1.2)).save(
                str(out / f"{name}-{page.number+1:02d}.png"))
    full = " ".join(content)
    for kind,count in (("Figure",nf),("Table",nt)):
        labels = re.findall(r"\b"+kind+" "+prefix+r"(\d+):",full)
        assert labels == list(map(str,range(1,count+1))), (name,kind,labels)
    if prefix:
        assert not re.search(r"\bFigure (?:1[5-9]|2[0-8])\b",full)
        assert "2.92%" in full
        for phrase in ("434 primary entries","162 mass-annotated", "Primary (434)", "Set aside (46)"):
            assert phrase in full, phrase
        assert "Primary (418)" not in full and "Set aside (42)" not in full
        page = next(pg for pg in doc if pg.search_for("Table S17:"))
        left = page.search_for("Greedy filter")
        right = page.search_for("Disjoint on both axes")
        assert left and right and left[0].x1 + 2 < right[0].x0, "Check S17 last row"
    else:
        assert "101 of 106" not in full and "2.92%" in full
        assert "Random spacing" in full and "0.00459" in full
    if len(doc)!=target:
        print("REVIEW  Local font or version changed pagination",name,len(doc),target)
    print("PASS ",name,len(doc),"pages,",nf,"figures,",nt,"tables, zero Typst warnings")
    doc.close()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    dest = parser.parse_args().out
    dest.mkdir(parents=True,exist_ok=True)
    validate_tables()
    check_figures()
    compile_proof("manuscript","",5,0,18,dest)
    compile_proof("supplement","S",28,23,41,dest)
