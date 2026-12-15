from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest

base = Path(sys.argv[1]) / "data"
def read(rel):
    return pd.read_csv(base / rel, sep="\t", comment="#", low_memory=False)

events = read("oNCOs/oNCOs.tsv")
marks = read("oNCOs/oNCO.markers.tsv")
key = ["event_id", "pid", "ptype"]
assert events.event_id.is_unique
assert len(events)==28660 and len(marks)==78767
a = marks.merge(events[key+["AO","MPPs","gcMPPs"]], on=key, validate="many_to_one")
assert len(a)==len(marks)
a = a[a.AO==0].sort_values(["event_id","pos"])
print("Unambiguous events",a.event_id.nunique())
a["snp"] = (a.mrktype=="snp") & a.gfa.isin(list("ACGT")) & a.gma.isin(list("ACGT"))
a["snp"] &= a.gfa.ne(a.gma) & (a.allele.eq(a.gfa)|a.allele.eq(a.gma))
a["donor_gf"] = a.allele.eq(a.gfa) == a.converted.eq(1)
a["donor"] = np.where(a.donor_gf,a.gfa,a.gma)
a["recipient"] = np.where(a.donor_gf,a.gma,a.gfa)
a["delta"] = a.donor.isin(["C","G"]).astype(int) - a.recipient.isin(["C","G"]).astype(int)
a["S"] = a.allele.isin(["G","C"])
rates = a[a.snp & a.converted.eq(1) & a.delta.ne(0)].groupby("ptype").S.mean()
print("All converted W/S markers by parental sex",rates.to_dict())

pairs,triples,anchors = [],[],[]
for _,m in a[a.MPPs>=2].groupby("event_id",sort=False):
    n = len(m)
    if n!=m.MPPs.iloc[0] or m.converted.sum()!=m.gcMPPs.iloc[0]:
        raise ValueError("Inconsistent event")
    if not m.snp.all() or m.donor_gf.nunique()!=1: continue
    if m.converted.iloc[0]!=1 or m.converted.iloc[-1]!=1: continue
    d = m.delta.to_numpy()
    span = int(m.pos.iloc[-1]-m.pos.iloc[0]+1)
    if n>=3 and d[0]==d[-1]==0 and d.sum()!=0:
        anchors.append((span,d.sum()>0))
    if n==2 and abs(d).sum()==1:
        passenger = m.iloc[int(d[0]!=0)]
        out = pairs
    elif n==3 and d[1]==0 and d[0]*d[2]==1:
        passenger = m.iloc[1]
        out = triples
    else:
        continue
    rich = passenger.donor if d.sum()>0 else passenger.recipient
    focal = "A" if rich in ("A","T") else "C"
    out.append(dict(pid=passenger.pid,sex=passenger.ptype,span=span,
                    focal=focal,phase=(focal==rich),observed=(passenger.allele==focal),
                    hit=(passenger.allele==rich),copied=bool(passenger.converted),
                    richer_source=(d.sum()>0)))

for name,rows in [("pairs",pairs),("triples",triples)]:
    x=pd.DataFrame(rows)
    print(name,"events, probands, hits, proportion, median span",
          len(x),x.pid.nunique(),x.hit.sum(),x.hit.mean(),x.span.median())
    sums=(x.hit.astype(float)-x.hit.mean()).groupby(x.pid).sum()
    g=len(sums)
    se=np.sqrt(g/(g-1)*(sums**2).sum())/len(x)
    print("normal interval clustered by proband",x.hit.mean()+np.array([-1,1])*1.96*se)
    print("event Wilson interval",binomtest(int(x.hit.sum()),len(x)).proportion_ci(method="wilson"))
    print(x.groupby(["focal","phase"])["observed"].agg(["sum","size","mean"]))
    print(x.groupby("sex").hit.agg(["sum","size","mean"]))
    print(pd.crosstab(x.richer_source,x.copied))
    for limit in [100,1000]:
        w=x[x.span<=limit]
        print("maximum marker span",limit,"hits",int(w.hit.sum()),"n",len(w))
    if name == "triples":
        from scipy.stats import hypergeom
        N = len(x)
        R = int(x.richer_source.sum())
        C = int(x.copied.sum())
        K = int((x.richer_source & x.copied).sum())
        assert (x.hit == (x.richer_source == x.copied)).all()
        def hits(k):
            return N - R - C + 2*k
        lower = hits(max(0, R + C - N))
        upper = hits(min(R, C))
        avg = hits(R*C/N)
        print("rich flank source, copied center, joint", R, C, K)
        print("observed, minimum, maximum, random overlap mean",
              hits(K), lower, upper, avg)
        print("random overlap upper tail", hypergeom.sf(K-1, N, R, C))
    if name=="pairs":
        assert x.copied.all()
        print("sex-weighted marker benchmark",x.sex.map(rates).mean())
print("neutral endpoints, richer source, n, median span",
      sum(hit for span,hit in anchors),len(anchors),np.median([s for s,h in anchors]))

if (base/"DNMs/dnms.tsv").exists():
    mut=read("DNMs/dnms.tsv")
    snv=mut[mut.Ref.isin(list("ACGT")) & mut.Alt.isin(list("ACGT")) &
            mut.Ref.ne(mut.Alt)].copy()
    snv["ws"]=snv.Ref.isin(["G","C"])!=snv.Alt.isin(["G","C"])
    for w in (snv,snv[snv.mut_class!="CpG>TpG"]):
        print("W/S de novo", w.ws.sum(),len(w),w.ws.mean())
