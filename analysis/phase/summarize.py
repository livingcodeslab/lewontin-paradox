#!/usr/bin/env python3
"""Summarize draws, with exact per-tract independent phase-randomization expectations."""
import csv, math, collections, sys
from pathlib import Path

MEANS=(16.9,724.7)
FW=[.99475*MEANS[0],.00525*MEANS[1]]
WEIGHTS=[f/sum(FW) for f in FW]
def p_tie(k):
    if k%2: return 0.
    return math.exp(math.lgamma(k+1)-2*math.lgamma(k//2+1)-k*math.log(2.))

def read_file(path):
    counts={}
    qc={}
    hist=collections.Counter()
    for line in Path(path).read_text().splitlines():
        key,*vals=line.split('\t')
        if key=='phase_draw':
            j,f,k,d,b,end,n=map(int,vals)
            if d>k or (k-d)%2 or (b and k<2) or end not in (-1,0,1,2) or (end!=2 and (not b or (end==0)!=(d==0))):raise ValueError('Invalid phase cell')
            hist[j,f,k,d,b,end]+=n
        elif key=='phase_qc':
            j,f,a,v=map(int,vals)
            qc[j,f]=a,v
        elif key=='phase_settings':
            seed,reps=map(int,vals)
        elif key in ('core_con_sites','matches','mismatches','target_cols','con_sites','gc_conserving'):
            counts[key]=int(vals[0])
    for j in (0,1):
        if sum(qc[j,f][0] for f in (0,1)) != counts['core_con_sites']*reps:
            raise ValueError('Focal-site count discrepancy')
        for f in (0,1):
            if sum(n for (r,s,k,d,b,end),n in hist.items() if r==j and s==f)!=qc[j,f][1]:
                raise ValueError('Histogram size discrepancy')
    if counts['gc_conserving']!=counts['con_sites']: raise ValueError('Site-count discrepancy')
    return counts,qc,hist,seed,reps

def ratio(a,b):
    return a/b if b else None
def summarize(paths):
    """Pool counts over directions. Preserve the original size-biased mixture before excluding censored draws."""
    hist=collections.Counter()
    qc=collections.Counter()
    nsites=0
    reps_set=set()
    for path in paths:
        counts,q,h,seed,reps=read_file(path)
        nsites+=counts['core_con_sites']
        reps_set.add(reps)
        hist.update(h)
        for (j,f),(a,v) in q.items():
            qc[j,f]+=a
    if len(reps_set)!=1:raise ValueError('Use equal replicate counts across directions')
    for focal,fs in [('all',(0,1)),('AT',(0,)),('CG',(1,))]:
        for model,weights in [('human_2comp',WEIGHTS),('short',(1,0)),('long',(0,1))]:
            total=sum(qc[j,f]*weights[j] for j in (0,1) for f in fs)
            valid=any_ws=both=multi=tie=ref_tie=same=ref_same=abs_d=pair_num=pair_den=n_ws=0.
            ends=opposed=endtie=0.
            for (j,f,k,d,b,end),n in hist.items():
                if f not in fs:continue
                w=weights[j]*n
                valid+=w
                n_ws+=k*w
                both+=b*w
                abs_d+=d*w
                if end!=2:
                    ends+=w
                    if end==-1:opposed+=w
                    if end==0:endtie+=w
                if k>0:any_ws+=w
                if k<2:continue
                multi+=w
                if d==0:tie+=w
                if d==k:same+=w
                ref_tie+=w*p_tie(k)
                ref_same+=w*2.**(1-k)
                pair_num+=w*(d*d-k)
                pair_den+=w*k*(k-1)
            yield dict(focal=focal,model=model,sites=int(round(total/next(iter(reps_set)))),
                kept=ratio(valid,total),any_ws=ratio(any_ws,valid),both_sides=ratio(both,valid),
                multi_ws=ratio(multi,valid),net_nonzero=ratio(any_ws-tie,valid),
                null_net_nonzero=ratio(any_ws-ref_tie,valid),mean_abs_D=ratio(abs_d,valid),
                mean_ws_count=ratio(n_ws,valid),tie_given_multi=ratio(tie,multi),
                null_tie_given_multi=ratio(ref_tie,multi),all_same_given_multi=ratio(same,multi),
                null_all_same_given_multi=ratio(ref_same,multi),pair_sign_product=ratio(pair_num,pair_den),
                concordant_ws_ends=ratio(ends,valid),opposed_per_valid=ratio(opposed,valid),
                tie_given_ends=ratio(endtie,ends),opposed_given_ends=ratio(opposed,ends))
def save(rows,out):
    rows=list(rows)
    with Path(out).open('w', newline='') as f:
        writer=csv.DictWriter(f, list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

if __name__=='__main__':
    if len(sys.argv)<3:raise SystemExit('Usage: summarize.py OUT.tsv DIRECTION.tsv [...]')
    save(summarize(sys.argv[2:]),sys.argv[1])
