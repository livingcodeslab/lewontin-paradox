#!/usr/bin/env python3
"""Synthetic coordinate/count test for matched_site_stats (ambiguity, gaps, repeats)."""
from __future__ import annotations
import os, sys, tempfile, subprocess, json
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
BIN = os.path.join(REPO, "analysis", "bin", "matched_site_stats")

def parse_cigar(cig):
    out=[]; n=""
    for c in cig:
        if c.isdigit(): n+=c
        else: out.append((int(n or '0'),c)); n=""
    return out

def reference(qseq,tseq,records,core_windows):
    # independent Python implementation of the explicit coordinate rules
    # unique intervals from PAF record spans
    qevents=[]; tevents=[]
    for rec in records:
        qn,qs,qe,strand,tn,ts,te,cig=rec
        qevents += [(qn,qs,1),(qn,qe,-1)]
        tevents += [(tn,ts,1),(tn,te,-1)]
    def unique_intervals(events):
        from collections import defaultdict
        by=defaultdict(list)
        for n,p,d in events: by[n].append((p,d))
        out=defaultdict(list)
        for n,ev in by.items():
            ev.sort(); cov=0; prev=None
            for pos,grp in __import__('itertools').groupby(ev,key=lambda x:x[0]):
                delta=sum(x[1] for x in grp)
                if prev is not None and pos>prev and cov==1: out[n].append((prev,pos))
                cov+=delta; prev=pos
        return out
    qu=unique_intervals(qevents); tu=unique_intervals(tevents)
    def covered(iv,name,lo,hi):
        # return sorted offset intervals relative to lo for forward coordinate range
        out=[]; cov=0
        for s,e in iv.get(name,[]):
            a=max(s,lo);b=min(e,hi)
            if b>a: out.append((a-lo,b-lo)); cov+=b-a
        return out,cov
    def intersect(a,b):
        out=[];i=j=0
        while i<len(a) and j<len(b):
            s=max(a[i][0],b[j][0]);e=min(a[i][1],b[j][1])
            if e>s: out.append((s,e))
            if a[i][1]<b[j][1]:i+=1
            else:j+=1
        return out
    st=dict(raw_matched=0,query_repeat_excluded=0,target_repeat_excluded=0,repeat_excluded=0,
            unique_matched=0,gap_query=0,gap_target=0,ambiguous=0,callable=0,query_gc=0,target_gc=0,
            mismatches=0,gc_changing=0,gc_conserving=0,core_callable=0,core_query_gc=0,core_target_gc=0,
            core_mismatches=0,core_gc_changing=0,core_gc_conserving=0)
    def acgt(c): return c in 'ACGT'; gc=lambda c:c in 'GC'
    for qn,qs,qe,strand,tn,ts,te,cig in records:
        qseg=qseq[qs:qe]; tseg=tseq[ts:te]
        qi=0;ti=0
        for n,op in parse_cigar(cig):
            if op in '=X':
                st['raw_matched']+=n
                if strand=='+': qf_lo=qs+qi; qf_hi=qs+qi+n; qrev=False
                else: qf_lo=qe-qi-n; qf_hi=qe-qi; qrev=True
                qo,qc=covered(qu,qn,qf_lo,qf_hi)
                to,tc=covered(tu,tn,ts+ti,ts+ti+n)
                # map q forward overlaps to CIGAR offsets
                if qrev: qoff=[(n-b,n-a) for a,b in qo]
                else: qoff=qo
                surv=intersect(qoff,to)
                st['query_repeat_excluded']+=n-qc; st['target_repeat_excluded']+=n-tc
                us=sum(b-a for a,b in surv); st['unique_matched']+=us; st['repeat_excluded']+=n-us
                # core offsets on target
                co,cc=covered(core_windows,tn,ts+ti,ts+ti+n)
                for a,b in surv:
                    # split core segments
                    pos=a
                    for cs,ce in co:
                        s=max(pos,cs);e=min(b,ce)
                        if e<=s: continue
                        if s>pos: process_segment(qseg,tseg,qi,ti,pos,s,False,st)
                        process_segment(qseg,tseg,qi,ti,s,e,True,st)
                        pos=e
                    if pos<b: process_segment(qseg,tseg,qi,ti,pos,b,False,st)
                qi+=n;ti+=n
            elif op=='I': st['gap_query']+=n;qi+=n
            elif op=='D': st['gap_target']+=n;ti+=n
    return st

def process_segment(qseq,tseq,qi,ti,a,b,core,st):
    for k in range(a,b):
        q=qseq[qi+k].upper();t=tseq[ti+k].upper()
        if not (q in 'ACGT' and t in 'ACGT'):
            st['ambiguous']+=1; continue
        st['callable']+=1; qg=q in 'GC';tg=t in 'GC';st['query_gc']+=qg;st['target_gc']+=tg
        diff=q!=t; st['mismatches']+=diff
        ch=diff and qg!=tg; co=diff and qg==tg
        st['gc_changing']+=ch; st['gc_conserving']+=co
        if core:
            st['core_callable']+=1;st['core_query_gc']+=qg;st['core_target_gc']+=tg
            st['core_mismatches']+=diff;st['core_gc_changing']+=ch;st['core_gc_conserving']+=co

def main():
    qseq='ACGTACGTACGTACGTACGTACGT'  # 24
    tseq='ACGTACGAACGTACGTACGTACGT'  # pos 7 T->A diff; 8 A? let's compute in reference
    # more explicit ambiguities
    qseq=list(qseq); tseq=list(tseq)
    qseq[11]='N'; qseq=''.join(qseq); tseq=''.join(tseq)
    with tempfile.TemporaryDirectory() as td:
        qfa=os.path.join(td,'q.fa'); tfa=os.path.join(td,'t.fa')
        open(qfa,'w').write('>chr1\n'+qseq+'\n')
        open(tfa,'w').write('>chr1\n'+tseq+'\n')
        # record1: q[0,10) t[0,10), 5=1X4= ; record2 overlaps q[5,10) => q repeats;
        # record3: q[15,20) t[12,17) with 2=1I2= gap query; record4 tests core mask
        records=[('chr1',0,10,'+','chr1',0,10,'5=1X4='),
                 ('chr1',5,15,'+','chr1',12,22,'10='),
                 ('chr1',15,20,'+','chr1',12,17,'2=1I2=')]
        paf=os.path.join(td,'test.paf')
        with open(paf,'w') as fh:
            for qn,qs,qe,strand,tn,ts,te,cig in records:
                fh.write(f"{qn}\t{len(qseq)}\t{qs}\t{qe}\t{strand}\t{tn}\t{len(tseq)}\t{ts}\t{te}\t0\t0\t255\tcg:Z:{cig}\n")
        core=os.path.join(td,'core.tsv');open(core,'w').write('chr1\t0\t10\n')
        res=subprocess.run([BIN,paf,qfa,tfa,core,'synthetic'],capture_output=True,text=True,check=True)
        lines=[x for x in res.stdout.splitlines() if x.strip()]
        hdr=lines[0].split('\t'); vals=lines[1].split('\t')
        got={k:(v if k=='direction' else int(v)) for k,v in zip(hdr,vals)}
        exp=reference(qseq,tseq,records,{'chr1':[(0,10)]})
        keys=list(exp.keys())
        ok=all(got[k]==exp[k] for k in keys)
        out=pd.DataFrame([{'test':'synthetic_ambiguous_gap_repeat','all_ok':ok}]+[
            {'test':'field_'+k,'expected':exp[k],'observed':got[k],'ok':got[k]==exp[k]} for k in keys])
        out.to_csv(os.path.join(HERE,"stage3_synthetic_matched_test.tsv"),sep="\t",index=False)
        print(out.to_string(index=False));assert ok

if __name__=='__main__': main()
