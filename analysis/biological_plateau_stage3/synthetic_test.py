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

def reference(qseq,tseq,records,core_windows,stats_records=None):
    # independent Python implementation of the explicit coordinate rules
    # unique intervals from PAF record spans
    qevents=[]; tevents=[]
    for rec in records:
        qn,qs,qe,strand,tn,ts,te,cig=rec
        qevents += [(qn,qs,1),(qn,qe,-1)]
        tevents += [(tn,ts,1),(tn,te,-1)]
    if stats_records is None:
        stats_records = records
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
    for qn,qs,qe,strand,tn,ts,te,cig in stats_records:
        qseg=qseq[qs:qe]; tseg=tseq[ts:te]
        if strand=='-':
            tr=str.maketrans('ACGTN','TGCAN')
            qseg=qseg.translate(tr)[::-1]
        def norm(iv):
            if not iv: return []
            iv=sorted(iv); out=[]
            for a,b in iv:
                if out and a<=out[-1][1]: out[-1]=(out[-1][0],max(out[-1][1],b))
                else: out.append((a,b))
            return out
        qi=0;ti=0
        for n,op in parse_cigar(cig):
            if op in '=X':
                st['raw_matched']+=n
                if strand=='+': qf_lo=qs+qi; qf_hi=qs+qi+n; qrev=False
                else: qf_lo=qe-qi-n; qf_hi=qe-qi; qrev=True
                qo,qc=covered(qu,qn,qf_lo,qf_hi)
                to,tc=covered(tu,tn,ts+ti,ts+ti+n)
                qo=norm(qo); to=norm(to)
                # map q forward overlaps to CIGAR offsets
                if qrev: qoff=norm([(n-b,n-a) for a,b in qo])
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
    qseq=('ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC')  # 50
    tseq=('ACGTACGAACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC')
    qseq=list(qseq); tseq=list(tseq)
    qseq[11]='N'; qseq=''.join(qseq); tseq=''.join(tseq)
    # reverse record q[20:35) vs t[25:40), plus two q-overlapping records
    tr=str.maketrans('ACGTN','TGCAN')
    tseq=tseq[:25] + qseq[20:35].translate(tr)[::-1] + tseq[40:]
    # target regions for two extra records (they are q-repeated, zero surviving)
    tseq=tseq[:40] + qseq[23:29] + tseq[46:]
    with tempfile.TemporaryDirectory() as td:
        qfa=os.path.join(td,'q.fa'); tfa=os.path.join(td,'t.fa')
        open(qfa,'w').write('>chr1\n'+qseq+'\n')
        open(tfa,'w').write('>chr1\n'+tseq+'\n')
        # record1: q[0,10) t[0,10), 5=1X4= ; record2 overlaps q[5,10) => q repeats;
        # record3: q[15,20) t[12,17) with 2=1I2= gap query; record4 tests core mask
        records=[('chr1',0,10,'+','chr1',0,10,'5=1X4='),
                 ('chr1',5,15,'+','chr1',12,22,'10='),
                 ('chr1',15,20,'+','chr1',12,17,'2=1I2='),
                 ('chr1',20,35,'-','chr1',25,40,'15='),
                 ('chr1',23,26,'+','chr1',40,43,'3='),
                 ('chr1',29,32,'+','chr1',43,46,'3=')]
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
        rows_out=[{'test':'synthetic_ambiguous_gap_repeat','all_ok':ok}]+[
            {'test':'field_'+k,'expected':exp[k],'observed':got[k],'ok':got[k]==exp[k]} for k in keys]
        # Second case: reverse-strand record with multiple descending query
        # intervals intersecting multiple target/core intervals.  This regression
        # directly exercises the interval-normalisation rule.
        q2 = ('ACGT' * 30)  # 120
        q2l = list(q2); q2l[35] = 'N'; q2 = ''.join(q2l)
        tr2 = str.maketrans('ACGTN', 'TGCAN')
        # make target reverse-complement of q2[20:80] at target [20:80]
        t2l = list('ACGT' * 30)
        t2l[20:80] = list(q2[20:80].translate(tr2)[::-1])
        t2 = ''.join(t2l)
        rec2 = [('chr1', 20, 80, '-', 'chr1', 20, 80, '60='),
                ('chr1', 30, 40, '+', 'chr1', 90, 100, '10='),
                ('chr1', 50, 60, '+', 'chr1', 100, 110, '10=')]
        qfa2 = os.path.join(td, 'q2.fa'); tfa2 = os.path.join(td, 't2.fa')
        open(qfa2, 'w').write('>chr1\n' + q2 + '\n')
        open(tfa2, 'w').write('>chr1\n' + t2 + '\n')
        paf2 = os.path.join(td, 'test2.paf')
        with open(paf2, 'w') as fh:
            for qn, qs, qe, strand, tn, ts, te, cig in rec2:
                fh.write(f"{qn}\t{len(q2)}\t{qs}\t{qe}\t{strand}\t{tn}\t{len(t2)}\t{ts}\t{te}\t0\t0\t255\tcg:Z:{cig}\n")
        core2 = os.path.join(td, 'core2.tsv')
        open(core2, 'w').write('chr1\t20\t40\nchr1\t60\t80\n')
        res2 = subprocess.run([BIN, paf2, qfa2, tfa2, core2, 'reverse_synthetic'], capture_output=True, text=True, check=True)
        lines2 = [x for x in res2.stdout.splitlines() if x.strip()]
        hdr2 = lines2[0].split('\t'); vals2 = lines2[1].split('\t')
        got2 = {k: (v if k == 'direction' else int(v)) for k, v in zip(hdr2, vals2)}
        exp2 = reference(q2, t2, rec2, {'chr1': [(20, 40), (60, 80)]})
        ok2 = all(got2[k] == exp2[k] for k in exp2)
        rows_out.append({'test': 'synthetic_reverse_strand_descending_intervals', 'all_ok': ok2})
        rows_out += [{'test': 'reverse_field_' + k, 'expected': exp2[k], 'observed': got2[k],
                      'ok': got2[k] == exp2[k]} for k in exp2]
        # Third case: shared-subset PAF whose uniqueness must be evaluated
        # against the full alignment PAF(s) passed as extra repeat arguments.
        full_rec3 = [('chr1', 0, 20, '+', 'chr1', 0, 20, '20='),
                     ('chr1', 10, 30, '+', 'chr1', 10, 30, '20=')]
        stats_rec3 = [full_rec3[0]]
        paf3 = os.path.join(td, 'stats3.paf'); full3 = os.path.join(td, 'full3.paf')
        for path, recs in [(full3, full_rec3), (paf3, stats_rec3)]:
            with open(path, 'w') as fh:
                for qn, qs, qe, strand, tn, ts, te, cig in recs:
                    fh.write(f"{qn}\t{len(q2)}\t{qs}\t{qe}\t{strand}\t{tn}\t{len(t2)}\t{ts}\t{te}\t0\t0\t255\tcg:Z:{cig}\n")
        res3 = subprocess.run([BIN, paf3, qfa2, tfa2, core2, 'repeat_paf_synthetic', full3, '-'],
                              capture_output=True, text=True, check=True)
        lines3 = [x for x in res3.stdout.splitlines() if x.strip()]
        hdr3 = lines3[0].split('\t'); vals3 = lines3[1].split('\t')
        got3 = {k: (v if k == 'direction' else int(v)) for k, v in zip(hdr3, vals3)}
        exp3 = reference(q2, t2, full_rec3, {'chr1': [(20, 40), (60, 80)]}, stats_records=stats_rec3)
        ok3 = all(got3[k] == exp3[k] for k in exp3) and got3['repeat_paf_records'] == len(full_rec3)
        rows_out.append({'test': 'synthetic_repeat_mask_from_full_paf', 'all_ok': ok3})
        rows_out += [{'test': 'repeat_field_' + k, 'expected': exp3[k], 'observed': got3[k],
                      'ok': got3[k] == exp3[k]} for k in exp3]
        out = pd.DataFrame(rows_out)
        out.to_csv(os.path.join(HERE,"stage3_synthetic_matched_test.tsv"),sep="\t",index=False)
        print(out.to_string(index=False)); assert ok and ok2 and ok3

if __name__=='__main__': main()
