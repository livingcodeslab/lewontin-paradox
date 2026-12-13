#!/usr/bin/env python3
"""Synthetic tests for both phased backgrounds, cancellation, edges, masks, polarity and the kernel."""
import math, subprocess as sp, os
from pathlib import Path
from tempfile import TemporaryDirectory
from summarize import read_file,summarize,p_tie,WEIGHTS,MEANS

BINARY=Path(__file__).resolve().parents[1]/'bin/phase_pilot'
def rc(a):return a[::-1].translate(str.maketrans('ACGT','TGCA'))
def exercise(uid,l,r,cig='3X',rev=False,chunk=8000000,split=False,masked=False):
    padding=12000
    A='A'*padding
    q=A+l+A
    t=A+r+A
    Path('q.fa').write_text('>Q\n'+(rc(q) if rev else q)+'\n')
    Path('t.fa').write_text('>T\n'+t+'\n')
    op='-' if rev else '+'
    if split:
        cut=padding+1
        records=[f'Q\t{len(q)}\t0\t{cut}\t+\tT\t{len(t)}\t0\t{cut}\t{padding}\t{cut}\t60\tcg:Z:{padding}=1X',
                 f'Q\t{len(q)}\t{cut}\t{len(q)}\t+\tT\t{len(t)}\t{cut}\t{len(t)}\t{padding}\t{padding+2}\t60\tcg:Z:2X{padding}=']
    else:
        records=[f'Q\t{len(q)}\t0\t{len(q)}\t{op}\tT\t{len(t)}\t0\t{len(t)}\t{padding*2}\t{max(len(q),len(t))}\t60\tcg:Z:{padding}={cig}{padding}=']
    Path('a.paf').write_text('\n'.join(records)+'\n')
    for f in ['q.fa','t.fa','a.paf']:
        sp.run(['bgzip','-f',f],check=True)
        if f.endswith('fa'):sp.run(['samtools','faidx',f+'.gz'],check=True)
    W=padding+1
    Path('mask.bed').write_text(f'T\t0\t{W}\t{int(not masked)}\nT\t{W}\t{2*W}\t1\nT\t{2*W}\t{3*W}\t1\n')
    file=Path(uid+'.tsv')
    with file.open('w') as out:
        sp.run([BINARY,'a.paf.gz','q.fa.gz','t.fa.gz','20',str(chunk),'target','mask.bed',str(W)],
            check=True,env=dict(os.environ,PHASE_REPS='100000',PHASE_SEED='151'),stdout=out)
    raw=read_file(file)
    z=next(summarize([file]))
    return raw[2], z

def main():
    x,a=exercise('original','ATT','GAC')
    for u,l,r,rev in [('phase','AAT','GTC',False),('exchange','GAC','ATT',False),('rc','ATT','GAC',True)]:
        y,b=exercise(u,l,r,rev=rev,chunk=1001)
        assert x==y and a==b
    _,b=exercise('tie','ATC','GAT')
    assert a['both_sides']==b['both_sides'] and b['any_ws']==a['any_ws']
    assert a['tie_given_multi']==0 and b['tie_given_multi']==1
    assert a['all_same_given_multi']==1 and b['all_same_given_multi']==0
    assert abs(a['null_tie_given_multi']-.5)<1e-8 and abs(p_tie(4)-.375)<1e-8
    assert a['pair_sign_product']==1 and b['pair_sign_product']==-1
    expected=sum(w*(1-1/m)**2 for w,m in zip(WEIGHTS,MEANS))
    assert abs(a['both_sides']-expected)<.004
    print('Two-flank probability for adjacent changes, expected %.6f, simulated %.6f'%(expected,a['both_sides']))
    for name,args in [('blocked',dict(split=True)),('masked',dict(masked=True))]:
        _,u=exercise(name,'ATT','GAC',**args)
        assert u['multi_ws']==0 and u['kept']<0.1 and u['any_ws']>0
    _,g=exercise('gap','AATT','GAC',cig='1X1I2X')
    assert g['multi_ws']==0 and 0<g['kept']<.1
    _,c=exercise('CG','ACT','GGC')
    assert c['all_same_given_multi']==1
    # Two extremes have GC on the same homolog. The three internal
    # W/S sites can reverse their aggregate contrast.
    _,e=exercise('ends','AGTGGA','GAAAAG',cig='6X')
    assert e['opposed_per_valid']>0 and 0<e['opposed_given_ends']<=1
    assert a['opposed_given_ends']==0 and b['opposed_given_ends'] is None
    print('PASS | matched phase swaps, sign symmetry, exact cancellation, orientation, core edges, PAF breaks, indel, CG, kernel, end conflicts and null')
if __name__=='__main__':
    cwd=os.getcwd()
    with TemporaryDirectory() as d:
        try:os.chdir(d);main()
        finally:os.chdir(cwd)
