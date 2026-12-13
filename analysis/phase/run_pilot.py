#!/usr/bin/env python3
"""Read local VGP inputs using the repo's normal paths. No network access.
Run at the root of the checked-out manuscript repository.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,csv,gzip,hashlib,json,os,re,subprocess as sp,time
from summarize import read_file,save,summarize
BASE=Path(__file__).resolve().parents[1]
V=Path('results/vgp500/v1')
def table(file):
    with file.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def resolve(acc):
    text=sp.check_output(['bash','-c','source analysis/fasta_paths.sh && find_asm "$1"','pilot',acc],text=True).strip()
    path=Path(text)
    if not path.is_file():raise FileNotFoundError(path)
    for suffix in (['.fai','.gzi'] if path.suffix=='.gz' else ['.fai']):
        if not Path(text+suffix).is_file():raise FileNotFoundError('Missing existing index '+text+suffix)
    return path
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pair-root',type=Path,default=Path(os.getenv('PAIR_ROOT','/moosefs/erikg/vgp/pri_alt/results/pairs')))
    p.add_argument('--mask-dir',type=Path,default=Path(os.getenv('MASK_DIR',str(V/'tract_work/core_masks'))))
    p.add_argument('--out',type=Path,default=Path('phase-pilot-results/pilot'))
    p.add_argument('--pairs',nargs='+',help='Use only these exact pair IDs from the inventory')
    p.add_argument('--run',action='store_true',help='Without this, print the candidate list and exit')
    p.add_argument('--jobs',default=2,type=int)
    p.add_argument('--reps',default=2,type=int)
    p.add_argument('--seed',default=1729,type=int)
    a=p.parse_args()
    if not 1<=a.reps<=1000000 or a.jobs<1:p.error('invalid jobs or reps')
    inventory={x['acc_a']+'__'+x['acc_b']:x for x in table(V/'pair_inventory_species.tsv')}
    known={(x['pair'],x['dir']):x for x in table(V/'swdef_audit/tract_opportunity_by_direction.tsv')}
    pilot=['GCA_028858595.1__GCF_028858705.1','GCA_048771995.1__GCA_048772025.1','GCA_048544215.1__GCA_048544225.1']
    selected=list(dict.fromkeys(a.pairs or pilot))
    for pair in selected:
        row=inventory[pair]
        print(pair,row['org_a'],row['type_a'],row['type_b'],sep='\t',flush=True)
    if not a.run:return
    inputs=[]
    for pair in selected:
        root=a.pair_root/pair
        j=json.loads((root/'.complete.json').read_text())['per_direction']
        if set(j)!={d for pid,d in known if pid==pair}: raise ValueError('Direction set changed for '+pair)
        for d,expected in sorted(j.items()):
            paf=root/(pair+'.'+d+'.1to1.paf.gz')
            with gzip.open(paf,'rt') as g:
                fields=next(line.split('\t') for line in g if line.strip() and not line.startswith('#'))
            q,t=[re.match(r'^(GC[AF]_\d+\.\d+)',fields[k]).group(1) for k in (0,5)]
            if set(pair.split('__'))!={q,t}:raise ValueError('Unexpected sample IDs '+str(paf))
            mask=a.mask_dir/(q+'_vs_'+t+'.core.bed')
            if not mask.is_file() or not mask.stat().st_size:raise FileNotFoundError(mask)
            inputs.append((pair,d,expected,paf,resolve(q),resolve(t),mask))
    a.out.mkdir(exist_ok=False,parents=True)
    def execute(job):
        pair,d,expected,paf,q,t,mask=job
        name=pair+'.'+d
        seed=int.from_bytes(hashlib.sha256((name+'/'+str(a.seed)).encode()).digest()[:8],'big')
        tmp=a.out/(name+'.partial')
        start=time.monotonic()
        with tmp.open('w') as fw:
            sp.run([BASE/'bin/phase_pilot',paf,q,t,'20','8000000','target',mask,'1000000'],
                   env=dict(os.environ, PHASE_REPS=str(a.reps),PHASE_SEED=str(seed)),stdout=fw,check=True)
        counts,_,_,_,_=read_file(tmp)
        for k in ('matches','mismatches','target_cols'):
            if counts[k]!=int(expected[k]):raise ValueError(name+' failed '+k)
        row=known[pair,d]
        for k,key in [('con_sites','n'),('core_con_sites','core_n')]:
            exp=0 if row[key] in ('NA','') else int(row[key])
            if counts[k]!=exp:raise ValueError(name+' failed '+k)
        out=a.out/(name+'.tsv')
        tmp.rename(out)
        elapsed=round(time.monotonic()-start,2)
        print('Validated',name,'seconds',elapsed,flush=True)
        return pair,d,out,elapsed
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:done=list(ex.map(execute,inputs))
    rows=[]
    for pair in selected:
        paths=[]
        for pid,d,path,elapsed in done:
            if pid!=pair:continue
            paths.append(path)
            rows.extend(dict(pair=pair,direction=d,seconds=elapsed,**row) for row in summarize([path]))
        rows.extend(dict(pair=pair,direction='pooled',seconds=None,**row) for row in summarize(paths))
    save(rows,a.out/'summary.tsv')
    print('Wrote',a.out/'summary.tsv')
if __name__=='__main__':main()
