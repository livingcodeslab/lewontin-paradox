#!/usr/bin/env python3
"""Select pairs by metadata, or aggregate fully validated runs by entry."""
from pathlib import Path
from collections import defaultdict
import argparse,csv
from summarize import summarize,save

def rows(file):
    with file.open() as f:return list(csv.DictReader(f,delimiter='\t'))
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('mode',choices=['parents','numbered','pseudo','other','all'])
p.add_argument('runs',nargs='*',type=Path,help='No arguments lists pairs. With run directories, require a complete stratum.')
p.add_argument('--out',type=Path)
a=p.parse_args()
root=Path('results/vgp500/v1')
inv=rows(root/'pair_inventory_species.tsv')
lookup={x['pair']:x['species'] for x in rows(root/'swdef_audit/tract_opportunity_by_pair.tsv')}
meta={x['species']:x for x in rows(root/'swdef_audit/tract_opportunity.tsv')}
def stratum(x):
    s,t=x['type_a'].lower(),x['type_b'].lower()
    def both(l,r):return (l in s and r in t) or (l in t and r in s)
    if both('maternal','paternal'):return 'parents'
    if both('(haplotype 1)','(haplotype 2)'):return 'numbered'
    if both('alternate-pseudohaplotype','principal pseudohaplotype'):return 'pseudo'
    return 'other'
ids={x['acc_a']+'__'+x['acc_b']:stratum(x) for x in inv if a.mode in ('all',stratum(x))}
if not a.runs:
    for pair in sorted(ids): print(pair)
    raise SystemExit(0)
if not a.out:p.error('Specify --out TSV')
expected={(x['pair'],x['dir']) for x in rows(root/'swdef_audit/tract_opportunity_by_direction.tsv') if x['pair'] in ids}
found={}
for run in a.runs:
    for r in rows(run/'summary.tsv'):
        key=(r['pair'],r['direction'])
        if key not in expected or r['focal']!='all' or r['model']!='human_2comp': continue
        if key in found:raise ValueError('Duplicate direction '+str(key))
        found[key]=run/('.'.join(key)+'.tsv')
if set(found)!=expected:raise ValueError('Missing directions '+repr(sorted(expected-set(found))[:6]))
by=defaultdict(list)
for (pair,d),path in found.items():by[lookup[pair]].append(path)
table=[]
for name,files in sorted(by.items()):
    for row in summarize(files):
        table.append(dict(species=name,stratum=a.mode,directions=len(files),flag=meta[name]['flag'],
                          has_census=meta[name]['has_census'],pi_ch_core=meta[name]['pi_ch_core'],**row))
save(table,a.out)
