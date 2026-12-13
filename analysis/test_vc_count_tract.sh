#!/usr/bin/env bash
# Coordinate regression test for vc_count_tract: mixed-strand records and
# shuffled order, checked against an independently constructed histogram.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${BIN:-$HERE/../bin/vc_count_tract}"
HTS_PREFIX="${HTS_PREFIX:-/home/shuoc/tool/miniconda3/envs/BG}"
export PATH="$HTS_PREFIX/bin:$PATH"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
python3 - "$T" <<'PY'
import random, sys
out=sys.argv[1]; random.seed(7)
q=list(''.join(random.choice('ACGT') for _ in range(1000)))
def rc(s): return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def mut(s,ch):
    s=list(s)
    for i,b in ch.items(): s[i]=b
    return ''.join(s)
# W/S at 100, 600, 800; GC-conserving at 200, 500, 900.
for i,b in {100:'A',600:'A',800:'A',200:'T',500:'T',900:'T'}.items(): q[i]=b
q=''.join(q)
t1=mut(q[0:300],{100:'G',200:'A'})
t2=mut(rc(q[300:700]),{99:'G',199:'T'})
t3=mut(q[700:1000],{100:'G',200:'A'})
q2=list(''.join(random.choice('ACGT') for _ in range(100))); q2[50]='T'; q2=''.join(q2)
t4=mut(q2,{50:'A'})
open(out+'/q.fa','w').write('>Q\n'+q+'\n>Q2\n'+q2+'\n')
open(out+'/t.fa','w').write('>T1\n'+t1+'\n>T2\n'+t2+'\n>T3\n'+t3+'\n>T4\n'+t4+'\n')
cig='100=1X99=1X99='
open(out+'/a.paf','w').write('\n'.join([
 f'Q2\t100\t0\t100\t+\tT4\t100\t0\t100\t99\t100\t60\tcg:Z:50=1X49=',
 f'Q\t400\t300\t700\t-\tT2\t400\t0\t400\t398\t400\t60\tcg:Z:99=1X99=1X200=',
 f'Q\t300\t0\t300\t+\tT1\t300\t0\t300\t298\t300\t60\tcg:Z:{cig}',
 f'Q\t300\t700\t1000\t+\tT3\t300\t0\t300\t298\t300\t60\tcg:Z:{cig}'])+'\n')
PY
bgzip -f "$T/q.fa"; bgzip -f "$T/t.fa"; bgzip -f "$T/a.paf"
samtools faidx "$T/q.fa.gz"; samtools faidx "$T/t.fa.gz"
"$BIN" "$T/a.paf.gz" "$T/q.fa.gz" "$T/t.fa.gz" > "$T/out.tsv"
for c in T1 T2 T3 T4; do printf '%s\t0\t1000000\t1\n' "$c"; done > "$T/core.bed"
"$BIN" "$T/a.paf.gz" "$T/q.fa.gz" "$T/t.fa.gz" 20 8000000 target \
    "$T/core.bed" 1000000 > "$T/out_core.tsv"
python3 - "$T/out.tsv" "$T/out_core.tsv" <<'PY'
import collections, math, sys
def load(path, kind):
    h=collections.Counter()
    for line in open(path):
        p=line.rstrip('\n').split('\t')
        if p[0]==kind: h[(int(p[1]),int(p[2]))]=int(p[3])
    return h
def b(d): return 25 if d<=0 else int(math.log10(d)*4)+1
# Q2 is a different query contig with one GC-conserving variant and no
# W/S neighbour: it must contribute only (none,none), never leak into Q.
expected=collections.Counter({(b(100),b(400)):1,(b(400),b(100)):1,
                             (b(100),25):1,(25,25):1})
assert load(sys.argv[1],'tract')==expected, 'all-site histogram/boundary regression'
assert load(sys.argv[2],'core_tract')==expected, 'core-mask histogram regression'
print('vc_count_tract coordinate + core-mask test: PASS')
PY
