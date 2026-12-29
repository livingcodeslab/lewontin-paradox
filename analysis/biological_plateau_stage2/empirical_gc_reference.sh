#!/usr/bin/env bash
# Compute per-species genome-wide GC from the primary assemblies for the
# 279 species with compiled Nc. Writes /tmp/genome_gc_full.tsv
set -u
OUT=/tmp/genome_gc_full.tsv
ASM_NCBI=/moosefs/erikg/vgp/pri_alt/asm_ncbi
ASM_ALT=/moosefs/erikg/vgp/pri_alt/asm_alt
echo -e "key\tgenome_gc\tgc3_notdone\tcallable_bases" > "$OUT"
python3 - <<'PYEOF' > /tmp/gc_tasks.txt
import csv
rows = list(csv.DictReader(open('/moosefs/erikg/lewontin-paradox/results/vgp500/v1/variant_classes/all.tsv'), delimiter='\t'))
seen = {}
for r in rows:
    sp = r['species']
    if sp in seen: continue
    key = sp
    a = r['asm_query']
    seen[sp] = a
import os
ncbi = '/moosefs/erikg/vgp/pri_alt/asm_ncbi'
alt = '/moosefs/erikg/vgp/pri_alt/asm_alt'
for sp, a in seen.items():
    p1 = f"{ncbi}/{a}.genomic.fna.gz"
    p2 = f"{alt}/{a}.fna.gz"
    path = p1 if os.path.exists(p1) else (p2 if os.path.exists(p2) else "")
    w = sp.lower().replace('(', ' ').replace(')', '').split()
    key = w[0] + '_' + w[1]
    if path:
        print(f"{key}\t{path}")
PYEOF
count_gc() {
  key="$1"; path="$2"
  awk -v k="$key" 'BEGIN{g=0;t=0;c=0} /^>/{next} {n=length($0); g+=gsub(/[GgCc]/,"",$0); t+=n; c+=n} END{printf "%s\t%.6f\t-\t%d\n", k, (t>0? g/t : 0), t}' <(zcat "$path")
}
export -f count_gc
cat /tmp/gc_tasks.txt | xargs -P 32 -n 2 bash -c 'count_gc "$@"' _ >> "$OUT"
echo "GC_DONE $(($(wc -l < "$OUT") - 1)) species"
