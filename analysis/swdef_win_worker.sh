#!/usr/bin/env bash
# Windowed substitution-class census for one PAF.
#   swdef_win_worker.sh PAF OUTDIR [QUERY_ACCESSION TARGET_ACCESSION]
# Environment: WINDOW_BASES (default 5,000,000), WINDOW_SUFFIX (default .win5).
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/fasta_paths.sh"
f="$1"; ROWS="$2"; mkdir -p "$ROWS"
W="${WINDOW_BASES:-5000000}"; SUFFIX="${WINDOW_SUFFIX:-.win5}"
WCBIN="${WINDOW_CLASSES:-$HERE/../bin/window_classes}"
b=$(basename "$f"); b=${b%.paf.gz}; b=${b%.paf}
if [[ $# -ge 4 ]]; then q=$3; t=$4; outbase="${q}_vs_${t}"; else q=${b%%_vs_*}; t=${b##*_vs_}; outbase="$b"; fi
qf=$(find_asm "$q"); tf=$(find_asm "$t")
[[ -n "$qf" && -n "$tf" ]] || { printf 'MISSING_FASTA\t%s\n' "$b" >> "$ROWS/_missing.tsv"; exit 0; }
tmp=$(mktemp)
"$WCBIN" "$f" "$qf" "$tf" "$W" "$tmp" 2>/dev/null \
  || { printf 'WC_FAIL\t%s\n' "$b" >> "$ROWS/_failures.tsv"; rm -f "$tmp"; exit 0; }
awk -f "$HERE/aggregate_windows.awk" "$tmp" | sort -k1,1 -k2,2n > "$ROWS/$outbase$SUFFIX"
rm -f "$tmp"
