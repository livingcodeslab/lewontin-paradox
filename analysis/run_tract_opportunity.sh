#!/usr/bin/env bash
# Re-process the existing 1:1 alignments with vc_count_tract to emit, per pair
# and per authoritative direction, a joint histogram of the nearest GC-changing
# neighbours around every GC-conserving heterozygote.
#
# This does NOT generate or alter alignments. It reads the committed
# .1to1.paf.gz files and the same bgzipped assemblies as run_variant_classes.sh,
# and validates each pass against the committed counts in .complete.json.
#
#   run_tract_opportunity.sh OUT.tsv [JOBS]
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${BIN:-$HERE/../bin/vc_count_tract}"
PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
SHUO=/mnt/nvme2n1/shuoc/alt_genomes_copy
CACHE=/moosefs/erikg/vgp/pri_alt/asm_ncbi
PARTS="${PARTS:-results/vgp500/v1/tract_opportunity_parts}"
MASK_DIR="${MASK_DIR:-results/vgp500/v1/tract_work/core_masks}"
if [[ "${1:-}" != "--one" ]]; then
  OUT="${1:?usage: run_tract_opportunity.sh OUT.tsv [JOBS]}"
  JOBS="${2:-8}"
  PARTS="${OUT%.tsv}_parts"
  mkdir -p "$PARTS"
  export PARTS
fi

source "$HERE/fasta_paths.sh"

one_pair() {
  local pid=$1 pdir="$PAIR_ROOT/$1" part="$PARTS/$1.tsv" tmp
  mkdir -p "$PARTS"
  [[ -s "$part" ]] && return 0
  tmp=$(mktemp)
  local dir em et ec paf qacc tacc qfa tfa raw val
  while IFS=$'\t' read -r dir em et ec; do
    [[ -n "$dir" ]] || continue
    paf="$pdir/$pid.$dir.1to1.paf.gz"
    if [[ ! -f "$paf" ]]; then echo "FAIL $pid $dir: missing PAF" >&2; continue; fi
    qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
    tacc=$(zcat "$paf" | head -1 | cut -f6 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
    qfa=$(find_asm "$qacc") || { echo "FAIL $pid $dir: no FASTA $qacc" >&2; continue; }
    tfa=$(find_asm "$tacc") || { echo "FAIL $pid $dir: no FASTA $tacc" >&2; continue; }
    mask="$MASK_DIR/${qacc}_vs_${tacc}.core.bed"
    [[ -s "$mask" ]] || { echo "FAIL $pid $dir: missing core mask $mask" >&2; continue; }
    raw=$(mktemp)
    if ! "$BIN" "$paf" "$qfa" "$tfa" 20 8000000 target "$mask" 1000000 > "$raw" 2>"$raw.err"; then
      echo "FAIL $pid $dir: $(head -1 "$raw.err")" >&2; rm -f "$raw" "$raw.err"; continue
    fi
    rm -f "$raw.err"
    # Validate the exact committed accounting before keeping the histogram.
    val=$(awk -F'\t' -v em="$em" -v et="$et" -v ec="$ec" '
      { v[$1]=$2 }
      END { print (v["mismatches"]==em && v["matches"]==et && v["target_cols"]==ec \
                  && v["con_sites"]==v["gc_conserving"] \
                  && v["core_con_sites"]<=v["con_sites"]) ? "yes" : "NO" }' "$raw")
    if [[ "$val" != yes ]]; then
      echo "FAIL $pid $dir: counts differ from .complete.json" >&2; rm -f "$raw"; continue
    fi
    awk -F'\t' -v OFS='\t' -v p="$pid" -v d="$dir" '
      $1=="con_sites"      { print p,d,"con_sites",$2 }
      $1=="tract"          { print p,d,"tract",$2,$3,$4 }
      $1=="core_con_sites" { print p,d,"core_con_sites",$2 }
      $1=="core_tract"     { print p,d,"core_tract",$2,$3,$4 }' "$raw" >> "$tmp"
    rm -f "$raw"
  done < <(awk -f "$HERE/paf_expected.awk" "$pdir/.complete.json")
  if [[ -s "$tmp" ]]; then mv "$tmp" "$part"; else rm -f "$tmp"; fi
}
export -f one_pair find_asm
export BIN PAIR_ROOT SHUO CACHE PARTS MASK_DIR

if [[ "${1:-}" == "--one" ]]; then one_pair "$2"; exit $?; fi
OUT="${1:?usage: run_tract_opportunity.sh OUT.tsv [JOBS]}"
ls "$PAIR_ROOT" | xargs -P "$JOBS" -n1 bash "$0" --one
cat "$PARTS"/*.tsv > "$OUT"
gzip -9 -c "$OUT" > "$OUT.gz"
echo "RUN COMPLETE: $(cut -f1 "$OUT" | sort -u | wc -l) pairs, $(wc -l < "$OUT") rows"
