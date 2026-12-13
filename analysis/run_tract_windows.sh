#!/usr/bin/env bash
# Build the 1 Mb window census from the SAME current 1:1 PAFs used by the
# tract pass. This avoids mixing compartment masks from an older alignment set.
#
#   run_tract_windows.sh OUTDIR [JOBS]
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ "${1:-}" != "--one" ]]; then
  OUT="${1:?usage: run_tract_windows.sh OUTDIR [JOBS]}"
  JOBS="${2:-8}"
  mkdir -p "$OUT"
  export OUT
fi
PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
source "$HERE/fasta_paths.sh"

one_pair() {
  local pid=$1 pdir="$PAIR_ROOT/$1" dir em et ec paf qacc tacc
  while IFS=$'\t' read -r dir em et ec; do
    [[ -n "$dir" ]] || continue
    paf="$pdir/$pid.$dir.1to1.paf.gz"
    [[ -f "$paf" ]] || { echo "FAIL $pid $dir: missing PAF" >&2; continue; }
    qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
    tacc=$(zcat "$paf" | head -1 | cut -f6 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
    WINDOW_BASES=1000000 WINDOW_SUFFIX=.win \
      bash "$HERE/swdef_win_worker.sh" "$paf" "$OUT" "$qacc" "$tacc"
  done < <(awk -f "$HERE/paf_expected.awk" "$pdir/.complete.json")
}
export -f one_pair
export OUT HERE PAIR_ROOT
if [[ "${1:-}" == "--one" ]]; then one_pair "$2"; exit $?; fi
ls "$PAIR_ROOT" | xargs -P "$JOBS" -n1 bash "$0" --one
echo "TRACT WINDOWS COMPLETE: $(find "$OUT" -maxdepth 1 -name '*.win' | wc -l) files"
