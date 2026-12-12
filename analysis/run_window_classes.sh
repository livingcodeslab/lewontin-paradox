#!/usr/bin/env bash
# Regenerate the 1 Mb (or requested) window census for every pair direction.
#
#   run_window_classes.sh OUTDIR [JOBS]
#
# Environment: PAIR_SWDEF (the same one-to-one PAF source used for the
# committed compartment census), WINDOW_BASES, WINDOW_SUFFIX.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${1:?usage: run_window_classes.sh OUTDIR [JOBS]}"
JOBS="${2:-8}"
PAIR_SWDEF="${PAIR_SWDEF:-/moosefs/erikg/vgp/pri_alt/results/pairs_swdef}"
export WINDOW_BASES="${WINDOW_BASES:-1000000}"
export WINDOW_SUFFIX="${WINDOW_SUFFIX:-.win}"
mkdir -p "$OUT"
find "$PAIR_SWDEF" -maxdepth 1 -name '*.paf' -print0 \
  | xargs -0 -P "$JOBS" -n1 bash "$HERE/swdef_win_worker.sh" "{}" "$OUT"
echo "window census complete: $(find "$OUT" -maxdepth 1 -name "*${WINDOW_SUFFIX}" | wc -l) files"
