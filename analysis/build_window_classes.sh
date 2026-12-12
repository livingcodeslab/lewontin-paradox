#!/usr/bin/env bash
# Build the per-window substitution-class counter used for the compartment masks.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HTS_PREFIX="${HTS_PREFIX:-/home/shuoc/tool/miniconda3/envs/BG}"
for d in "$HTS_PREFIX" /usr/local /usr; do
  if [[ -f "$d/include/htslib/faidx.h" ]] && compgen -G "$d/lib/libhts.so*" >/dev/null; then
    HTS_PREFIX="$d"; break
  fi
done
OUT="${OUT:-$HERE/../bin/window_classes}"
mkdir -p "$(dirname "$OUT")"
gcc -O3 -march=native -Wall -Wextra -o "$OUT" "$HERE/window_classes.c" \
    -I"$HTS_PREFIX/include" -L"$HTS_PREFIX/lib" -lhts \
    -Wl,-rpath,"$HTS_PREFIX/lib"
echo "built $OUT"
