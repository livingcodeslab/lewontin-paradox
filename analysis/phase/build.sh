#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
src=analysis/vc_count_tract.c
test -s "$src" || { echo 'Run this script from the repository root' >&2; exit 1; }
out="$HERE/../bin"
mkdir -p "$out"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 "$HERE/instrument.py" "$src" > "$tmp/phase_pilot.c"
prefix=${HTS_PREFIX:-/home/shuoc/tool/miniconda3/envs/BG}
if [[ -f "$prefix/include/htslib/faidx.h" ]]; then
    flags=(-I"$prefix/include" -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -lhts)
elif command -v pkg-config >/dev/null && pkg-config --exists htslib; then
    read -ra flags <<< "$(pkg-config --cflags --libs htslib)"
else
    flags=(-lhts)
fi
gcc -O3 -Wall -Wextra -I"$HERE" "$tmp/phase_pilot.c" -o "$out/phase_pilot" "${flags[@]}" -lm
