#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
src=analysis/vc_count_tract.c
test -s "$src" || { echo 'Run from the repository root' >&2; exit 1; }
mkdir -p "$HERE/bin"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 "$HERE/instrument2.py" "$src" > "$tmp/phase2.c"
prefix=${HTS_PREFIX:-/home/shuoc/tool/miniconda3/envs/BG}
if [[ -f "$prefix/include/htslib/faidx.h" ]]; then
    flags=(-I"$prefix/include" -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -lhts)
elif command -v pkg-config >/dev/null && pkg-config --exists htslib; then
    read -ra flags <<< "$(pkg-config --cflags --libs htslib)"
else
    flags=(-lhts)
fi
gcc -O3 -Wall -Wextra -I"$HERE" "$tmp/phase2.c" -o "$HERE/bin/phase2" "${flags[@]}" -lm
