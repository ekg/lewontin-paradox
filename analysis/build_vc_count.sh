#!/usr/bin/env bash
# Build vc_count against htslib.
#
# htslib is the same BGZF/faidx backend samtools uses, which is the point: the
# assemblies stay bgzipped and faidx seeks into them, so nothing is decompressed
# wholesale. Set HTS_PREFIX to override the htslib location.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

HTS_PREFIX="${HTS_PREFIX:-/home/shuoc/tool/miniconda3/envs/BG}"
for d in "$HTS_PREFIX" /usr/local /usr; do
  if [[ -f "$d/include/htslib/faidx.h" ]] \
     && compgen -G "$d/lib/libhts.so*" >/dev/null; then
    HTS_PREFIX="$d"; break
  fi
done

if [[ ! -f "$HTS_PREFIX/include/htslib/faidx.h" ]]; then
  echo "error: htslib headers not found; set HTS_PREFIX" >&2
  exit 1
fi

OUT="${OUT:-$HERE/../bin/vc_count}"
mkdir -p "$(dirname "$OUT")"

echo "htslib: $HTS_PREFIX"
gcc -O3 -march=native -Wall -Wextra \
    -o "$OUT" vc_count.c \
    -I"$HTS_PREFIX/include" -L"$HTS_PREFIX/lib" -lhts \
    -Wl,-rpath,"$HTS_PREFIX/lib"
echo "built $OUT"
