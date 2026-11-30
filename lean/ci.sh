#!/usr/bin/env bash
# Canonical build + guard for the Lean formalization.
#
# This is the single command that reproduces the build. It is the same sequence
# CI runs (.github/workflows/lean.yml), so "it builds" means the same thing
# locally and on GitHub.
#
#   ./ci.sh              # fast path: prebuilt Mathlib oleans, then build
#   ./ci.sh --from-source  # compile Mathlib from source (~1-2 h on 32+ cores)
#
# Pinning: the build is fully determined by two committed files —
#   lean-toolchain       the Lean toolchain (resolved by elan)
#   lake-manifest.json   the exact git revision of every dependency, Mathlib
#                        included. `lake exe cache get` fetches oleans built for
#                        exactly that Mathlib revision, so the cache matches.
set -euo pipefail
cd "$(dirname "$0")"

FROM_SOURCE=0
[[ "${1:-}" == "--from-source" ]] && FROM_SOURCE=1

echo "== guard: no sorry/admit =="
if grep -rnE '\b(sorry|admit)\b' src; then
  echo "FAIL: formalization contains sorry/admit" >&2
  exit 1
fi
echo "ok"

echo "== guard: no axiom declarations =="
if grep -rnE '^\s*(noncomputable\s+)?axiom\s' src; then
  echo "FAIL: formalization introduces an axiom" >&2
  exit 1
fi
echo "ok"

if [[ $FROM_SOURCE -eq 0 ]]; then
  echo "== fetching prebuilt Mathlib oleans for the pinned manifest =="
  if ! lake exe cache get; then
    echo "WARN: cache fetch failed (offline, or no cache for this Mathlib rev)." >&2
    echo "      Falling back to compiling Mathlib from source; expect 1-2 h." >&2
    FROM_SOURCE=1
  fi
fi

if [[ $FROM_SOURCE -eq 1 ]]; then
  echo "== building (from source) =="
else
  echo "== building =="
fi
lake build

echo "== done: $(find src -name '*.lean' | wc -l) modules, no sorry, no axioms =="
