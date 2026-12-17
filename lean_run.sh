#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="${TMPDIR:-/tmp}"
LEAN_PATH="${LEAN_PATH:-}"
if [ -n "${MATHLIB_CACHE:-}" ] && [ -d "$MATHLIB_CACHE" ]; then
  [ -d "$MATHLIB_CACHE/build/lib/lean" ] && LEAN_PATH="$MATHLIB_CACHE/build/lib/lean"
  for lib in "$MATHLIB_CACHE"/packages/*/.lake/build/lib/lean; do
    [ -d "$lib" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$lib"
  done
elif [ -d ".lake/packages" ]; then
  [ -d ".lake/build/lib/lean" ] && LEAN_PATH=".lake/build/lib/lean"
  for lib in .lake/packages/*/.lake/build/lib/lean; do
    [ -d "$lib" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$lib"
  done
fi
export LEAN_PATH
export LEAN_NUM_THREADS=1
leanbin="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.35.0/bin/lean}"
if [ ! -x "$leanbin" ]; then
  leanbin="$(command -v lean)"
fi
"$leanbin" --version
awk '/^end PC90204/{for(i=1;i<=n;i++) print "#print axioms PC90204." a[i]} /^(theorem|lemma) /{a[++n]=$2} {print}' PC90204.lean | "$leanbin" -j1 --stdin
