#!/bin/bash
# Sprucewood entry point.  usage: run.sh <msa.fasta> <out.nwk> <threads>
DIR="$(cd "$(dirname "$0")" && pwd)"
IN="$1"; OUT="$2"; THREADS="${3:-1}"
if [ -z "$IN" ] || [ -z "$OUT" ]; then
  echo "usage: run.sh <msa.fasta> <out.nwk> <threads>" >&2
  exit 2
fi
export OMP_NUM_THREADS="$THREADS"
export OMP_STACKSIZE=64M
ulimit -s unlimited 2>/dev/null || true
if [ ! -x "$DIR/bin/treebuild_native" ] && [ ! -x "$DIR/bin/treebuild_generic" ]; then
  bash "$DIR/build.sh" >&2
fi
# prefer the -march=native build; fall back to the portable one if it cannot run here
BIN="$DIR/bin/treebuild_native"
if ! "$BIN" --selftest x >/dev/null 2>&1; then BIN="$DIR/bin/treebuild_generic"; fi
rm -f "$OUT" "$OUT.tmp" 2>/dev/null
"$BIN" "$IN" "$OUT" "$THREADS"
rc=$?
if [ $rc -ne 0 ]; then
  if [ -s "$OUT" ]; then
    # the search was interrupted after a checkpoint tree had been written: keep that tree
    echo "warning: $BIN exited with status $rc; keeping the last checkpoint tree" >&2
    rc=0
  elif [ "$BIN" != "$DIR/bin/treebuild_generic" ] && [ -x "$DIR/bin/treebuild_generic" ]; then
    echo "warning: $BIN exited with status $rc; retrying with the portable build" >&2
    "$DIR/bin/treebuild_generic" "$IN" "$OUT" "$THREADS"
    rc=$?
  fi
fi
exit $rc
