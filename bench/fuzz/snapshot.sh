#!/bin/bash
# Freezes the current release (and, if built, debug) binary for fuzz jobs:
# bench/fuzz/snap/{FastK,Histex,Tabex,Profex,Logex} -> snap/mmkt, and
# bench/fuzz/dsnap/... -> the debug build (overflow checks on).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
for kind in release debug; do
  bin=$root/target/$kind/mmkt
  [ -x "$bin" ] || continue
  d=$here/snap; [ $kind = debug ] && d=$here/dsnap
  mkdir -p "$d"
  cp "$bin" "$d/mmkt.new" && mv "$d/mmkt.new" "$d/mmkt"
  for t in FastK Histex Tabex Profex Logex; do ln -sf mmkt "$d/$t"; done
  echo "$d: $(date -r "$d/mmkt") from $bin"
done
