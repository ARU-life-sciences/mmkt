#!/bin/bash
# Freezes the current release (and, if built, debug) binary for fuzz jobs:
# bench/fuzz/snap/mmkt with FastK-named wrappers next to it (as bench/bin:
# FastK, Histex, Tabex, Profex, Logex and Fastmerge run `mmkt compat ...`),
# and bench/fuzz/dsnap/... for the debug build (overflow checks on).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
for kind in release debug; do
  bin=$root/target/$kind/mmkt
  [ -x "$bin" ] || continue
  d=$here/snap; [ $kind = debug ] && d=$here/dsnap
  mkdir -p "$d"
  cp "$bin" "$d/mmkt.new" && mv "$d/mmkt.new" "$d/mmkt"
  for t in FastK:count Histex:hist Tabex:table Profex:prof Logex:combine Fastmerge:merge; do
    rm -f "$d/${t%%:*}"
    printf '#!/bin/sh\nexec "$(dirname "$0")/mmkt" compat %s "$@"\n' "${t#*:}" > "$d/${t%%:*}"
    chmod +x "$d/${t%%:*}"
  done
  echo "$d: $(date -r "$d/mmkt") from $bin"
done
