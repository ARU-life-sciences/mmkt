#!/bin/bash
# Before/after of two mmkt binaries on one node through count_reads.sh (7
# threads): for each --mem in MEMS (default "12 4 2"), REPS (default 2)
# repetitions in ABBA order (old new, new old, ...), so drift hits both
# alike; with FASTK=1, FastK last. HEAD and K pass through to
# count_reads.sh; EXTRA (VAR=value,...) is set for both binaries. Runs
# are labelled old-mM and new-mM.
#
#   bq -q yesterday -n 7 -m 30G -t 1h -J mmkt_ab -- env HEAD=200000 K=40 \
#     OLD=$PWD/bench/out/perf/mmkt-A NEW=$PWD/bench/out/perf/mmkt-B \
#     bench/perf/count_ab.sh
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
specs=()
for m in ${MEMS:-12 4 2}; do
  for r in $(seq 1 "${REPS:-2}"); do
    a=old-m$m:$OLD:$m:${EXTRA:-}
    b=new-m$m:$NEW:$m:${EXTRA:-}
    if [ $((r % 2)) = 1 ]; then specs+=("$a" "$b"); else specs+=("$b" "$a"); fi
  done
done
[ -n "${FASTK:-}" ] && specs+=(fastk)
echo "# $(uptime)"
exec "$here/bench/perf/count_reads.sh" 7 "${specs[@]}"
