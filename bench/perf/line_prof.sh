#!/bin/bash
# Source-line perf profile of one mmkt count on a subset of the HiFi reads
# (first N reads), one thread, small --mem so that it counts in fills with
# hash tables, as the full read set does: where the scatter and the hash
# adds spend their cycles.
#   bq -n 1 -m 24G -t 2h -J mmkt_lprof -- bench/perf/line_prof.sh MMKT_BINARY READS MEM_GB
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
bin=$1 nreads=$2 mem=$3
w=$(mktemp -d /tmp/mmkt-lp.XXXXXX); trap 'rm -rf "$w"' EXIT
cp "$bin" "$w/mmkt"
mmft head -n "$nreads" "$here/bench/data/real/reads.fa.gz" > "$w/in.fa"
echo "host $(hostname); $(mmft stats "$w/in.fa" | cut -f1-4 | tr '\n' ' ')"
MMKT_TIMING=1 "$w/mmkt" count -k 31 -T 1 --mem "$mem" -o "$w/o" "$w/in.fa" 2>&1 >/dev/null | grep -E '^\s+\S+\s+[0-9.]+s$' | awk '{t[$1]+=$2; n[$1]++} END {for (p in t) printf "  %-10s %7.2fs (%d)\n", p, t[p], n[p]}'
perf record -F 2999 -o "$w/p.data" -- "$w/mmkt" count -k 31 -T 1 --mem "$mem" -o "$w/o" "$w/in.fa" > /dev/null 2>&1
echo "--- symbols"
perf report -i "$w/p.data" --no-children --sort symbol --stdio 2>/dev/null | grep -E '^\s+[0-9.]+%' | sed -E 's/ {3,}/ /g' | cut -c1-160 | head -12
echo "--- source lines"
perf report -i "$w/p.data" --no-children --sort srcline --stdio 2>/dev/null | grep -E '^\s+[0-9.]+%' | sed -E 's/ {3,}/ /g' | head -45
