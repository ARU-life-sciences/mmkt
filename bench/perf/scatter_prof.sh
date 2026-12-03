#!/bin/bash
# perf profile of one mmkt count (k31 assembly, one thread, one round):
# counters (cycles, instructions, cache and dTLB misses, page faults) and
# the top symbols, to see where the scatter's time goes.
#
#   bq -n 1 -m 16G -t 1h -J mmkt_sprof -- bench/perf/scatter_prof.sh MMKT_BINARY [ENV=VALUE...]
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
bin=$1; shift
w=$(mktemp -d /tmp/mmkt-sp.XXXXXX); trap 'rm -rf "$w"' EXIT
cp "$bin" "$w/mmkt"; cp "$(readlink -f "$here/bench/data/genome.fa.gz")" "$w/in.fa.gz"
echo "host $(hostname); env: $*"
run() { env "$@" MMKT_TIMING=1 "$w/mmkt" count -k 31 -T 1 --mem 8 -o "$w/o" "$w/in.fa.gz"; }
run "$@" 2>&1 >/dev/null | grep -E '^\s+\S+\s+[0-9.]+s$'
perf stat -e cycles,instructions,cache-misses,dTLB-load-misses,dTLB-store-misses,page-faults,L1-dcache-load-misses -o "$w/ps" -- env "$@" "$w/mmkt" count -k 31 -T 1 --mem 8 -o "$w/o" "$w/in.fa.gz" >/dev/null 2>&1
sed -n '/Performance/,$p' "$w/ps" | grep -v '^\s*$'
perf record -F 1999 -g -o "$w/p.data" -- env "$@" "$w/mmkt" count -k 31 -T 1 --mem 8 -o "$w/o" "$w/in.fa.gz" >/dev/null 2>&1
echo "--- top symbols (self)"
perf report -i "$w/p.data" --no-children --sort symbol --stdio 2>/dev/null | grep -E '^\s+[0-9.]+%' | head -25
echo "--- top symbols (children)"
perf report -i "$w/p.data" --children --sort symbol --stdio 2>/dev/null | grep -E '^\s+[0-9.]+%' | head -25
