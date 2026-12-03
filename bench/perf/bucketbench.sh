#!/bin/bash
# Bucket-sort kernel timings (examples/bucketbench) with perf counters and
# an annotated profile of the split, on a compute node.
#   bq -n 1 -m 4G -t 30 -J mmkt_bb -- bench/perf/bucketbench.sh BUCKETBENCH_BINARY
set -uo pipefail
w=$(mktemp -d /tmp/mmkt-bb.XXXXXX); trap 'rm -rf "$w"' EXIT
cp "$1" "$w/bb"
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
for a in "147000 50" "147000 50" "40000 50" "600000 50" "147000 30"; do "$w/bb" $a; done
perf stat -e cycles,instructions,L1-dcache-load-misses,L1-dcache-loads,dTLB-load-misses,branch-misses,cache-misses "$w/bb" 147000 50 2>&1 | grep -vE '^\s*$'
perf record -F 4999 -o "$w/p.data" "$w/bb" 147000 50 > /dev/null 2>&1
perf report -i "$w/p.data" --no-children --sort symbol --stdio 2>/dev/null | grep -E '^\s+[0-9.]+%' | head -8
for f in 'mmkt::radix::split_into<u64>' 'mmkt::radix::leaf_sort<u64>'; do
  echo "--- annotate $f"
  perf annotate -i "$w/p.data" --stdio "$f" 2>/dev/null | grep -E '^\s+[0-9]+\.[0-9]+ ' | sort -rn | head -14
done
