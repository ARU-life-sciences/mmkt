#!/bin/bash
# Two checks on the assembly, k31, on one node:
#  1. `mmkt count -t` with --mem 4 against 12 (FastK's -M default, used by
#     `compat count`): time and peak memory, outputs compared;
#  2. `mmkt profile` of a 10 kb query against the assembly's table (a 3-byte,
#     128 MB index), old binary against new: the time is mostly opening it.
#
#   bq -n 8 -m 40G -t 1h -J mmkt_om -- bench/perf/open_mem.sh THREADS OLD NEW
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
T=$1 old=$2 new=$3
w=$(mktemp -d /tmp/mmkt-om.XXXXXX)
trap 'rm -rf "$w"' EXIT
cp "$old" "$w/old"; cp "$new" "$w/new"
cp "$(readlink -f "$here/bench/data/genome.fa.gz")" "$w/in.fa.gz"
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2), $T threads"
for r in 1 2; do
  for m in 4 12; do
    /usr/bin/time -f "%e %M" -o "$w/t" "$w/new" count -k 31 -t -T "$T" --mem $m -o "$w/m$m" "$w/in.fa.gz" 2>/dev/null
    read -r e rss < "$w/t"
    echo "MEM $m rep $r wall $e rss $((rss / 1024)) MB md5 $(cat "$w/m$m.hist" "$w/m$m.ktab" "$w"/.m$m.ktab.* | md5sum | cut -c1-10)"
  done
  rm -f "$w"/m12.* "$w"/.m12.*
  [ "$r" = 1 ] && rm -f "$w"/m4.* "$w"/.m4.*
done
python3 - "$w/q.fa" <<'P'
import random, sys
random.seed(3)
open(sys.argv[1], "w").write(">q\n" + "".join(random.choice("ACGT") for _ in range(10000)) + "\n")
P
head -c 16 "$w/m4.ktab" | od -An -tu4
for r in 1 2 3; do
  for b in old new; do
    sync; /usr/bin/time -f "%e %M" -o "$w/t" "$w/$b" profile -T "$T" -t "$w/m4" -o "$w/p$b" "$w/q.fa" 2>/dev/null
    read -r e rss < "$w/t"
    echo "PROF $b rep $r wall $e rss $((rss / 1024)) MB md5 $(md5sum < "$w/p$b.prof" | cut -c1-10)"
  done
done
