#!/bin/bash
# Counts the full ddMalSylv1 HiFi read set (bench/data/real/reads.fa.gz,
# 26.8 Gb; k31, every count in a table) with mmkt variants and FastK on one
# node, for before/after comparisons. Per run: a RUN line (wall, user, sys,
# peak RSS), mmkt's phase times summed over fills or rounds (MMKT_TIMING),
# and md5s of the .hist and the table files, which must agree between mmkt
# variants (the .hist also with FastK's).
#
#   bq -q yesterday -n 7 -m 100G -t 3h -J mmkt_cr -- \
#     bench/perf/count_reads.sh THREADS SPEC...
#
# SPEC: `fastk[:ARGS]`, or LABEL:BINARY:MEM_GB[:VAR=value,...[:ARGS]] for
# `BINARY count --mem MEM_GB ARGS` with those environment variables (MEM_GB
# `-`: no --mem, the default). ARGS are extra arguments, commas for spaces
# (`-p,--parts,7`); with -p, the profiles' md5 is shown too. Binaries are
# copied to node-local /tmp first, so give paths that stay put
# (bench/out/perf/...). With HEAD=N in the environment, only the first N
# reads are counted (copied to node-local /tmp first; 200000 reads are
# 3.1 Gb, 457M distinct 31-mers); with K=N, k is N instead of 31.
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
T=$1; shift
reads=$(readlink -f "$here/bench/data/real/reads.fa.gz")
w=$(mktemp -d /tmp/mmkt-cr.XXXXXX); trap 'rm -rf "$w"' EXIT
if [ -n "${HEAD:-}" ]; then
  mmft head -n "$HEAD" "$reads" > "$w/head.fa" || exit 1
  reads=$w/head.fa
fi
k=${K:-31}
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2), $T threads, k $k, reads $reads"
for spec in "$@"; do
  [ "${spec%%:*}" = fastk ] && continue
  IFS=: read -r label bin mem env args <<< "$spec"
  cp "$bin" "$w/bin.$label"
done
phases() { awk '/^\s+\S+\s+[0-9.]+s$/ {t[$1]+=$2; n[$1]++} END {for (p in t) printf "      %-10s %8.2fs  (%d times)\n", p, t[p], n[p]}' "$1" | sort; }
# with MMKT_RSS=1: most resident memory (GiB) at the end of each phase, and
# the first phase at whose end the peak had been reached
rss() { awk '$1 == "@rss" {if ($3 > m[$2]) m[$2] = $3; if ($4 > h) {h = $4; at = $2}} END {for (p in m) printf "      rss %-10s %6.2f\n", p, m[p]; if (h) printf "      peak %.2f GiB, reached by the end of %s\n", h, at}' "$1" | sort; }
for spec in "$@"; do
  rm -rf "$w/o"*  "$w/.o"*
  if [ "${spec%%:*}" = fastk ]; then
    label=fastk; args=; [ "$spec" = fastk ] || args=${spec#fastk:}
    /usr/bin/time -f "%e %U %S %M" -o "$w/t" "$here/ref/FASTK/FastK" -k$k -t1 -T"$T" ${args//,/ } -P"$w" -N"$w/o" "$reads" > "$w/out" 2> "$w/err"; rc=$?
  else
    IFS=: read -r label bin mem env args <<< "$spec"
    memarg=(--mem "$mem"); [ "$mem" = - ] && memarg=()
    /usr/bin/time -f "%e %U %S %M" -o "$w/t" env ${env//,/ } MMKT_TIMING=1 "$w/bin.$label" count -v -k $k -t -T "$T" "${memarg[@]}" ${args//,/ } -o "$w/o" "$reads" > "$w/out" 2> "$w/err"; rc=$?
  fi
  read -r e u s m < <(tail -1 "$w/t")
  printf 'RUN %-24s wall %7.2f user %8.2f sys %7.2f rss %6d MB rc %d\n' "$label" "$e" "$u" "$s" $((m / 1024)) $rc
  grep '^mmkt:' "$w/err" | sed 's/^/      /'
  phases "$w/err"
  rss "$w/err"
  [ $rc = 0 ] || tail -5 "$w/err"
  echo "      hist  $(md5sum < "$w/o.hist" | cut -c1-32)"
  [ "$label" = fastk ] || echo "      table $(cat "$w/o.ktab" "$w"/.o.ktab.* | md5sum | cut -c1-32)"
  if [ -e "$w/o.prof" ]; then
    n=$(ls "$w"/.o.prof.* | wc -l)
    echo "      prof  $( (cat "$w/o.prof"; for i in $(seq 1 "$n"); do cat "$w/.o.pidx.$i" "$w/.o.prof.$i"; done) | md5sum | cut -c1-32) ($n parts)"
  fi
done
