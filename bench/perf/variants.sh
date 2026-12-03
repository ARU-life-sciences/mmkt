#!/bin/bash
# Times mmkt variants (binaries and/or environment switches) counting one
# input on one node, repetitions interleaved so drift hits all alike. Per
# run: a RUN line (wall, user, sys, peak RSS), the phase times (MMKT_TIMING,
# summed over fills or rounds) and an md5 of the .hist (and of the table
# with -t), which must agree between variants.
#
#   bq -n THREADS -m 24G -t 2h -J mmkt_var -- \
#     bench/perf/variants.sh THREADS INPUT K MEM_GB REPS "COUNT_OPTS" SPEC...
#
# SPEC: LABEL:BINARY[:VAR=value,...], or `fastk` (FastK -t1 when COUNT_OPTS
# has -t; its table is split per thread, so only its .hist md5 compares).
# COUNT_OPTS: extra `mmkt count` options, e.g. "-t" (write the table to
# node-local /tmp) or "". The input is copied to /tmp first.
set -uo pipefail
T=$1 input=$2 k=$3 mem=$4 reps=$5 opts=$6; shift 6
w=$(mktemp -d /tmp/mmkt-var.XXXXXX); trap 'rm -rf "$w"' EXIT
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2), $T threads, k$k, --mem $mem, opts '$opts', input $input"
# keep the extension: FastK knows its inputs by name
b=$(basename "$input"); in=$w/in; [[ "$b" == *.* ]] && in=$w/in.${b#*.}
cp "$(readlink -f "$input")" "$in"
here=$(cd "$(dirname "$0")/../.." && pwd)
for spec in "$@"; do
  [ "$spec" = fastk ] && continue
  IFS=: read -r label bin env <<< "$spec"
  cp "$bin" "$w/bin.$label"
done
for r in $(seq "$reps"); do
  for spec in "$@"; do
    rm -f "$w"/o.* "$w"/.o.*
    if [ "$spec" = fastk ]; then
      label=fastk; t=""; [[ "$opts" == *-t* ]] && t=-t1
      /usr/bin/time -f "%e %U %S %M" -o "$w/t" "$here/ref/FASTK/FastK" -k"$k" $t -T"$T" -P"$w" -N"$w/o" "$in" > "$w/out" 2> "$w/err"; rc=$?
      sum="h:$(md5sum < "$w/o.hist" | cut -c1-8)"
    else
      IFS=: read -r label bin env <<< "$spec"
      /usr/bin/time -f "%e %U %S %M" -o "$w/t" env ${env//,/ } MMKT_TIMING=1 "$w/bin.$label" count -k "$k" -T "$T" --mem "$mem" $opts -o "$w/o" "$in" > "$w/out" 2> "$w/err"; rc=$?
      sum="h:$(md5sum < "$w/o.hist" | cut -c1-8) t:$(cat "$w"/o.ktab "$w"/.o.ktab.* 2>/dev/null | md5sum | cut -c1-8)"
    fi
    read -r e u s m < <(tail -1 "$w/t")
    ph=$(awk '/^\s+\S+\s+[0-9.]+s$/ {t[$1]+=$2} END {for (p in t) printf "%s=%.2f ", p, t[p]}' "$w/err")
    printf 'RUN %-14s rep %d wall %7.2f user %7.2f sys %6.2f rss %6d MB rc %d md5 %s | %s\n' "$label" "$r" "$e" "$u" "$s" $((m / 1024)) $rc "$sum" "$ph"
    [ $rc = 0 ] || tail -3 "$w/err"
  done
done
