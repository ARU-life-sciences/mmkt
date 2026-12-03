#!/bin/bash
# Memory over time of a count with self-profile (FastK's `-k31 -t1 -p`, run
# as `mmkt compat count`) for several builds on one node. Per run: a RUN line
# (wall, peak RSS, md5 of the hist, table and profiles, which must agree),
# then per phase (MMKT_TIMING) its time and the highest resident memory
# sampled while it ran (every 0.1 s).
#
#   bq -q yesterday -n 7 -m 40G -t 2h -J mmkt_spm -- \
#     bench/perf/selfprof_mem.sh THREADS INPUT REPS SPEC...
#
# SPEC: LABEL:BINARY[:VAR=value,...]. The input is copied to /tmp (or $SPM_TMP) first.
set -uo pipefail
T=$1 input=$2 reps=$3; shift 3
w=$(mktemp -d "${SPM_TMP:-/tmp}/mmkt-spm.XXXXXX"); trap 'rm -rf "$w"' EXIT
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2), $T threads, input $input"
b=$(basename "$input"); in=$w/in; [[ "$b" == *.* ]] && in=$w/in.${b#*.}
cp "$(readlink -f "$input")" "$in"
for spec in "$@"; do
  IFS=: read -r label bin env <<< "$spec"
  cp "$bin" "$w/bin.$label"
done
for r in $(seq "$reps"); do
  for spec in "$@"; do
    IFS=: read -r label bin env <<< "$spec"
    rm -f "$w"/o.* "$w"/.o.*
    : > "$w/rss"
    t0=$(date +%s.%N)
    env ${env//,/ } MMKT_TIMING=1 "$w/bin.$label" compat count -k31 -t1 -T"$T" -p -N"$w/o" "$in" > "$w/out" 2> "$w/err" &
    pid=$!
    # each sample: resident KB and the number of phases finished so far
    while kill -0 $pid 2>/dev/null; do
      kb=$(awk '/^VmRSS/ {print $2}' /proc/$pid/status 2>/dev/null)
      [ -n "$kb" ] && echo "$kb $(grep -c '^  [a-z]' "$w/err")" >> "$w/rss"
      sleep 0.1
    done
    wait $pid; rc=$?
    wall=$(echo "$(date +%s.%N) - $t0" | bc)
    sum=$(cat "$w"/o.hist "$w"/o.ktab "$w"/.o.ktab.* "$w"/o.prof "$w"/.o.prof.* "$w"/.o.pidx.* 2>/dev/null | md5sum | cut -c1-10)
    peak=$(awk '$1 > m {m = $1} END {printf "%.2f", m / 1048576}' "$w/rss")
    printf 'RUN %-10s rep %d wall %7.2f peak %6s GiB rc %d md5 %s\n' "$label" "$r" "$wall" "$peak" $rc "$sum"
    # phase i (1-based) ran while i-1 phases had finished
    grep '^  [a-z]' "$w/err" | awk -v f="$w/rss" '
      BEGIN { while ((getline l < f) > 0) { split(l, a, " "); if (a[1] > m[a[2]]) m[a[2]] = a[1] } }
      { printf "      %-12s %8s  peak during %6.2f GiB\n", $1, $2, m[NR - 1] / 1048576 }
      END { if (m[NR] > 0) printf "      %-12s %8s  peak during %6.2f GiB\n", "(after)", "", m[NR] / 1048576 }'
    [ $rc = 0 ] || tail -3 "$w/err"
  done
done
