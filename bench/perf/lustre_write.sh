#!/bin/bash
# How fast a table is written to Lustre: counts the assembly (k31, native
# `mmkt count -t`) with each SPEC, into a directory with the default layout
# (default), directories striped 4 and 8 wide (c4, c8), the default with as
# many part files as threads (parts) or node-local /tmp (tmp). Prints RUN
# lines with the table phases (w:index, w:parts, w:stub) and the stripe
# count of the first part, and removes every table.
#
#   bq -n 8 -m 24G -t 1h -J mmkt_lw -- bench/perf/lustre_write.sh THREADS REPS SPEC...
#
# SPEC: LABEL:MMKT_BINARY:LAYOUT, LAYOUT one of the above.
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
T=$1 reps=$2; shift 2
w=$(mktemp -d /tmp/mmkt-lw.XXXXXX)
l=$here/bench/out/perf/lustre.$$
trap 'rm -rf "$w" "$l"' EXIT
mkdir -p "$l/default" "$l/c4" "$l/c8"
lfs setstripe -c 4 -S 4M "$l/c4"
lfs setstripe -c 8 -S 4M "$l/c8"
for spec in "$@"; do IFS=: read -r label bin lay <<< "$spec"; cp "$bin" "$w/bin.$label"; done
cp "$(readlink -f "$here/bench/data/genome.fa.gz")" "$w/in.fa.gz"
echo "host $(hostname), $T threads"
for r in $(seq "$reps"); do
  for spec in "$@"; do
    IFS=: read -r label bin lay <<< "$spec"
    dir=$l/$lay parts=1
    [ "$lay" = parts ] && dir=$l/default parts=$T
    [ "$lay" = tmp ] && dir=$w
    MMKT_TIMING=1 /usr/bin/time -f "%e" -o "$w/t" "$w/bin.$label" count -k 31 -t -T "$T" --parts "$parts" --mem 8 -o "$dir/o" "$w/in.fa.gz" 2> "$w/err" > /dev/null
    ph=$(awk '/^\s+w:\S+\s+[0-9.]+s$/ {printf "%s=%s ", $1, $2}' "$w/err")
    echo "RUN $label $lay rep $r wall $(tail -1 "$w/t") | $ph $(lfs getstripe -c "$dir/.o.ktab.1" 2>/dev/null | tr '\n' ' ')"
    rm -f "$dir"/o.* "$dir"/.o.*
  done
done
