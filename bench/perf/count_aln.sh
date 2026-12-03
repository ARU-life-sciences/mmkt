#!/bin/bash
# FastK and mmkt (as FastK: `compat count -k31 -t1`) on one SAM, BAM or CRAM
# file, on one node. Per run: a RUN line (wall, user, sys, peak RSS), then
# md5s of the .hist and of the table's entries (every part's body, in
# order), which must agree between all runs.
#
#   bq -q yesterday -n 7 -m 60G -t 6h -J mmkt_aln -- \
#     bench/perf/count_aln.sh THREADS INPUT[@BYTES] MMKT_BINARY...
#
# Each binary runs in turn, labelled with its file name; give binaries that
# stay put (bench/out/perf/...): they are copied first. INPUT@BYTES (CRAM):
# count only the file's first BYTES, a container boundary (from the .crai),
# with an end-of-file container added. Copies and outputs go to node-local
# /tmp (or $ALN_TMP). FASTK=0 skips FastK.
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
T=$1 input=${2%@*} cut=
[ "$input" = "$2" ] || cut=${2##*@}
shift 2
w=$(mktemp -d "${ALN_TMP:-/tmp}/mmkt-aln.XXXXXX"); trap 'rm -rf "$w"' EXIT
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2), $T threads, input $input${cut:+ (first $cut bytes)}"
for bin in "$@"; do cp "$bin" "$w/$(basename "$bin")"; done
in=$input
if [ -n "$cut" ]; then
  in=$w/in.cram
  head -c "$cut" "$input" > "$in"
  # CRAM 3's EOF container
  printf '\x0f\x00\x00\x00\xff\xff\xff\xff\x0f\xe0\x45\x4f\x46\x00\x00\x00\x00\x01\x00\x05\xbd\xd9\x4f\x00\x01\x00\x06\x06\x01\x00\x01\x00\x01\x00\xee\x63\x01\x4b' >> "$in"
fi
run() {
  local label=$1; shift
  rm -rf "$w"/o.* "$w"/.o.*
  /usr/bin/time -f "%e %U %S %M" -o "$w/t" "$@" > "$w/out" 2> "$w/err"; local rc=$?
  read -r e u s m < <(tail -1 "$w/t")
  printf 'RUN %-14s wall %8.2f user %9.2f sys %8.2f rss %6d MB rc %d\n' "$label" "$e" "$u" "$s" $((m / 1024)) $rc
  if [ $rc != 0 ]; then tail -5 "$w/err"; return; fi
  grep -v '^  [a-z]' "$w/err" | head -3
  echo "      hist    $(md5sum < "$w/o.hist" | cut -d' ' -f1)"
  echo "      entries $(for p in $(seq 1 "$T"); do tail -c +13 "$w/.o.ktab.$p"; done | md5sum | cut -d' ' -f1)"
  echo "      table parts $(du -cb --apparent-size "$w"/.o.ktab.* | tail -1 | awk '{printf "%.2f GB", $1 / 1e9}')"
}
[ "${FASTK:-1}" = 0 ] || run fastk "$here/ref/FASTK/FastK" -k31 -t1 -T"$T" -P"$w" -N"$w/o" "$in"
for bin in "$@"; do
  b=$(basename "$bin")
  run "$b" "$w/$b" compat count -k31 -t1 -T"$T" -N"$w/o" "$in"
done
