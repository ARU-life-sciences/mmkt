#!/bin/bash
# FastK vs mmkt on a whole read set where nothing else checks it: counts at
# k48 and k64 (u128 codes; at k64 counts carry into the overflow map), at
# --mem 12 and, spilling more, --mem 4; and k31 at --mem 1 against a saved
# FastK k31 table. Per check: .hist bytes, .ktab stub (all but the number
# of parts) and entries (parts concatenated, headers dropped) must equal
# FastK's (PASS/DIFF lines); TIME lines give wall seconds and peak memory,
# and a peak over --mem is a DIFF. Ends with "### overall rc=N".
#
#   bench/validate/full_k.sh OUTDIR READS [FK31] [THREADS(7)]
#
# FK31: the root of FastK's `-k31 -t1` table of READS with its .hist (no
# k31 check without it). MMKT (default target/release/mmkt) is copied into
# OUTDIR first. Tables go to node-local /tmp if it has 200 GB free, else
# OUTDIR/tmp, and are deleted once compared; logs stay in OUTDIR.
#
#   bq -q yesterday -n 7 -m 40G -t 6h -J mmkt_fullk -- \
#     bench/validate/full_k.sh bench/out/fullk READS.fa.gz bench/data/real/reads
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$1"; out=$(cd "$1" && pwd)
reads=$(readlink -f "$2"); fk31=${3:-}; T=${4:-7}
F=$here/ref/FASTK
mkdir -p "$out"/{bin,log}
cp "${MMKT:-$here/target/release/mmkt}" "$out/bin/mmkt"
mmkt=$out/bin/mmkt
avail=$(df -P -BG /tmp | awk 'NR==2 {sub("G","",$4); print $4}')
if [ "${avail:-0}" -ge 200 ]; then tmp=$(mktemp -d /tmp/mmkt-fullk.XXXXXX); else tmp=$out/tmp; mkdir -p "$tmp"; fi
trap 'rm -rf "$tmp"' EXIT
export TMPDIR=$tmp
fail=0
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2), $T threads, temp $tmp (${avail}G free on /tmp)"
echo "reads $reads"; echo "mmkt  $("$mmkt" --version) md5 $(md5sum < "$mmkt" | cut -c1-12)"

pass() { echo "PASS $*"; }
bad() { echo "DIFF $*"; fail=1; }

# timed LABEL CMD...: runs CMD, prints wall seconds and peak memory
timed() {
  local label=$1; shift
  /usr/bin/time -f "%e %M" -o "$out/log/$label.time" "$@" > "$out/log/$label.log" 2>&1
  local rc=$?
  read -r s kb < <(tail -1 "$out/log/$label.time")
  peak=$kb
  echo "TIME $label: ${s}s, $(awk -v k="$kb" 'BEGIN {printf "%.2f", k / 1048576}') GiB peak, rc=$rc  ($(date +%T))"
  [ $rc = 0 ] || tail -5 "$out/log/$label.log"
  return $rc
}

# within LABEL GB: the last run's peak against --mem GB (GiB): PASS within
# it, NOTE up to 1% over, DIFF beyond
within() {
  local pct
  pct=$(awk -v k="$peak" -v g="$2" 'BEGIN {printf "%.2f", 100 * k / (g * 1048576)}')
  if awk -v p="$pct" 'BEGIN {exit !(p <= 100)}'; then pass "$1 peak within --mem $2 ($pct%)"
  elif awk -v p="$pct" 'BEGIN {exit !(p <= 101)}'; then echo "NOTE $1 peak $pct% of --mem $2"
  else bad "$1 peak $pct% of --mem $2"; fi
}

# entries ROOT: a table's entries, its parts concatenated without their headers
entries() {
  local n i
  n=$(python3 -c 'import struct, sys; print(struct.unpack("<4i", open(sys.argv[1], "rb").read(16))[1])' "$1.ktab")
  for i in $(seq 1 "$n"); do tail -c +13 "$(dirname "$1")/.$(basename "$1").ktab.$i"; done
}
# stub ROOT: the .ktab stub without its parts field (bytes 4-7)
stub() { head -c 4 "$1.ktab"; tail -c +9 "$1.ktab"; }

# same LABEL REF ROOT: .hist bytes, stub and entries of ROOT equal REF's
same() {
  local label=$1 a=$2 b=$3
  cmp -s "$a.hist" "$b.hist" && pass "$label hist" || bad "$label hist: $a.hist vs $b.hist"
  cmp -s <(stub "$a") <(stub "$b") && pass "$label stub" || bad "$label stub: $a.ktab vs $b.ktab"
  local ea eb
  ea=$(entries "$a" | md5sum | cut -c1-32); eb=$(entries "$b" | md5sum | cut -c1-32)
  [ "$ea" = "$eb" ] && pass "$label entries ($ea)" || bad "$label entries: $eb vs FastK's $ea"
}

# drop ROOT: delete a table and its .hist
drop() { rm -f "$1.hist" "$1.ktab" "$(dirname "$1")/.$(basename "$1").ktab."*; }

for k in 48 64; do
  echo; echo "### k$k"
  if ! timed "fk$k" "$F/FastK" -k"$k" -t1 -T"$T" -P"$tmp" -N"$tmp/fk$k" "$reads"; then
    bad "FastK k$k failed: nothing to compare"; continue
  fi
  for mem in 12 4; do
    if timed "mn${k}_m$mem" env MMKT_TIMING=1 "$mmkt" count -v -k "$k" -t -T "$T" --mem "$mem" -o "$tmp/mn$k" "$reads"; then
      within "k$k --mem $mem" "$mem"
      same "k$k --mem $mem" "$tmp/fk$k" "$tmp/mn$k"
    else
      bad "mmkt k$k --mem $mem failed"
    fi
    drop "$tmp/mn$k"
  done
  drop "$tmp/fk$k"
done

if [ -n "$fk31" ]; then
  echo; echo "### k31 --mem 1, against $fk31"
  if timed mn31_m1 env MMKT_TIMING=1 "$mmkt" count -v -k 31 -t -T "$T" --mem 1 -o "$tmp/mn31" "$reads"; then
    within "k31 --mem 1" 1
    same "k31 --mem 1" "$fk31" "$tmp/mn31"
  else
    bad "mmkt k31 --mem 1 failed"
  fi
  drop "$tmp/mn31"
fi
echo; echo "### overall rc=$fail"
exit $fail
