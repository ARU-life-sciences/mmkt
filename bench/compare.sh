#!/usr/bin/env bash
# Compare mmkt (run as FastK) with FastK on the same inputs: .hist and, at
# -T1, .ktab byte for byte; at -T>1 the concatenated table entries and the
# text of Histex/Tabex (FastK's tools reading mmkt's files and vice versa).
# CUTS gives the table cutoffs (-tN; default 1). With MEMS="0.02 0.05" the
# native `mmkt count --mem GB --parts T` is compared with FastK too: at such
# budgets the input is read in batches and the counts spilled and merged.
# usage: [CUTS="1 3"] [MEMS="..."] bench/compare.sh OUTDIR "K..." "T..." INPUT...
set -uo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
FK=$here/ref/FASTK
MK=$here/bench/bin
MMKT=${MMKT:-$here/target/release/mmkt}
out=$1; ks=$2; ts=$3; shift 3
mkdir -p "$out/fk" "$out/mk" "$out/tmp"
fail=0
part() { echo "$(dirname "$1")/.$(basename "$1").ktab.$2"; }
# NAME FASTK_PREFIX MMKT_PREFIX T: the files of a table and histogram
files() {
  local r=$1 f=$2 m=$3 T=$4
  cmp -s $f.hist $m.hist && r+=" hist=same" || { r+=" hist=DIFF"; fail=1; }
  cmp -s $f.ktab $m.ktab && r+=" stub=same" || { r+=" stub=DIFF"; fail=1; }
  a=$(for p in $(seq 1 $T); do tail -c +13 "$(part $f $p)"; done | md5sum)
  b=$(for p in $(seq 1 $T); do tail -c +13 "$(part $m $p)"; done | md5sum)
  [ "$a" == "$b" ] && r+=" entries=same" || { r+=" entries=DIFF"; fail=1; }
  if [ "$T" == 1 ]; then cmp -s "$(part $f 1)" "$(part $m 1)" && r+=" part=same" || { r+=" part=DIFF"; fail=1; }; fi
  echo -n "$r"
}
for k in $ks; do for T in $ts; do for t in ${CUTS:-1}; do
  tag="k${k}_T${T}"; [ "$t" != 1 ] && tag+="_t$t"
  $FK/FastK -k$k -t$t -T$T -N$out/fk/$tag -P$out/tmp "$@" 2>/dev/null || { echo "$tag: FastK failed"; continue; }
  $MK/FastK -k$k -t$t -T$T -N$out/mk/$tag "$@" || { echo "$tag: mmkt FAILED"; fail=1; continue; }
  r=$(files "$tag:" $out/fk/$tag $out/mk/$tag $T)
  # FastK's tools on mmkt's files, and mmkt's tools on FastK's files
  for args in "-A" "" "-h1:32767 -A" "-k" "-G" "-h5:20"; do
    if ! cmp -s <($FK/Histex $args $out/fk/$tag) <($MK/Histex $args $out/fk/$tag); then r+=" Histex[$args]=DIFF"; fail=1; fi
  done
  for args in "-A" "" "-t3 -A" "-C"; do
    if ! cmp -s <($FK/Tabex $args $out/mk/$tag) <($MK/Tabex $args $out/fk/$tag); then r+=" Tabex[$args]=DIFF"; fail=1; fi
  done
  echo "$r"
  for m in ${MEMS:-}; do
    "$MMKT" count -k $k -t$t -T $T --parts $T --mem $m --tmp $out/tmp -o $out/mk/${tag}_m$m "$@" 2>/dev/null \
      || { echo "${tag}_m$m: mmkt count FAILED"; fail=1; continue; }
    echo "$(files "${tag}_mem$m:" $out/fk/$tag $out/mk/${tag}_m$m $T)"
    rm -f $out/mk/${tag}_m$m.* $out/mk/.${tag}_m$m.*
  done
  rm -f $out/fk/$tag.* $out/fk/.$tag.* $out/mk/$tag.* $out/mk/.$tag.*
done; done; done
exit $fail
