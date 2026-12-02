#!/usr/bin/env bash
# Compare mmkt (run as FastK) with FastK on the same inputs: .hist and, at
# -T1, .ktab byte for byte; at -T>1 the concatenated table entries and the
# text of Histex/Tabex (FastK's tools reading mmkt's files and vice versa).
# usage: bench/compare.sh OUTDIR "K..." "T..." INPUT...
set -uo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
FK=$here/ref/FASTK
MK=$here/bench/bin
out=$1; ks=$2; ts=$3; shift 3
mkdir -p "$out/fk" "$out/mk" "$out/tmp"
fail=0
for k in $ks; do for T in $ts; do
  tag="k${k}_T${T}"
  $FK/FastK -k$k -t1 -T$T -N$out/fk/$tag -P$out/tmp "$@" 2>/dev/null || { echo "$tag: FastK failed"; continue; }
  $MK/FastK -k$k -t1 -T$T -N$out/mk/$tag "$@" || { echo "$tag: mmkt FAILED"; fail=1; continue; }
  r="$tag:"
  cmp -s $out/fk/$tag.hist $out/mk/$tag.hist && r+=" hist=same" || { r+=" hist=DIFF"; fail=1; }
  cmp -s $out/fk/$tag.ktab $out/mk/$tag.ktab && r+=" stub=same" || { r+=" stub=DIFF"; fail=1; }
  a=$(for p in $(seq 1 $T); do tail -c +13 $out/fk/.$tag.ktab.$p; done | md5sum)
  b=$(for p in $(seq 1 $T); do tail -c +13 $out/mk/.$tag.ktab.$p; done | md5sum)
  [ "$a" == "$b" ] && r+=" entries=same" || { r+=" entries=DIFF"; fail=1; }
  if [ "$T" == 1 ]; then cmp -s $out/fk/.$tag.ktab.1 $out/mk/.$tag.ktab.1 && r+=" part=same" || { r+=" part=DIFF"; fail=1; }; fi
  # FastK's tools on mmkt's files, and mmkt's tools on FastK's files
  for args in "-A" "" "-h1:32767 -A" "-k" "-G" "-h5:20"; do
    if ! cmp -s <($FK/Histex $args $out/fk/$tag) <($MK/Histex $args $out/fk/$tag); then r+=" Histex[$args]=DIFF"; fail=1; fi
  done
  for args in "-A" "" "-t3 -A" "-C"; do
    if ! cmp -s <($FK/Tabex $args $out/mk/$tag) <($MK/Tabex $args $out/fk/$tag); then r+=" Tabex[$args]=DIFF"; fail=1; fi
  done
  echo "$r"
done; done
exit $fail
