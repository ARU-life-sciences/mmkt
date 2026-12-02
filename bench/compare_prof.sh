#!/bin/bash
# Compares mmkt's profiles with FastK's, through both Profex implementations.
#
#   bench/compare_prof.sh OUTDIR "K..." "T..." INPUT TABLE_INPUT
#
# Self profiles (-p) of INPUT, and relative profiles (-p:TABLE) of INPUT
# against TABLE_INPUT's table. Every Profex output (-A, -z, -A -z, report) of
# FastK's files must equal mmkt's Profex on mmkt's files, FastK's Profex on
# mmkt's files and mmkt's Profex on FastK's files.
set -uo pipefail
out=$1 ks=$2 ts=$3 input=$4 tinput=$5
here=$(cd "$(dirname "$0")/.." && pwd)
F=$here/ref/FASTK M=$here/bench/bin
mkdir -p "$out" "$here/bench/tmp"
fail=0
for k in $ks; do
  "$F/FastK" -k"$k" -T1 -t1 -P"$here/bench/tmp" -N"$out/tab_k$k" "$tinput" || exit 1
  for T in $ts; do
    for mode in self rel; do
      opt=-p; [ $mode = rel ] && opt=-p:$out/tab_k$k
      f=$out/fk_${mode}_k${k}_T$T m=$out/mm_${mode}_k${k}_T$T
      "$F/FastK" -k"$k" -T"$T" $opt -P"$here/bench/tmp" -N"$f" "$input" || exit 1
      "$M/FastK" -k"$k" -T"$T" $opt -N"$m" "$input" || exit 1
      res=""
      for flags in -A -z "-A -z" ""; do
        "$F/Profex" $flags "$f" > "$f.txt"
        ok=same
        for alt in "$M/Profex $flags $m" "$F/Profex $flags $m" "$M/Profex $flags $f"; do
          $alt | cmp -s - "$f.txt" || { ok="DIFF($alt)"; fail=1; }
        done
        res="$res ${flags:-report}=$ok"
      done
      [ $mode = self ] && { cmp -s "$f.hist" "$m.hist" && res="$res hist=same" || { res="$res hist=DIFF"; fail=1; }; }
      echo "k${k}_T${T}_$mode:$res"
    done
  done
done
exit $fail
