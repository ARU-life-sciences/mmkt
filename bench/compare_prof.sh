#!/bin/bash
# Compares mmkt's profiles with FastK's, through both Profex implementations.
#
#   [MEMS="0.02 0.05"] bench/compare_prof.sh OUTDIR "K..." "T..." INPUT TABLE_INPUT
#
# Self profiles (-p) of INPUT, and relative profiles (-p:TABLE) of INPUT
# against TABLE_INPUT's table. Every Profex output (-A, -z, -A -z, report) of
# FastK's files must equal mmkt's Profex on mmkt's files, FastK's Profex on
# mmkt's files and mmkt's Profex on FastK's files. The native commands are
# checked too, by FastK's Profex: `mmkt profile` for -p:TABLE, and for -p
# `mmkt count -p` at each --mem of MEMS (batched, counts spilled and the
# input profiled against the table on disk).
set -uo pipefail
out=$1 ks=$2 ts=$3 input=$4 tinput=$5
here=$(cd "$(dirname "$0")/.." && pwd)
F=$here/ref/FASTK M=$here/bench/bin
MMKT=${MMKT:-$here/target/release/mmkt}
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
      # the native commands' profiles, as other names for mmkt's
      natives=()
      if [ $mode = rel ]; then
        "$MMKT" profile -t "$out/tab_k$k" -T "$T" --parts "$T" -o "${m}_nat" "$input" && natives+=("${m}_nat") || fail=1
      else
        for mem in ${MEMS:-}; do
          "$MMKT" count -k "$k" -p -T "$T" --parts "$T" --mem "$mem" --tmp "$here/bench/tmp" -o "${m}_m$mem" "$input" \
            && natives+=("${m}_m$mem") || fail=1
        done
      fi
      res=""
      for flags in -A -z "-A -z" ""; do
        "$F/Profex" $flags "$f" > "$f.txt"
        ok=same
        for alt in "$M/Profex $flags $m" "$F/Profex $flags $m" "$M/Profex $flags $f"; do
          $alt | cmp -s - "$f.txt" || { ok="DIFF($alt)"; fail=1; }
        done
        for n in "${natives[@]}"; do
          "$F/Profex" $flags "$n" | cmp -s - "$f.txt" || { ok="DIFF(native $n)"; fail=1; }
        done
        res="$res ${flags:-report}=$ok"
      done
      [ $mode = self ] && { cmp -s "$f.hist" "$m.hist" && res="$res hist=same" || { res="$res hist=DIFF"; fail=1; }; }
      for n in "${natives[@]}"; do
        [ $mode = self ] && { cmp -s "$f.hist" "$n.hist" || { res="$res hist($n)=DIFF"; fail=1; }; }
      done
      echo "k${k}_T${T}_$mode:$res (native: ${#natives[@]})"
    done
  done
done
exit $fail
