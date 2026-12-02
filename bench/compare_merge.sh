#!/bin/bash
# Compares mmkt's Fastmerge with FastK's.
#
#   bench/compare_merge.sh OUTDIR K INPUT...   (4 or more inputs)
#
# Builds a FastK table (+ .hist) per input (k=K; alternately -t1 and -t2,
# and 1 or 3 parts), then merges them with both programs over a set of
# option lines; compares the .hist, the stub, every part and the Tabex -A
# text. FastK's Fastmerge only heapifies more than 3 tables (with 2 or 3
# its output can be out of order, FK-34), so all the tables are merged,
# and mmkt's merge of the first two is checked against FastK's Logex
# 'A |+ B' instead.
set -uo pipefail
out=$1 k=$2
shift 2
here=$(cd "$(dirname "$0")/.." && pwd)
F=$here/ref/FASTK M=$here/bench/bin
mkdir -p "$out/fk" "$out/mm" "$here/bench/tmp"
srcs=()
i=0
for input in "$@"; do
  i=$((i + 1))
  t=$(( i % 2 + 1 )); T=$(( i % 2 * 2 + 1 ))
  "$F/FastK" -k"$k" -T$T -t$t -P"$here/bench/tmp" -N"$out/s$i" "$input" 2>/dev/null || exit 1
  srcs+=("$out/s$i")
done
optsets=("-t" "-h" "-ht" "-ht -T1" "-ht -T3" "-t -T2 -#3" "-ht -T4 -#2" "-t -T2 -S1of3" "-t -T2 -S2of3" "-ht -T3 -S3of3")
fail=0
# two tables: against Logex's sum (one thread, so one part)
"$F/Logex" -T1 -h "$out/fk/u=A |+ B" "${srcs[@]:0:2}" > /dev/null
for o in "-ht -T1" "-ht -T3 -#2"; do
  rm -f "$out/mm"/u.* "$out/mm"/.u.*
  # shellcheck disable=SC2086
  "$M/Fastmerge" $o "$out/mm/u" "${srcs[@]:0:2}" || fail=1
  "$F/Tabex" -A "$out/fk/u" > "$out/fk/t.txt" 2>&1
  "$F/Tabex" -A "$out/mm/u" > "$out/mm/t.txt" 2>&1
  "$F/Histex" -h1:32767 "$out/fk/u" | tail -n +3 > "$out/fk/h.txt"
  "$F/Histex" -h1:32767 "$out/mm/u" | tail -n +3 > "$out/mm/h.txt"
  res=""
  cmp -s "$out/fk/t.txt" "$out/mm/t.txt" || res="$res tabex"
  cmp -s "$out/fk/h.txt" "$out/mm/h.txt" || res="$res histex"
  if [ -n "$res" ]; then echo "two tables '$o' vs Logex: DIFF$res"; fail=1; else echo "two tables '$o' vs Logex: same ($(wc -l < "$out/mm/t.txt") entries)"; fi
done
for o in "${optsets[@]}"; do
  for set in all; do
    s=("${srcs[@]}")
    for side in fk mm; do
      bin=$F/Fastmerge; [ $side = mm ] && bin=$M/Fastmerge
      rm -f "$out/$side"/m.* "$out/$side"/.m.*
      # shellcheck disable=SC2086
      "$bin" $o "$out/$side/m" "${s[@]}" > "$out/$side/err" 2>&1 || { echo "'$o' $set: $side failed: $(head -3 "$out/$side/err")"; fail=1; }
    done
    res=""
    if [[ $o == *h* ]]; then cmp -s "$out/fk/m.hist" "$out/mm/m.hist" || res="$res hist"; fi
    if [[ $o == *t* ]]; then
      cmp -s "$out/fk/m.ktab" "$out/mm/m.ktab" || res="$res stub"
      for p in "$out"/fk/.m.ktab.*; do cmp -s "$p" "$out/mm/$(basename "$p")" || res="$res $(basename "$p")"; done
      "$F/Tabex" -A "$out/fk/m" > "$out/fk/t.txt" 2>&1
      "$M/Tabex" -A "$out/mm/m" > "$out/mm/t.txt" 2>&1
      cmp -s "$out/fk/t.txt" "$out/mm/t.txt" || res="$res tabex"
    fi
    if [ -n "$res" ]; then echo "'$o' $set: DIFF$res"; fail=1; else echo "'$o' $set: same ($(wc -l < "$out/mm/t.txt" 2>/dev/null) entries)"; fi
  done
done
# error messages
for bad in "-T0 -t" "-S0of2 -t" "-S3of2 -t" "-S1o2 -t" "-S1of0 -t" "" "-x -t"; do
  # shellcheck disable=SC2086
  a=$("$F/Fastmerge" $bad "$out/fk/x" "${srcs[@]:0:2}" 2>&1 | tr -s '\n' | sed 's/^\s*//; s/^[A-Za-z]*: //')
  # shellcheck disable=SC2086
  b=$("$M/Fastmerge" $bad "$out/mm/x" "${srcs[@]:0:2}" 2>&1 | tr -s '\n' | sed 's/^\s*//; s/^[A-Za-z]*: //')
  [ "$a" = "$b" ] || { echo "error text '$bad' differs:"; echo "  FastK: $a"; echo "  mmkt:  $b"; fail=1; }
done
exit $fail
