#!/bin/bash
# Compares mmkt's Logex with FastK's on small tables.
#
#   bench/compare_logex.sh OUTDIR K "T..." INPUT_A INPUT_B INPUT_C
#
# Builds FastK tables A, B, C (k=K) and runs a set of expressions through
# both Logex programs with -h, -H and narrow histogram ranges; compares the
# .hist files and the tables (stub, parts, and Tabex -A text).
set -uo pipefail
out=$1 k=$2 ts=$3
here=$(cd "$(dirname "$0")/.." && pwd)
F=$here/ref/FASTK M=$here/bench/bin
mkdir -p "$out/fk" "$out/mm" "$here/bench/tmp"
i=0
for input in "$4" "$5" "$6"; do
  n=$(echo ABC | cut -c$((i + 1)))
  "$F/FastK" -k"$k" -T1 -t1 -P"$here/bench/tmp" -N"$out/$n" "$input" || exit 1
  i=$((i + 1))
done
exprs=(
  'A &. B' 'A |+ B' 'A - B' 'A ^ B' 'A &- B' 'B &- A' 'A &* B' 'A &< B' 'A |> B' 'A |. B'
  '(A |> B |> C)[-3]' '#A |+ #B |+ #C' '#(A & B)' 'A[5-10,20-]' 'A{40-60}' '(A |. B){0-30,70-}'
  'A |< B &+ C' 'A[3]' 'C - (A |. B)' '(A &+ B) &+ C' 'A[-2] ^ B[3-]' '#(A & B & C)' 'A |* B' '(A - B)[7-]' '#(A |+ B[2-])[1]'
)
fail=0
for T in $ts; do
  for hopt in -h -H -h2:9 -h40 -h1:1; do
    e=0
    for x in "${exprs[@]}"; do
      e=$((e + 1))
      tabs=("$out/A"); [[ $x == *B* ]] && tabs+=("$out/B"); [[ $x == *C* ]] && tabs+=("$out/C")
      for side in fk mm; do
        bin=$F/Logex; [ $side = mm ] && bin=$M/Logex
        rm -f "$out/$side/e$e".* "$out/$side/.e$e".*
        "$bin" -T"$T" "$hopt" "$out/$side/e$e=$x" "${tabs[@]}" > "$out/$side/err" 2>&1 \
          || { echo "T$T $hopt '$x': $side failed: $(head -3 "$out/$side/err")"; fail=1; }
      done
      res=""
      cmp -s "$out/fk/e$e.hist" "$out/mm/e$e.hist" || res="$res hist"
      if [ "$hopt" != -H ]; then
        cmp -s "$out/fk/e$e.ktab" "$out/mm/e$e.ktab" || res="$res stub"
        for p in $(seq 1 "$T"); do cmp -s "$out/fk/.e$e.ktab.$p" "$out/mm/.e$e.ktab.$p" || res="$res part$p"; done
        "$F/Tabex" -A "$out/fk/e$e" > "$out/fk/t.txt" 2>&1
        "$M/Tabex" -A "$out/mm/e$e" > "$out/mm/t.txt" 2>&1
        cmp -s "$out/fk/t.txt" "$out/mm/t.txt" || res="$res tabex"
      fi
      [ -n "$res" ] && { echo "T$T $hopt '$x': DIFF$res"; fail=1; }
    done
    echo "T$T $hopt: ${#exprs[@]} expressions checked"
  done
done
# multiple assignments in one run
"$F/Logex" -T2 -h "$out/fk/m1=A &. B" "$out/fk/m2=B |+ C" "$out/A" "$out/B" "$out/C" > /dev/null
"$M/Logex" -T2 -h "$out/mm/m1=A &. B" "$out/mm/m2=B |+ C" "$out/A" "$out/B" "$out/C" > /dev/null
for m in m1 m2; do cmp -s "$out/fk/$m.hist" "$out/mm/$m.hist" && cmp -s "$out/fk/$m.ktab" "$out/mm/$m.ktab" || { echo "multi $m: DIFF"; fail=1; }; done
# error messages
for bad in 'A & B & C' 'A & B' 'A &! B' '(A' 'A[5 6]' 'A $ B' '(A & B)[3]'; do
  a=$("$F/Logex" -H "$out/fk/x=$bad" "$out/A" "$out/B" 2>&1 | tr -s '\n' | sed 's/^\s*//; s/^[A-Za-z]*: //')
  b=$("$M/Logex" -H "$out/mm/x=$bad" "$out/A" "$out/B" 2>&1 | tr -s '\n' | sed 's/^\s*//; s/^[A-Za-z]*: //')
  [ "$a" = "$b" ] || { echo "error text '$bad' differs:"; echo "  FastK: $a"; echo "  mmkt:  $b"; fail=1; }
done
exit $fail
