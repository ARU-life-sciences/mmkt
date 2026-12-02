#!/bin/bash
# An empty filter list, A{} or A[]: FastK's Logex parser counts one range in
# its first pass but fills none in the second (Logex.c filter()), so the
# range is uninitialised malloc memory (valgrind: "Conditional jump or move
# depends on uninitialised value(s)" in eval_expression). In practice it
# behaves as {0} / [0]. mmkt treats the list as empty and keeps nothing.
# Rejecting [] and {} as syntax errors would be the clean choice for mmkt.
here=$(cd "$(dirname "$0")" && pwd)
F=${FASTK_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt/ref/FASTK}; M=${MMKT_SHIM_DIR:-$here/../../../bench/fuzz/snap}
d=$(mktemp -d "$PWD/lx.XXXX"); cd $d
printf '>a\naaaaaaaaaaaaaaaaaaaaaacgtacgatcgatcgatgctagctagcatcgatcgactagcatcgatcgatcgtagctagctagcatcgatcgac\n' > a.fa
$F/FastK -k5 -t1 -P. -Nt a.fa
for e in 'x=A{}' 'x=A{0}' 'x=A[]'; do
  $F/Logex -T1 -H1:10 "f$e" t; $M/Logex -T1 -H1:10 "m$e" t
  echo "$e: FastK Histex -A: $($F/Histex -A -h1:10 fx | tr '\n' ' ')  mmkt: $($F/Histex -A -h1:10 mx | tr '\n' ' ')"
done
cd ..; rm -rf $d
