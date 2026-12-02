#!/bin/bash
# FastK's Logex at -T4 with one empty input table is non-deterministic:
# over 20 runs some segfault and some write a different (wrong) table and
# histogram; -T1 is stable and equals mmkt's output at any -T.
here=$(cd "$(dirname "$0")" && pwd)
F=${FASTK_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt/ref/FASTK}; M=${MMKT_SHIM_DIR:-$here/../../../bench/fuzz/snap}
d=$(mktemp -d ./lx.XXXX); cd $d
python3 -c "
import random; r=random.Random(7)
for n,L in (('a',20000),('b',20000),('c',60000)):
    open(n+'.fa','w').write('>x\n'+''.join(r.choice('acgt') for _ in range(L))+'\n')
"
for x in a b c; do $F/FastK -k17 -T2 -t1 -P. -N$x $x.fa; done
$F/FastK -k17 -T1 -t1000 -P. -Ne a.fa   # every k-mer cut: an empty table
$F/Logex -T1 -h "ref=A |+ B |+ C |+ D" a b c e; ref=$(md5sum < ref.hist)
fk_bad=0; fk_crash=0; mk_bad=0
for i in $(seq 20); do
  $F/Logex -T4 -h "f$i=A |+ B |+ C |+ D" a b c e 2>/dev/null; rc=$?
  if [ $rc -ge 128 ]; then fk_crash=$((fk_crash+1)); elif [ "$(md5sum < f$i.hist)" != "$ref" ]; then fk_bad=$((fk_bad+1)); fi
  $M/Logex -T4 -h "m$i=A |+ B |+ C |+ D" a b c e; [ "$(md5sum < m$i.hist)" != "$ref" ] && mk_bad=$((mk_bad+1))
done
echo "20 runs at -T4: FastK crashed $fk_crash, FastK differs from its -T1 output $fk_bad; mmkt differs $mk_bad"
cd ..; rm -rf $d
