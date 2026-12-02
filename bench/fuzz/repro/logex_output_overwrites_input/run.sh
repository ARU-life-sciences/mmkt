#!/bin/bash
# Logex with an output name equal to one of its input tables: mmkt deletes
# the input's stub and truncates its (memory-mapped) parts before reading
# them, then dies with SIGBUS (exit 135); the input table is destroyed.
# FastK asks "Output table ./x.ktab already exists, continue?" instead.
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../../.." && pwd)
M=${MMKT_SHIM_DIR:-$root/bench/bin}
d=$(mktemp -d ./lx.XXXX); cd $d
python3 -c "
import random; r=random.Random(9)
for n in 'ab': open(n+'.fa','w').write('>x\n'+''.join(r.choice('acgt') for _ in range(5000))+'\n')"
$M/FastK -k17 -T2 -t1 -Nx a.fa; $M/FastK -k17 -T2 -t1 -Ny b.fa
$M/Logex -T2 'x=A|+B' x y; echo "mmkt Logex rc=$?"
ls -la x.ktab .x.ktab.* 2>&1
cd ..; rm -rf $d
