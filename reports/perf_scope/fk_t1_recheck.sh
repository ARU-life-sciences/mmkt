#!/bin/bash
# Recheck of the validation job's genome k31_T1 DIFF: FastK's part file on
# Lustre was 4,087 bytes short of its header. Rerun FastK -k31 -t1 -T1 on
# the assembly to node-local /tmp and compare with mmkt's table byte for byte.
set -uo pipefail
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt
w=$(mktemp -d /tmp/mmkt-fkre.XXXXXX); trap 'rm -rf $w' EXIT
asm=bench/out/real/genome/tmp/GCA_965277935.2.fa
mk=bench/out/real/genome/mk
ref/FASTK/FastK -k31 -t1 -T1 -P$w -N$w/k31_T1 $asm || { echo "FastK failed"; exit 1; }
ls -l $w/.k31_T1.ktab.1 $mk/.k31_T1.ktab.1 bench/out/real/genome/fk/.k31_T1.ktab.1
python3 -c "import struct,sys; d=open(sys.argv[1],'rb').read(12); n=struct.unpack('<iq',d)[1]; print('header entries',n,'expected size',12+7*n)" $w/.k31_T1.ktab.1
for f in .k31_T1.ktab.1 k31_T1.ktab k31_T1.hist; do
  if cmp -s $w/$f $mk/$f; then echo "SAME $f"; else echo "DIFF $f"; cmp $w/$f $mk/$f | head -2; fi
done
echo "old Lustre FastK part vs new: $(cmp bench/out/real/genome/fk/.k31_T1.ktab.1 $w/.k31_T1.ktab.1 2>&1 | head -1)"
