#!/bin/bash
# A .ktab stub whose cumulative index is not monotone (one bit flipped) is
# accepted by Table::open; a DNA address lookup then indexes past the part
# and mmkt aborts (SIGABRT, exit 134). FastK's Tabex prints garbage or
# nothing but does not crash on the same file.
here=$(cd "$(dirname "$0")" && pwd)
F=${FASTK_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt/ref/FASTK}; M=${MMKT_SHIM_DIR:-$here/../../bench/fuzz/snap}
d=$(mktemp -d ./ktab.XXXX); cd $d
printf '>a\nacgtacgatcgatcgatgctagctagcatcgatcgactagcatcgatcgatcgatcgtagctagctagcatcgatcgac\n' > a.fa
$M/FastK -k5 -t1 -Nt a.fa
# index entry 15 (bytes 136..143 of the stub): add 2^33
python3 -c "
d=bytearray(open('t.ktab','rb').read()); d[140]^=2; open('t.ktab','wb').write(d)"
$M/Tabex t ac; echo "mmkt Tabex rc=$?"
$F/Tabex t ac; echo "FastK Tabex rc=$?"
cd ..; rm -rf $d
