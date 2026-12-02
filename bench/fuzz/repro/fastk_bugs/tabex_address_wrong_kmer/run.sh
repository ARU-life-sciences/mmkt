#!/bin/bash
# FastK's Tabex prints the wrong k-mer for some single-index or DNA-prefix
# addresses near the end of a table (the k-mer prefix comes from the wrong
# index bucket: libfastk.c GoTo_Kmer_Index); the full listing is right.
# mmkt's Tabex (on FastK's own table) prints the listing's k-mer.
here=$(cd "$(dirname "$0")" && pwd)
F=${FASTK_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt/ref/FASTK}; M=${MMKT_SHIM_DIR:-$here/../../../bench/fuzz/snap}
d=$(mktemp -d ./tabex.XXXX); cd $d
$F/FastK -k14 -T1 -t -P. -Nt "$here/in.fq.gz"
echo "full listing, entry 229749: $($F/Tabex t | sed -n '229751p')"
echo "FastK Tabex t 229749:       $($F/Tabex t 229749 | tail -1)"
echo "mmkt  Tabex t 229749:       $($M/Tabex t 229749 | tail -1)"
echo "FastK Tabex t tttct (first entry): $($F/Tabex t tttct | sed -n 2p)"
echo "mmkt  Tabex t tttct (first entry): $($M/Tabex t tttct | sed -n 2p)"
cd ..; rm -rf $d
