#!/bin/bash
# FastK -p writes 129 profiles for this 130-record FASTA: the last record
# (empty) gets none. Removing any record makes it go away (block layout).
# mmkt writes 130 (Profex prints "Read 130" with no values).
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../../../.." && pwd)
F=${FASTK_DIR:-$root/ref/FASTK}; M=${MMKT_SHIM_DIR:-$root/bench/bin}
d=$(mktemp -d ./prof.XXXX); cp "$here/in.fa" $d; cd $d
$F/FastK -k9 -T1 -p -P. -Nfk in.fa; $M/FastK -k9 -T1 -p -Nmk in.fa
echo "records $(grep -c '>' in.fa)  FastK profiles $($F/Profex -A fk | grep -c Read)  mmkt profiles $($F/Profex -A mk | grep -c Read)"
cd ..; rm -rf $d
