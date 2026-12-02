#!/bin/bash
# FastK -p:TABLE gives 0 for the last k-mer of "caactctat" (atagag, count 10 in the table); mmkt gives 10.
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../../../../.." && pwd)
F=${FASTK_DIR:-$root/ref/FASTK}; M=${MMKT_SHIM_DIR:-$root/bench/bin}
d=$(mktemp -d ./relprof.XXXX); cp "$here"/*.fa $d; cd $d
$F/FastK -k6 -T1 -t1 -P. -Nref ref.fa
$F/Tabex ref atagag | tail -1
$F/FastK -k6 -T1 -p:ref -P. -Nfk q.fa; $M/FastK -k6 -T1 -p:ref -Nmk q.fa
echo "FastK: $($F/Profex -A fk | tail -n +2 | tr '\n' ' ')  mmkt: $($F/Profex -A mk | tail -n +2 | tr '\n' ' ')"
cd ..; rm -rf $d
