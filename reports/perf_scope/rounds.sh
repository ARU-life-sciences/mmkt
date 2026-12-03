#!/bin/bash
# Performance scoping: the cost of counting rounds on real reads. A 3 Gb
# random sample of the ddMalSylv1 HiFi reads, k31, one thread; mmkt with
# memory budgets of 4 (default), 12 and 32 GB, and FastK.
set -uo pipefail
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt
o=$PWD/bench/out/prof_scope; w=$(mktemp -d /tmp/mmkt-rounds.XXXXXX); trap 'rm -rf $w' EXIT
export TMPDIR=/tmp MMKT=$o/mmkt
F=ref/FASTK M=bench/bin
reads=$(readlink -f "$(tol -p ddMalSylv1)/genomic_data/ddMalSylv1/pacbio/fasta/m84047_250109_115558_s1.ccs.bc2026.trim.fasta.gz")
mmft sample -s 3Gb --seed 3 -w 0 -o $w/r.fa "$reads"
mmft stats $w/r.fa | cut -f1-6
run() {
  local l=$1; shift
  /usr/bin/time -f "%e %U %S %M" -o $w/t "$@" > $w/out 2> $w/err; local rc=$?
  read -r e u s m < <(tail -1 $w/t)
  printf 'RUN %-24s wall %7.2f user %7.2f sys %6.2f rss %6d MB rc %d\n' "$l" "$e" "$u" "$s" $((m / 1024)) $rc
  rg '^\s+\S+\s+[0-9.]+s$' $w/err | awk '{t[$1]+=$2; n[$1]++} END {for (p in t) printf "      %-9s %8.2fs  (%d times)\n", p, t[p], n[p]}' | sort -k1,1
}
run "fk k31 T1" $F/FastK -k31 -t1 -T1 -P$w -N$w/f $w/r.fa
rm -f $w/f.* $w/.f.*
for g in 4 12 32; do
  MMKT_TIMING=1 run "mk k31 T1 -M$g" $M/FastK -k31 -t1 -T1 -M$g -N$w/m $w/r.fa
  rm -f $w/m.* $w/.m.*
done
MMKT_TIMING=1 run "mk k23 T1 -M4" $M/FastK -k23 -t1 -T1 -M4 -N$w/m $w/r.fa
