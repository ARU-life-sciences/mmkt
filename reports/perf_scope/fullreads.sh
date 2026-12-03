#!/bin/bash
# Performance scoping: where mmkt's time goes on the full ddMalSylv1 HiFi
# read set (k31, 8 threads): read/count/write split (-v) and phase times
# (MMKT_TIMING) at the default 4 GB sort memory and at 32 GB.
set -uo pipefail
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt
o=$PWD/bench/out/prof_scope; w=$(mktemp -d /tmp/mmkt-full.XXXXXX); trap 'rm -rf $w' EXIT
export TMPDIR=/tmp
reads=$(readlink -f "$(tol -p ddMalSylv1)/genomic_data/ddMalSylv1/pacbio/fasta/m84047_250109_115558_s1.ccs.bc2026.trim.fasta.gz")
echo "host $(hostname), reads $reads ($(du -h "$reads" | cut -f1))"
: # read cost measured in job 408239: mmft stats -j8 8.0 s
for m in 4 32; do
  echo "## mmkt count k31 T8 -M $m"
  MMKT_TIMING=1 /usr/bin/time -f "TIME wall %e s user %U sys %S rss %M KB" $o/mmkt count -v -k 31 -t -T 8 --mem $m -o $w/m "$reads" 2>&1 \
    | awk '/^\s+\S+\s+[0-9.]+s$/ {t[$1]+=$2; n[$1]++; next} {print} END {for (p in t) printf "      %-9s %8.2fs  (%d times)\n", p, t[p], n[p]}'
  rm -f $w/m.* $w/.m.*
done
