#!/bin/bash
# Performance scoping, many threads: phase times of mmkt and wall time of
# FastK on the genome at T4/T8/T16, and the cost of writing the table to
# Lustre vs node-local /tmp (one part file and one per thread).
set -uo pipefail
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt
o=$PWD/bench/out/prof_scope; w=$(mktemp -d /tmp/mmkt-prof.XXXXXX); L=$o/lustre_out; mkdir -p $L
trap 'rm -rf $w $L' EXIT
export TMPDIR=/tmp MMKT=$o/mmkt
F=ref/FASTK M=bench/bin
cp -L bench/data/genome.fa.gz $w/genome.fa.gz; g=$w/genome.fa.gz; cp bench/data/chr1.fa $w/; c1=$w/chr1.fa
run() {
  local l=$1; shift
  /usr/bin/time -f "%e %U %S %M" -o $w/t "$@" > $w/out 2> $w/err; local rc=$?
  read -r e u s m < <(tail -1 $w/t)
  printf 'RUN %-30s wall %7.2f user %7.2f sys %6.2f rss %6d MB rc %d\n' "$l" "$e" "$u" "$s" $((m / 1024)) $rc
  rg '^\s+\S+\s+[0-9.]+s$' $w/err | sed 's/^/    /'
}
echo "host $(hostname) $(lscpu | rg 'Model name' | sed 's/.*: *//'), $(nproc) cpus"
for k in 31 23; do
  for T in 4 8 16; do
    echo "## genome k$k T$T"
    run "fk count T$T" $F/FastK -k$k -t1 -T$T -P$w -N$w/f $g
    MMKT_TIMING=1 run "mk count T$T (tmp, T parts)" $M/FastK -k$k -t1 -T$T -N$w/m $g
    MMKT_TIMING=1 run "mk count T$T (lustre, T parts)" $M/FastK -k$k -t1 -T$T -N$L/m $g
    MMKT_TIMING=1 run "mk count T$T (lustre, 1 part)" $MMKT count -k $k -t -T $T -o $L/n $g
    MMKT_TIMING=1 run "mk count T$T (no table)" $MMKT count -k $k -T $T -o $w/h $g
    rm -f $w/m* $w/.m* $L/* $L/.* $w/h* 2>/dev/null
    run "fk -p:table chr1 T$T" $F/FastK -k$k -T$T -p:$w/f.ktab -P$w -N$w/fr $c1
    MMKT_TIMING=1 run "mk -p:table chr1 T$T" $M/FastK -k$k -T$T -p:$w/f.ktab -N$w/mr $c1
    run "fk self -p chr1 T$T" $F/FastK -k$k -t1 -T$T -p -P$w -N$w/fp $c1
    MMKT_TIMING=1 run "mk self -p chr1 T$T" $M/FastK -k$k -t1 -T$T -p -N$w/mp $c1
    run "fk Logex genome&chr1 T$T" $F/Logex -T$T -h "$w/fl=A&.B" $w/f $w/fp
    run "mk Logex genome&chr1 T$T" $M/Logex -T$T -h "$w/ml=A&.B" $w/f $w/fp
    rm -f $w/f* $w/.f* $w/m* $w/.m*
  done
done
