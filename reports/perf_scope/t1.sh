#!/bin/bash
# Performance scoping, one thread: wall time, peak memory and mmkt's phase
# times (MMKT_TIMING) for each workload, FastK alongside; then perf profiles.
set -uo pipefail
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt
o=bench/out/prof_scope; w=$(mktemp -d /tmp/mmkt-prof.XXXXXX); trap 'rm -rf $w' EXIT
export TMPDIR=/tmp MMKT=$PWD/$o/mmkt
F=ref/FASTK M=bench/bin
c1=bench/data/chr1.fa; c2=bench/data/chr2.fa; g=bench/data/genome.fa.gz
cp $c1 $c2 $w/; cp -L $g $w/genome.fa.gz; c1=$w/chr1.fa; c2=$w/chr2.fa; g=$w/genome.fa.gz   # node-local inputs: no Lustre noise
run() { # LABEL CMD...: wall, user, sys, peak RSS; mmkt's phases from stderr
  local l=$1; shift
  /usr/bin/time -f "%e %U %S %M" -o $w/t "$@" > $w/out 2> $w/err; local rc=$?
  read -r e u s m < <(tail -1 $w/t)
  printf 'RUN %-22s wall %7.2f user %7.2f sys %6.2f rss %6d MB rc %d\n' "$l" "$e" "$u" "$s" $((m / 1024)) $rc
  rg '^\s+\S+\s+[0-9.]+s$' $w/err | sed 's/^/    /'
}
echo "host $(hostname) $(lscpu | rg 'Model name' | sed 's/.*: *//')"
for k in 23 31; do
  echo "## count, k$k, T1"
  run "fk chr1 k$k" $F/FastK -k$k -t1 -T1 -P$w -N$w/f1 $c1
  MMKT_TIMING=1 run "mk chr1 k$k" $M/FastK -k$k -t1 -T1 -N$w/m1 $c1
  run "fk genome k$k" $F/FastK -k$k -t1 -T1 -P$w -N$w/fg $g
  MMKT_TIMING=1 run "mk genome k$k" $M/FastK -k$k -t1 -T1 -N$w/mg $g
  MMKT_TIMING=1 run "mk genome k$k (no table)" $MMKT count -k $k -T 1 -o $w/mh $g
  echo "## profiles, k$k, T1"
  run "fk chr1 self -p k$k" $F/FastK -k$k -T1 -p -P$w -N$w/fp $c1
  MMKT_TIMING=1 run "mk chr1 self -p k$k" $M/FastK -k$k -T1 -p -N$w/mp $c1
  $F/FastK -k$k -t1 -T1 -P$w -N$w/tab2 $c2
  run "fk chr1 -p:chr2 k$k" $F/FastK -k$k -T1 -p:$w/tab2.ktab -P$w -N$w/fr $c1
  MMKT_TIMING=1 run "mk chr1 -p:chr2 k$k" $M/FastK -k$k -T1 -p:$w/tab2.ktab -N$w/mr $c1
  echo "## tables, k$k, T1"
  run "fk Logex A&.B k$k" $F/Logex -T1 -h "$w/fl=A&.B" $w/f1 $w/tab2
  run "mk Logex A&.B k$k" $M/Logex -T1 -h "$w/ml=A&.B" $w/f1 $w/tab2
  cp $w/f1.ktab $w/f1b.ktab; for p in $w/.f1.ktab.*; do cp $p ${p/.f1./.f1b.}; done; cp $w/f1.hist $w/f1b.hist
  cp $w/tab2.ktab $w/t2b.ktab; for p in $w/.tab2.ktab.*; do cp $p ${p/.tab2./.t2b.}; done; cp $w/tab2.hist $w/t2b.hist
  run "fk Fastmerge 4 k$k" $F/Fastmerge -ht -T1 -P$w $w/fm $w/f1 $w/tab2 $w/f1b $w/t2b
  run "mk Fastmerge 4 k$k" $M/Fastmerge -ht -T1 $w/mm $w/f1 $w/tab2 $w/f1b $w/t2b
  run "mk shared 4 k$k" $MMKT shared -T 1 $w/f1 $w/tab2 $w/f1b $w/t2b
  rm -f $w/f* $w/m* $w/.f* $w/.m* $w/tab2* $w/.tab2* $w/t2b* $w/.t2b*
done
echo "## reading only (mmft stats, all bases parsed)"
run "mmft stats genome.gz" mmft stats -j 1 $g
run "zcat genome.gz" bash -c "zcat $g > /dev/null"
echo "## perf"
perf stat -e cycles,instructions,cache-misses,branch-misses -o $w/ps -- $M/FastK -k31 -t1 -T1 -N$w/q $c1 2>/dev/null; sed -n '/Performance/,$p' $w/ps | rg -v '^\s*$'
for spec in "count_k31:$M/FastK -k31 -t1 -T1 -N$w/q $c1" "count_k23:$M/FastK -k23 -t1 -T1 -N$w/q $c1" "selfprof_k23:$M/FastK -k23 -T1 -p -N$w/q $c1"; do
  n=${spec%%:*}; cmd=${spec#*:}
  perf record -F 1999 -o $w/$n.data -- $cmd > /dev/null 2>&1 || echo "perf record failed for $n"
  echo "--- perf $n: top symbols (self %)"
  perf report -i $w/$n.data --no-children --sort symbol --stdio 2>/dev/null | rg '^\s+[0-9.]+%' | head -25
  rm -f $w/q* $w/.q*
done
