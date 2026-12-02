#!/bin/bash
# Stress checks of mmkt against FastK on large or extreme inputs, in an LSF
# job with node-local scratch. One section per run:
#
#   threads   3M reads (~270 Mb): mmkt at -T1/8/32/48/52 (52 twice) vs FastK -T8:
#             .hist bytes, .ktab stub (less the parts field) and entries, Profex
#             text of sampled reads; k=5 and k=32; a -t cut that leaves nothing
#   extremes  40 Mb of 'a', 30 Mb of 'ac' repeats, 50 Mb uniform random (k=32 and k=5)
#   big       11M reads of 30-150 bp (~1 Gb) in 4 gz files, -T8 and -T32
#   logex10   Logex over 10 tables at -T1 and -T8, byte for byte
#
#   bq -q yesterday -n 4 -m 32G -t 4h -J stress_threads -- bench/fuzz/stress.sh threads
#   bq -n 8 -m 64G -t 8h -J stress_big -- bench/fuzz/stress.sh big
#
# Prints PASS/FAIL lines and timings (max RSS from /usr/bin/time).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
F=${FASTK_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt/ref/FASTK}
M=${MMKT_SHIM_DIR:-$here/snap}
G="python3 $here/gen_stress.py"
export TMPDIR=/tmp
w=$(mktemp -d /tmp/mmkt-stress-$1.XXXXXX)
trap 'rm -rf "$w"' EXIT
cd "$w" || exit 1
mkdir -p tmp
echo "# $(hostname) section=$1 $(date) cores=${LSB_DJOB_NUMPROC:-?}"
fails=0

timed() { # label cmd... : runs, logs wall time and max RSS
  local label=$1; shift
  /usr/bin/time -f "%e %M" -o time.txt "$@" > out.txt 2> err.txt
  local rc=$?
  read -r secs kb < <(tail -1 time.txt)
  echo "  run $label: rc=$rc ${secs}s $((kb / 1024)) MB"
  [ $rc -ne 0 ] && { echo "  stderr: $(tail -c 300 err.txt)"; }
  return $rc
}
entries() { # md5 of a table's entries (all parts' payloads, in order)
  local d b n
  d=$(dirname "$1"); b=$(basename "$1")
  n=$(od -A n -t d4 -j 4 -N 4 "$1.ktab" | tr -d ' ')
  for i in $(seq 1 "$n"); do tail -c +13 "$d/.$b.ktab.$i"; done | md5sum | cut -c1-32
}
stub() { (head -c 4 "$1.ktab"; tail -c +9 "$1.ktab") | md5sum | cut -c1-32; }
same() { # name a b
  if [ "$2" == "$3" ]; then echo "PASS $1"; else echo "FAIL $1: $2 vs $3"; fails=$((fails + 1)); fi
}
md5() { md5sum < "$1" | cut -c1-32; }
prof_sample() { # profiles prefix, read count: Profex -A of reads at both ends and the middle
  local n=$2 m=$(($2 / 2))
  $3/Profex -A "$1" 1-200 "$m-$((m + 200))" "$((n - 200))-$n" | md5sum | cut -c1-32
}

compare_counts() { # name ref mmkt [prof nreads]
  same "$1 hist" "$(md5 $2.hist)" "$(md5 $3.hist)"
  if [ -f "$2.ktab" ]; then
    same "$1 ktab stub" "$(stub $2)" "$(stub $3)"
    same "$1 ktab entries" "$(entries $2)" "$(entries $3)"
  fi
  if [ $# -ge 4 ]; then
    same "$1 Profex (FastK reader)" "$(prof_sample $2 $4 $F)" "$(prof_sample $3 $4 $F)"
    same "$1 Profex (mmkt reader)" "$(prof_sample $2 $4 $F)" "$(prof_sample $3 $4 $M)"
  fi
}

case $1 in
threads)
  $G genome g.fa 20e6 11
  $G reads g.fa r.fq.gz 3e6 12
  n=3000000
  timed "FastK -T8 k31" $F/FastK -k31 -T8 -t2 -p -Ptmp -Nf31 r.fq.gz
  for T in 1 8 32 48 52 52; do
    o=m31_T$T; [ -e $o.hist ] && o=${o}_again
    timed "mmkt -T$T k31" $M/FastK -k31 -T$T -t2 -p -N$o r.fq.gz
    compare_counts "k31 -T$T ($o) vs FastK -T8" f31 $o $n
    [ $o != m31_T52 ] && [ $o != m31_T52_again ] && rm -f $o.* .$o.*
  done
  same "k31 -T52 twice: .prof part bytes" "$(cat .m31_T52.prof.* | md5sum)" "$(cat .m31_T52_again.prof.* | md5sum)"
  same "k31 -T52 twice: .ktab part bytes" "$(cat .m31_T52.ktab.* | md5sum)" "$(cat .m31_T52_again.ktab.* | md5sum)"
  rm -f m31_T52* .m31_T52* f31.prof .f31.p*
  for k in 5 32; do
    timed "FastK -T8 k$k" $F/FastK -k$k -T8 -t1 -Ptmp -Nf$k r.fq.gz
    timed "mmkt -T52 k$k" $M/FastK -k$k -T52 -t1 -Nm$k r.fq.gz
    compare_counts "k$k -T52 vs FastK -T8" f$k m$k
  done
  timed "FastK -t32767" $F/FastK -k31 -T8 -t32767 -Ptmp -Nfe r.fq.gz
  timed "mmkt -t32767" $M/FastK -k31 -T52 -t32767 -Nme r.fq.gz
  compare_counts "empty table (-t32767)" fe me
  same "empty table: Tabex -A" "$($F/Tabex -A fe | md5sum)" "$($F/Tabex -A me | md5sum)"
  same "empty table: mmkt Tabex -A prints nothing" "" "$($M/Tabex -A me 2>/dev/null)"
  ;;
extremes)
  $G homo a.fa 40e6 a
  for k in 21 32; do
    timed "FastK homopolymer k$k" $F/FastK -k$k -T4 -t1 -p -Ptmp -Nfa$k a.fa
    timed "mmkt homopolymer k$k" $M/FastK -k$k -T16 -t1 -p -Nma$k a.fa
    compare_counts "40 Mb of a, k$k" fa$k ma$k
    same "40 Mb of a, k$k: Profex -A -z" "$($F/Profex -A -z fa$k | md5sum)" "$($F/Profex -A -z ma$k | md5sum)"
    same "40 Mb of a, k$k: mmkt Profex -A -z" "$($F/Profex -A -z fa$k | md5sum)" "$($M/Profex -A -z ma$k | md5sum)"
  done
  rm -f a.fa .fa* .ma* fa* ma*
  $G homo ac.fa 30e6 ac
  timed "FastK ac k32" $F/FastK -k32 -T4 -t1 -p -Ptmp -Nfac ac.fa
  timed "mmkt ac k32" $M/FastK -k32 -T16 -t1 -p -Nmac ac.fa
  compare_counts "30 Mb of ac, k32" fac mac
  same "30 Mb of ac: Profex -A -z" "$($F/Profex -A -z fac | md5sum)" "$($M/Profex -A -z mac | md5sum)"
  rm -f ac.fa .fac* .mac* fac* mac*
  $G random u.fa 50e6 21
  for k in 32 5; do
    timed "FastK random k$k" $F/FastK -k$k -T8 -t1 -Ptmp -Nfu$k u.fa
    timed "mmkt random k$k" $M/FastK -k$k -T16 -t1 -Nmu$k u.fa
    compare_counts "50 Mb uniform random, k$k" fu$k mu$k
  done
  ;;
big)
  $G genome g.fa 50e6 31
  $G reads g.fa r.fq.gz 11e6 32 4
  ls -la r.*.fq.gz
  timed "FastK -T8" $F/FastK -k31 -T8 -t2 -Ptmp -Nf r.1.fq.gz r.2.fq.gz r.3.fq.gz r.4.fq.gz
  rm -rf tmp/*
  timed "mmkt -T8" $M/FastK -k31 -T8 -t2 -Nm8 r.1.fq.gz r.2.fq.gz r.3.fq.gz r.4.fq.gz
  compare_counts "1 Gb reads -T8" f m8
  same "1 Gb reads -T8: stub bytes" "$(md5 f.ktab)" "$(md5 m8.ktab)"
  rm -f m8.* .m8.*
  timed "mmkt -T32" $M/FastK -k31 -T32 -t2 -Nm32 r.1.fq.gz r.2.fq.gz r.3.fq.gz r.4.fq.gz
  compare_counts "1 Gb reads -T32 vs FastK -T8" f m32
  ;;
logex10)
  $G genome g.fa 5e6 41
  for x in A B C D E F G H I J; do
    $G reads g.fa $x.fq.gz 2e5 $(printf '%d' "'$x")
    $F/FastK -k25 -T4 -t1 -Ptmp -Nt$x $x.fq.gz
  done
  tabs="tA tB tC tD tE tF tG tH tI tJ"
  for T in 1 8; do
    for tool in F M; do
      d=$tool$T; mkdir -p $d
      exe=$F/Logex; [ $tool = M ] && exe=$M/Logex
      timed "Logex $tool -T$T" $exe -T$T -h1:1000 "$d/u=A|+B|+C|+D|+E|+F|+G|+H|+I|+J" \
        "$d/d=(A|+B|+C|+D|+E)-(F|+G|+H|+I|+J)" "$d/c=#(A&B&C&D&E&F&G&H&I&J)" "$d/x=(A^B^C^D^E^F^G^H^I^J)[2-]" $tabs
    done
    for o in u d c x; do
      same "Logex 10 tables -T$T $o.hist" "$(md5 F$T/$o.hist)" "$(md5 M$T/$o.hist)"
      same "Logex 10 tables -T$T $o.ktab" "$(md5 F$T/$o.ktab)" "$(md5 M$T/$o.ktab)"
      for p in $(seq 1 $T); do
        same "Logex 10 tables -T$T .$o.ktab.$p" "$(md5 F$T/.$o.ktab.$p)" "$(md5 M$T/.$o.ktab.$p)"
      done
    done
  done
  ;;
*) echo "unknown section $1"; exit 2 ;;
esac
echo "# done $(date): $fails failures"
[ $fails -eq 0 ]
