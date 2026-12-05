#!/bin/bash
# FastK against mmkt at k above 32 (and at the edges of mmkt's code and
# word types below it), through every bench/compare*.sh:
#   count    compare.sh: in memory (FastK's command line), and the native
#            count streamed and spilled at --mem 0.02 and 0.05; -t1 and
#            -t3; -T1 and -T3 (parts); chr1_5M and the 2,000 HiFi reads
#   prof     compare_prof.sh: -p (also `mmkt count -p --mem`), -p:TABLE
#            (also `mmkt profile`): chr1_5M against chr1's table
#   logex    compare_logex.sh: Logex on three overlapping 1 Mb slices
#   merge    compare_merge.sh: Fastmerge of five slices
#   hoco     compare_hoco.sh: -c and -bc on its own generated inputs
#   shared   bench/validate/windows_shared.sh at K=40 (Logex pairs, and
#            FastK -p:TABLE + Profex -z summed into windows)
# Prints each script's lines and "### NAME rc=N"; exits 1 if any differs.
#
#   bq -q yesterday -n 7 -m 30G -t 12h -J mmkt_longk -- bench/validate/long_k.sh [WHAT...]
#
# MMKT (default target/release/mmkt) is the binary under test, copied
# first. Work goes to node-local /tmp, removed at the end.
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
D=$here/bench/data
export TMPDIR=/tmp
w=$(mktemp -d /tmp/mmkt-longk.XXXXXX)
trap 'rm -rf "$w"' EXIT
cp "${MMKT:-$here/target/release/mmkt}" "$w/mmkt"
export MMKT=$w/mmkt
echo "# $(hostname) $(lscpu | sed -n 's/^Model name: *//p') $(date)"
what=${*:-count prof logex merge hoco shared}
slice() { mmft extract -r "$2" "$D/$1.fa" > "$w/$3.fa"; }
rc=0
run() { # NAME CMD...: run, report its status
  local name=$1; shift
  echo "### $name"
  "$@"
  local r=$?
  echo "### $name rc=$r"
  [ $r = 0 ] || rc=1
}
for x in $what; do
  case $x in
    count)
      run count-k32-edges env CUTS="1 3" MEMS="0.02 0.05" bash "$here/bench/compare.sh" "$w/c1" "5 21 23 24 31 32" "1 3" "$D/chr1_5M.fa"
      run count-chr1 env CUTS="1 3" MEMS="0.02 0.05" bash "$here/bench/compare.sh" "$w/c2" "33 34 38 39 40 47 48 56 63 64" "1 3" "$D/chr1_5M.fa"
      run count-reads env CUTS="1 3" MEMS="0.02 0.05" bash "$here/bench/compare.sh" "$w/c3" "33 39 40 64" "1 3" "$D/real/sample2k.fa"
      rm -rf "$w"/c[123] ;;
    prof)
      run prof env MEMS="0.02 0.05" bash "$here/bench/compare_prof.sh" "$w/p" "33 38 39 40 64" "1 3" "$D/chr1_5M.fa" "$D/chr1.fa"
      rm -rf "$w/p" ;;
    logex)
      slice chr1_5M 1-1000000 la; slice chr1_5M 500001-1500000 lb; slice chr1_5M 1200001-2000000 lc
      for k in 33 40 64; do
        run logex-k$k bash "$here/bench/compare_logex.sh" "$w/l$k" $k "1 3" "$w/la.fa" "$w/lb.fa" "$w/lc.fa"
        rm -rf "$w/l$k"
      done ;;
    merge)
      for i in 1 2 3 4 5; do slice chr1_5M $((i * 600000 - 599999))-$((i * 600000 + 400000)) m$i; done
      for k in 33 40 64; do
        run merge-k$k bash "$here/bench/compare_merge.sh" "$w/m$k" $k "$w"/m[12345].fa
        rm -rf "$w/m$k"
      done ;;
    hoco)
      run hoco bash "$here/bench/compare_hoco.sh" "$w/h" "33 40 64" "1 3"
      rm -rf "$w/h" ;;
    shared)
      run shared-windows-k40 env K=40 bash "$here/bench/validate/windows_shared.sh" "$w/ws" "$MMKT"
      rm -rf "$w/ws" ;;
  esac
done
echo "### overall rc=$rc"
exit $rc
