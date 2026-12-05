#!/bin/bash
# Checks `mmkt shared` and `mmkt windows` against the FastK pipelines they
# replace in ploidyspec, on 8 chromosomes of bench/data/genome.fa.gz (k=21,
# or K=N in the environment):
#  - shared: Logex -H 'X=A &. B' for every pair + the sum of `Histex -A X`
#    (ploidyspec common.py run_logex_batch / sum_hist_distinct);
#  - windows: FastK -p:TABLE + `Profex -z` + ploidyspec's binning awk, summed
#    into windows (windowed.py profile_bins / window_counts), with and
#    without a repeat cap.
#   bench/validate/windows_shared.sh DIR MMKT
set -euo pipefail
dir=$1 mmkt=$2
k=${K:-21}
repo=$(cd "$(dirname "$0")/../.." && pwd)
fk=$repo/ref/FASTK
T=${LSB_DJOB_NUMPROC:-4}
export TMPDIR=/tmp
mkdir -p "$dir"/fa "$dir"/tab "$dir"/lx "$dir"/prof
cd "$dir"
names=""
for i in 1 2 3 4 5 6 7 8; do
  id=OZ2558$((84 + i)).1
  [ -s fa/c$i.fa ] || mmft grep -p $id "$repo/bench/data/genome.fa.gz" > fa/c$i.fa
  [ -s tab/c$i.ktab ] || "$mmkt" count -k $k --table 1 -T $T -o tab/c$i fa/c$i.fa 2> /dev/null
  names="$names c$i"
done
tm() { /usr/bin/time -f "$1: %e s wall, %M KB" "${@:2}"; }
# every timing starts with the tables and sequences in the page cache
cat tab/* tab/.c* fa/* > /dev/null

echo "== shared"
tm "mmkt shared" "$mmkt" shared -T $T tab/c{1..8} -o shared.tsv
L=(A B C D E F G H)
exprs=()
for a in 0 1 2 3 4 5 6; do for b in $(seq $((a + 1)) 7); do exprs+=("lx/p${a}_$b=${L[a]} &. ${L[b]}"); done; done
tm "Logex -T$T -H (28 pairs) + Histex" bash -c '"$0" -T'$T' -H "${@}" && for f in lx/p*.hist; do "'$fk'/Histex" -A ${f%.hist} | awk -v f=$f "{s+=\$2} END {print f\"\t\"s}"; done > logex.tsv' \
  "$fk/Logex" "${exprs[@]}" tab/c{1..8}
for i in 1 2 3 4 5 6 7 8; do printf 'c%s\t' $i; "$fk/Histex" -A tab/c$i | awk '{s+=$2} END {print s}'; done > totals.tsv

echo "== windows (c1 against c1 and c2)"
for t in c1 c2; do
  tm "FastK -p:$t -T$T" "$fk/FastK" -k$k -T$T -p:tab/$t -Nprof/$t fa/c1.fa
done
awk_bins='$2 == "-" && $3 ~ /^[0-9]+$/ && (m == 0 || substr($4, 2) + 0 <= m) {
    s = $1; e = $3
    while (s <= e) { b = int(s / g); be = (b + 1) * g - 1; t = (e < be) ? e : be; n[b] += t - s + 1; s = t + 1 }
}
END { for (b in n) print b "\t" n[b] }'
for g in 50000 1000; do for m in 0 3; do for t in c1 c2; do
  tm "Profex -z + awk ($t g$g m$m)" bash -c '"$0" -z prof/'$t' 1 | awk -v g='$g' -v m='$m' "$1" > prof/'$t'.g'$g'.m'$m'.bins' "$fk/Profex" "$awk_bins"
done; done; done
tm "mmkt windows 100k/50k" "$mmkt" windows -T $T fa/c1.fa tab/c1 tab/c2 -w 100k -s 50k -o w100k.tsv
tm "mmkt windows 100k/50k cap 3" "$mmkt" windows -T $T fa/c1.fa tab/c1 tab/c2 -w 100k -s 50k --max-count 3 -o w100k.m3.tsv
tm "mmkt windows 10k/3k" "$mmkt" windows -T $T fa/c1.fa tab/c1 tab/c2 -w 10k -s 3k -o w10k.tsv
tm "mmkt windows 10k/3k cap 3" "$mmkt" windows -T $T fa/c1.fa tab/c1 tab/c2 -w 10k -s 3k --max-count 3 -o w10k.m3.tsv
python3 "$repo/bench/validate/windows_shared.py" . $k
