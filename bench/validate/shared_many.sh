#!/bin/bash
# `mmkt shared` on 24 sequences of bench/data/genome.fa.gz (k=21) against
# ploidyspec's batched Logex (common.py group_pair_batches(letter_cap=8) +
# run_logex_batch): every pair's count compared, and both timed.
#   bench/validate/shared_many.sh DIR MMKT
set -euo pipefail
dir=$1 mmkt=$2
repo=$(cd "$(dirname "$0")/../.." && pwd)
fk=$repo/ref/FASTK
T=${LSB_DJOB_NUMPROC:-4}
export TMPDIR=/tmp
w=$(mktemp -d /tmp/shared_many.XXXXXX); trap 'rm -rf "$w"' EXIT
mkdir -p "$dir"/tab "$dir"/lx
cd "$dir"
zcat "$repo/bench/data/genome.fa.gz" > $w/g.fa
mmft len $w/g.fa | sort -k2,2nr | head -24 | cut -f1 > ids.txt
i=0
while read -r id; do
  i=$((i + 1))
  mmft extract $w/g.fa "$id" > $w/s.fa
  "$mmkt" count -k 21 --table=1 -T $T -o tab/s$i $w/s.fa 2> /dev/null
done < ids.txt
cat tab/* tab/.s* > /dev/null
/usr/bin/time -f "mmkt shared, 24 tables: %e s wall, %M KB" "$mmkt" shared -T $T tab/s{1..24} -o shared24.tsv
python3 - "$fk" > batches.sh <<'PY'
import itertools, sys
fk = sys.argv[1]
n, cap = 24, 8
def group_pair_batches(n, letter_cap=8):
    if n <= letter_cap:
        return [(list(range(n)), list(itertools.combinations(range(n), 2)))]
    out = []
    for i in range(n):
        targets = list(range(i + 1, n))
        for k in range(0, len(targets), letter_cap - 1):
            chunk = targets[k:k + letter_cap - 1]
            if chunk:
                out.append(([i] + chunk, [(0, p + 1) for p in range(len(chunk))]))
    return out
L = "ABCDEFGH"
for bi, (idxs, pairs) in enumerate(group_pair_batches(n, cap)):
    ex = " ".join(f"'lx/b{idxs[a]}_{idxs[b]}={L[a]} &. {L[b]}'" for a, b in pairs)
    print(f"{fk}/Logex -H {ex} " + " ".join(f"tab/s{i + 1}" for i in idxs))
PY
echo "ploidyspec batches: $(wc -l < batches.sh) Logex calls"
/usr/bin/time -f "Logex batches (sequential, -T4 each): %e s wall, %M KB" bash batches.sh
for f in lx/*.hist; do printf '%s\t%s\n' "$f" "$("$fk/Histex" -A "${f%.hist}" | awk '{s+=$2} END {print s+0}')"; done > logex24.tsv
python3 - <<'PY'
import csv
got = {}
for r in csv.DictReader(open("shared24.tsv"), delimiter="\t"):
    got[(int(r["a"][1:]) - 1, int(r["b"][1:]) - 1)] = int(r["shared"])
want = {}
for l in open("logex24.tsv"):
    f, s = l.split("\t")
    a, b = f.split("/b")[1].split(".hist")[0].split("_")
    want[(int(a), int(b))] = int(s)
bad = sum(got.get(p) != v for p, v in want.items())
print(f"shared, 24 tables: {len(got)} pairs from mmkt, {len(want)} from Logex, {bad} differ")
PY
rm -rf tab lx batches.sh
