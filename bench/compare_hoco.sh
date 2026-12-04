#!/usr/bin/env bash
# Compare mmkt (run as FastK) with FastK on homopolymer compression (-c) and
# bar-code prefixes (-bc<int>): for each option set, .hist and the table stub
# byte for byte, the table entries (and, at -T1, the part file), the self
# profiles (-p) and the relative profiles (-p:TABLE, against FastK's table
# made with the same options) through Profex -A, both ways round.
# usage: bench/compare_hoco.sh OUTDIR "K..." "T..." [INPUT...]
# Without inputs it makes its own in OUTDIR: FASTA (wrapped, runs across
# line ends, mixed-case runs, N runs, reads shorter than k and than the
# prefix), the same as FASTQ and gzip, and 25,000 reads with runs (gzipped
# FASTQ), and compares each of them, and the two FASTQ files together.
# Records over ~100 kb are avoided: FastK cuts them into 1 MB data blocks
# and skips the -bc prefix again at each cut (FK-46).
set -uo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
F=$here/ref/FASTK
M=$here/bench/bin
out=$1; ks=$2; ts=$3; shift 3
mkdir -p "$out/fk" "$out/mk" "$out/tmp"
if [ $# -eq 0 ]; then
  python3 - "$out" <<'EOF'
import random, sys
out = sys.argv[1]
random.seed(11)
def run(alpha):
    return random.choice(alpha) * random.choice([1, 1, 1, 2, 3, 4, 7, 12])
recs = []
for i in range(400):
    kind = i % 8
    if kind == 0:   # shorter than the prefix (and than k)
        s = ''.join(run('ACGT') for _ in range(random.randint(1, 6)))
    elif kind == 1: # mixed case, so AaAa is no run
        s = ''.join(run('AaCcGgTt') for _ in range(random.randint(10, 300)))
    elif kind == 2: # runs of N and of other letters
        s = ''.join(run('ACGTNNNRY') for _ in range(random.randint(10, 300)))
    elif kind == 3: # long, mostly plain
        s = ''.join(run('ACGT') for _ in range(random.randint(1000, 5000)))
    else:
        s = ''.join(run('ACGTacgt') for _ in range(random.randint(5, 400)))
    if s:
        recs.append(s)
with open(f'{out}/edge.fa', 'w') as fa, open(f'{out}/edge.fq', 'w') as fq:
    for i, s in enumerate(recs):
        w = random.choice([7, 60, 80, 10**9])
        fa.write(f'>r{i}\n' + ''.join(s[j:j + w] + '\n' for j in range(0, len(s), w)))
        fq.write(f'@r{i}\n{s}\n+\n{"I" * len(s)}\n')
with open(f'{out}/reads.fq', 'w') as fq:
    for i in range(25000):
        s = ''.join(run('ACGT') for _ in range(random.randint(30, 200)))
        fq.write(f'@q{i}\n{s}\n+\n{"I" * len(s)}\n')
EOF
  gzip -kf "$out/edge.fa" "$out/reads.fq"
  # FastK refuses inputs of mixed types (and deletes .gz inputs then,
  # FK-01): files read together are plain FASTQ
  sets=("$out/edge.fa" "$out/edge.fq" "$out/edge.fa.gz" "$out/reads.fq.gz" "$out/edge.fq $out/reads.fq")
else
  sets=("$*")
fi
fail=0
for input in "${sets[@]}"; do
  echo "== $input"
  for opts in "-c" "-bc16" "-c -bc16" "-c -bc3" "-bc0"; do
    o=${opts// /}
    for k in $ks; do for T in $ts; do
      tag="k${k}_T${T}${o}"
      $F/FastK -k$k -t1 -p -T$T $opts -N$out/fk/$tag -P$out/tmp $input 2>/dev/null || { echo "$tag: FastK failed"; continue; }
      $M/FastK -k$k -t1 -p -T$T $opts -N$out/mk/$tag $input || { echo "$tag: mmkt FAILED"; fail=1; continue; }
      r="$tag:"
      cmp -s $out/fk/$tag.hist $out/mk/$tag.hist && r+=" hist=same" || { r+=" hist=DIFF"; fail=1; }
      cmp -s $out/fk/$tag.ktab $out/mk/$tag.ktab && r+=" stub=same" || { r+=" stub=DIFF"; fail=1; }
      a=$(for p in $(seq 1 $T); do tail -c +13 $out/fk/.$tag.ktab.$p; done | md5sum)
      b=$(for p in $(seq 1 $T); do tail -c +13 $out/mk/.$tag.ktab.$p; done | md5sum)
      [ "$a" == "$b" ] && r+=" entries=same" || { r+=" entries=DIFF"; fail=1; }
      if [ "$T" == 1 ]; then cmp -s $out/fk/.$tag.ktab.1 $out/mk/.$tag.ktab.1 && r+=" part=same" || { r+=" part=DIFF"; fail=1; }; fi
      cmp -s <($F/Tabex -A $out/fk/$tag) <($F/Tabex -A $out/mk/$tag) && r+=" Tabex=same" || { r+=" Tabex=DIFF"; fail=1; }
      # self profiles, every read, through both Profex implementations
      cmp -s <($F/Profex -A $out/fk/$tag 1-#) <($F/Profex -A $out/mk/$tag 1-#) && r+=" prof=same" || { r+=" prof=DIFF"; fail=1; }
      cmp -s <($F/Profex -A $out/fk/$tag 1-#) <($M/Profex -A $out/mk/$tag 1-#) && r+=" Profex=same" || { r+=" Profex=DIFF"; fail=1; }
      # relative profiles against FastK's table of the same options
      $F/FastK -k$k -T$T $opts -p:$out/fk/$tag -N$out/fk/rel_$tag -P$out/tmp $input 2>/dev/null || { echo "$tag: FastK -p:TABLE failed"; continue; }
      $M/FastK -k$k -T$T $opts -p:$out/fk/$tag -N$out/mk/rel_$tag $input || { echo "$tag: mmkt -p:TABLE FAILED"; fail=1; continue; }
      cmp -s <($F/Profex -A $out/fk/rel_$tag 1-#) <($F/Profex -A $out/mk/rel_$tag 1-#) && r+=" rel=same" || { r+=" rel=DIFF"; fail=1; }
      echo "$r"
      # few files left behind (file quotas)
      rm -f $out/fk/$tag.* $out/fk/.$tag.* $out/mk/$tag.* $out/mk/.$tag.* \
            $out/fk/rel_$tag.* $out/fk/.rel_$tag.* $out/mk/rel_$tag.* $out/mk/.rel_$tag.*
    done; done
  done
done
exit $fail
