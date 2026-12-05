#!/bin/bash
# Validation of `mmkt enrich matrix` against the subgenome-separation
# tutorial (k-mer-approaches-for-biodiversity-genomics wiki, "Separate
# sub-genomes of an allopolyploid"): Scalesia atractyloides GCA_947069175.1,
# k=13, homeolog pairs chr12-chr19, chr20-chr1, chr11-chr5. Clustering the
# matrix should split {chr20, chr12, chr11} from {chr19, chr1, chr5}.
#
#   bench/validate/scalesia.sh DIR MMKT   (DIR holds scalesia.fna.gz)
set -euo pipefail
dir=$1 mmkt=$2
here=$(cd "$(dirname "$0")" && pwd)
cd "$dir"
mkdir -p fa tab
chrs="1 5 11 12 19 20"
# the six chromosomes, named chrN ("..., chromosome: chr_N, ..." in NCBI headers)
if [ ! -s fa/chr20.fa ]; then
  zcat scalesia.fna.gz | awk -v want=" $chrs " '
    /^>/ { p = 0
           if (match($0, /chr_[0-9]+/)) { c = substr($0, RSTART + 4, RLENGTH - 4)
             if (index(want, " " c " ")) { p = 1; f = "fa/chr" c ".fa"; print ">chr" c > f } }
           next }
    p { print > f }'
fi
: > tables.tsv
: > ones.tsv
for c in $chrs; do
  [ -s tab/chr$c.ktab ] || "$mmkt" count -k 13 --table=1 -T "${LSB_DJOB_NUMPROC:-8}" -o tab/chr$c fa/chr$c.fa
  printf 'chr%s\ttab/chr%s\n' $c $c >> tables.tsv
  printf 'chr%s\t1\n' $c >> ones.tsv
done
printf 'chr12\tchr19\nchr20\tchr1\nchr11\tchr5\n' > pairs.tsv
# normalised by each table's sum of counts; and raw counts (N = 1)
/usr/bin/time -f 'matrix: %e s, %M KB' "$mmkt" enrich matrix --tables tables.tsv --pairs pairs.tsv --min-max 100 -v -o matrix.tsv
/usr/bin/time -f 'matrix (N=1): %e s, %M KB' "$mmkt" enrich matrix --tables tables.tsv --pairs pairs.tsv --min-max 100 --norm ones.tsv -o raw.tsv
python3 "$here/cluster.py" matrix.tsv raw.tsv
