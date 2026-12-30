#!/bin/bash
# Checks `mmkt comp` against MerquryFK byte for byte, on synthetic inputs
# made by comp_gen.py (seeded): a diploid's reads (15x per haplotype, 0.3%
# errors, an organelle at 1500x, a reads-only contaminant) and assemblies
# with errors, an N gap, soft-masking, an IUPAC base, short, k-long, all-N
# and empty records, a false duplication and an assembly-only contig.
#
#   bench/validate/comp_golden.sh DIR MMKT
#
# FastK and MerquryFK must be on PATH. Tested with the container
# quay.io/sanger-tol/fastk:1.2-c1, and with FastK 13b5f7e and MERQURY.FK
# c4f91ae built from source (with a stub Rscript that exits 0: MerquryFK
# writes its data files before it plots). MerquryFK runs with -k (keeps the
# .cni/.asmi spectra) and -T1, as one thread makes its output deterministic.
# Cases: one assembly, two, gzipped, the edge records, k = 21, and mmkt on 8
# threads. Every file is compared byte for byte. FastK 1.2 merges an empty
# record with the next (FK-48 in notes/fastk_repros.md, fixed in 059ec64):
# there, MerquryFK's edge files are first put as a fixed FastK makes them
# (edge.fa's record 2 is empty and record 3's header line is 22 bytes).
set -u
dir=$1 mmkt=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR=${TMPDIR:-/tmp}
mkdir -p "$dir" && cd "$dir" || exit 1

if [ ! -s reads.ktab ]; then
  python3 "$here/comp_gen.py"
  FastK -k31 -t1 -T1 -P"$TMPDIR" -Nreads reads.fa
  FastK -k21 -t1 -T1 -P"$TMPDIR" -Nreads21 reads.fa
fi
merquryfk() {  # case, MerquryFK arguments...
  local name=$1; shift
  [ -s "$name/out.qv" ] && return
  rm -rf "$name"; mkdir "$name"
  ( cd "$name" && MerquryFK -k -T1 -P"$TMPDIR" "$@" out > mfk.out 2> mfk.err ) || echo "MerquryFK $name failed"
}
merquryfk one ../reads ../asm1.fa
merquryfk two ../reads ../asm1.fa ../asm2.fa
merquryfk gz ../reads.ktab ../asm1.fa.gz
merquryfk edge ../reads ../edge.fa
merquryfk k21 ../reads21 ../asm1.fa

fail=0
check() {  # MerquryFK's case, mmkt's, files...
  local g=$1 m=$2; shift 2
  for f in "$@"; do
    if cmp -s "$g/$f" "$m/$f"; then echo "same   $m/$f"; else echo "DIFFER $m/$f"; fail=1; fi
  done
}
run() {  # name, threads, inputs...
  local name=$1 t=$2; shift 2
  rm -rf "mm_$name"; mkdir "mm_$name"
  "$mmkt" comp -T "$t" -o "mm_$name/out" "$@" 2> "mm_$name/err" || { echo "FAILED $name"; tail -5 "mm_$name/err"; fail=1; }
}
one="out.qv out.asm1.qv out.asm1_only.bed out.completeness.stats out.asm1.spectra-cn.cni out.spectra-asm.asmi"
run one 1 reads asm1.fa;          check one mm_one $one
run one8 8 reads asm1.fa;         check one mm_one8 $one
run two 1 reads asm1.fa asm2.fa;  check two mm_two $one out.asm2.qv out.asm2_only.bed out.asm2.spectra-cn.cni out.spectra-cn.cni
run gz 1 reads.ktab asm1.fa.gz;   check gz mm_gz $one
run edge 1 reads edge.fa;         check edge mm_edge out.qv out.completeness.stats out.edge.spectra-cn.cni out.spectra-asm.asmi
if [ "$(grep -c . edge/out.edge.qv)" = 11 ]; then  # FastK 1.2: 10 records and the header
  mkdir -p edge_fixed
  awk 'NR == 4 {print "0\t0\t-nan\t-nan"} 1' edge/out.edge.qv > edge_fixed/out.edge.qv
  awk -F'\t' -v OFS='\t' '$1 == 2 {$2 -= 22; $3 -= 22} $1 >= 2 {$1 += 1} 1' edge/out.edge_only.bed > edge_fixed/out.edge_only.bed
  echo "(edge: MerquryFK ran on FastK 1.2; its .qv and BED put as FastK 059ec64 makes them)"
  check edge_fixed mm_edge out.edge.qv out.edge_only.bed
else
  check edge mm_edge out.edge.qv out.edge_only.bed
fi
run k21 1 reads21 asm1.fa;        check k21 mm_k21 $one
echo "fail=$fail"
exit $fail
