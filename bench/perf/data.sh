#!/bin/bash
# Benchmark inputs for the performance work (reports/perf_scope.pdf), in
# bench/data/real: FastK-layout k31 tables of the ddMalSylv1 HiFi reads
# (888 M entries) and hap1 assembly (370 M), 8 parts each, readable by
# FastK and mmkt, plus the 2,000-read sample the validation job profiles.
#
#   bq -q yesterday -n 7 -m 90G -t 2h -J mmkt_data -- bench/perf/data.sh MMKT_BINARY
#
# MMKT_BINARY: an mmkt build (copied first, so rebuilding meanwhile changes
# nothing). The tables are equal to FastK's (bench/validate/real_reads.sh).
set -euo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
out=$here/bench/data/real
mkdir -p "$out"
w=$(mktemp -d /tmp/mmkt-data.XXXXXX); trap 'rm -rf "$w"' EXIT
cp "$1" "$w/mmkt"
reads=$(readlink -f "$(tol -p ddMalSylv1)/genomic_data/ddMalSylv1/pacbio/fasta/m84047_250109_115558_s1.ccs.bc2026.trim.fasta.gz")
asm=$(tol -f ddMalSylv1 hap1)
echo "host $(hostname); reads $reads; asm $asm; mmkt $("$w/mmkt" --version)"
ln -sf "$reads" "$out/reads.fa.gz"
ln -sf "$asm" "$out/asm.fa.gz"
mmft sample -n 2000 --seed 7 -o "$out/sample2k.fa" "$reads"
/usr/bin/time -f "TIME asm %e s %M KB" "$w/mmkt" compat count -k31 -t1 -T8 -M12 -N"$out/asm" "$asm"
/usr/bin/time -f "TIME reads %e s %M KB" "$w/mmkt" compat count -k31 -t1 -T8 -M32 -N"$out/reads" "$reads"
ls -la "$out"
