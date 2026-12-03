#!/bin/bash
# FastK vs mmkt at full scale on real data: a HiFi read set and an assembly
# of the same sample. One LSF job; prints a PASS or DIFF line per check,
# TIME lines (wall seconds, peak memory) and "### overall rc=N" at the end.
#
#   bench/validate/real_reads.sh OUTDIR READS ASM [THREADS(7)]
#
#   reads   FastK and `mmkt compat count` (-k31 -t1 -TTHREADS), and the native
#           `mmkt count`: .hist bytes, .ktab stub and entries; Histex text
#           (7 modes) and Tabex text (whole table, a cutoff, -C, addresses),
#           every tool reading every tool's files
#   prof    the assembly and 2,000 sampled reads profiled against the reads
#           table (-p:TABLE), and the assembly's own profiles (-p):
#           Profex text, both tools on both tools' files
#   logex   Logex expressions over the reads and assembly tables
#   merge   Fastmerge of four tables (reads, assembly, chr1, chr2)
#   genome  bench/compare.sh on the assembly (k31, -T1 and -TTHREADS)
#   down    MerquryFK (-k: its plotting data, QV, completeness) and
#           GenomeScope 2.1 (on `Histex -G`) for each tool's reads table
#
# Needs ref/FASTK (FastK v1.2), target/release/mmkt (copied into OUTDIR
# first, so rebuilding during the job changes nothing), mmft, and the modules
# fastk/1.2-c1 (MerquryFK) and genomescope/2.1.0. FastK's and MerquryFK's
# temporary files go to node-local /tmp if it has 200 GB free, else to
# OUTDIR/tmp. If every check passes, the tables and profiles are deleted
# at the end; the logs and small text outputs stay.
#
#   bq -q yesterday -n 7 -m 100G -t 12h -J mmkt_real -- \
#     bench/validate/real_reads.sh bench/out/real READS.fa.gz ASM.fa.gz 7
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$1"; out=$(cd "$1" && pwd)
reads=$(readlink -f "$2"); asm=$(readlink -f "$3"); T=${4:-7}
F=$here/ref/FASTK                 # FastK v1.2, built from source
M=$here/bench/bin                 # FastK-named wrappers running `$MMKT compat`
mkdir -p "$out"/{bin,fk,mk,mn,cmp,down}
cp "$here/target/release/mmkt" "$out/bin/mmkt"
export MMKT=$out/bin/mmkt
avail=$(df -P -BG /tmp | awk 'NR==2 {sub("G","",$4); print $4}')
if [ "${avail:-0}" -ge 200 ]; then tmp=$(mktemp -d /tmp/mmkt-real.XXXXXX); else tmp=$out/tmp; mkdir -p "$tmp"; fi
trap 'rm -rf "$tmp"' EXIT
export TMPDIR=$tmp
fail=0
echo "host $(hostname), $T threads, temp $tmp (${avail}G free on /tmp)"
echo "reads $reads"; echo "asm   $asm"; echo "mmkt  $("$MMKT" --version)"

sect() { echo; echo "### $*  ($(date +%T))"; }
pass() { echo "PASS $*"; }
bad() { echo "DIFF $*"; fail=1; }

# hashn: md5 and byte count of stdin
hashn() {
  python3 -c '
import hashlib, sys
h, n = hashlib.md5(), 0
for b in iter(lambda: sys.stdin.buffer.read(1 << 22), b""):
    h.update(b); n += len(b)
print(h.hexdigest(), n)'
}

# timed LABEL CMD...: runs CMD, prints wall seconds and peak memory
timed() {
  local label=$1; shift
  /usr/bin/time -f "%e %M" -o "$out/cmp/$label.time" "$@" > "$out/cmp/$label.log" 2>&1
  local rc=$?
  read -r s kb < <(tail -1 "$out/cmp/$label.time")
  echo "TIME $label: ${s}s, $((kb / 1024)) MB peak, rc=$rc"
  [ $rc = 0 ] || { tail -5 "$out/cmp/$label.log"; }
  return $rc
}

# same LABEL CMD...: the stdout of every CMD (shell text) must be equal and not empty
same() {
  local label=$1; shift
  local ref="" c h rc
  for c in "$@"; do
    h=$(eval "$c" 2>>"$out/cmp/stderr.txt" | hashn); rc=$?
    [ $rc = 0 ] || { bad "$label: rc=$rc from: $c"; return; }
    if [ -z "$ref" ]; then ref=$h
    elif [ "$h" != "$ref" ]; then bad "$label: $c gives $h, the first gives $ref"; return; fi
  done
  [ "${ref#* }" != 0 ] || { bad "$label: no output"; return; }
  pass "$label (${ref#* } bytes, ${#@} ways)"
}

# entries ROOT: a table's entries, its parts concatenated without their headers
entries() {
  local n i
  n=$(python3 -c 'import struct, sys; print(struct.unpack("<4i", open(sys.argv[1], "rb").read(16))[1])' "$1.ktab")
  for i in $(seq 1 "$n"); do tail -c +13 "$(dirname "$1")/.$(basename "$1").ktab.$i"; done
}
# stub ROOT: the .ktab stub without its parts field (bytes 4-7)
stub() { head -c 4 "$1.ktab"; tail -c +9 "$1.ktab"; }

# tables LABEL ROOT...: .hist bytes (when present), stubs and entries equal
tables() {
  local label=$1 a=$2; shift 2
  local b
  for b in "$@"; do
    if [ -e "$a.hist" ]; then cmp -s "$a.hist" "$b.hist" && pass "$label hist $(basename "$b")" || bad "$label hist: $a.hist vs $b.hist"; fi
    if cmp -s "$a.ktab" "$b.ktab"; then pass "$label stub $(basename "$b")"
    elif cmp -s <(stub "$a") <(stub "$b"); then pass "$label stub $(basename "$b") (all but the number of parts)"
    else bad "$label stub: $a.ktab vs $b.ktab"; fi
  done
  local cmds=() r
  for r in "$a" "$@"; do cmds+=("entries $r"); done
  same "$label entries" "${cmds[@]}"
}

# ------------------------------------------------------------------ reads
sect "reads: count the reads (k31, all counts)"
timed fk_reads "$F/FastK" -k31 -t1 -T"$T" -P"$tmp" -N"$out/fk/reads" "$reads" || { echo "FastK failed: nothing to compare"; exit 1; }
timed mk_reads "$M/FastK" -k31 -t1 -T"$T" -N"$out/mk/reads" "$reads" || bad "mmkt compat count failed"
timed mn_reads "$MMKT" count -k 31 -t -T "$T" -o "$out/mn/reads" "$reads" || bad "mmkt count failed"
tables "reads" "$out/fk/reads" "$out/mk/reads" "$out/mn/reads"
fk=$out/fk/reads mk=$out/mk/reads mn=$out/mn/reads
for a in "-A" "" "-h1:32767 -A" "-k" "-G" "-h5:20" "-k -h2:100 -A"; do
  same "Histex [$a]" "$F/Histex $a $fk" "$M/Histex $a $fk" "$F/Histex $a $mk" "$M/Histex $a $mk" "$M/Histex $a $mn"
done
same "Tabex [-A] whole table" "$F/Tabex -A $fk" "$M/Tabex -A $fk" "$F/Tabex -A $mk" "$M/Tabex -A $mk" "$M/Tabex -A $mn"
same "Tabex [-t4 -A]" "$F/Tabex -t4 -A $fk" "$M/Tabex -t4 -A $mk"
same "Tabex [-C]" "$F/Tabex -C $fk" "$M/Tabex -C $mk" "$M/Tabex -C $mn"
n=$("$F/Tabex" "$fk" 0 | awk 'NR==1 {print $5}')
echo "reads table: $n entries"
addr="0-999 $((n / 2))-$((n / 2 + 500)) $((n - 20))-$((n - 1)) aaaaaaaaaaaa acgtacgtac cgcgcg ttttttt-tttttttttttt gggggggggggggggggggggggggggggga ccccccccccccccccccccccccccccccc"
# Tabex takes one address (or range) a run
each() { local x; for x in $addr; do "$@" "$x"; done; }
# with -A, an empty range's "Nothing found" goes to stdout in FastK and to
# stderr in mmkt (FK-16, deliberate), so that check takes both streams
each2() { local x; for x in $addr; do "$@" "$x" 2>&1; done; }
same "Tabex addresses" "each $F/Tabex $fk" "each $M/Tabex $fk" "each $F/Tabex $mk" "each $M/Tabex $mn"
same "Tabex -A addresses (stdout+stderr, FK-16)" "each2 $F/Tabex -A $fk" "each2 $M/Tabex -A $mk" "each2 $M/Tabex -A $mn"

# ------------------------------------------------------------------ profiles
sect "prof: profiles against the reads table, and of the assembly"
na=$(mmft names "$asm" | wc -l)
mmft sample -n 2000 --seed 7 -o "$out/sample.fa" "$reads"
ns=$(grep -c '>' "$out/sample.fa")
echo "assembly: $na sequences; sample: $ns reads"
for set in asm sample; do
  input=$asm; [ $set = sample ] && input=$out/sample.fa
  timed "fk_${set}_rel" "$F/FastK" -k31 -T"$T" -p:"$fk.ktab" -P"$tmp" -N"$out/fk/${set}_rel" "$input" || bad "FastK -p:TABLE $set failed"
  timed "mk_${set}_rel" "$M/FastK" -k31 -T"$T" -p:"$mk.ktab" -N"$out/mk/${set}_rel" "$input" || bad "mmkt -p:TABLE $set failed"
done
timed fk_asm_self "$F/FastK" -k31 -t1 -T"$T" -p -P"$tmp" -N"$out/fk/asm" "$asm" || bad "FastK -p asm failed"
timed mk_asm_self "$M/FastK" -k31 -t1 -T"$T" -p -N"$out/mk/asm" "$asm" || bad "mmkt -p asm failed"
tables "asm" "$out/fk/asm" "$out/mk/asm"
for p in asm_rel sample_rel asm; do
  modes=("-A -z" "-z" "-A")
  [ $p = sample_rel ] && modes+=("")
  for a in "${modes[@]}"; do
    f=$out/fk/$p m=$out/mk/$p
    same "Profex [$a] $p" "$F/Profex $a $f" "$M/Profex $a $f" "$F/Profex $a $m" "$M/Profex $a $m"
  done
  nn=$na; [ $p = sample_rel ] && nn=$ns
  r="$nn 1-$((nn < 3 ? nn : 3))"
  same "Profex [report] $p, reads $r" "$F/Profex $out/fk/$p $r" "$M/Profex $out/mk/$p $r"
done

# ------------------------------------------------------------------ Logex
sect "logex: expressions over the reads (A) and assembly (B) tables"
for t in fk mk; do
  L=$F; [ $t = mk ] && L=$M
  timed "${t}_logex" "$L/Logex" -T"$T" -h \
    "$out/$t/lx_both=A&.B" "$out/$t/lx_asm_only=B-A" "$out/$t/lx_solid=A[4-]" "$out/$t/lx_sum=A|+B" \
    "$out/fk/reads" "$out/fk/asm" || bad "$t Logex failed"
  timed "${t}_logex_h" "$L/Logex" -T"$T" -h2:100 "$out/$t/lx_cn=A&+B[2-]" "$out/fk/reads" "$out/fk/asm" || bad "$t Logex -h2:100 failed"
done
for x in both asm_only solid sum cn; do tables "Logex $x" "$out/fk/lx_$x" "$out/mk/lx_$x"; done

# ------------------------------------------------------------------ Fastmerge
sect "merge: Fastmerge of the reads, assembly, chr1 and chr2 tables"
for c in chr1 chr2; do
  "$F/FastK" -k31 -t1 -T"$T" -P"$tmp" -N"$out/fk/$c" "$here/bench/data/$c.fa" || bad "FastK $c failed"
done
srcs="$out/fk/reads $out/fk/asm $out/fk/chr1 $out/fk/chr2"
timed fk_merge "$F/Fastmerge" -ht -T"$T" -P"$tmp" "$out/fk/merged" $srcs || bad "FastK Fastmerge failed"
timed mk_merge "$M/Fastmerge" -ht -T"$T" "$out/mk/merged" $srcs || bad "mmkt Fastmerge failed"
tables "merge" "$out/fk/merged" "$out/mk/merged"

# ------------------------------------------------------------------ the assembly through compare.sh
sect "genome: bench/compare.sh on the assembly"
"$here/bench/compare.sh" "$out/genome" 31 "1 $T" "$asm" || fail=1

# ------------------------------------------------------------------ downstream tools
sect "down: MerquryFK and GenomeScope on each tool's reads table"
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
module load fastk/1.2-c1
for t in fk mk; do
  mkdir -p "$out/down/$t"
  ( cd "$out/down/$t" && timed "${t}_merqury" MerquryFK -k -T"$T" -P"$tmp" "$out/$t/reads" "$asm" mq ) || echo "NOTE MerquryFK on $t's table: rc=$?"
done
module unload fastk/1.2-c1
module load genomescope/2.1.0
"$F/Histex" -G "$out/fk/reads" > "$out/down/fk/reads.histo"
"$M/Histex" -G "$out/mk/reads" > "$out/down/mk/reads.histo"
for t in fk mk; do
  ( cd "$out/down/$t" && timed "${t}_genomescope" genomescope.R --input reads.histo --output gs --ploidy 2 --kmer_length 31 --name_prefix gs --json_report ) \
    || echo "NOTE GenomeScope on $t: rc=$?"
done
# every MerquryFK and GenomeScope output that is not an image or a log
nf=0
while IFS= read -r f; do
  nf=$((nf + 1))
  cmp -s "$out/down/fk/$f" "$out/down/mk/$f" || bad "downstream file $f differs"
done < <(cd "$out/down/fk" && find . -type f ! -name '*.png' ! -name '*.pdf' ! -name '*.log' ! -name '*.time' ! -name '*.ktab' ! -name '.*' | sort)
missing=$(diff <(cd "$out/down/fk" && find . -type f | sort) <(cd "$out/down/mk" && find . -type f | sort))
[ -z "$missing" ] || bad "downstream outputs differ in which files exist: $missing"
[ "$nf" -gt 0 ] && pass "downstream: $nf MerquryFK and GenomeScope text files identical" || bad "downstream: no files to compare"
for f in "$out"/down/fk/*.qv "$out"/down/fk/*.completeness.stats "$out"/down/fk/gs/gs_summary.txt; do
  [ -e "$f" ] && { echo "--- $(basename "$f") (FastK's table; mmkt's is identical if no DIFF above)"; head -20 "$f"; }
done

echo
echo "### overall rc=$fail  ($(date +%T))"
if [ $fail = 0 ]; then
  find "$out" \( -name '*.ktab' -o -name '.*.ktab.*' -o -name '*.prof' -o -name '.*.pidx.*' -o -name '.*.prof.*' \) -delete
  rm -rf "$out/bin" "$out/sample.fa" "$out/genome/tmp"
  echo "tables and profiles deleted; logs and text outputs kept in $out"
fi
exit $fail
