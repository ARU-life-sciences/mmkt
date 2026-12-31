# FastK bug reproductions

Reproductions for the FastK bugs listed in `notes/fastk_review.md` (FK-01..FK-50), written so
that each can be pasted into a GitHub issue on https://github.com/thegenemyers/FASTK.

**FastK version tested:** thegenemyers/FASTK commit `0e24fb4` (v1.2), built with its Makefile on
x86_64 Linux (Ubuntu 22.04, gcc 11.4).

**How to run a block.** Each block is self-contained bash: it makes a fresh directory with
`mktemp -d`, writes its inputs there, runs the FastK tools (they must be on `PATH`) and prints what
shows the bug. Every tool that takes a temporary directory gets `-P"$d"`. The files stay in `$d` for
inspection (`rm -rf "$d"` afterwards), except FK-43, which deletes its 2.6 GB at the end. The
destructive cases (FK-01, FK-07, FK-14b, FK-14d) only touch files the block made in `$d`. A few
blocks need Python 3.9 or later (seeded random inputs), FK-19, FK-36 and FK-41 use `valgrind`
for one extra line, and FK-44 and FK-45 need `samtools`.

**How the outputs were captured.** Each "Observed" block is the verbatim output of running the
block with `bash repro.sh` against the 0e24fb4 binaries, with the temporary directory written as
`$d`. Because the blocks ran as a script, bash reports crashes as
`repro.sh: line N: PID Segmentation fault ...`; an interactive shell prints these differently.
FK-30 and FK-43 were run on a compute node with a local ext4 `/tmp`; the rest ran on a Lustre
file system.

**Upstream check** (all issues and PRs of thegenemyers/FASTK, open and closed, on 2026-12-03).
Two of the bugs below are already reported: FK-06 (issue #22) and FK-38 (issue #15). Several others
are related to existing issues, as noted in each entry.

## Summary

| FK | bug | reproduced | suggest an issue | upstream |
|----|-----|------------|------------------|----------|
| FK-01 | Mixed input types delete the user's .gz inputs | yes | yes | none |
| FK-02 | Decompressed .gz copy left in -P; overwrites a same-named file | yes | yes | related: #15, #2 |
| FK-03 | FASTQ with `+name` lines mis-split between threads | yes | yes | none |
| FK-04 | FASTA without a final newline | yes | yes | none |
| FK-05 | Hang with T+1..1.5T gzipped inputs | yes | yes | none |
| FK-06 | Segfault on input with no k-mers; empty-file message | yes | comment on #22 | **#22** |
| FK-07 | Failed run deletes an earlier run's outputs | yes | yes | none |
| FK-08 (= FK-40) | Logex spins at its overwrite prompt when stdin is at EOF | yes | yes | none |
| FK-09 | Logex segfaults when the output directory is missing | yes | yes | none |
| FK-10 | CRLF: `\r` read as a base | yes | yes | none |
| FK-11 | Upper-case extensions refused; type from name only | yes | yes (bug) + feature request | related: #20, #1 |
| FK-12 | -P refuses `..` and dot-name paths | yes | yes | none |
| FK-13 | Missing output directory found only at the end | yes (ends in a segfault, not exit 1) | yes | none |
| FK-13b (new) | Clean_Exit frees the input partition twice (segfault) | yes | yes | none |
| FK-14a | Clean_Exit calls Fastrm from PATH | yes | yes (low) | none |
| FK-14b | Unquoted rm -f: a space in -N deletes other files | yes | yes | none |
| FK-14c | Scratch files left when killed | yes | yes | none |
| FK-14d | Failing run deletes another run's scratch | yes | yes | related: #15 |
| FK-15 | Multi-line FASTQ silently misparsed | yes | yes | none |
| FK-16 | `Tabex -A` on an empty table writes a message to stdout | yes | yes (low) | none |
| FK-17 | 32-bit read ids and profile lengths | no (code only) | no (mention in FK-42a) | none |
| FK-18 | No magic number or size check in .hist | partly | yes (low) | none |
| FK-19 | Bytes >= 0x80 index arrays negatively | partly (valgrind only) | yes (low) | none |
| FK-20 | `-v` prints peak memory as 0MB | yes | yes (low) | none |
| FK-21 | .hist created executable | yes | yes (low) | none |
| FK-22 | Odd -N values | yes | yes (low) | none |
| FK-23 | Fails in a read-only working directory | yes (worse than noted) | yes | related: #27 |
| FK-24 | Fastmerge: sum of exactly 32767 missing from instances | yes | yes | none |
| FK-25a | Profex prints `(null)` for zero reads | yes (edited file) | no (note only) | none |
| FK-25b | `Profex -1` format-string segfault | yes | yes | none |
| FK-26 | Tabex DNA addresses not canonicalised | yes | yes (bug or feature) | none |
| FK-27 | Homopolymer compression is case-sensitive | yes | yes | none |
| FK-28 | BAM/SAM semantics | n/a | no | none |
| FK-29 | Histex output conventions | n/a | no | none |
| FK-30 | Unchecked and short writes | yes | yes | related: PR #11 |
| FK-31 | Logex parts per thread; "refer ta" typo | typo: yes | typos: one small issue | none |
| FK-32 | Defaults and resource use | n/a | no | none |
| FK-33 | Fastmerge drops k-mers before the pivot prefix | yes | yes | none |
| FK-34 | Fastmerge with 2-3 sources: unsorted, duplicates | yes | yes | none |
| FK-35 | `-p` loses profiles of trailing reads without k-mers | yes | yes | none |
| FK-36 | `-p:TABLE` buffer overflow, wrong/impossible values | yes | yes | none |
| FK-37 | Tabex lookups in the last bucket print wrong k-mers | yes | yes | none |
| FK-38 | Logex -T>1 crashes with an empty table | partly (crash yes; wrong output not seen) | comment on #15 | **#15** |
| FK-39 | Logex segfault on `#(...)` with a filter | yes | yes | none |
| FK-40 | Same as FK-08 | yes | see FK-08 | none |
| FK-41 | Empty Logex filter uses an uninitialised range | yes | yes (low) | none |
| FK-42a | Integer options and indices wrap at 2^32 | yes | yes | none |
| FK-42b | Logex segfaults when out of file descriptors | yes | yes | none |
| FK-43 | Table parts over 2 GiB lose 4,087 bytes | yes | yes | none |
| FK-44 | Valid SAM records stop FastK; SAM N counts as `a` | yes | yes | none |
| FK-45 | CRAM: <= 8 containers fail, 3.1/2.1 and a missing reference crash, 0x900 records counted | yes | yes (one or three) | none |
| FK-48 | An empty FASTA record takes the next header line as sequence | yes | no: fixed after 1.2 | fixed in 059ec64 |
| FK-49 | No build from a fresh clone since 003fa0d (htscodecs missing) | yes (13b5f7e) | posted | **#38** |
| FK-50 | Before 64572b9 (2021-04-02), k-mers split over consecutive table entries | yes (0c9c0d7) | no: fixed before 1.0 | fixed in 64572b9 |

---

## FK-01: FastK deletes the user's .gz input files when the inputs are of mixed type

**Suggested title:** FastK deletes the user's .gz inputs when given inputs of mixed type

When FastK is given three or more input files (or at least T/2 of them), gzipped inputs are read
in place (`gz_ok` is true, io.c:2319) and their `File_Object` records `zipd = 1` with the path of
the user's original `.gz` file. If FastK then stops with "All files must be of the same type" (or
an IO-buffer allocation failure), it calls `Free_Gunzips` (io.c:2328, 2392, 2438, 2529) only
`if (gz_ok)`, and `Free_Gunzips` unlinks every file with `zipd` set (io.c:269-276), which here are
the user's inputs. The condition is inverted: the temporary decompressed copies (made when `gz_ok`
is false) are the ones to remove. A realistic trigger is `FastK reads1.fq.gz reads2.fq.gz asm.fa.gz`.
Suggested fix: call `Free_Gunzips` only when `!gz_ok`, and never unlink a path given on the
command line.

```bash
d=$(mktemp -d); cd "$d"
printf '@r1\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' | gzip > a.fq.gz
cp a.fq.gz b.fq.gz
printf '>s\nCGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGT\n' > c.fa
ls
FastK -k21 -T1 -P"$d" a.fq.gz b.fq.gz c.fa; echo "exit $?"
ls
```

Observed (both `.gz` inputs are gone):

```
a.fq.gz
b.fq.gz
c.fa

FastK: All files must be of the same type

*** Error Exit 1 ***
exit 1
c.fa
```

Expected: the same error and exit status, with `a.fq.gz`, `b.fq.gz` and `c.fa` all still present.

Reproduced: **yes**. Upstream: none.

---

## FK-02: a single gzipped input is decompressed into -P and never removed

**Suggested title:** Gzipped input decompressed into -P is never removed and overwrites a same-named file

With one or two input files and `-T` more than twice that (for example one `.gz` at the default
`-T4`; `gz_ok` is false, io.c:2319), FastK runs
`system("gunzip -c path >SORT_PATH/root.fq")` (io.c:183-195) and then sets `zipd = 0`, so
`Free_File` (io.c:260-267) never unlinks the copy, on success or failure. With the default
`-P $TMPDIR` every `FastK reads.fq.gz` leaves the whole decompressed read set in `/tmp`. The
copy's name depends only on the input's base name, so it silently overwrites a file of that name
in the `-P` directory, and two concurrent runs on `s1/reads.fq.gz` and `s2/reads.fq.gz` with the
same `-P` write the same file (wrong counts with no error; from reading the code). The shell
command quotes nothing and its exit status is not checked. Suggested fix: decompress into a
unique `mkstemp`/`mkdtemp` name, check the command's status, and unlink the copy on every exit
path (or stream the gzip data, as is done when there are enough files).

```bash
d=$(mktemp -d); cd "$d"; mkdir scratch
printf '@r1\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' | gzip > r.fq.gz
# 1. a single .gz input at the default -T4: its decompressed copy stays in the -P dir
FastK -k21 -t1 -P"$d/scratch" r.fq.gz; echo "exit $?"
ls -A scratch
# 2. the copy is named <root>.fq in -P, so it overwrites a file of that name
echo "my precious file" > r.fq
FastK -k21 -t1 -P"$d" r.fq.gz; echo "exit $?"
head -2 r.fq
```

Observed (`r.fq` left in `scratch/`; the user's `r.fq` replaced by the reads):

```
  Even split not possible, dividing into 1 parts (1.6 x request)
exit 0
r.fq
  Even split not possible, dividing into 1 parts (1.6 x request)
exit 0
@r1
CAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA
```

Expected: `scratch/` empty after the first run, and `head -2 r.fq` printing `my precious file`.

Reproduced: **yes**. Upstream: related to #15 (open; it mentions decompressed files left behind,
and the reply says cleanup was added for abnormal exits; the copy is still left after a normal
exit at 0e24fb4) and #2 (closed; gunzip of a symlink).

---

## FK-03: plain FASTQ with `+name` separator lines is mis-split between threads

**Suggested title:** Uncompressed FASTQ with '+name' separator lines is mis-parsed at -T>1 (counts depend on -T)

To split one uncompressed FASTQ between threads FastK seeks to a byte offset and takes the first
line starting with `@` as a record start, rejecting it only if the previous line was exactly `+`
or empty (`fast_nearest`, io.c:440-506, line 465). When the separator line repeats the read name
(`+SRR...`, as `fastq-dump` writes by default) and a quality line starts with `@` (Phred 31), the
quality line is taken as a header and the 4-line state machine stays out of phase for the rest of
that thread's part. Gzipped FASTQ and FASTA are not affected. Suggested fix: when resynchronising,
check four consecutive lines (`@`, sequence, `+`, quality of the same length as the sequence)
rather than one character.

```bash
d=$(mktemp -d); cd "$d"
# 2,000 reads of 150 bp; the '+' line repeats the read name (as fastq-dump writes it)
# and every quality line starts with '@' (Phred 31)
python3 - <<'EOF'
import random
r = random.Random(3)
with open('srr.fq', 'w') as f:
    for i in range(1, 2001):
        s = ''.join(r.choice('ACGT') for _ in range(150))
        q = '@' + ''.join(r.choice('5?@ABCDEFGHI') for _ in range(149))
        f.write(f'@SRR000001.{i} {i} length=150\n{s}\n+SRR000001.{i} {i} length=150\n{q}\n')
EOF
for T in 1 2 3 4; do
  FastK -k21 -T$T -P"$d" -Nsrr srr.fq 2>/dev/null
  echo "-T$T: $(Histex srr | grep Input)"
done
```

Observed:

```
-T1:   Input: 260,000 unique 21-mers
-T2:   Input: 130,910 unique 21-mers
-T3:   Input: 87,360 unique 21-mers
-T4:   Input: 87,360 unique 21-mers
```

Expected: `260,000 unique 21-mers` at every `-T` (2,000 random reads of 150 bp, 130 21-mers each).

Reproduced: **yes**. Upstream: none.

---

## FK-04: FASTA without a final newline

**Suggested title:** FASTA without a final newline: last record dropped, or fused with the next file's first record

A file that ends inside a sequence line leaves the parser in state ASEQ, and the read is closed
only `if (state == AEOL)` (io.c:738), so the last record is never ended. With one file it is
dropped; with several files the line length is not reset between files (io.c:633-745), so the
unterminated last record of one file and the first record of the next become one read, adding
k-1 k-mers that are in neither sequence. Many writers omit the final newline. Suggested fix: close
an open record at end of file in any sequence state, and reset the parser state per file.

```bash
d=$(mktemp -d); cd "$d"
# two 40 bp records, no newline at the end of the file
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n>b\nCGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGT' > nonl.fa
printf '>c\nGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACC\n' > second.fa
{ cat nonl.fa; echo; } > nl.fa                     # the same with a final newline
plens() { Profex -A "$1" | awk '/^Read/{if (NR > 1) printf "%d ", n; n = 0; next} {n++} END {print n}'; }
for f in nl nonl; do
  FastK -k21 -T1 -t1 -p -P"$d" -N$f $f.fa 2>/dev/null
  echo "$f.fa: $(Tabex $f | head -1); profile lengths: $(plens $f)"
done
FastK -k21 -T1 -t1 -p -P"$d" -Ntwo nonl.fa second.fa 2>/dev/null
echo "nonl.fa second.fa: $(Tabex two | head -1); profile lengths: $(plens two)"
```

Observed:

```
nl.fa: Opening 21-mer table with 40 entries; profile lengths: 20 20
nonl.fa: Opening 21-mer table with 20 entries; profile lengths: 20
nonl.fa second.fa: Opening 21-mer table with 80 entries; profile lengths: 20 60
```

Expected: `nonl.fa` gives 40 entries and profile lengths `20 20`, as `nl.fa` does; the two files
together give 60 entries and profile lengths `20 20 20`.

Reproduced: **yes**. Upstream: none.

---

## FK-05: FastK hangs when the number of gzipped inputs is in (T, 1.5T]

**Suggested title:** FastK hangs (heap overflow in Partition_Input) when given between T+1 and 1.5T gzipped files

`parm` has `NTHREADS` entries (io.c:2294), but when `nfiles <= 1.5*NTHREADS` the code sets
`ITHREADS = nfiles` and writes `parm[t]` for `t < ITHREADS` (io.c:2374-2392), past the end of the
array. valgrind reports `Invalid write of size 8` in `Partition_Input` (checked with 3 files at
`-T2`); without valgrind the process spins at 100% CPU after "Even split not possible". Affected:
3 files at `-T2`, 5 or 6 at `-T4`, 9-12 at `-T8`. The killed run also leaves its scratch files.
Suggested fix: size `parm` by `max(NTHREADS, nfiles)`, or cap `ITHREADS` at `NTHREADS`.

```bash
d=$(mktemp -d); cd "$d"; mkdir scratch
printf '@r1\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' | gzip > a.fq.gz
for n in 2 3 4 5; do
  timeout 20 FastK -k21 -T2 -t1 -P"$d/scratch" -Ng$n $(yes a.fq.gz | head -$n) 2>/dev/null
  echo "$n .gz files at -T2: exit $?"
done
ls -A scratch
```

Observed (exit 124 is `timeout` killing the hung run):

```
2 .gz files at -T2: exit 0
3 .gz files at -T2: exit 124
4 .gz files at -T2: exit 0
5 .gz files at -T2: exit 0
g3.0.T0
g3.0.T1
g3.0.T2
```

Expected: exit 0 for every count, and `scratch/` empty.

Reproduced: **yes**. Upstream: none.

---

## FK-06: input with no valid k-mer crashes FastK; an empty file gives a nonsense message

**Suggested title:** Segfault on input with no k-mers; empty input reports "Cannot open N files simultaneously"

An input in which no read has a valid k-mer (all N, or all reads shorter than k) makes FastK
segfault after "Even split not possible" (crash site not located). An empty file gives a garbage
partition count: `gsize`/`ratio` from an empty first block (FastK.c:419-429) produce an absurd
`NPARTS`, reported as "Cannot open 768614343 files simultaneously". One all-N window or one tiny
contig is enough to kill a pipeline that runs FastK per region. Suggested fix: detect "no k-mers"
after the first block and write valid empty outputs (or exit with a clear message); reject an
empty input before computing `NPARTS`.

```bash
d=$(mktemp -d); cd "$d"
printf '>n\n%s\n' "$(printf 'N%.0s' $(seq 100))" > onlyN.fa    # 100 Ns
printf '>a\nACGTACGT\n>b\nACG\n' > short.fa                     # reads shorter than k
: > empty.fa
for f in onlyN short empty; do
  echo "== $f.fa"; FastK -k21 -T1 -t1 -P"$d" -N$f $f.fa; echo "exit $?"
done
```

Observed:

```
== onlyN.fa
  Even split not possible, dividing into 1 parts (2.0 x request)
repro.sh: line 5: 3123992 Segmentation fault      FastK -k21 -T1 -t1 -P"$d" -N$f $f.fa
exit 139
== short.fa

FastK: Warming Sequences are on average smaller than 1.5x k-mer size!
repro.sh: line 5: 3124055 Segmentation fault      FastK -k21 -T1 -t1 -P"$d" -N$f $f.fa
exit 139
== empty.fa

FastK: Cannot open 768614343 files simultaneously

*** Error Exit 1 ***
exit 1
```

Expected: exit 0 with empty `.hist`/`.ktab` (or a clear "no k-mers in input" error), and a clear
"input is empty" message for `empty.fa`.

Reproduced: **yes**. Upstream: **duplicate of #22** (open: "FastK: Segmentation fault with small
data", a 4 bp read at k=40). The all-N case and the empty-file message could be added there as a
comment rather than a new issue.

---

## FK-07: a failed run deletes an earlier run's good outputs

**Suggested title:** A failed run deletes the outputs of an earlier successful run with the same -N

`Clean_Exit` (FastK.c:181-221) runs `rm -f PATH/ROOT.hist PATH/ROOT.ktab PATH/ROOT.prof` and the
hidden parts on almost every error, including argument errors found late (k < 5 is checked only in
split.c:769, after the input has been read). Re-running with a wrong option therefore deletes the
tables a previous run made, and pipelines that skip work when `ROOT.ktab` exists lose their cache.
Suggested fix: validate all arguments before any I/O; on error remove only files this run created
(write outputs under temporary names and rename them at the end).

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > in.fa
FastK -k21 -T1 -t1 -p -P"$d" -Ngood in.fa; ls -A
FastK -k3  -T1 -t1    -P"$d" -Ngood in.fa; echo "exit $?"     # a mistyped re-run
ls -A
```

Observed:

```
  Even split not possible, dividing into 1 parts (1.6 x request)
good.hist
good.ktab
.good.ktab.1
.good.pidx.1
good.prof
.good.prof.1
in.fa

FastK: K-mer must be at least 5

*** Error Exit 1 ***
exit 1
in.fa
```

Expected: the error, with `good.hist`, `good.ktab`, `good.prof` and their parts still present.

Reproduced: **yes**. Upstream: none.

---

## FK-08 (= FK-40): Logex spins forever at its overwrite prompt when stdin is at EOF

**Suggested title:** Logex loops at 100% CPU on "Output table ... already exists, continue?" when stdin is at EOF

When an output table exists, Logex asks on stdin whether to continue and reads with
`while ((x = getc(stdin)) != '\n')` (Logex.c:1332-1345), which never sees `'\n'` at end of file, so
it loops forever. Batch jobs (LSF, SLURM, cron) have stdin at `/dev/null`, so a re-run hangs instead
of failing. FK-40 in the review is the same bug. Suggested fix: treat EOF as "no" and exit non-zero,
or do not prompt (overwrite as FastK and Histex do, or add a no-clobber option).

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > a.fa
printf '>b\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGAAA\n' > b.fa
FastK -k21 -T1 -t1 -P"$d" -NtA a.fa 2>/dev/null; FastK -k21 -T1 -t1 -P"$d" -NtB b.fa 2>/dev/null
Logex 'tAB=A&.B' tA tB; echo "first run: exit $?"
TIMEFORMAT='CPU: %U s user in %R s'
time timeout 10 Logex 'tAB=A&.B' tA tB < /dev/null; echo "second run, stdin at EOF: exit $?"
```

Observed (`timeout` kills it after 10 s, all of it user CPU):

```
first run: exit 0
Output table ./tAB.ktab already exists, continue? CPU: 9.340 s user in 10.005 s
second run, stdin at EOF: exit 124
```

Expected: the second run ends at once, with an error (or by overwriting).

Reproduced: **yes**. Upstream: none.

---

## FK-09: Logex segfaults when the output directory does not exist

**Suggested title:** Logex segfaults when an output path's directory does not exist

The per-thread part files are opened with `fopen` and the result is not checked (Logex.c:1437-1440;
also the stub at 1509 and the histogram at 1545), so a missing directory crashes Logex, in table and
in `-H` mode. Suggested fix: check every `fopen`/`open` and report the path and `strerror(errno)`;
ideally check output directories before starting.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > a.fa
printf '>b\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGAAA\n' > b.fa
FastK -k21 -T1 -t1 -P"$d" -NtA a.fa 2>/dev/null; FastK -k21 -T1 -t1 -P"$d" -NtB b.fa 2>/dev/null
Logex 'nodir/x=A&.B' tA tB; echo "exit $?"
Logex -H 'nodir/x=A&.B' tA tB; echo "exit $?"
```

Observed:

```
repro.sh: line 5: 3133612 Segmentation fault      Logex 'nodir/x=A&.B' tA tB
exit 139
repro.sh: line 6: 3133616 Segmentation fault      Logex -H 'nodir/x=A&.B' tA tB
exit 139
```

Expected: an error such as `Logex: Cannot create nodir/x.ktab: No such file or directory`, exit 1.

Reproduced: **yes**. Upstream: none.

---

## FK-10: CRLF line endings

**Suggested title:** CRLF line endings: '\r' is read as a sequence character

The FASTA/FASTQ sequence states add every byte except `'\n'` (io.c:713-736), so with Windows line
endings each `'\r'` becomes a non-ACGT base: the k-1 k-mers spanning every line break are lost and
each profile gets one extra position per line. (Tested on FASTA; FASTQ goes through the same states.)
Suggested fix: drop a `'\r'` that comes right before `'\n'`.

```bash
d=$(mktemp -d); cd "$d"
# record a is 2 x 30 bp lines, record b one 40 bp line; CRLF line ends
printf '>a\r\nCAGATTTTCATATTATGCAGAAAATCTACT\r\nCGAGTCGGTTATCTTCGGATACTGTATAGT\r\n>b\r\nGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACC\r\n' > crlf.fa
tr -d '\r' < crlf.fa > lf.fa
plens() { Profex -A "$1" | awk '/^Read/{if (NR > 1) printf "%d ", n; n = 0; next} {n++} END {print n}'; }
for f in lf crlf; do
  FastK -k21 -T1 -t1 -p -P"$d" -N$f $f.fa 2>/dev/null
  echo "$f.fa: $(Tabex $f | head -1); profile lengths: $(plens $f)"
done
```

Observed:

```
lf.fa: Opening 21-mer table with 60 entries; profile lengths: 40 20
crlf.fa: Opening 21-mer table with 40 entries; profile lengths: 42 21
```

Expected: `crlf.fa` gives the same as `lf.fa`: 60 entries, profile lengths `40 20`.

Reproduced: **yes** (FASTA). Upstream: none.

---

## FK-11: upper-case extensions are refused; the type comes from the file name only

**Suggested title:** Upper-case file extensions (.FA, .FASTQ.GZ) are refused

`Fetch_File` (io.c:137-163) strips a known suffix case-insensitively (via `Root`) but then opens
`root` + the lower-case suffix, so `UPPER.FA` is looked up as `UPPER.fa` and refused; the same
happens to `R.FASTQ.GZ` (checked separately: same message). That part is a bug. The rest of the entry is a feature
request: the
input type is decided only by the name, so `.fna`, `.fas`, `.fsa`, files without an extension and
`/dev/stdin` (or process substitution) are refused, and a misnamed gzip file is read as text
(issue #20). Suggested fix: open the name as given; optionally detect the format from the first
bytes (`>`, `@`, gzip magic).

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
cp x.fa x.fna; cp x.fa UPPER.FA; cp x.fa noext
for f in x.fa x.fna UPPER.FA noext; do
  FastK -k21 -T1 -P"$d" -Nout $f 2>&1 | grep -v 'Even split'; echo "$f: exit ${PIPESTATUS[0]}"
done
cat x.fa | FastK -k21 -T1 -P"$d" -Nout /dev/stdin; echo "/dev/stdin: exit $?"
```

Observed:

```
x.fa: exit 0

FastK: Cannot open x.fna as a .cram|[bs]am|f{ast}[aq][.gz]|db|dam file

*** Error Exit 1 ***
x.fna: exit 1

FastK: Cannot open UPPER.FA as a .cram|[bs]am|f{ast}[aq][.gz]|db|dam file

*** Error Exit 1 ***
UPPER.FA: exit 1

FastK: Cannot open noext as a .cram|[bs]am|f{ast}[aq][.gz]|db|dam file

*** Error Exit 1 ***
noext: exit 1

FastK: Cannot open /dev/stdin as a .cram|[bs]am|f{ast}[aq][.gz]|db|dam file

*** Error Exit 1 ***
/dev/stdin: exit 1
```

Expected: `UPPER.FA` accepted (exit 0). Accepting `x.fna`, `noext` and `/dev/stdin` would be a
feature.

Reproduced: **yes**. Upstream: related to #20 (open; misnamed gzip input segfaults, which content
detection would also fix) and #1 (closed; an earlier `.fa` suffix-table typo).

---

## FK-12: -P refuses relative paths starting with `..` or a dot-name

**Suggested title:** -P rejects relative paths that start with '..' or '.name' (". not followed by /")

The `-P` handling (FastK.c:364-375; the same code in Fastmerge.c:550-558) treats a leading `.` as
either `./` or `.` alone and rejects anything else, so `-P..`, `-P../tmp` and `-P.cache` fail.
Suggested fix: only special-case `.` and `./`; prepend the cwd to every other relative path.

```bash
d=$(mktemp -d); cd "$d"
mkdir -p sub/.hidden scratch; cd sub
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -P.. x.fa; echo "-P..: exit $?"
FastK -k21 -T1 -P../scratch x.fa; echo "-P../scratch: exit $?"
FastK -k21 -T1 -P.hidden x.fa; echo "-P.hidden: exit $?"
```

Observed:

```

FastK: -P option: . not followed by /
-P..: exit 1

FastK: -P option: . not followed by /
-P../scratch: exit 1

FastK: -P option: . not followed by /
-P.hidden: exit 1
```

Expected: all three accepted (exit 0).

Reproduced: **yes**. Upstream: none.

---

## FK-13: a missing output directory is found only at the end, with a misleading message

**Suggested title:** Missing output directory is detected only after all the work, as "Enough disk space?"

The `.hist` is opened at the very end of counting (count.c:1891-1909); the `open` result is not
checked and only the last `write` is, so a missing `-N` directory is reported after all the work as
`Cannot write to nodir/out.hist.  Enough disk space?`. On a read set this loses hours. Suggested
fix: check that the output directory exists and is writable before reading input, and report the
real error (`strerror(errno)`). The same run then crashes in `Clean_Exit`; that is a separate bug
(FK-13b below). The notes saw exit 1 here because `Fastrm` was not on `PATH` (FK-14a makes
`Clean_Exit` stop early); with FastK installed normally the run ends in a segfault.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -t1 -p -P"$d" -Nnodir/out x.fa; echo "exit $?"
```

Observed:

```
  Even split not possible, dividing into 1 parts (1.6 x request)
FastK: Cannot write to nodir/out.hist.  Enough disk space?

*** Error Exit 1 ***
repro.sh: line 3: 3134197 Segmentation fault      FastK -k21 -T1 -t1 -p -P"$d" -Nnodir/out x.fa
exit 139
```

Expected: an immediate `Cannot create nodir/out.hist: No such file or directory`, exit 1.

Reproduced: **yes**, with a segfault after the message (exit 139) where the notes had exit 1.
Upstream: none.

---

## FK-13b (new): any error after input partitioning segfaults in Clean_Exit

**Suggested title:** Errors after the input partition is freed crash in Clean_Exit (IOPACK freed twice)

`main` frees the input partition with `Free_Input_Partition(io)` (FastK.c:508) but leaves the global
`IOPACK` pointing at it, and `Clean_Exit` frees it again (FastK.c:213-214). Every error raised
during sorting, table merging or profile merging (a missing output directory, a scratch file
deleted by another run, a full disk) therefore ends in a segfault (exit 139) instead of exit 1,
after the cleanup commands have run. valgrind on the FK-13 block confirms it: `Invalid read of size 4`
in `Free_Input_Partition`, called from `Clean_Exit` (from `Sorting`), on a block freed in `main`.
This is not in the review notes; it was found while reproducing FK-13. Suggested fix: set
`IOPACK = NULL` after line 508.

The FK-13 block above shows it (`Segmentation fault`, exit 139, after `*** Error Exit 1 ***`), and
so does the first run in FK-14d below.

Expected: exit 1 after the error message.

Reproduced: **yes** (seen in FK-13 and FK-14d). Upstream: none.

---

## FK-14a: Clean_Exit calls Fastrm by its bare name

**Suggested title:** Clean_Exit runs "Fastrm" from PATH: "Fastrm: not found" and "Could not clean up !" when FastK is run by path

`Clean_Exit` runs `Fastrm -f SORT_PATH/ROOT.U*.ktab` through `system()` (FastK.c:206-208), relying
on `PATH`. When FastK is run by its full path (a common install pattern), the shell cannot find
`Fastrm`, the error is printed twice (the command is run twice, lines 207-208), and FastK reports
`Could not clean up !`. Suggested fix: delete the files directly with `unlink` (or locate Fastrm
next to the running binary), and run each cleanup step once.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
F=$(command -v FastK)
PATH=/usr/bin:/bin "$F" -k3 -T1 -P"$d" x.fa; echo "exit $?"    # FastK run by full path, not on PATH
```

Observed:

```

FastK: K-mer must be at least 5

*** Error Exit 1 ***
sh: 1: Fastrm: not found
sh: 1: Fastrm: not found

   Could not clean up !
exit 1
```

Expected: only the k-mer message and `*** Error Exit 1 ***`.

Reproduced: **yes**. Upstream: none.

---

## FK-14b: unquoted shell cleanup deletes unrelated files when -N contains a space

**Suggested title:** Clean_Exit builds unquoted rm -f commands: a space in -N or -P deletes unrelated files

`Clean_Exit` builds `rm -f %s/%s.hist %s/%s.ktab %s/%s.prof` and similar commands with `sprintf`
and runs them with `system()` (FastK.c:188-208) without quoting. With `-N"results 2"` the command
becomes `rm -f ./results 2.hist ./results 2.ktab ./results 2.prof`, which deletes a file called
`results`; a `*` or other glob character in a name or in `-P` expands the same way. The gunzip
command of FK-02 (io.c:191) has the same problem. Suggested fix: remove files with `unlink()` on
exact paths instead of shell commands.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
echo "unrelated data" > results
ls
FastK -k3 -T1 -P"$d" -N"results 2" x.fa; echo "exit $?"      # any failing run with a space in -N
ls
```

Observed (`results` was deleted by a run that only wanted to remove `results 2.*`):

```
results
x.fa

FastK: K-mer must be at least 5

*** Error Exit 1 ***
exit 1
x.fa
```

Expected: `results` still listed after the failed run.

Reproduced: **yes**. Upstream: none.

---

## FK-14c: scratch files are left behind when FastK is killed

**Suggested title:** Scratch files are left in -P when FastK is interrupted or killed

FastK installs no signal handlers, so a run stopped by SIGTERM or SIGINT (an LSF/SLURM job killed for
its run time or memory) leaves its scratch files (`ROOT.*.T*`, `.L*`, `.P*`) in `-P`, which is `/tmp`
by default. Suggested fix: catch SIGINT/SIGTERM/SIGHUP and remove this run's scratch files (only those
it created) before exiting.

```bash
d=$(mktemp -d); cd "$d"; mkdir scratch
python3 -c "
import random; random.seed(14)
s = random.randbytes(20_000_000).translate(bytes.maketrans(bytes(range(256)), b'ACGT' * 64))
open('big.fa', 'wb').write(b'>r\n' + s + b'\n')"
FastK -k31 -T2 -t1 -P"$d/scratch" big.fa & pid=$!
until [ -n "$(ls -A scratch)" ]; do sleep 0.1; done; sleep 0.5
kill -TERM $pid; wait $pid; echo "FastK exit $? (SIGTERM)"
ls -A scratch
```

Observed:

```
FastK exit 143 (SIGTERM)
big.0.T0
```

Expected: `scratch/` empty after the run is terminated.

Reproduced: **yes**. Upstream: none.

---

## FK-14d: a failing run deletes another run's scratch files

**Suggested title:** A failing run deletes the scratch files of another run with the same root in the same -P

`Clean_Exit` removes `SORT_PATH/ROOT.*.[TLP]*` (FastK.c:201-203), a glob that also matches the
scratch files of any other run with the same root in the same `-P`, even one writing to a different
output directory. A run that fails at once (here an invalid `-k`) thus kills a long run next to it,
which then stops with `File ... should exist but doesn't?` (or `Cannot open external file`,
depending on timing) and crashes (FK-13b). Scratch names that depend
only on the root are the known underlying problem (issue #15); this entry is about the cleanup
deleting files the failing run did not create. Suggested fix: put each run's scratch files in its
own `mkdtemp` directory under `-P` and remove only that directory.

```bash
d=$(mktemp -d); cd "$d"; mkdir scratch run1 run2
python3 -c "
import random; random.seed(14)
s = random.randbytes(20_000_000).translate(bytes.maketrans(bytes(range(256)), b'ACGT' * 64))
open('reads.fa', 'wb').write(b'>r\n' + s + b'\n')"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > run2/reads.fa
FastK -k31 -T2 -t1 -P"$d/scratch" -Nrun1/reads reads.fa & pid=$!
until [ -n "$(ls -A scratch)" ]; do sleep 0.1; done       # wait for the first run's scratch files
echo "scratch: $(ls -A scratch | tr '\n' ' ')"
FastK -k3 -T1 -P"$d/scratch" -Nrun2/reads run2/reads.fa; echo "second run: exit $?"
echo "scratch: $(ls -A scratch | tr '\n' ' ')"
wait $pid; echo "first run: exit $?"
ls -A run1
```

Observed:

```
scratch: reads.0.T0 

FastK: K-mer must be at least 5

*** Error Exit 1 ***
second run: exit 1
scratch: 

FastK: File $d/scratch/reads.0.T0 should exist but doesn't?

*** Error Exit 1 ***
repro.sh: line 12: 3220872 Segmentation fault      FastK -k31 -T2 -t1 -P"$d/scratch" -Nrun1/reads reads.fa
first run: exit 139
```

Expected: the second run fails alone; the first run finishes (exit 0) and `run1/` holds
`reads.hist`, `reads.ktab` and its parts.

Reproduced: **yes**. Upstream: related to #15 (open; runs that share a root and `-P` collide,
acknowledged there).

---

## FK-15: multi-line FASTQ is silently misparsed

**Suggested title:** Multi-line (wrapped) FASTQ is silently misparsed

The FASTQ parser is a fixed 4-line state machine (io.c:686-711). A FASTQ file whose sequence and
quality lines are wrapped (allowed by the original Sanger format and written by some tools) is read
as different "reads" with no warning and exit status 0. Suggested fix: either support wrapped records
(read quality until its length equals the sequence's) or fail with an error naming the record.

```bash
d=$(mktemp -d); cd "$d"
python3 - <<'EOF'
import random
r = random.Random(15)
with open('ml.fq', 'w') as f:                # 3 reads of 120 bp, sequence and quality wrapped at 60
    for i in range(3):
        s = ''.join(r.choice('ACGT') for _ in range(120)); q = 'I' * 120
        f.write(f'@r{i}\n{s[:60]}\n{s[60:]}\n+\n{q[:60]}\n{q[60:]}\n')
EOF
FastK -k21 -T1 -t1 -p -P"$d" -Nml ml.fq; echo "exit $?"
echo "$(Tabex ml | head -1); profiles: $(Profex -A ml | grep -c Read)"
```

Observed (5 "reads" and 80 k-mers from 3 reads of 120 bp):

```
  Even split not possible, dividing into 1 parts (1.1 x request)
exit 0
Opening 21-mer table with 80 entries; profiles: 5
```

Expected: 3 profiles and 300 entries (3 x 100 21-mers), or an error.

Reproduced: **yes**. Upstream: none.

---

## FK-16: `Tabex -A` on an empty table prints a message to stdout

**Suggested title:** Tabex -A prints "Nothing found in range given !" to stdout for an empty table

`Tabex.c:376-377` prints `\nNothing found in range given !\n` to stdout, exit 0, before considering
`-A`, so scripts that parse the tab-separated `-A` output read the words as data (one such script
failed with `ValueError: invalid literal for int()`). An empty table arises from `FastK -t N` when no
k-mer reaches N, or from Logex. Suggested fix: with `-A`, print nothing for an empty range (or print
the message to stderr).

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -t100 -P"$d" -Nt x.fa 2>/dev/null      # nothing occurs 100 times: empty table
Tabex -A t > out.tsv; echo "exit $?"
od -c out.tsv
```

Observed:

```
exit 0
0000000  \n   N   o   t   h   i   n   g       f   o   u   n   d       i
0000020   n       r   a   n   g   e       g   i   v   e   n       !  \n
0000040
```

Expected: `out.tsv` empty, exit 0.

Reproduced: **yes**. Upstream: none.

---

## FK-17: 32-bit read ids and profile lengths

Not reproduced (no practical test input). From the source: `Profile_Index` holds `int nreads`
(libfastk.h:99, libfastk.c:1592) and Profex keeps read ids and profile lengths in `int`
(Profex.c:100-101, 135, 146, where `plen = Fetch_Profile(...)` returns `int64`). More than 2^31
reads, or a profiled sequence with more than 2^31 k-mer positions, would overflow. A test needs over
2^31 reads or a sequence over 2 Gbp, so there is no repro here. The command-line side of the same
32-bit limit is FK-42a, which has one; this could be mentioned in that issue rather than filed
alone.

---

## FK-18: Histex accepts truncated and foreign files

**Suggested title:** .hist files have no magic number or size check: truncated files are read silently

`Load_Histogram` (libfastk.c:50-91) reads the header and body without checking `read()` results or
the file size, and the formats carry no magic number or version. A 5-byte file is reported as
`Out of memory`, a truncated histogram is read silently (exit 0, with uninitialised bins), and a
table stub renamed to `.hist` is parsed as a histogram. Suggested fix: check that the file size equals
`28 + 8*(high-low+1)`, that `1 <= low <= high <= 32767` and that `k` is sane, and say what is wrong;
longer term add a magic number and version to each format.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -t1 -P"$d" -Nt x.fa 2>/dev/null
printf hello > hello.hist; Histex hello; echo "5-byte file: exit $?"
head -c 100 t.hist > trunc.hist; Histex -A trunc; echo "first 100 bytes of t.hist: exit $?"
cp t.ktab bogus.hist; Histex -A -h1:5 bogus; echo "table stub as histogram: exit $?"
od -A d -t d4 -N 16 t.ktab
```

Observed:

```
Histex: Out of memory (Allocating histogram)
5-byte file: exit 1
1	20
first 100 bytes of t.hist: exit 0
Histex: Range of histogram, [1,1], does not superset requested range
table stub as histogram: exit 1
0000000          21           1           1           1
0000016
```

Expected: an error naming the file for each of the three (for example `hello.hist is not a FastK
histogram (5 bytes)`), exit 1.

Reproduced: **partly**. The 5-byte file gives `Out of memory` as in the notes, and the truncated
histogram is accepted with exit 0. The notes' renamed-stub case printed a nonsense count
(`1  25769803776`); here the stub of a small table has `low = high = 1` and Histex stops with a range
error instead, which still shows the stub being read as a histogram but not the garbage value.
Upstream: none.

---

## FK-19: bytes >= 0x80 in a sequence index arrays with a negative value

**Suggested title:** Non-ASCII bytes in sequences index lookup tables with a negative index (UB)

split.c reads sequence bytes through a `char *` and uses them as array indices (`int x = s[p];
Tran[x]`, split.c:1032-1035, also 165 and 203). On platforms where `char` is signed, a byte >= 0x80
gives a negative index. In this build the k-mer table and profile are the same as with `N` in that
position, but valgrind reports an invalid stack read in `Determine_Scheme` for the 0xE9 byte and not
for `N`. Suggested fix: index with `(uint8) s[p]`, or map such bytes to N when reading input.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTNCTTCGCCTGATA\n' > n.fa
printf '>a\nCAGATTTTCATATTATGCAGAAAATCT\xe9CTTCGCCTGATA\n' > hi.fa      # byte 0xE9 where n.fa has N
for f in n hi; do FastK -k21 -T1 -t1 -p -P"$d" -N$f $f.fa 2>/dev/null; done
cmp <(Tabex hi | tail -n +2) <(Tabex n | tail -n +2) && echo "tables equal"
cmp <(Profex hi 1) <(Profex n 1) && echo "profiles equal"
for f in n hi; do
  echo "== valgrind, $f.fa:"; valgrind -q FastK -k21 -T1 -t1 -P"$d" -Nv$f $f.fa 2>&1 | grep -A3 'Invalid read' | sed 's/(in .*//'
done
```

Observed:

```
tables equal
profiles equal
== valgrind, n.fa:
== valgrind, hi.fa:
==3139465== Invalid read of size 8
==3139465==    at 0x117372: Determine_Scheme 
==3139465==    by 0x10DE02: main 
==3139465==  Address 0x1ffeffe648 is on thread 1's stack
```

Expected: no valgrind error for either file.

Reproduced: **partly**. No visible effect on the outputs, as the notes say; the out-of-bounds read
is shown by valgrind. Upstream: none.

---

## FK-20: `-v` reports peak memory as 0MB

**Suggested title:** FastK -v prints peak memory in the wrong unit ("0MB")

FastK.c:165 divides `ru_maxrss` by 10^6 and prints "MB", but on Linux `ru_maxrss` is in kilobytes, so
a 54 MB run prints `0MB`. Suggested fix: divide by 1024 on Linux (bytes on macOS).

```bash
d=$(mktemp -d); cd "$d"
python3 -c "
import random; r = random.Random(20)
print('>r'); print(''.join(r.choice('ACGT') for _ in range(2_000_000)))" > x.fa
/usr/bin/time -f "max RSS from time: %M KB" FastK -v -k21 -T1 -t1 -P"$d" x.fa 2>&1 | grep -E 'Total Resources|max RSS'
```

Observed:

```
Total Resources:  0.322u  0.192s  0.856w  60.2%  0MB
max RSS from time: 54608 KB
```

Expected: about `54MB` (54,608 KB, as `time` reports).

Reproduced: **yes**. Upstream: none.

---

## FK-21: `.hist` files are created executable

**Suggested title:** FastK creates .hist files with execute permission (mode 0777 & ~umask)

count.c:1068, 1590 and 1897 create outputs with `S_IRWXU|S_IRWXG|S_IRWXO`, so with umask 022 the
`.hist` is `-rwxr-xr-x`; table parts (table.c) use 0666. Suggested fix: use 0666 (`S_IRUSR|S_IWUSR|
S_IRGRP|S_IWGRP|S_IROTH|S_IWOTH`) everywhere.

```bash
d=$(mktemp -d); cd "$d"; umask 022
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -t1 -p -P"$d" x.fa 2>/dev/null
stat -c '%A %n' x.* .x.*
```

Observed:

```
-rw-r--r-- x.fa
-rwxr-xr-x x.hist
-rw-r--r-- x.ktab
-rw-r--r-- x.prof
-rw-r--r-- .x.ktab.1
-rw-r--r-- .x.pidx.1
-rw-r--r-- .x.prof.1
```

Expected: `-rw-r--r-- x.hist`.

Reproduced: **yes**. Upstream: none.

---

## FK-22: odd -N values

**Suggested title:** -N ending in '/' or in .ktab gives hidden or doubled-suffix outputs

FastK takes the output root from `-N` with `Root(OUT_NAME, "")` and `PathTo` (FastK.c:406-408), so
`-Nod/` gives an empty root and hidden files `od/.hist`, `od/.ktab`, `od/..ktab.1`, and
`-Nnf/foo.ktab` keeps `.ktab` in the root (`foo.ktab.ktab`), so `Tabex nf/foo.ktab` cannot open the
table. Fastmerge already refuses such names (Fastmerge.c:588). Suggested fix: reject an empty root,
and either strip one known extension or reject names ending in `.hist`, `.ktab` or `.prof`.

```bash
d=$(mktemp -d); cd "$d"; mkdir od nf
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -t1 -P"$d" -Nod/ x.fa 2>/dev/null; echo "-Nod/: $(ls -A od | tr '\n' ' ')"
FastK -k21 -T1 -t1 -P"$d" -Nnf/foo.ktab x.fa 2>/dev/null; echo "-Nnf/foo.ktab: $(ls -A nf | tr '\n' ' ')"
Tabex nf/foo.ktab | head -1
```

Observed:

```
-Nod/: .hist .ktab ..ktab.1 
-Nnf/foo.ktab: foo.ktab.hist foo.ktab.ktab .foo.ktab.ktab.1 
Tabex: Cannot open nf/foo.ktab
```

Expected: an error for `-Nod/`; for `-Nnf/foo.ktab` either an error or `foo.hist`, `foo.ktab`,
`.foo.ktab.1`.

Reproduced: **yes**. Upstream: none.

---

## FK-23: FastK fails when the working directory is not writable

**Suggested title:** FastK fails in a read-only working directory: the ".xxx" file-descriptor probe sets RLIMIT_NOFILE to 3

To learn the next free file descriptor FastK creates and unlinks `./.xxx` (FastK.c:477-479), then
sets the soft `RLIMIT_NOFILE` to exactly `(NPARTS+3)*NTHREADS + tid` (FastK.c:487). In a read-only
working directory `open` returns -1, so with one thread and one block the limit becomes 3 (only
stdin, stdout and stderr):
FastK cannot open its scratch files, and the cleanup shell started by `system()` cannot even load
libc ("Error 24", too many open files). The review noted from the code that a read-only directory gives
`tid = -1` but not what follows; running it shows FastK fails outright. Even in a writable
directory the limit is set exactly,
never raised to the hard limit, so child shells in `Clean_Exit` can fail the same way when FastK
holds many files open. Suggested fix: get the next descriptor with `dup(0)`/`fcntl` (or skip the
probe), and raise the soft limit to the hard limit instead of setting it to a computed value.

```bash
d=$(mktemp -d); cd "$d"; mkdir ro out
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
chmod a-w ro; cd ro
FastK -k21 -T1 -t1 -P"$d" -N"$d/out/x" ../x.fa; echo "read-only cwd: exit $?"
ls -A ../out
```

Observed:

```
  Even split not possible, dividing into 1 parts (1.6 x request)

FastK: Cannot open external files in $d

*** Error Exit 1 ***
sh: error while loading shared libraries: libc.so.6: cannot open shared object file: Error 24

   Could not clean up !
read-only cwd: exit 1
```

Expected: the same result as from a writable directory: exit 0 and `out/x.hist`, `out/x.ktab`,
`out/.x.ktab.1`.

Reproduced: **yes, and worse than the notes say** (FastK fails, not just a lower limit). Upstream:
related to #27 (closed as user error), whose log ends with the same
`sh: error while loading shared libraries: libc.so.6: cannot open shared object file: Error 24`.

---

## FK-24: Fastmerge drops the instance count of a k-mer whose summed count is exactly 32767

**Suggested title:** Fastmerge: a merged count of exactly 32767 is missing from the histogram's instance total

When the summed count of a merged k-mer is above 32767 Fastmerge adds the sources' counts to the
instance total of the top bin (`hist[0x8001]`), but its test is `if (icnt > 0x7fff)`
(Fastmerge.c:321), so a sum of exactly 32767 goes to `hist[32767]` without adding 32767 instances.
FastK's own counter uses `>= 0x7fff` (MSDsort.c:498, 519). `Histex -k` (and `-G`, which uses that
total) then under-reports the top bin. Suggested fix: use `>=` at Fastmerge.c:321.

```bash
d=$(mktemp -d); cd "$d"
# the 21-mer AAA...A occurs 32,000 times in a.fa and 767 times in b.fa: 32,767 in total.
# a.fa is the largest table and starts with that k-mer (so FK-33 does not interfere);
# four sources (so FK-34 does not interfere)
printf '>a\n%s\n>a2\nGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACC\n' "$(head -c 32020 /dev/zero | tr '\0' A)" > a.fa
printf '>b\n%s\n' "$(head -c 787 /dev/zero | tr '\0' A)" > b.fa
printf '>c\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > c.fa
printf '>d\nCGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGT\n' > d.fa
for x in a b c d; do FastK -k21 -T1 -t1 -P"$d" $x.fa 2>/dev/null; done
cat a.fa b.fa c.fa d.fa > all.fa; FastK -k21 -T1 -t1 -P"$d" all.fa 2>/dev/null
Fastmerge -T1 -h -t merged a b c d
echo "Tabex merged AAAAAAAAAAAAAAAAAAAAA: $(Tabex merged AAAAAAAAAAAAAAAAAAAAA | tail -1)"
echo "== distinct k-mers in the 32767 bin, Fastmerge's histogram:"; Histex -A -h1:32767 merged | tail -1
echo "== k-mer instances in the >= 32767 bin, FastK on all inputs at once:"; Histex -k -A -h1:32767 all | tail -1
echo "== the same from Fastmerge's histogram:";                             Histex -k -A -h1:32767 merged | tail -1
```

Observed (the merged k-mer is in the table with count 32767 and in the 32767 bin of the distinct-k-mer
histogram, but its instances are missing):

```
Tabex merged AAAAAAAAAAAAAAAAAAAAA:          0: aaaaaaaaaaaaaaaaaaaaa = 32767
== distinct k-mers in the 32767 bin, Fastmerge's histogram:
32767	1
== k-mer instances in the >= 32767 bin, FastK on all inputs at once:
32767	32767
== the same from Fastmerge's histogram:
1	60
```

Expected: Fastmerge's last line `32767	32767`, as for FastK on all inputs at once.

Reproduced: **yes**. Upstream: none.

---

## FK-25a: Profex prints `(null)` for a profile set with no reads

**Suggested title:** Profex reports "range (null) is empty!" for a profile set with no reads

With no read arguments Profex uses the range 1..nreads; when there are no reads it reports the range
as empty and prints `argv[c]`, which is NULL at that point (Profex.c:156). FastK itself cannot write a
profile set with no reads (it crashes on such input, FK-06), so the block edits the read count in a
profile index header to zero; other writers of the format can produce one. Suggested fix: with no
reads and no arguments, print nothing and exit 0.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -p -P"$d" x.fa 2>/dev/null
# FastK cannot itself write a profile set with no reads (it crashes on such input), so set the
# read count in the index part's header (bytes 12-19) to 0, as another writer of the format might
printf '\0\0\0\0\0\0\0\0' | dd of=.x.pidx.1 bs=1 seek=12 conv=notrunc status=none
Profex x; echo "exit $?"
```

Observed:

```
Profex: range (null) is empty!
exit 1
```

Expected: no output, exit 0.

Reproduced: **yes** (with an edited file). Worth reporting only as a small note, since FastK cannot
produce the input. Upstream: none.

---

## FK-25b: `Profex -1` uses the command line as a printf format

**Suggested title:** Profex -1 segfaults when the command line contains '%' (format-string bug)

`oneAddProvenance(file1,"1.0","%s >?.prf",command)` (Profex.c:122) passes `"1.0"` as the program
name and `"%s >?.prf"` as the version, so the command line becomes the format string. A `%` anywhere
in the arguments (a file name, a read argument) makes it read missing varargs: here a segfault. The
provenance is written before the read arguments are checked. Suggested fix:
`oneAddProvenance(file1,"Profex","1.0","%s >?.prf",command)`.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -p -P"$d" x.fa 2>/dev/null
Profex -1 x 1 > /dev/null; echo "Profex -1 x 1: exit $?"
Profex -1 x '%s%s%s%s%s%s%s%s' > /dev/null; echo "Profex -1 x '%s%s%s%s%s%s%s%s': exit $?"
```

Observed:

```
Profex -1 x 1: exit 0
repro.sh: line 5: 3143775 Segmentation fault      Profex -1 x '%s%s%s%s%s%s%s%s' > /dev/null
Profex -1 x '%s%s%s%s%s%s%s%s': exit 139
```

Expected: `Profex: argument '%s%s%s%s%s%s%s%s' is not an integer`, exit 1.

Reproduced: **yes** (the notes had this from the source only). Upstream: none.

---

## FK-26: Tabex DNA addresses are not canonicalised

**Suggested title:** Tabex does not find a k-mer given as its reverse complement

Tables store canonical k-mers, but `Interpret` in Tabex (Tabex.c:243-270) compresses a DNA address
with `compress_norm` as given, so a k-mer typed on the other strand is not found, although the library's
`GoTo_Kmer_String` (libfastk.c) canonicalises. For a full-length k-mer Tabex could look up its
canonical form; for a shorter prefix the current behaviour (a range of the sorted table) can stay.
Suggested fix: canonicalise full-length k-mer addresses (or document that addresses must be
canonical). The other two points of the review entry are covered elsewhere: the `%d` index parsing
in FK-42a and the "Indx" typo in the typos note at the end.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGA\n' > x.fa      # one 21-mer, stored as is (it is the canonical strand)
FastK -k21 -T1 -t1 -P"$d" -Nt x.fa 2>/dev/null
Tabex t CAGATTTTCATATTATGCAGA       # the stored strand
Tabex t TCTGCATAATATGAAAATCTG       # its reverse complement: same canonical k-mer
```

Observed:

```
Opening 21-mer table with 1 entries
         0: cagattttcatattatgcaga =     1

Nothing found in range given !
```

Expected: both lookups print `0: cagattttcatattatgcaga =     1`.

Reproduced: **yes**. This could be filed as a bug or as a feature request. Upstream: none.

---

## FK-27: homopolymer compression is case-sensitive

**Suggested title:** Homopolymer compression (-c) treats 'T' and 't' as different bases

Without `-c` FastK ignores case, but the homopolymer-compression code compares raw characters
(`c != lastc` in the `ADD` macro and `homo_compress`, io.c:284-294), so `TTtt` is compressed to `Tt`,
two bases, instead of `T`. Soft-masked input then gives different hoco k-mers from the same sequence
in upper case. Suggested fix: compare case-folded bases.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATAGGGG\n' > upper.fa
printf '>a\nCAGATTttCATATTATGCAGAAaaTCTACTTCGCCTGATAGgGg\n' > mixed.fa     # same sequence, some runs in mixed case
for c in "" -c; do
  for f in upper mixed; do FastK -k15 -T1 -t1 $c -P"$d" -N$f$c $f.fa 2>/dev/null; done
  cmp -s <(Tabex upper$c | tail -n +2) <(Tabex mixed$c | tail -n +2) && r=same || r=different
  echo "FastK ${c:-(no -c)}: upper $(Tabex upper$c | head -1 | grep -o '[0-9]* entries'), mixed $(Tabex mixed$c | head -1 | grep -o '[0-9]* entries'): $r"
done
```

Observed:

```
FastK (no -c): upper 30 entries, mixed 30 entries: same
FastK -c: upper 18 entries, mixed 23 entries: different
```

Expected: `same` with `-c` as well.

Reproduced: **yes** (the notes had this from the source only). Upstream: none.

---

## FK-30: write errors and short writes are not detected

**Suggested title:** Unchecked and short writes: a full disk can leave truncated outputs with exit status 0

Most `write()`, `fwrite()`, `read()` and `fopen()` results are ignored (libfastk.c histogram, stub and
part headers; count.c:1077-1079 and 1898-1904; Logex.c 1058, 1193, 1509-1527, 1545-1553; io.c read
loops), and where a `write` is checked only `< 0` is tested, so a short write passes. Here a 100 KB
file-size limit stands in for a full disk: the `.hist` is cut to 102,400 bytes, FastK exits 0 and
Histex reads it without complaint. Suggested fix: a `write_all` helper that loops on short writes
and fails on errors, used for every output (this also fixes FK-43).

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
# a 100 KB file-size limit stands in for a full disk (needs a local filesystem; Lustre ignores it)
( trap '' XFSZ; ulimit -f 100; FastK -k21 -T1 -t1 -P"$d" x.fa 2>/dev/null ); echo "FastK exit $?"
echo "x.hist is $(stat -c %s x.hist) bytes; a complete .hist is $((28 + 8*32767)) bytes"
Histex x | head -5; echo "Histex exit $?"
```

Observed (run on ext4; Lustre does not enforce `ulimit -f`, so the block shows nothing there):

```
FastK exit 0
x.hist is 102400 bytes; a complete .hist is 262164 bytes

Histogram of unique 21-mers of x

  Input: 20 unique 21-mers

Histex exit 0
```

Expected: FastK reports a write error and exits non-zero.

Reproduced: **yes** (the notes had this from the source only). Upstream: related to PR #11 (open;
fixes the error check of one `fwrite()` in split.c only).

---

## FK-33: Fastmerge drops k-mers that sort before the largest table's first prefix

**Suggested title:** Fastmerge drops k-mers smaller than the first index prefix of the largest source table

Fastmerge partitions the work by the largest source table (the pivot), and thread 0 starts every
table at `GoTo_Kmer_Entry(pivot[0])`, the pivot's first entry cut to its first `ibyte` bytes, not at
entry 0. K-mers in other tables that sort before that prefix are skipped, in the table and in the
histogram. Large read tables rarely show it (the largest usually has a k-mer with the smallest
prefix); small or skewed tables lose k-mers silently. Suggested fix: start thread 0 at entry 0 of
every table.

```bash
d=$(mktemp -d); cd "$d"
python3 - <<'EOF'
import random
r = random.Random(33)
rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
kmers = set()
while len(kmers) < 200:                    # 200 canonical 12-mers that all start with CC
    s = 'CC' + ''.join(r.choice('ACGT') for _ in range(10))
    if s < rc(s): kmers.add(s)
kmers = sorted(kmers)
w = lambda name, seqs: open(name, 'w').write(''.join(f'>{i}\n{s}\n' for i, s in enumerate(seqs)))
w('a.fa', kmers)                           # the largest table
w('b.fa', ['A' * 12])                      # one k-mer, AAAAAAAAAAAA, that sorts before all of a's
w('c.fa', kmers[:50]); w('d.fa', kmers[50:100])
EOF
for x in a b c d; do FastK -k12 -T1 -t1 -P"$d" $x.fa 2>/dev/null; done
Fastmerge -T1 -t merged a b c d
Logex -T1 'logex=A |+ B |+ C |+ D' a b c d
echo "Fastmerge: $(Tabex merged | head -1)   Logex: $(Tabex logex | head -1)"
echo "AAAAAAAAAAAA in Fastmerge output: $(Tabex -A merged | grep -c '^aaaaaaaaaaaa')   in Logex output: $(Tabex -A logex | grep -c '^aaaaaaaaaaaa')"
```

Observed:

```
Fastmerge: Opening 12-mer table with 200 entries   Logex: Opening 12-mer table with 201 entries
AAAAAAAAAAAA in Fastmerge output: 0   in Logex output: 1
```

Expected: 201 entries, including `aaaaaaaaaaaa`, as Logex gives.

Reproduced: **yes**. Upstream: none (#30 is about tables built with `-t5`, not this).

---

## FK-34: Fastmerge with 2 or 3 sources writes unsorted tables with duplicates

**Suggested title:** Fastmerge with 2 or 3 source tables writes out-of-order and duplicated k-mers

In `table_thread` the initial heap is built only `if (ntabs > 3)` (Fastmerge.c:303-305), so with 2
or 3 sources `heap[1]` starts as table 0 and the equal-key markers are unset: each thread emits
table 0's first k-mer first whatever the others hold, and equal first k-mers are not combined. The
result is out of order and holds duplicates (about one per thread range), which FastK's readers do
not expect (lookups can miss), and the histogram counts them twice.
Suggested fix: build the initial heap whenever `ntabs > 1`.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > a.fa
printf '>b\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n>c\nCGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGT\n' > b.fa
for x in a b; do FastK -k21 -T1 -t1 -P"$d" $x.fa 2>/dev/null; done
Fastmerge -T1 -t merged a b
Logex -T1 'logex=A |+ B' a b
echo "Fastmerge: $(Tabex merged | head -1)   Logex: $(Tabex logex | head -1)"
Tabex -C merged
Tabex merged | head -4
```

Observed (the first k-mer appears twice with count 1 instead of once with 2; `Tabex -C` finds the
table out of order):

```
Fastmerge: Opening 21-mer table with 41 entries   Logex: Opening 21-mer table with 40 entries

Out of Order 0b 0b
 23 23
 fd fd
 e4 e4
 c3 c3
 00 00
         1: aagtagattttctgcataata =     1
         0: aagtagattttctgcataata =     1
         1: aagtagattttctgcataata =     1
Opening 21-mer table with 41 entries
         0: aagtagattttctgcataata =     1
         1: aagtagattttctgcataata =     1
         2: acagtatccgaagataaccga =     1
```

Expected: 40 entries, `Table is OK`, and `aagtagattttctgcataata = 2` once.

Reproduced: **yes**. Upstream: none.

---

## FK-35: FastK -p loses the profiles of trailing reads that have no k-mers

**Suggested title:** FastK -p writes too few profiles when more than ~1,000 reads at the end have no k-mers

Phase 4 merges profile fragments in panels of `PAN_SIZE = 1024*NPARTS` ids (merge.c:847) with
`for (panel = nbase; naval > 0; panel = nanel)` (merge.c:266): the loop stops as soon as no part has
fragments left, so reads after the last fragment that fall into a later panel (reads shorter than k,
or empty) never get a profile. Here one 40 bp read is followed by 2,000 reads of 4 bp: only 1,013
profiles are written, and later read numbers are "out of range". (The review entry had this from a
fuzzer as a single dropped final empty read whose appearance depended on block layout; the panel
loop explains that, and the block shows it directly.) Suggested fix: continue the loop until
`panel >= nidx`, emitting empty profiles for the remaining reads.

```bash
d=$(mktemp -d); cd "$d"
# one 40 bp read followed by 2,000 reads shorter than k (4 bp each)
{ printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n'
  for i in $(seq 2000); do printf '>s%d\nACGT\n' $i; done; } > x.fa
for T in 1 4; do
  FastK -k9 -T$T -p -P"$d" x.fa 2>/dev/null
  echo "-T$T: reads $(grep -c '>' x.fa), profiles $(Profex -A x | grep -c Read)"
done
Profex x 2001
```

Observed:

```
-T1: reads 2001, profiles 1013
-T4: reads 2001, profiles 1013
Profex: Id 2001 is out of range [1,1013]
```

Expected: 2,001 profiles at every `-T`; `Profex x 2001` prints an empty profile for read 2001.

Reproduced: **yes**, more strongly than the notes describe (988 profiles lost, not one). Upstream:
none.

---

## FK-36: FastK -p:TABLE overflows a buffer when neighbouring counts differ a lot

**Suggested title:** Relative profiles (-p:TABLE): heap overflow gives a wrong last value, and impossible counts at -T>1

For a short read whose k-mer counts in the table jump by large amounts, the relative profile is
wrong at its end: at `-T1` the last value is 0, and at `-T4` the last two values are impossible
counts (32356, 32256) far above anything in the table. valgrind reports an invalid write (in
`memmove`, called from `profile_list_thread`) and an invalid read in `profile_write_thread`, both
just past a block that `Sorting` shrinks to `skmers*CMER_WORD` bytes with `Realloc` (count.c:1740,
1742). The likely cause: the compressed profile fragments are built in place in that buffer
("build list of compressed profile fragments in place in i_sort") and, for counts that need 2-byte
deltas, can need more bytes than the buffer holds. Counts of 100, 1, 100, 1, of 40, 1, 40, 1 and
the fuzzer's 63, 5, 13, 10 all trigger it (same symptoms, two valgrind errors each); 10, 1, 10, 1
and 1, 2, 3, 4 do not. Suggested fix: size that buffer for the
worst-case compressed length, or do not shrink it before building the fragments.

```bash
d=$(mktemp -d); cd "$d"
# a reference in which the four 6-mers of the read CAACTCTAT occur 100, 1, 100 and 1 times
for km in CAACTC:100 AACTCT:1 ACTCTA:100 CTCTAT:1; do
  for i in $(seq ${km#*:}); do printf '>r\n%s\n' ${km%:*}; done
done > ref.fa
printf '>q\nCAACTCTAT\n' > q.fa
FastK -k6 -T1 -t1 -P"$d" -Nref ref.fa 2>/dev/null
for T in 1 4; do
  FastK -k6 -T$T -p:ref -P"$d" -Nq$T q.fa 2>/dev/null
  echo "-T$T relative profile of CAACTCTAT: $(Profex -A q$T | tail -n +2 | tr '\n' ' ')"
done
valgrind -q FastK -k6 -T1 -p:ref -P"$d" -Nv q.fa 2>&1 | grep -E 'Invalid|by 0x[0-9A-F]+: profile_' | sed 's/(in .*//'
```

Observed:

```
-T1 relative profile of CAACTCTAT: 100 1 100 0 
-T4 relative profile of CAACTCTAT: 100 1 32356 32256 
==3145945== Invalid write of size 1
==3145945==    by 0x11C88D: profile_list_thread 
==3145945== Invalid read of size 1
```

Expected: `100 1 100 1` at every `-T`, and no valgrind errors.

Reproduced: **yes**, with a small synthetic reference in place of the fuzzer's. The notes' wording
(last k-mer 0 "sometimes") fits; the `-T4` values and the valgrind trace are new. Upstream: none
(#3, closed, is about duplicate table entries, not this).

---

## FK-37: Tabex lookups in the last partial bucket return the wrong k-mer

**Suggested title:** Tabex index and DNA lookups near the end of a table print the wrong k-mer prefix

`inverse_index` (libfastk.c:322-347) maps blocks of `2^shift` table indices to their first prefix,
for `inlen = nels >> shift` blocks, and sets the extra entry `inver[inlen] = ixlen-1` (line 344), the
last possible prefix. `GoTo_Kmer_Index` (libfastk.c:1346) and `Fetch_Kmer` (libfastk.c:577) start at
`inver[i >> shift]`, so for every index in the last, partial block (`i >= inlen << shift`) the prefix
starts at `ixlen-1` and the printed k-mer gets the wrong first bytes (here `tttt`), unless its true
prefix is the last one. This hits the last `nels mod 2^shift` entries: 4 of 2,980 here, up to a few
hundred in larger tables. Address lookups by index or by DNA prefix both go through it; full listings
do not. Suggested fix: `inver[inlen] = inver[inlen-1]` (a valid lower bound; the `while` loop then
finds the right prefix).

```bash
d=$(mktemp -d); cd "$d"
python3 -c "
import random; r = random.Random(37)
print('>r'); print(''.join(r.choice('ACGT') for _ in range(3000)))" > x.fa
FastK -k21 -T1 -t1 -P"$d" -Nt x.fa 2>/dev/null
Tabex t | head -1
echo "== full listing, last 5 entries:"; Tabex t | tail -5
echo "== the same entries looked up one at a time:"; for i in 2975 2976 2977 2978 2979; do Tabex t $i | tail -1; done
echo "== looked up by the k-mer of entry 2977:"; Tabex t ttcttgtatcgaaggagccaa | tail -1
echo "== looked up by the 5-base prefix ttctt:"; Tabex t ttctt | sed -n 2p
```

Observed (entries 2976-2979 print with `tttt` in place of their first four bases):

```
Opening 21-mer table with 2,980 entries
== full listing, last 5 entries:
      2975: ttatccttcatgaaagccaaa =     1
      2976: ttatggcgcggctacccacaa =     1
      2977: ttcttgtatcgaaggagccaa =     1
      2978: ttgaaattcgaatagatgaaa =     1
      2979: ttgtgcctggcatcccccaaa =     1
== the same entries looked up one at a time:
      2975: ttatccttcatgaaagccaaa =     1
      2976: ttttggcgcggctacccacaa =     1
      2977: tttttgtatcgaaggagccaa =     1
      2978: ttttaattcgaatagatgaaa =     1
      2979: ttttgcctggcatcccccaaa =     1
== looked up by the k-mer of entry 2977:
      2977: tttttgtatcgaaggagccaa =     1
== looked up by the 5-base prefix ttctt:
      2977: tttttgtatcgaaggagccaa =     1
```

Expected: each single lookup prints the same line as the listing.

Reproduced: **yes**. Upstream: none.

---

## FK-38: Logex at -T>1 segfaults intermittently when an input table is empty

**Suggested title:** Logex crashes intermittently at -T>1 when an input table is empty

With an empty input table, Logex at more than one thread segfaults in a fraction of runs; at `-T1`
it is stable. valgrind (which serialises threads) shows nothing, so it looks like a race in how
threads split an empty table. In the run below 4 of 50 crashed at `-T4`; over all runs of this
setup the rate was about 1 in 10 at `-T4` to `-T16` (6 of 50, 3 of 30, 4 of 30, 1 of 30). The
review notes also report a silently wrong table and histogram now and then; that was not seen in
about 170 runs here. Suggested fix: handle a table with no entries
before partitioning the work (for example drop it from the thread split, or use one thread).

```bash
d=$(mktemp -d); cd "$d"
python3 -c "
import random; r = random.Random(7)
print('>x'); print(''.join(r.choice('ACGT') for _ in range(20000)))" > a.fa
FastK -k17 -T2 -t1 -P"$d" -Na a.fa 2>/dev/null
FastK -k17 -T1 -t1000 -P"$d" -Ne a.fa 2>/dev/null       # nothing occurs 1000 times: an empty table
Tabex e
for T in 1 4; do
  crash=0
  for i in $(seq 50); do Logex -T$T -h "o${T}_$i=A |+ B" e a; [ $? -ge 128 ] && crash=$((crash+1)); done
  echo "Logex -T$T 'A |+ B' e a: $crash of 50 runs crashed"
done 2>&1 | grep -v 'Segmentation fault'
```

Observed:

```

Nothing found in range given !
Logex -T1 'A |+ B' e a: 0 of 50 runs crashed
Logex -T4 'A |+ B' e a: 4 of 50 runs crashed
```

Expected: 0 of 50 crashed at both thread counts.

Reproduced: **partly**. The crash reproduces, at a lower rate than the notes' 6 of 20. The silently
wrong output was not seen. Upstream: **duplicate of #15** (open; "Logex ... segfault happened when
contigs.ktab was empty", intermittent). The reply there says empty tables were fixed, but the crash
still happens at 0e24fb4, so a comment on #15 with this block may fit better than a new issue.

---

## FK-39: Logex segfaults on `#(...)` with a filter inside

**Suggested title:** Logex segfaults on a top-level #(...) whose argument contains a filter

`Logex 'f=#(A[2-] |+ B)'` segfaults; `#(A |+ B)` and `(A[2-] |+ B)` work. `compile_expression`
returns a NULL table for this form (from the fuzzing notes). Suggested fix: handle a filtered
operand under `#`, or reject the expression with a syntax error.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > a.fa
printf '>b\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGAAA\n' > b.fa
FastK -k21 -T1 -t1 -P"$d" -NA a.fa 2>/dev/null; FastK -k21 -T1 -t1 -P"$d" -NB b.fa 2>/dev/null
Logex -T1 'f1=#(A |+ B)' A B; echo "#(A |+ B): exit $?"
Logex -T1 'f2=(A[2-] |+ B)' A B; echo "(A[2-] |+ B): exit $?"
Logex -T1 'f3=#(A[2-] |+ B)' A B; echo "#(A[2-] |+ B): exit $?"
```

Observed:

```
#(A |+ B): exit 0
(A[2-] |+ B): exit 0
repro.sh: line 7: 3153654 Segmentation fault      Logex -T1 'f3=#(A[2-] |+ B)' A B
#(A[2-] |+ B): exit 139
```

Expected: exit 0 for the third expression too (or a syntax error).

Reproduced: **yes**. Upstream: none.

---

## FK-41: an empty Logex filter uses an uninitialised range

**Suggested title:** Logex accepts empty filters A{} and A[] and reads an uninitialised range

`filter()` in Logex.c counts one range in its first pass over `{}`/`[]` but fills none in the second,
so the range is uninitialised (valgrind: "Conditional jump or move depends on uninitialised value(s)"
in `eval_expression`). In practice it acts as `{0}`/`[0]`. Suggested fix: reject an empty filter as a
syntax error.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nAAAAAAAAAAAAAAAAAAAAAACGTACGATCGATCGATGCTAGCTAGCATCGATCGACTAGCATCGATCGATCGTAGCTAGCTAGCATCGATCGAC\n' > a.fa
FastK -k5 -T1 -t1 -P"$d" -Nt a.fa 2>/dev/null
i=0
for e in 'A{0}' 'A{}' 'A[0]' 'A[]'; do
  i=$((i+1)); Logex -T1 "x$i=$e" t; echo "x$i=$e: exit $?, Tabex -A: $(Tabex -A x$i | tr '\n' ' ')"
done
valgrind -q Logex -T1 'v=A{}' t 2>&1 | grep -m1 'uninitialised'
```

Observed (`A{}` gives the same as `A{0}`, `A[]` the same as `A[0]`):

```
x1=A{0}: exit 0, Tabex -A: aaaaa	18 
x2=A{}: exit 0, Tabex -A: aaaaa	18 
x3=A[0]: exit 0, Tabex -A:  Nothing found in range given ! 
x4=A[]: exit 0, Tabex -A:  Nothing found in range given ! 
==3153813== Conditional jump or move depends on uninitialised value(s)
```

Expected: a syntax error for `A{}` and `A[]`.

Reproduced: **yes**. Upstream: none.

---

## FK-42a: integer options and indices wrap at 2^32

**Suggested title:** Integer options and table/read indices are parsed into int and wrap (-T4294967297 means -T1)

Integer options are read into `int` (`ARG_POSITIVE`, gene_core.h), Tabex reads indices with
`sscanf("%d")` (Tabex.c:229) and Profex with `strtol` into `int` (Profex.c:135-146), so values wrap
modulo 2^32: `-T4294967296` is refused as 0, `-T4294967297` runs with one thread, `Tabex x 4294967297`
lists entry 1, `Profex x 4294967297` prints read 1, and `Logex -h3:4294967298` is read as `-h3:2`.
Suggested fix: parse with `strtoll` into `int64`, check for overflow, and report the value given.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T4294967296 -t1 -P"$d" x.fa; echo "-T4294967296: exit $?"
FastK -k21 -T4294967297 -t1 -p -P"$d" x.fa 2>/dev/null; echo "-T4294967297: exit $?, table parts: $(ls -A | grep ktab | tr '\n' ' ')"
echo "== Tabex x 4294967297:"; Tabex x 4294967297 | tail -1
echo "== Tabex x 1:";          Tabex x 1 | tail -1
echo "== Profex x 4294967297:"; Profex x 4294967297 | head -2
echo "== Logex -h3:4294967298 'y=A' x:"; Logex -h3:4294967298 'y=A' x; echo "exit $?"
```

Observed:

```
FastK: Number of threads must be positive (0)
-T4294967296: exit 1
-T4294967297: exit 0, table parts: x.ktab .x.ktab.1 
== Tabex x 4294967297:
         1: agaaaatctacttcgcctgat =     1
== Tabex x 1:
         1: agaaaatctacttcgcctgat =     1
== Profex x 4294967297:

Read 1:
== Logex -h3:4294967298 'y=A' x:

Logex: Histogram range is invalid
exit 1
```

Expected: each out-of-range value refused with a message that shows the value given (or, for
`Tabex`/`Profex`, "out of range").

Reproduced: **yes**. Upstream: none.

---

## FK-42b: Logex segfaults when it runs out of file descriptors

**Suggested title:** Logex segfaults when it cannot open its part files (too many threads for the fd limit)

Logex opens one part file per thread and output, and the `fopen` results are not checked (as in
FK-09), so with more threads than free file descriptors it crashes. Suggested fix: check the opens,
or compare `-T` with `RLIMIT_NOFILE` up front and report it.

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > a.fa
FastK -k21 -T1 -t1 -P"$d" -NA a.fa 2>/dev/null
( ulimit -n 64; Logex -T100 'x=A' A ); echo "Logex -T100 with 64 file descriptors: exit $?"
```

Observed:

```
repro.sh: line 4: 3154315 Segmentation fault      Logex -T100 'x=A' A
Logex -T100 with 64 file descriptors: exit 139
```

Expected: an error such as `Logex: Cannot open .x.ktab.62: Too many open files`, exit 1.

Reproduced: **yes**. Upstream: none.

---

## FK-43: table parts over 2 GiB lose 4,087 bytes

**Suggested title:** Table parts over 0x7ffff000 bytes are silently truncated (write() not looped)

In `merge_table_thread` the output buffer is capped at `BUFLEN_UINT8 = 0x7ffffff8` bytes
(table.c:371) and flushed with one `write(afile,abuf,c)` of up to 2^31-9 bytes (a whole number of
entries), checking only `< 0` (table.c:268, 321). Linux writes at most `0x7ffff000` bytes per call
(`MAX_RW_COUNT`), so 4,087 bytes of that flush are dropped while `anum += c` puts the full count in
the part header. Every entry after that point is misaligned (4,087 is not a multiple of the entry
size), so Tabex, Logex and `-p:TABLE` read garbage there. It hits any part over 0x7ffff000 bytes
whose buffer is that large: with the default `-M12`, `-T1` (and `-T2` with one block). Suggested fix:
loop until all bytes are written (and use `int64` for `c`).

This block needs several GB of free disk (the table part alone is 2.3 GB) and about 4 GB of
memory, and took about 1 minute on one core (330 Mb of random sequence gives about 330 million
distinct 31-mers, 7 bytes each in the part: 2.31 GB, over 0x7ffff000 = 2,147,479,552 bytes).

```bash
d=$(mktemp -d); cd "$d"
# 330 Mb of seeded random sequence: about 330 million distinct canonical 31-mers,
# so at -T1 the one table part is about 2.31 GB (over 0x7ffff000 = 2,147,479,552 bytes).
python3 - <<'EOF' || exit 1
import random
random.seed(43)
tr = bytes.maketrans(bytes(range(256)), b'ACGT' * 64)
with open('big.fa', 'wb') as f:
    f.write(b'>r\n')
    for _ in range(3300):                      # 3,300 x 100 kb = 330 Mb
        s = random.randbytes(100_000).translate(tr)
        f.write(b'\n'.join(s[i:i+100] for i in range(0, len(s), 100)) + b'\n')
EOF
FastK -k31 -t1 -T1 -P"$d" -Nbig big.fa; echo "FastK exit $?"
python3 - <<'EOF'
import os, struct
k, nparts, minval, ibyte = struct.unpack('<4i', open('big.ktab', 'rb').read(16))
entry = (k + 3) // 4 + 2 - ibyte          # bytes per entry in a part
with open('.big.ktab.1', 'rb') as f:
    _, n = struct.unpack('<iq', f.read(12))
want, have = 12 + n * entry, os.path.getsize('.big.ktab.1')
print(f'entries in part header: {n}, bytes per entry: {entry}')
print(f'expected part size: {want}  actual: {have}  missing: {want - have}')
EOF
timeout 900 Tabex -C big | head -20
cd /; rm -rf "$d"
```

Observed (the counts 400 and 384 are impossible: every k-mer in this input occurs once):

```
FastK exit 0
entries in part header: 329999970, bytes per entry: 7
expected part size: 2309999802  actual: 2309995715  missing: 4087

Out of Order bc1a2d bc1a2d
 00 53
 f3 f3
 bd 60
 40 93
 da ec
 306782794: gttaacggagtcaaaattatgttccaaatcg =   400
 306782793: gttaacggagtcccatttatcgaagcattgt =   384
 306782794: gttaacggagtcaaaattatgttccaaatcg =   400
```

Expected: `missing: 0` and `Table is OK`.

Reproduced: **yes**. Upstream: none.

## FK-44: valid SAM records stop FastK, and SAM bases are read differently from BAM

**Suggested title:** SAM input: secondary records without SEQ, one-letter names and records without
optional fields stop FastK; N counts as `a`

`sam_record_scan` (io.c:1430-1490) stops the run on three kinds of valid SAM record:

- SEQ `*` on a secondary or supplementary record: "No sequence for read?" (io.c:1456) is checked
  before the `flags & 0x900` skip (io.c:1466). Aligners write secondary alignments without SEQ
  (minimap2 does by default), so FastK cannot read their SAM output, while the same records in BAM
  are skipped (io.c:1357).
- A one-character QNAME: "Empty header name" (`qlen <= 1`, io.c:1440). SAM allows one-character
  names, and `*` for none.
- A record with qualities and no optional fields: "No auxilliary tags in SAM record, file
  corrupted?" (io.c:1481). The 11 mandatory fields make a whole record. (Records with QUAL `*` and
  no optional fields got through in these tests.)

SAM bases also go through `IUPAC_2_DNA` (io.c:1398), which makes every byte below 0x80 a base: N,
and every other letter except B/C/S/Y (`c`), G/K (`g`) and T (`t`), is read as `a`. In BAM, N and
the other IUPAC codes are not acgt and break k-mers, as in FASTA. So the same reads count
differently as SAM and as BAM: one 100 bp read with an N in the middle gives 80 distinct 21-mers
from SAM and 59 from BAM (only 59 of its 21-mers avoid the N).

Suggested fix: skip 0x900 records before looking at SEQ; skip a record without SEQ with the existing
warning instead of stopping; accept one-character names and records without optional fields; break
k-mers at non-ACGT bases in SAM as in BAM and FASTA.

The block needs `samtools` on `PATH` for the BAM (tested with samtools 1.20).

```bash
d=$(mktemp -d)
python3 - "$d" <<'EOF'
import random, sys
random.seed(44)
d = sys.argv[1]
r = ''.join(random.choice('ACGT') for _ in range(100))
H = '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c\tLN:1000\n@RG\tID:x\n'
def rec(name, flag, pos, s, qual='*', tags='\tRG:Z:x'):
    return f'{name}\t{flag}\tc\t{pos}\t60\t100M\t*\t0\t0\t{s}\t{qual}{tags}\n'
files = {
    'ok':        rec('read1', 0, 1, r),
    'secondary': rec('read1', 0, 1, r) + rec('read1', 256, 201, '*'),   # SEQ * on a secondary
    'onechar':   rec('r', 0, 1, r),                                     # a one-letter QNAME
    'notags':    rec('read1', 0, 1, r, qual='I' * 100, tags=''),        # no optional fields
    'n':         rec('read1', 0, 1, r[:50] + 'N' + r[51:]),             # one N (also as BAM below)
}
for name, body in files.items():
    open(f'{d}/{name}.sam', 'w').write(H + body)
EOF
for f in ok secondary onechar notags; do
  FastK -k21 -t1 -P"$d" -N"$d/$f" "$d/$f.sam"; echo "$f.sam: exit $?"
done
samtools view -b -o "$d/n.bam" "$d/n.sam"
for f in n.sam n.bam; do
  FastK -k21 -t1 -P"$d" -N"$d/${f/./_}" "$d/$f"
  echo "$f: $(Tabex "$d/${f/./_}" -A | wc -l) distinct 21-mers"
done
```

Observed:

```
ok.sam: exit 0

FastK: No sequence for read?

*** Error Exit 1 ***
secondary.sam: exit 1

FastK: Empty header name

*** Error Exit 1 ***
onechar.sam: exit 1

FastK: No auxilliary tags in SAM record, file corrupted?

*** Error Exit 1 ***
notags.sam: exit 1
n.sam: 80 distinct 21-mers
n.bam: 59 distinct 21-mers
```

Expected: every file read (exit 0), the secondary record skipped, and the same count from `n.sam`
as from `n.bam`.

Reproduced: **yes**. Upstream: none.

## FK-45: CRAM input: small files fail, CRAM 3.1 and 2.1 crash, a missing reference crashes, every record is counted

**Suggested titles** (one issue each, or one with the three points):

- FK-45a: "CRAM files of 8 or fewer containers fail without a message (genes_cram_index increments
  i, not j)"
- FK-45b: "CRAM 3.1 and 2.1 files, and CRAMs whose reference cannot be found, segfault"
- FK-45c: "CRAM input counts secondary and supplementary records; BAM and SAM input skip them"

**FK-45a.** `genes_cram_index` (io.c:1760-1780) scans the first nine containers into `cash[10]`.
If the file ends among them (eight or fewer data containers), it copies them with
`for (j = 0; j < i; i++) zoff[j] = cash[i];`, which increments `i` instead of `j` and reads past
`cash`; FastK then stops with only `*** Error Exit 1 ***`. samtools puts 10,000 reads in a
container by default, so every CRAM of up to about 80,000 reads fails (in a separate test, 800
reads at 100 per container failed and 900 worked). Fix: `for (j = 0; j < i; j++) zoff[j] = cash[j];`.

**FK-45b.** CRAM 3.1 files (htslib 1.10.2, which FastK bundles, reports "Failure to decode slice")
and CRAM 2.1 files (no message) segfault. So does a reference-based CRAM whose reference htslib
cannot find (the file named by `@SQ UR:` moved, no `REF_PATH`): htslib reports "Unable to fetch
reference" and FastK goes on to crash rather than stop with a message. The CRAM reading loop
(io.c:1876-1900) does not check for decoding errors. Suggested fix: refuse versions the bundled
htslib cannot read (or update it), and stop with a message when a slice cannot be decoded.

**FK-45c.** The CRAM loop takes every record `cram_get_seq` returns; unlike the BAM (io.c:1357)
and SAM (io.c:1466) readers it has no `flags & 0x900` test. In this block 600 of the 3,000 records
are secondary or supplementary: FastK profiles 2,400 reads from the BAM and 3,000 from each CRAM it
can read, and the counts differ. Suggested fix: skip records with `flags & 0x900`, as for BAM.

The block needs `samtools` on `PATH` (tested with samtools 1.20) and Python 3.

```bash
d=$(mktemp -d)
python3 - "$d" <<'EOF'
import hashlib, os, random, sys
random.seed(45)
d = sys.argv[1]
seq = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
refs = {'chrA': seq(3000), 'chrB': seq(2000)}
with open(f'{d}/ref.fa', 'w') as f:
    for n, s in refs.items():
        f.write(f'>{n}\n{s}\n')
# a REF_PATH cache, as htslib looks references up by their MD5
os.mkdir(f'{d}/cache')
for s in refs.values():
    open(f'{d}/cache/' + hashlib.md5(s.encode()).hexdigest(), 'w').write(s)
H = '@HD\tVN:1.6\tSO:unsorted\n@RG\tID:x\n' + ''.join(f'@SQ\tSN:{n}\tLN:{len(s)}\n' for n, s in refs.items())
with open(f'{d}/reads.sam', 'w') as f:
    f.write(H)
    for i in range(3000):
        n = random.choice(list(refs)); p = random.randrange(len(refs[n]) - 100)
        flag = [0, 16, 256, 2048, 0, 16, 0, 16, 0, 16][i % 10]
        f.write(f'read{i}\t{flag}\t{n}\t{p+1}\t60\t100M\t*\t0\t0\t{refs[n][p:p+100]}\t*\tRG:Z:x\n')
EOF
cd "$d"
samtools faidx ref.fa
samtools view -b -o reads.bam reads.sam
opt="--output-fmt-option seqs_per_slice=100"
samtools view -C --output-fmt-option no_ref=1 -o few.cram reads.sam               # one container
samtools view -C --output-fmt-option no_ref=1 $opt -o noref.cram reads.sam         # 30 containers
samtools view -C -T ref.fa $opt -o ref.cram reads.sam                              # against ref.fa
samtools view -C --output-fmt-option no_ref=1 $opt --output-fmt-option version=3.1 -o v31.cram reads.sam
samtools view -C --output-fmt-option no_ref=1 $opt --output-fmt-option version=2.1 -o v21.cram reads.sam
reads() { Profex "$1" 1-# | grep -c '^Read'; }
same() { cmp -s "$1.hist" reads_bam.hist && echo "same counts as reads.bam" || echo "counts DIFFER from reads.bam"; }
for f in reads.bam noref.cram few.cram ref.cram v31.cram v21.cram; do
  FastK -k21 -t1 -p -P"$d" -N"${f/./_}" "$f"; rc=$?
  [ $rc = 0 ] && echo "$f: exit 0, $(reads ${f/./_}) reads profiled, $(same ${f/./_})" || echo "$f: exit $rc"
done
# the reference moved away: found by neither the UR tag nor the working directory
mkdir elsewhere; mv ref.fa ref.fa.fai elsewhere/
FastK -k21 -t1 -p -P"$d" -Nmoved ref.cram; echo "ref.cram, reference moved: exit $?"
REF_PATH="$d/cache/%s" FastK -k21 -t1 -p -P"$d" -Nref_path ref.cram; rc=$?
echo "ref.cram, REF_PATH: exit $rc, $(reads ref_path) reads profiled, $(same ref_path)"
```

Observed:

```
reads.bam: exit 0, 2400 reads profiled, same counts as reads.bam
noref.cram: exit 0, 3000 reads profiled, counts DIFFER from reads.bam

*** Error Exit 1 ***
few.cram: exit 1
ref.cram: exit 0, 3000 reads profiled, counts DIFFER from reads.bam
[E::cram_next_slice] Failure to decode slice
[E::cram_next_slice] Failure to decode slice
repro.sh: line N: PID Segmentation fault      FastK -k21 -t1 -p -P"$d" -N"${f/./_}" "$f"
v31.cram: exit 139
repro.sh: line N: PID Segmentation fault      FastK -k21 -t1 -p -P"$d" -N"${f/./_}" "$f"
v21.cram: exit 139
[E::fai_build3_core] Failed to open the file $d/ref.fa
[E::refs_load_fai] Failed to open reference file '$d/ref.fa'
[E::cram_get_ref] Failed to populate reference for id 0
[E::cram_decode_slice] Unable to fetch reference #0:1005-2917

[E::cram_next_slice] Failure to decode slice
[E::fai_build3_core] Failed to open the file $d/ref.fa
[E::refs_load_fai] Failed to open reference file '$d/ref.fa'
[E::cram_get_ref] Failed to populate reference for id 0
[E::cram_decode_slice] Unable to fetch reference #0:1005-2917

[E::cram_next_slice] Failure to decode slice
repro.sh: line N: PID Segmentation fault      FastK -k21 -t1 -p -P"$d" -Nmoved ref.cram
ref.cram, reference moved: exit 139
ref.cram, REF_PATH: exit 0, 3000 reads profiled, counts DIFFER from reads.bam
```

Expected: every file read, 2,400 reads profiled from each with the same counts as `reads.bam`, and
a message rather than a crash when the reference cannot be found.

Reproduced: **yes**. Upstream: none.

---

## FK-48: An empty FASTA record takes the next header line as its sequence

**Suggested title:** "An empty FASTA record swallows the next header line: two records merge,
positions shift, header letters are counted"

In the FASTA reader's state machine the newline that ends a header leads to `ASEQ` (io.c:690-695),
which adds every byte up to the next newline to the sequence (io.c:728-732); only `AEOL`, the state at
the start of a later line, checks for `>` (io.c:717-725). So the first line after a header is always
taken as sequence. After an empty record (a header followed straight by another header), the next
header line and the next record's bases become one record. Assemblies can hold empty records (some
pipelines leave them for contigs they removed), and then: there is one profile fewer; the merged
profile starts with one empty position per byte of the swallowed header, so positions in that record
are off by the header's length (MerquryFK's `_only.bed` intervals for it are shifted by exactly that);
and a header with k a/c/g/t letters in a row adds k-mers that are in no sequence. Suggested fix: go to
`AEOL` rather than `ASEQ` at the end of a header, so that a `>` at the start of the next line ends an
empty record.

```bash
d=$(mktemp -d)
cd "$d"
# three records, the first empty: FastK makes two profiles, the first 14 positions long
printf '>e\n>b x\nACGTTGCAAG\n>c\nGGCATTCAGC\n' > e.fa
FastK -k5 -T1 -t1 -p -P"$d" -Ne e.fa
echo "exit $?"
Profex e 1-2
# a header with five a/c/g/t letters in a row adds k-mers to the table
printf '>e\n>b acgta\nTTTTTTTTTT\n' > h.fa
FastK -k5 -T1 -t1 -P"$d" -Nh h.fa
Tabex -A h
```

Observed (two profiles where there are two non-empty records but three records; read 1 is `>b x`
plus b's bases, 14 bytes, so 10 positions with the first 4 empty; `>b acgta` adds `acgta` and the four
k-mers across it into `TTTTTTTTTT`, whose only k-mer is `aaaaa`):

```
exit 0

Read 1:
     0:     0
     1:     0
     2:     0
     3:     0
     4:     1
     5:     1
     6:     1
     7:     2
     8:     2
     9:     1

Read 2:
     0:     1
     1:     1
     2:     1
     3:     1
     4:     1
     5:     1
aaaaa	6
aaaat	1
aaata	1
aatac	1
acgta	1
atacg	1
```

Expected: three records, the first empty (no profile positions), b's profile 6 positions long; the
second table holding only `aaaaa 6`.

Reproduced: **yes**. Upstream: not reported (issues and PRs searched for "empty" and "header",
2026-12-30), but **fixed in 059ec64** (2026-12-15, after 1.2), whose `HSKP` goes to `AEOL`: at
13b5f7e this block prints the expected output (read 1 empty, read 2 six positions, the table only
`aaaaa 6`), plus a warning that sequences are short. FastK 1.2, and the fastk/1.2-c1 container
that runs MerquryFK at ToL, still have it.

---

## FK-49: FastK does not build from a fresh clone since 003fa0d

<!-- check: skip needs network (git clone) and builds FastK -->

**Suggested title:** "Build fails from a fresh clone since 003fa0d: HTSLIB lacks htscodecs and
hts_probe_cc.sh"

Commit 003fa0d ("Latest versions of htslib and ONElib", 2026-12-15) updated the bundled htslib
to 1.25. Its Makefile includes `htscodecs.mk` (HTSLIB/Makefile:152), which `configure` writes or,
failing that, its own rule makes by running `./hts_probe_cc.sh` and including
`htscodecs_bundled.mk` (HTSLIB/Makefile:132-135); and libhts.a is built from the sources in the
`htscodecs/` folder, a git submodule in htslib. None of the three is in the FastK repository, so
`make libhts.a` fails; FastK's Makefile goes on regardless (`cd HTSLIB; make libhts.a; cd ..`), and
the build stops at the link with `cannot find HTSLIB/libhts.a`. So no commit since 003fa0d,
including the fixes in 059ec64, 030e7d9, 19c2fbb and 13b5f7e, builds from GitHub. Suggested fix:
add `hts_probe_cc.sh`, `htscodecs_bundled.mk` and the htscodecs sources from the htslib 1.25
release tarball (which bundles them) to HTSLIB, and stop the top Makefile when `make libhts.a`
fails.

```bash
d=$(mktemp -d); cd "$d"
git clone -q https://github.com/thegenemyers/FASTK.git
cd FASTK
git log --oneline -1
make > build.log 2>&1
echo "exit $?"
grep -E 'not found|No such file|Error [0-9]' build.log
ls HTSLIB/htscodecs HTSLIB/htscodecs_bundled.mk HTSLIB/hts_probe_cc.sh
```

Observed (on Ubuntu 22.04, gcc 11.4):

```
13b5f7e Bug fixes to SAM/BAM/CRAM reading
exit 2
/bin/sh: 1: ./hts_probe_cc.sh: not found
Makefile:152: htscodecs.mk: No such file or directory
make[1]: *** [Makefile:135: htscodecs.mk] Error 127
/usr/bin/ld: cannot find HTSLIB/libhts.a: No such file or directory
make: *** [Makefile:26: FastK] Error 1
ls: cannot access 'HTSLIB/htscodecs': No such file or directory
ls: cannot access 'HTSLIB/htscodecs_bundled.mk': No such file or directory
ls: cannot access 'HTSLIB/hts_probe_cc.sh': No such file or directory
```

Expected: `make` builds FastK and the other programs, as it does at 0e24fb4.

Reproduced: **yes** (13b5f7e). Upstream: **#38** (posted 2026-12-30,
https://github.com/thegenemyers/FASTK/issues/38).

---

## FK-50: FastK before April 2021 splits k-mers over consecutive table entries

<!-- check: skip needs network (git clone) and builds two 2021 FastK commits -->

**Suggested title:** none: fixed in 64572b9 (2021-04-02), before v1.0.0. Kept as a record of how
tables made by earlier builds are damaged, since some are still in use.

The radix sort in MSDsort.c finishes small buckets (`THR0`, 15) with `shell_sort`, which then
groups equal records for `COUNT` (MSDsort.c:120-126 at 0c9c0d7). It sorts
`garray = array+digit`, the records from the current digit on, but compares
`mycmp(garray+j,array+i,cmp)`: record j from the digit on against record i from its start
(MSDsort.c:122). Equal records then seldom compare equal (only where their bytes happen to match
out of step, as in low-complexity k-mers), so each record of a k-mer in such a bucket makes its own
entry, with the count of that record, in consecutive entries; two different records could also
compare equal, and then the later one's records are counted in the earlier one's entry. The table
is still sorted (Tabex's CHECK passes it), its histogram counts each part as a k-mer, and a lookup
finds one of the parts. Any FastK built before 64572b9 does it, on any input: with -T1 and -T4
alike, 38,193,185 entries in place of 18,613,724 on 3 Mb of genome at 20x (10 kb reads, 1%
substitutions). 19,583,660 of those entries equal the one before; taken as one with it, the
table holds 64572b9's k-mers with 64572b9's counts but for 4,199 low-complexity k-mers (such as
`aaaaaaaaaaaaaaaaaaaaaaaaaaacaag`), missing, their counts added to an earlier k-mer's (3,447
k-mers, such as `aaaaaaaaaaaaaaaaaaaaaaaaaaacaaa`, 11 for 5). 64572b9 compares `garray+i`.

```bash
d=$(mktemp -d); cd "$d"
python3 - <<'PY'
import random
r = random.Random(50)
g = ''.join(r.choice('ACGT') for _ in range(20000))
comp = str.maketrans('ACGT', 'TGCA')
with open('reads.fa', 'w') as f:
    for i in range(200):
        s = r.randrange(len(g) - 2000)
        q = [b if r.random() >= 0.01 else r.choice('ACGT'.replace(b, '')) for b in g[s:s + 2000]]
        q = ''.join(q)
        f.write(f'>r{i}\n{q if r.random() < 0.5 else q[::-1].translate(comp)}\n')
PY
git clone -q https://github.com/thegenemyers/FASTK.git
cd FASTK
for c in 64572b9~1 64572b9; do
  git checkout -q $c
  make deflate.lib libhts.a FastK Tabex Histex > "$d/build.log" 2>&1 || echo "build of $c failed"
  t="$d/r_${c/\~/_}"
  ./FastK -k31 -t1 -T1 -P"$d" -N"$t" ../reads.fa
  echo "== $(git log --oneline -1)"
  ./Tabex "$t" CHECK 2>&1
  echo "k-mers in more than one entry: $(./Tabex "$t" LIST | awk '{print $2}' | uniq -d | wc -l)"
  ./Histex -h1:3 "$t" | tail -4
done
x=$(./Tabex "$d/r_64572b9_1" LIST | awk '$2 == p {print $2; exit} {p = $2}')
./Tabex "$d/r_64572b9_1" LIST | grep "$x"
./Tabex "$d/r_64572b9_1" "$x" | tail -1
./Tabex "$d/r_64572b9" "$x" | tail -1
```

Observed (on a compute node with a local /tmp, gcc 11.4): `0c9c0d7` is the commit before the fix.

```
== 0c9c0d7 Update io.c
Opening 31-mer table with 226,632 entries
The table is OK
k-mers in more than one entry: 14118
     Freq:        Count   Cum. %
 >=     3:        10308     4.5%
        2:          112     4.6%
        1:       216212   100.0%
== 64572b9 Bug in shell sort of MSDsort
Opening 31-mer table with 122,357 entries
The table is OK
k-mers in more than one entry: 0
     Freq:        Count   Cum. %
 >=     3:        19387    15.8%
        2:         2563    17.9%
        1:       100407   100.0%
         6: aaaaaacaacacacgaccttggtgcataatt =     1
         7: aaaaaacaacacacgaccttggtgcataatt =     1
         8: aaaaaacaacacacgaccttggtgcataatt =     1
         9: aaaaaacaacacacgaccttggtgcataatt =     1
        10: aaaaaacaacacacgaccttggtgcataatt =     1
        11: aaaaaacaacacacgaccttggtgcataatt =     1
        12: aaaaaacaacacacgaccttggtgcataatt =     1
        13: aaaaaacaacacacgaccttggtgcataatt =     1
        14: aaaaaacaacacacgaccttggtgcataatt =     1
        15: aaaaaacaacacacgaccttggtgcataatt =     1
        16: aaaaaacaacacacgaccttggtgcataatt =     1
        17: aaaaaacaacacacgaccttggtgcataatt =     1
        18: aaaaaacaacacacgaccttggtgcataatt =     1
        19: aaaaaacaacacacgaccttggtgcataatt =     1
aaaaaacaacacacgaccttggtgcataatt:     1 @ idx = 6
aaaaaacaacacacgaccttggtgcataatt:    14 @ idx = 6
```

Expected: one entry per k-mer, with the count of all its instances, as 64572b9 writes it (14 for
`aaaaaacaacacacgaccttggtgcataatt` here); the histogram and lookups then follow.

Reproduced: **yes** (0c9c0d7 against 64572b9). Upstream: fixed in 64572b9, before v1.0.0; not to
report. Tables FastK made before then are not mended by any FastK tool: mmkt reads equal
neighbouring entries as one k-mer, their counts added (see `notes/fastk_review.md`).

---

## Entries that are not bugs

**FK-28 (BAM/SAM semantics).** A design note: FastK keeps unmapped, QC-fail and duplicate records,
drops secondary and supplementary ones, and takes SEQ as stored (reverse-strand reads are not
reverse-complemented, so their profiles are in reference orientation). Not worth an issue, but one
sentence in the README on this would help people who profile aligned reads. (CRAM input skips
nothing: see FK-45c.)

**FK-29 (Histex output conventions).** Default range 1..100, the last row of `-A` output holds
everything >= HIGH with no marker, zero rows are omitted, `-G` replaces the last row. These are
conventions downstream tools rely on; not worth an issue. A documentation note on the folded last
row could prevent misreadings.

**FK-31 (Logex writes -T parts per output).** Each output table is a stub plus T hidden parts
whatever its size. A design choice; a possible feature request (one part for small outputs), not a
bug.

**FK-32 (defaults and resource use).** k=40, -T4, -M12, `-P $TMPDIR`, a ~1 GB sampling buffer even
for tiny inputs, 1+T or 1+2T files per table or profile set, no output on stdout. Quality-of-life
points rather than bugs; the default `-P` of `/tmp` matters on shared machines (FK-02, FK-14c), but
that is better argued in those issues than as a separate one.

**Typos in messages (from FK-26, FK-31, FK-32).** "Indx" (Tabex.c:231), "refer ta" (Logex.c:1396,
1398) and "Warming Sequences" (FastK.c:425). Worth one small issue or PR together, not one each:

```bash
d=$(mktemp -d); cd "$d"
printf '>a\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATA\n' > x.fa
FastK -k21 -T1 -t1 -P"$d" -NA x.fa 2>/dev/null; FastK -k21 -T1 -t1 -P"$d" -NB x.fa 2>/dev/null
Logex 'y=B' A B; echo "exit $?"
Tabex A 1x; echo "exit $?"
FastK -k21 -T1 -P"$d" -Nz x.fa 2>&1 | grep Warming
printf '>a\nACGTACGTACGT\n' > s.fa; FastK -k21 -T1 -t1 -P"$d" -Ns s.fa 2>&1 | grep Warming
```

```
Logex: Expression does not refer ta all the tables
exit 1
Tabex: Indx 1x is not an integer
exit 1
FastK: Warming Sequences are on average smaller than 1.5x k-mer size!
```

**FK-17 (32-bit read ids and profile lengths)** has no repro (see its entry); mention it in the
FK-42a issue.

**FK-40** is the same bug as FK-08.
