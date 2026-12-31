# FastK review for mmkt (2026-12-02)

Critical review of FastK (ref/FASTK, Gene Myers) as the tool mmkt replaces: bugs,
quirks downstream tools may rely on, and quality-of-life gaps, each with what mmkt
does now and what it should do.

**Evidence tags.** *Confirmed* = reproduced with the ref/FASTK binaries on tiny inputs
in `bench/out/review/` (commands below are run from that directory with
`F=../../../ref/FASTK M=../../bin`). *Code* = from reading the source only.
The items already known (empty FASTA record, profile codec bytes, part split vs -T,
Logex prompt/typo/`[]`/2^31 parts, -P collisions, default -P=/tmp) are not repeated
except where something new was found about them.

Inputs kept in `bench/out/review/`: nl.fa, nonl.fa, second.fa, crlf.fa, lf2.fa,
empty.fa, onlyN.fa, short.fa, ml.fq, hi.fa, long.fa (all < 4 KB).

---

## High

### FK-01 Mismatched input types make FastK delete the user's .gz inputs
- Where: io.c:2319 (`gz_ok = nfiles >= 3 || nfiles >= NTHREADS/2`), io.c:2328/2392/2438/2529
  (`if (gz_ok) Free_Gunzips(...)`), io.c:269-276 (`unlink(input[i].path)` when `zipd`).
- Category: bug (data loss). Severity: high. *Confirmed.*
- What happens: when gz_ok is true the File_Object path is the user's original .gz file
  (zipd = 1). On the error paths ("All files must be of the same type", IO-buffer Malloc
  failure) FastK calls Free_Gunzips, which unlinks every zipd file seen so far, i.e. the
  inputs. The condition is inverted: the temp copies (gz_ok false) are the ones that should
  be removed.
- Repro:
  ```
  cp r.fq.gz a.fq.gz; cp r.fq.gz b.fq.gz
  $F/FastK -k21 -T1 -t1 -P. -Nloss a.fq.gz b.fq.gz nl.fa
  #  FastK: All files must be of the same type   *** Error Exit 1 ***
  ls a.fq.gz b.fq.gz   # No such file or directory (both deleted)
  ```
  Realistic trigger: `FastK hifi1.fq.gz hifi2.fq.gz asm.fa.gz` (FASTQ+FASTA mix).
- mmkt now: reads every input in-process through mmft (gzip/BGZF/zstd sniffed); never
  creates, renames or deletes input files. Not affected.
- Recommendation: fix (already fixed by design). Add a regression test that inputs are
  untouched after any failing run (mixed formats, bad k, unreadable file).

### FK-02 Single gzipped input: decompressed copy left in -P (= /tmp by default), overwriting any same-named file there
- Where: io.c:183-195 (`system("gunzip -c path >SORT_PATH/root.fq")`, then `zipd = 0`),
  io.c:260-267 (`Free_File` unlinks only if `zipd`, which is now 0), io.c:2319.
- Category: bug (disk leak, data clobbering, silent corruption under concurrency).
  Severity: high. Leak and clobber *Confirmed*; concurrency corruption *Code*.
- What happens: with fewer gz files than T/2 (one .gz and the default -T4, or two .gz with
  -T>=6) FastK gunzips each input to `SORT_PATH/<root>.<ext without .gz>` and never
  deletes it, on success or failure. With the default `-P $TMPDIR` every
  `FastK reads.fq.gz` leaves the whole uncompressed read set in /tmp (very likely part of
  the admin's /tmp complaints). The temp name depends only on the input basename, so it
  (a) silently overwrites an existing file of that name in the -P dir (e.g. `-P.` next to
  `reads.fq` and `reads.fq.gz`), and (b) two concurrent runs on `s1/reads.fq.gz` and
  `s2/reads.fq.gz` with the same -P write the same temp file, giving wrong counts with no
  error. The `system()` call quotes nothing and its status is not checked (a failed gunzip,
  e.g. disk full, is counted as a truncated input).
- Repro:
  ```
  mkdir sp; $F/FastK -k21 -T4 -t1 -Psp -Ngz4 r.fq.gz; ls sp      # r.fq (718,032 bytes) left
  echo "my precious file" > r.fq; $F/FastK -k21 -T4 -t1 -P. -Nclob r.fq.gz
  head -1 r.fq                                                   # @r0  (overwritten)
  ```
  -T2/-T3 on the same file leave nothing (gz_ok true).
- mmkt now: decompresses in memory (mmft, threaded); no temp files at all; -P is accepted
  and ignored by the shim.
- Recommendation: fix (done by design). Keep "no temp files" as a stated guarantee; when
  engine 2 (external memory) arrives, put scratch in a unique `mkdtemp`-style directory
  under -P, remove it on success, error and SIGINT/SIGTERM, and never default to /tmp on
  this farm (default to the output directory).

### FK-03 Uncompressed FASTQ with `+name` separator lines is mis-split between threads (counts depend on -T)
- Where: io.c:440-506 `fast_nearest`, state UK, line 465
  (`alive = (c == '\n' && !(nl_2 || pl_1))`).
- Category: bug (silent wrong results). Severity: high. *Confirmed.*
- What happens: to split one uncompressed FASTQ between threads FastK seeks to a byte offset
  and takes the first `@` that starts a line, rejecting it only if the previous line was
  exactly `+` or empty. When the separator line repeats the read name (`+SRR...` — the
  default output of SRA `fastq-dump`, and older Illumina) a quality line that begins with
  `@` (Phred 31) is taken as a record start. The 4-line state machine never resyncs, so
  that thread's whole partition is parsed out of phase (quality strings and headers become
  "sequence").
- Repro (8,000 reads of 150 bp, `+SRR000001.i ...` lines, quality lines starting with `@`):
  ```
  FastK -k21 -T1: distinct=1,040,000    -T2: 520,910   -T3: 693,940   -T4: 261,300
        -T5: 624,780   -T6: 520,910   -T7: 595,010   -T8: 391,170
  mmkt  -T4: 1,040,000
  ```
  Generator: `python3 -c` writing `@SRR000001.{i} {i} length=150\n{seq}\n+SRR000001.{i} {i}
  length=150\n@{149 chars of '5?@ABCDEFGHI'}\n` (deleted after the test; 2.9 MB).
  gzipped FASTQ is not affected (whole files per thread); FASTA is not affected.
- mmkt now: mmft parses records sequentially (parallel decompression only), correct at any -T.
- Recommendation: fix (done). If mmkt ever splits plain FASTQ by byte offset, resync by
  validating 4 consecutive lines (`@`, seq, `+`, qual with len(qual) == len(seq)) rather
  than one character. Add this file shape to the test set.

### FK-04 FASTA without a final newline: last record dropped; with several files it is fused with the next file's first record
- Where: io.c:738 (`if (state == AEOL) END_SEQ(0)`: a file ending inside a sequence line is
  in state ASEQ, so its last read is never closed), olen is not reset between files
  (io.c:633-745).
- Category: bug (silent wrong results). Severity: high. *Confirmed.*
- What happens: one file: the last record disappears (read count one short, its k-mers
  missing). Several files: the unterminated last record of file i and the first record of
  file i+1 become one read, adding k-1 junction k-mers that exist in neither sequence.
- Repro (two 200 bp records, k=21):
  ```
  $F/FastK -k21 -T1 -t1 -p -P. -Nnonl nonl.fa     # 180 distinct, 1 profile (expected 360, 2)
  $F/FastK -k21 -T1 -t1 -p -P. -Ntwo nonl.fa second.fa
  #  560 distinct (expected 540); profiles 180, 380 positions (expected 180,180,180)
  ```
  Many tools (Python writers, `printf`, some aligner outputs) omit the final newline.
- mmkt now: correct (360 / 540, 3 profiles).
- Recommendation: fix (done). Keep the two inputs as regression tests.

### FK-05 FastK hangs forever when the number of gzipped files is in (T, 1.5T]
- Where: io.c:2294 (`parm` has NTHREADS entries) vs io.c:2374-2392 (`ITHREADS = nfiles` when
  `nfiles <= 1.5*NTHREADS`, then `parm[t]` written for t < ITHREADS).
- Category: bug (heap overflow, then infinite loop). Severity: high. *Confirmed.*
- What happens: e.g. 5 or 6 .gz files with -T4, 3 with -T2, 9-12 with -T8, 17-24 with
  -T16. valgrind: "Invalid write of size 8 ... 0 bytes after a block of size 352 alloc'd" in
  Partition_Input; without valgrind the process spins at 100% CPU indefinitely after
  printing "Even split not possible...". 4 or 7 files at -T4 work.
  ```
  for n in 4 5 6 7; do timeout 30 $F/FastK -k21 -T4 -t1 -P. -Ng$n $(yes a.fq.gz | head -$n); done
  # n=4 exit 0; n=5 exit 124 (hung); n=6 exit 124; n=7 exit 0
  ```
  Killed runs also leave scratch files (`ovf.0.T0..T4` were left in the -P dir).
- mmkt now: not affected (no per-file thread partition).
- Recommendation: fix (done). Test 1..2T gz inputs at a few -T values.

### FK-06 Input with no valid k-mer crashes FastK (segfault); empty input fails with a nonsense message
- Where: not located (crash after "Even split not possible"); empty input: FastK.c:419-429
  (gsize/ratio from an empty first block give a garbage NPARTS).
- Category: bug. Severity: high for pipelines (one all-N window or tiny contig kills a run).
  *Confirmed.*
- What happens:
  ```
  $F/FastK -k21 -T1 -t1 -p -P. -NonlyN onlyN.fa   # 500 N: Segmentation fault (139), leaves onlyN.NS.T0
  $F/FastK -k21 -T1 -t1 -p -P. -Nshort short.fa   # reads of 8 and 3 bp: Segmentation fault
  $F/FastK -k21 -T1 -t1 -p -P. -Nempty empty.fa   # "Cannot open 768614343 files simultaneously",
                                                  #  then "sh: Fastrm: not found", "Could not clean up!"
  ```
  Same with `-t1`, `-p` or neither. One valid k-mer anywhere is enough to avoid it.
  ploidyspec's windowed mode runs FastK per window, so a window inside an assembly gap
  would crash it.
- mmkt now: exit 0 and writes valid empty .hist/.ktab/.prof (FastK's Histex/Tabex read
  them; profiles of reads shorter than k are empty).
- Recommendation: fix (done). Keep as tests. Consider a stderr warning "no valid k-mers in
  input" (not an error).

### FK-07 A failed run deletes the previous run's good outputs
- Where: FastK.c:181-221 `Clean_Exit` (`rm -f PATH/ROOT.hist PATH/ROOT.ktab PATH/ROOT.prof`
  and the hidden parts), called on almost every error, including argument-level ones found
  late (k < 5 is only checked in split.c:769, after the input is read).
- Category: bug (data loss). Severity: high. *Confirmed.*
- Repro:
  ```
  $F/FastK -k21 -T1 -t1 -p -P. -Ngood nl.fa     # good.hist good.ktab .good.ktab.1 good.prof ...
  $F/FastK -k3  -T1 -t1    -P. -Ngood nl.fa     # FastK: K-mer must be at least 5
  ls good.*                                     # all gone
  ```
  ploidyspec skips rebuilding when `<prefix>.ktab` exists, so a failed re-run silently
  turns cached tables into missing ones.
- mmkt now: validates k before reading input (`Counter::new(k)?`), has no delete-on-error.
  But see M-6: a crash part-way through a rewrite leaves an old stub with new parts.
- Recommendation: fix (mostly done). Validate every argument before any I/O; on error,
  remove only files this run created; write outputs to temp names and rename at the end.

### FK-08 Logex spins forever when an output table exists and stdin is at EOF
- Where: Logex.c:1332-1345 (`while ((x = getc(stdin)) != '\n')` never sees '\n' at EOF).
- Category: bug (hang). Severity: high for batch use (LSF jobs have stdin = /dev/null).
  *Confirmed.* (The prompt itself is known; the infinite loop is new.)
- Repro:
  ```
  $F/Logex 'tAB=A&.B' tA tB                         # creates tAB.ktab
  timeout 5 $F/Logex 'tAB=A&.B' tA tB < /dev/null   # exit 124: "Output table ./tAB.ktab already
                                                    #  exists, continue? " then 100% CPU forever
  ```
  Only table mode; `-H` (ploidyspec) does not prompt.
- mmkt now: logex.rs does not prompt (overwrites).
- Recommendation: fix. Never read stdin. Default: overwrite (as FastK, Histex etc. do), or
  `--no-clobber` to refuse with an error; in the Logex shim, overwrite silently.

### FK-09 Logex segfaults when an output path's directory does not exist
- Where: Logex.c:1437-1440 (per-thread part `fopen` unchecked), 1509 (stub), 1545 (hist).
- Category: bug. Severity: medium-high. *Confirmed.*
  ```
  $F/Logex 'nodir/x=A&.B' tA tB      # Segmentation fault (139)
  $F/Logex -H 'nodir/x=A&.B' tA tB   # Segmentation fault (139)
  ```
- mmkt now: File::create with path context, so a clear error.
- Recommendation: fix (done); check all output dirs before starting the merge.

---

## Medium

### FK-10 CRLF line endings: '\r' is read as a base
- Where: io.c:713-736 (ASEQ/QSEQ add every non-'\n' byte).
- Category: bug. Severity: medium. *Confirmed* (FASTA); FASTQ by *Code*.
- What happens: every line end inserts an invalid base: in FASTA the k-1 k-mers spanning
  each line break are lost and each profile gets one extra (zero) position per line.
  ```
  crlf.fa (2 x 200 bp, record a split over two CRLF lines):
  FastK: 340 distinct (expected 360); profile of read 1 has 182 positions (expected 180), read 2 181
  ```
- mmkt now: correct (360; 180/180).
- Recommendation: fix (done; mmft strips '\r').

### FK-11 Input type is decided by file-name suffix only
- Where: io.c:137-163 (`Fetch_File`: 17 lower-case suffixes; matching is case-insensitive
  but the file opened is `root + lower-case suffix`).
- Category: QoL / bug. Severity: medium. *Confirmed.*
- What happens: `x.fna`, `.fas`, `.fsa`, `.fa.bgz`, files without an extension, `/dev/stdin`,
  process substitution and `-` are refused ("Cannot open ... as a .cram|[bs]am|f{ast}[aq][.gz]|db|dam
  file"); `UP.FA` / `reads.FASTQ.GZ` are refused too (it looks for `UP.fa`). A bare `-` is
  silently ignored as an empty option. A file named `x.fa.cram` would be read as CRAM when
  `x.fa` is given and missing.
- mmkt now: mmft sniffs content (FASTA/FASTQ/GenBank; plain/gzip/BGZF/zstd), reads `-` as
  stdin; the shim keeps FastK's "extension may be omitted" lookup (`resolve_input`).
- Recommendation: fix (done). See M-1 for the stdin output name.

### FK-12 `-P` refuses relative paths that start with `..` or a dot-name
- Where: FastK.c:364-375 (also Fastmerge.c:550-558).
- Category: bug. Severity: medium (low impact for mmkt since -P is ignored). *Confirmed.*
  ```
  $F/FastK -k21 -T1 -t1 -P.. -Npdd nl.fa          # FastK: -P option: . not followed by /
  $F/FastK -k21 -T1 -t1 -P../review -Npdd nl.fa   # same
  ```
- mmkt now: -P ignored.
- Recommendation: keep ignoring, but check that the directory exists so scripts that pass a
  bad -P still fail the same way (optional).

### FK-13 Missing output directory is found only after all the work, with a misleading message
- Where: count.c:1891-1909 (`.hist` opened at the very end, open() unchecked; only the last
  write is checked), table.c:427-489, merge.c.
- Category: QoL / bug. Severity: medium. *Confirmed.*
  ```
  $F/FastK -k21 -T1 -t1 -p -P. -Nnodir/out long.fa
  # FastK: Cannot write to nodir/out.hist.  Enough disk space?   (+ "Fastrm: not found", exit 1)
  ```
  On a read set this is hours of compute lost.
- mmkt now: reads and counts first, then fails at `write_hist` with the path and OS error
  (clear, but still late).
- Recommendation: fix: check (create-and-remove a probe, or at least `metadata(dir)`) that
  the output directory exists and is writable before reading input.

### FK-14 Clean_Exit: shell commands with unquoted paths, Fastrm by bare name, globs over other runs' scratch, no signal cleanup
- Where: FastK.c:181-221; table.c:427.
- Category: bug / QoL. Severity: medium. Fastrm and leftovers *Confirmed*; the rest *Code*.
- What happens: cleanup is `system("rm -f ...")` with unquoted PATH/ROOT/SORT_PATH (a space
  in -N/-P splits words, so `rm -f` targets other paths; `*` etc. glob), runs one command
  twice, calls `Fastrm` by bare name (not on PATH: "sh: 1: Fastrm: not found", "Could not
  clean up !", exit 1 whatever the original status — ploidyspec prepends FastK's dir to
  PATH for this), and deletes `SORT_PATH/ROOT.*.[TLP]*`, which also matches the scratch of
  another run with the same root in the same -P (that run then dies "File ... should exist
  but doesn't?"). Nothing is cleaned on SIGTERM/SIGKILL/MEMLIMIT: killed runs above left
  `ovf.0.T0..T2`, `ovf5.0.T0..T4`, `onlyN.NS.T0`.
- mmkt now: no scratch files; no shell-outs.
- Recommendation: fix (done). Never use a shell for file operations.

### FK-15 Multi-line FASTQ is silently misparsed
- Where: io.c:686-711 (fixed 4-line FASTQ state machine).
- Category: bug. Severity: medium (multi-line FASTQ is rare). *Confirmed.*
  ```
  ml.fq (3 reads of 120 bp, sequence and quality wrapped at 60):
  FastK: 5 "reads", 80 distinct (expected 3 reads, 300 distinct); exit 0
  mmkt:  "reading ml.fq: malformed FASTQ record at byte 0 (only 4-line FASTQ is supported)", exit 1
  ```
- mmkt now: errors out (good). The message says "byte 0"; the problem is the record's 3rd line.
- Recommendation: keep failing loudly (or support wrapped FASTQ in mmft); improve the
  error position (mmft).

### FK-16 `Tabex -A` on an empty table prints "Nothing found in range given !" to stdout
- Where: Tabex.c:376-377 (checked before -A is considered).
- Category: quirk that breaks parsers. Severity: medium. *Confirmed* (output); the
  ploidyspec failure is from reading its code.
- What happens: stdout is `\nNothing found in range given !\n`, exit 0. ploidyspec's
  `dump_high_copy_kmers` splits each line and does `int(parts[1])` → `ValueError:
  invalid literal for int() with base 10: 'found'`. With FastK an empty table could only
  come from a table built with -t N where nothing reaches N (FastK segfaults on inputs with
  no k-mers, FK-06); with mmkt it also comes from all-N/short inputs.
- mmkt now: replicates the message exactly (table.rs:145), including with -A.
- Recommendation: deviate: with -A print nothing to stdout for an empty range (message to
  stderr, or nowhere); keep the message in the default report style. Tell ploidyspec.

### FK-17 32-bit read ids and profile lengths in profiles and Profex
- Where: libfastk.h:99 (`int nreads` in Profile_Index), libfastk.c:1592; Profex.c:100-101,
  135, 146 (`int id1, id2, plen`; `plen = Fetch_Profile(...)` returns int64).
- Category: bug (limits). Severity: low-medium. *Code.*
- What happens: more than 2^31 reads (large short-read sets) or a profiled sequence of more
  than 2^31 k-mer positions (some plant/amphibian chromosomes) overflow; read ids above
  2^31 cannot be addressed.
- mmkt now: usize in Profiles/parse_read_ranges.
- Recommendation: keep 64-bit throughout; add a test that a > 2^31 count is at least not
  truncated in the API (unit test, not data).

### FK-18 Logex/Histex/FastK file formats have no magic, version or length check
- Where: libfastk.c:50-91 (Load_Histogram reads header and body without checking read()
  results or file size), libfastk.c:413-449 (stub), Open_Profiles.
- Category: QoL. Severity: medium. *Confirmed.*
  ```
  cp tA.ktab bogus.hist; $F/Histex -A bogus     # "1  25769803776", exit 0
  printf hello > trunc.hist; $F/Histex trunc    # "Histex: Out of memory (Allocating histogram)"
  ```
- mmkt now: same nonsense for the renamed stub (header fields look valid; file length not
  checked); truncated file → "Histex: Cannot open trunc" (the shim drops mmkt's real error,
  M-2). Tables are well validated (stub length vs index, part sizes vs counts, k match).
- Recommendation: in `Histogram::read_from`/`open`, require file length == 28 + 8*(high-low+1)
  and `high <= 32767`, `k` in 1..=1024; surface the real error. Native formats: magic,
  version, k, flags, counts, checksum.

---

## Low

### FK-19 Bytes >= 0x80 in sequences index translation tables with a negative index
- Where: split.c:1035/1032 (`char *s; int x = s[p]; Tran[x], Cran[x], Dran[x]`), also
  split.c:165/203.
- Category: bug (UB). Severity: low. *Confirmed harmless in this build* (hi.fa with 0xE9 gives
  the same table/profile as with N: 59 distinct, 22 zero positions), so results depend on
  what lies before those arrays.
- mmkt now: byte-indexed lookup, treats it as invalid.
- Recommendation: nothing; add hi.fa to tests.

### FK-20 `-v` reports memory in the wrong unit
- Where: FastK.c:165 (`ru_maxrss` is KB on Linux, divided by 1e6, printed as "MB").
- *Confirmed*: run with 80,196 KB max RSS prints `Total Resources: ... 0MB`.
- mmkt now: -v prints times only.
- Recommendation: mmkt -v should print peak RSS correctly (useful for bq -M sizing).

### FK-21 Outputs created executable (mode 0777 & ~umask)
- Where: count.c:1068, 1590, 1897 (`S_IRWXU|S_IRWXG|S_IRWXO`).
- *Confirmed*: `.hist` is `-rwxr-xr-x`; `.ktab` parts are 0644 (table.c uses 0666).
- mmkt now: 0644.
- Recommendation: nothing.

### FK-22 Odd `-N` values
- Where: FastK.c:406-408 (`Root(OUT_NAME, "")`, `PathTo`).
- *Confirmed*:
  - `-Nod/` writes hidden `od/.hist`, `od/.ktab`, `od/..ktab.1` (root is empty).
  - `-Nnf/foo.ktab` → `foo.ktab.hist`, `foo.ktab.ktab`, `.foo.ktab.ktab.1` (used verbatim;
    `Tabex nf/foo.ktab` then cannot open it). Fastmerge refuses such names
    (Fastmerge.c:588 "Target name cannot have a .hist, .ktab, or .prof suffix").
  - mmkt shim differs and is inconsistent within one run: `-Nnm/foo.ktab` → stub
    `foo.ktab` + `.foo.ktab.1` but `foo.ktab.hist`, `foo.ktab.prof`; `-Nnm/bar.hist` →
    `bar.hist` (the histogram) + `bar.hist.ktab`.
- Recommendation: shim: reject an empty root and names ending in .hist/.ktab/.prof with a
  clear error (as Fastmerge), or treat -N verbatim everywhere; native CLI: strip one known
  extension and use the same root for all outputs.

### FK-23 FastK writes `.xxx` in the current directory and lowers RLIMIT_NOFILE
- Where: FastK.c:473-489.
- *Code.* It creates/unlinks `./.xxx` to learn the next fd (concurrent runs in one cwd race
  harmlessly; a read-only cwd gives tid = -1), then sets the soft limit to exactly what it
  computes, which can be lower than before.
- mmkt now: n/a.

### FK-24 Fastmerge: top-bucket instance count misses k-mers whose summed count is exactly 32767
- Where: Fastmerge.c:321 (`if (icnt > 0x7fff)`; FastK's own counter uses `>= 0x7fff`,
  MSDsort.c:498/519).
- *Code.* A merged k-mer with total exactly 32767 goes to hist[32767] but its instances are
  not added to the I(32767) header value.
- mmkt now: `mmkt merge` uses `>=` (tests/merge.rs checks a sum of exactly 32767 against counting all the data at once).
- Recommendation: in `mmkt merge`, use `>=`; compare against FastK on a synthetic case and
  document the difference if kept exact.

### FK-25 Profex quirks
- Profex on a profile set with 0 reads: `Profex: range (null) is empty!`, exit 1
  (Profex.c:156 prints argv[c] when argv[c] is NULL). *Confirmed.* mmkt: exit 0, no output
  (keep).
- Profex.c:122 `oneAddProvenance(file1,"1.0","%s >?.prf",command)` misses the program-name
  argument, so the command line is used as a printf format (UB if it contains '%'). *Code.*
  mmkt does not do -1 output.

### FK-26 Tabex addresses
- Tabex.c:229 parses an index with `sscanf("%d")` (no entries past 2^31 addressable);
  a DNA address is not canonicalised, so `Tabex T <non-canonical k-mer>` finds nothing;
  "Indx" typo. *Code.*
- Recommendation: keep compatible in the shim; the library `get()`/native CLI lookup should
  canonicalise.

### FK-27 Homopolymer compression (-c) is case-sensitive
- Where: io.c ADD macro (`c != lastc`, io.c:557-570), io.c:284-294 `homo_compress`. *Confirmed.*
- `AaAa` is not a homopolymer run for FastK; runs of N collapse to one N.
- Details (FASTA/FASTQ, the ADD path): runs join across line breaks; `lastc` is 0 at the start of
  each input block (io.c:647) and NUL after each record (END_SEQ, io.c:548), so a NUL byte at the
  start of a record is dropped. SAM/BAM (`homo_compress` from Add_Data_Block, io.c:309) always
  keeps a read's first byte. `-bc` is applied after compression (split.c:154, 1075: `s +=
  BC_PREFIX` on the stored, compressed read), and a read left with fewer than k bases has an empty
  profile. `-bc` is parsed as option `b` whose value must start with `c` (FastK.c:257-265), so its
  messages are `-c '…' argument is not an integer` and `Bar code prefiex must be non-negative`,
  `-b`/`-bx` give `--b is not a legal optional argument`, and `-cbc3` (flags) gives `-b is an
  illegal option`. Values over 2^31 wrap (`-bc4294967296` is 0).
- mmkt (2026-12-04): reproduced: `--hoco`, `--skip N` (`mmkt count`, `mmkt profile`), `-c`,
  `-bc<int>` in `mmkt compat count` with FastK's parsing and messages (values over 2^31-1 are
  refused). bench/compare_hoco.sh: identical .hist, tables and profiles (-p, -p:TABLE) for
  FASTA, FASTQ, gzip, mixed case, N runs, reads shorter than k and the prefix, k 5..32. Except
  FK-46 and FK-47.

### FK-28 BAM/SAM semantics (for the mmst-based reader)
- Where: io.c:1357, 1466 (skip records with flag & 0x900), io.c:1317-1400.
- *Code.* FastK keeps unmapped, QC-fail (0x200) and duplicate (0x400) records, drops
  secondary/supplementary, and takes SEQ as stored (no reverse-complement of reverse-strand
  mapped reads, so their profiles are in reference orientation). '=' maps via INT_2_IUPAC.
- Recommendation: when adding BAM/CRAM with mmst, match this (counts are unaffected by
  orientation; profiles and read order are).

### FK-29 Histex output conventions (keep, document)
- Default range 1..100; the last row is ">= HIGH" in -A output with no marker; zero rows are
  omitted in -A; -G replaces the last row (1000) by instances(>=1000)/1000 (Histex.c:241-242).
  ploidyspec's `sum_hist_distinct` (sum of column 2 of `Histex -A`) relies on the fold into
  the last row. mmkt replicates; keep. A native `mmkt hist --tsv --all` (full range, every
  row, explicit `>=` marker or a separate `ge` column) would avoid misreadings.

### FK-30 Unchecked I/O everywhere
- *Code.* read()/write()/fwrite()/fopen() results ignored in libfastk.c (histogram, stub and
  part headers), count.c:1077-1079 and 1898-1904, Logex.c 1058/1193/1509-1527/1545-1553,
  io.c read loops (a read() of -1 is treated as an empty block; short reads shift the
  IO_BLOCK arithmetic). Disk-full or I/O errors can yield truncated outputs with exit 0.
- mmkt now: `write_all`/`at(path)?` everywhere checked so far.
- Recommendation: keep; also fsync is not needed, but check `flush()` results on BufWriters
  (profile.rs does).

### FK-31 Logex writes -T parts per output (default 4) regardless of size; typo "refer ta"
- Logex.c:1436-1440. Each pairwise intersection table is 1 stub + 4 hidden files.
  mmkt's logex.rs keeps the typo for message compatibility (fine) and `threads` parts.
- Recommendation: native default 1 part; shim may keep -T parts.

### FK-32 Defaults and resource use (QoL)
- k=40 (mmkt only supports 5..32 yet), -T4, -M12 (GB), -P=$TMPDIR; scratch named from the
  root only (known); FastK -p uses ~13 bytes/bp (ploidyspec measured); Get_First_Block
  allocates a ~1 GB sampling buffer even for tiny input (io.c:2606-2620, mostly untouched
  pages); the "Warming Sequences..." typo (FastK.c:425); no stdout output for anything;
  every table/profile is 1+T or 1+2T files, which is why FastK ships Fastrm/Fastmv/Fastcp
  and ploidyspec carries its own rename code for hidden shards (chrom_reconcile.py:386).

### FK-33 Fastmerge drops k-mers that sort before the largest table's first index prefix
- Where: Fastmerge.c main, thread partition: thread 0 starts each table at
  `GoTo_Kmer_Entry(pivot[0])`, the pivot's (largest table's) first entry cut to its
  first `ibyte` bytes, not at entry 0.
- *Confirmed* (2026-12-02): A = 200 12-mers all starting `cc`, B = one poly-A run;
  `Fastmerge -t -h M A B` gives 184 entries, A + B hold 185: `aaaaaaaaaaaa` (only in B)
  is missing from the table and the histogram, at -T1 and -T2.
- Rarely hit by large read tables (the largest table almost always has a k-mer with the
  smallest prefix), but small or skewed tables lose k-mers silently.
- mmkt: `mmkt merge` / Fastmerge shim start every table at 0 (documented difference).

### FK-34 Fastmerge with 2 or 3 sources writes out-of-order and duplicated k-mers
- Where: Fastmerge.c table_thread: `if (ntabs > 3) for (x = ntabs/2; ...) reheap(...)`,
  so with 2 or 3 tables the heap is never built; every thread emits table 0's first
  k-mer first whatever the others hold, and equal first k-mers are not grouped.
- *Confirmed*: two small tables at -T1: the first entry `aaaaaaaccccccaacaggat 14` is out of
  order and the same k-mer appears again later with 29 (should be one entry of 43, as
  `Logex 'A |+ B'` gives). chr1 + chr2 k23 tables at -T1: 63,215,730 entries vs
  63,215,729 (one duplicate); one per thread range in general. The histogram counts the
  duplicates, and FastK's readers assume sorted tables (lookups can miss).
- With >= 4 sources mmkt's merge matches Fastmerge byte for byte (stub, every part,
  histogram) over -T1..4, -#1..3 and -S slices, at k 12, 21, 32 (bench/compare_merge.sh).
  With 2 or 3, mmkt matches Logex 'A |+ B'. Fastmerge also crashed (segfault) once and
  reported "Could not write to file ..., out of disk space?" on quota-free Lustre in a
  few runs of bench/compare_merge.sh with 3 sources (not investigated).
- *In ToL's tables* (all 7,094 read tables opened with mmkt 0.8.0, 2026-12-30): 1,063 have
  misplaced entries (6,438 mended). By the read sets their fastk.fofn lists: 263 of 294 with 2,
  99 of 104 with 3, 0 of 1,860 with 1, 0 of 115 with 4 or more, and 701 of the 4,713 with no
  fofn (so a count by fofn, 282 in 0.8.0's notes, misses most). Effect seen: MerquryFK's
  completeness misses up to 6 solid k-mers (daAchPtar1, lcPonCord1; FastK's Logex on the same
  inputs gives MerquryFK's number, mmkt's combine mmkt's). Six more tables from 2021, refused by
  0.8.0: five hold k-mers in consecutive entries with their counts split, FastK's own bug FK-50
  (read since, one entry per k-mer); fDanRer4, one too, has a damaged index (see FK-50). Two (ilMimTili1,
  uyRhoBalt1) have a part whose size disagrees with its header: damaged files. FK-34's mend now
  only moves X to its place; X and its second are then read as one, as FK-50's split k-mers.

### FK-35..FK-42 Found by differential fuzzing (2026-12-02)
Details and run counts in notes/fuzz_report.md; repros in bench/fuzz/repro/fastk_bugs/. In each,
mmkt agrees with a naive model.
- **FK-35 (wrong result)** `FastK -p` can drop the profile of a final empty read (129 profiles for
  130 records; depends on the block layout). 886 of ~105,000 Profex comparisons in the fuzzer.
  More generally (notes/fastk_repros.md), every read after the last read with a k-mer that falls
  in a later merge panel loses its profile. Reads shorter than k are common at large k, so it
  shows most there: 148 of the 207 cases in the k 5-64 fuzz run (2026-12-05) were at k > 32
  (2,000 of 2,001 reads shorter than k 63: 1,024 profiles).
- **FK-36 (wrong result)** `FastK -p:TABLE` sometimes gives the last k-mer of a read count 0
  (`-k6 -p:ref` on `caactctat`: `63 5 13 0`, the last should be 10).
- **FK-37 (wrong result)** Tabex address lookups near the end of a table return the wrong k-mer
  (libfastk.c `GoTo_Kmer_Index`, the `inver` lookup); index and DNA-prefix addresses alike.
- **FK-38 (crash / wrong result)** Logex at -T > 1 with an empty input table segfaults about a third
  of the time and sometimes writes a wrong table silently (-T1 is stable). Hit in practice by a
  chromosome table that came out empty (a bad sequence ID in a bench script, 2026-12-02).
- **FK-39 (crash)** Logex segfaults on a top-level `#(...)` with a filter inside (`f=#(A[2-] |+ B)`).
- **FK-40 (hang)** Logex's "Output table ... already exists, continue?" spins at 100% CPU when stdin
  is at end of file.
- **FK-41 (undefined)** An empty filter (`A{}`, `A[]`) leaves the range uninitialised; it acts as
  `{0}`. mmkt keeps nothing (could reject `[]`/`{}` as a syntax error).
- **FK-42 (QoL)** Integer options and Tabex indices are read into an int: `-T4294967297` is `-T1`,
  `Tabex t 4294967297` lists entry 1, `Logex -h3:4294967298` is `-h3:2`. Logex segfaults when it
  runs out of file descriptors (many threads). mmkt matches the int reading for -h and refuses -T
  above 4096.

### FK-43 Table parts over 2 GiB lose 4,087 bytes (found by bench/validate/real_reads.sh, 2026-12-03)
- *Code.* table.c caps its output buffer at `0x7ffffff8` bytes (`BUFLEN_UINT8`, l. 370) and flushes it
  with one `write(afile,abuf,c)` of up to 2^31-9 bytes (a whole number of entries), checking only
  `< 0`. Linux writes at most `0x7ffff000` bytes per call (MAX_RW_COUNT), so 4,087 bytes of that
  flush are dropped, while `anum += c` puts the full count in the part's header.
- *Hits* a part file over 0x7ffff000 bytes whose buffer is over 0x7ffff000 bytes, i.e.
  SORT_MEMORY/((NPARTS+1)*T) beyond it: with the default -M12, `-T1` (and `-T2` with one block).
- *Seen:* `FastK -k31 -t1 -T1` on ddMalSylv1 hap1 (GCA_965277935.2, 604.5 Mb): the header says
  370,290,613 entries (2,592,034,303 bytes) but the part has 2,592,030,216 bytes, on Lustre and on
  node-local /tmp alike; it first differs from mmkt's at byte 12 + 0x7ffff000 + 1. Entries past that
  point are misaligned (4,087 is not a multiple of 7), so Tabex/Logex/-p:TABLE read garbage there.
  mmkt refuses the table ("part should hold 370290613 entries of 7 bytes"); its own T1 table has the
  right size and the same stub and hist as FastK's.
- Recommendation: loop on short writes (as `write_all` does).

### FK-44 Valid SAM records stop FastK; SAM N counts as a (found adding SAM/BAM/CRAM input, 2026-12-03)
- *Code.* `sam_record_scan` (io.c:1430-1490): SEQ `*` is fatal ("No sequence for read?", l. 1456)
  even on records the 0x900 test (l. 1466) would skip, so SAM with secondary alignments stored without
  SEQ (minimap2's default) cannot be read; a one-character QNAME (or `*`) is "Empty header name"
  (`qlen <= 1`, l. 1440); a record with qualities and no optional fields is "No auxilliary tags in SAM
  record" (l. 1481). SEQ goes through `IUPAC_2_DNA` (l. 1398), which makes every byte below 0x80 a
  base (N and most letters read as `a`), while BAM's N breaks k-mers: one 100 bp read with an N gives
  80 distinct 21-mers as SAM, 59 as BAM.
- mmkt: skips records without SEQ (as BAM), accepts one-letter names and records without tags, and
  keeps FastK's SAM base table so that SAM counts match FastK's.

### FK-45 CRAM input (found adding SAM/BAM/CRAM input, 2026-12-03)
- *a, code.* `genes_cram_index` (io.c:1760-1780): when the file ends within the first nine container
  scans (8 or fewer data containers), the copy loop `for (j = 0; j < i; i++) zoff[j] = cash[i];`
  increments `i`; FastK stops with only "*** Error Exit 1 ***". samtools writes 10,000 reads per
  container, so every CRAM of up to ~80,000 reads fails.
- *b, seen.* CRAM 3.1 and 2.1 files segfault (the bundled htslib is 1.10.2), and so does a
  reference-based CRAM whose reference cannot be found (htslib's "Unable to fetch reference", then a
  crash); decoding errors are not checked (io.c:1876-1900).
- *c, code.* The CRAM loop has no `flags & 0x900` test, unlike BAM (l. 1357) and SAM (l. 1466): the
  same records give 2,400 profiled reads as BAM and 3,000 as CRAM.
- mmkt (mmst's CRAM 3.0/3.1 reader): skips 0x900 records in CRAM too, so CRAM, BAM and SAM agree; on
  the CRAMs FastK can read (3.0, unaligned, which hold no 0x900 records) the counts are FastK's.

### FK-46 `-bc` is applied again wherever a long record is cut into data blocks (found adding -c/-bc, 2026-12-04)
- *Confirmed.* FastK reads into data blocks of 1 MB (`DT_BLOCK`, io.c:64). A record that does not fit
  is cut: the ADD macro (io.c:557-570; Add_Data_Block, io.c:313-322, for SAM/BAM) ends the block and
  starts the next with the last k-1 bases, so the k-mers across the cut are counted from the next
  piece. split.c treats every piece as a read and skips `BC_PREFIX` bases from each (split.c:154,
  1075), so the N k-mers that start at a cut are lost: `-k21 -bc5` on one 2.5 Mb record (two cuts)
  counts 10 fewer k-mer instances than the same record cut by hand.
- *Hits* only records over ~1 MB (assemblies), where a bar-code prefix makes little sense.
- mmkt: skips the prefix once per sequence; bench/compare_hoco.sh keeps to shorter records.

### FK-47 `-c` on SAM/BAM compresses a read twice when it starts a new data block (found adding -c/-bc, 2026-12-04)
- *Confirmed.* The SAM/BAM reader calls `while (Add_Data_Block(dset,theR->len,theR->seq))`
  (io.c:1604). Add_Data_Block compresses `seq` in place first (io.c:308-309, `homo_compress` writes a
  NUL after the compressed bases) and then returns 1 if the block is full (io.c:311-321), and the
  retry passes the original `len` again: the read is compressed a second time as its compressed
  bases, a NUL, and the stale uncompressed tail, whose k-mers are counted again: `-k21 -c` on
  25,000 reads with runs (60-200 runs each) gives 1,940,937 k-mer instances as SAM and 1,940,857 as
  FASTQ (the same 1,940,579 distinct k-mers).
- mmkt: compresses each read once, so SAM, BAM, CRAM and FASTA give the same counts.

### FK-48 An empty FASTA record takes the next header line as its sequence (found with mmkt comp's golden MerquryFK runs, 2026-12-30)
- *Confirmed.* In the FASTA state machine a header's newline leads to `ASEQ` (io.c:690-695), which
  adds every byte up to the next newline (io.c:728-732); only `AEOL`, at the start of a later line,
  looks for `>` (io.c:717-725). So the line after a header is always sequence: after an empty
  record, the next header line and the next record's bases become one record. `>e`, `>b x`,
  `ACGTTGCAAG`, `>c`, ... gives 2 profiles, the first 10 positions long with 4 empty ones.
- *Hits* assemblies with empty records (some pipelines write them for removed contigs): one record
  fewer, the next record's profile positions shifted by its header's length (MerquryFK's
  `_only.bed` positions for that record are too high by it), and a header with k a/c/g/t letters in
  a row adds k-mers (`>b acgta` adds 5 at k=5).
- mmkt: an empty record is an empty sequence. `count` and `profile` keep it (an empty profile);
  `comp` leaves it out, so its sequence numbers match MerquryFK's and its positions are right.
- *Upstream:* fixed in 059ec64 (2026-12-15, after 1.2): `HSKP` now goes to `AEOL`. The repro gives
  the right output at 13b5f7e. FastK 1.2 and the fastk/1.2-c1 container still have it, so
  MerquryFK runs on them do too. Not filed.

### FK-49 FastK does not build from a fresh clone since 003fa0d (found rerunning FK-48, 2026-12-30)
- *Confirmed* at 13b5f7e (and every commit since 003fa0d, 2026-12-15, "Latest versions of htslib
  and ONElib"). The bundled htslib is now 1.25, whose Makefile includes `htscodecs.mk` (made by
  `configure`, or by its own rule running `hts_probe_cc.sh`) and builds the htscodecs sources; the
  repository has neither `HTSLIB/hts_probe_cc.sh`, `HTSLIB/htscodecs_bundled.mk` nor
  `HTSLIB/htscodecs/` (a git submodule in htslib). FastK's Makefile ignores the failed `make
  libhts.a` (`cd HTSLIB; make libhts.a; cd ..`), so the error shown last is the link's: `cannot
  find HTSLIB/libhts.a`.
- *Hits* anyone building FastK from GitHub now, and so the fixes since 1.2 (FK-48 among them).
  Category: build; severity high (no binary), easy to fix.
- mmkt: none. To run current FastK here, its sources were built against 0e24fb4's `libhts.a`.
- *Upstream:* posted as #38 (2026-12-30).

### FK-50 FastK before April 2021 splits k-mers over consecutive table entries (found opening ToL's 2021 tables, 2026-12-30)
- Where: MSDsort.c:122 at 0c9c0d7, the commit before 64572b9 (2021-04-02, "Bug in shell sort of
  MSDsort"). `shell_sort` finishes small radix buckets (`THR0`, 15) and groups equal records for
  `COUNT` with `mycmp(garray+j,array+i,cmp)`, where `garray = array+digit`: record j from the
  current digit on against record i from its start. Equal records seldom compare equal, so the
  records of a k-mer in such a bucket make consecutive entries, each with part of its count; and
  where two different records compare equal (low-complexity k-mers, whose bytes match out of
  step), the later k-mer's records are counted in the earlier one's entry. 64572b9 compares
  `garray+i`; it is in every release (v1.0.0 on).
- *Confirmed* by building 0c9c0d7 and 64572b9 and counting the same seeded reads (repro in
  notes/fastk_repros.md): 226,632 entries against 122,357, 14,118 k-mers in more than one entry
  (one in 14 entries of count 1, where 64572b9 writes one of 14). Tabex's CHECK passes the table,
  Histex counts each part as a k-mer (216,212 of count 1 against 100,407), and a Tabex lookup
  finds one part (1 against 14). On 3 Mb of genome at 20x: 38,193,185 entries against
  18,613,724 at -T1 and -T4 alike; 19,583,660 entries equal the one before. `mmkt combine 'x=A'`
  of that table gives 64572b9's k-mers and counts but for 4,199 low-complexity k-mers (0.02%)
  missing, their counts in an earlier k-mer's entry (3,447 k-mers too high, none too low): those
  no reader can recover.
- *In ToL's tables:* five of the 7,094 read tables, all k31 in 16 parts, written 2021-07-29 to
  2021-07-31 by a FastK from before 64572b9 (entries merged by mmkt / entries): mCerEla1
  1,262,941 / 12,942,879,618, ilPieNapi1 5,976,321 / 1,193,308,677, icPodAlpi1 89,040 /
  1,467,565,495, iyVesCrab1 54,906 / 11,742,736,159, drEuoEuro1 8 / 1,678,438,619. Their .hist
  files count every entry, so against mmkt's merged histograms count 1 is too high (by 12 to
  6,710,140, ilPieNapi1) and count 2 too low (by up to 2,186,036), in 97 to 100 of the first 100
  bins (5 in drEuoEuro1): GenomeScope fits on them see extra low-count k-mers. FastK 1.2's Tabex
  lists both of ilPieNapi1's entries for `aaaaaaaaaaaaaaaaaaaaaaaaaaaaaac` (196 and 11,682);
  mmkt reads one k-mer of 11,878.
- *Hits* any table made by a FastK from before 2021-04-02, on any input: a lookup that finds one
  part gets too low a count, and the histogram counts each part. Category: bug (wrong output);
  severity medium (fixed in 2021, but such tables are still in use).
- mmkt: every reader takes equal neighbouring entries as one k-mer, their counts added (capped at
  32767); a k-mer belongs to the range holding its first entry, so streams over cut ranges,
  lookups, `combine`, `merge`, `matrix`, `windows` and profiles agree. Opening looks at the first
  4,096 entries of each part (all five tables show it there): `Table::split_kmers`, a warning and
  a run-log line say so. Writing such a table out (`merge`, `combine`) gives a sound one. FK-34's
  split k-mers are read the same way.
- *fDanRer4* (2021-08-09), refused by 0.8.0 with these five (for one of its split k-mers), is an
  FK-50 table (177 split entries in a full scan) damaged otherwise as well: 144 all-zero entries
  (k-mer a..a, count 0), in runs of 48 and 96 inside part 10, are counted in the index's first
  prefix, so up to them the index is 144 entries ahead of the entries, and each prefix's range
  ends with the next prefix's first entries (4,700,108 entries out of order, one per prefix of
  parts 1 to 10). No FastK build here writes count-0 entries. Each of its parts' first prefix
  holds over 65,536 entries (prefix 0 ends at entry 7,790,236), past what mmkt reads at a part's
  start, so mmkt also reads the last 256 entries of such a prefix, and refuses the table: "the
  index is 144 entries ahead of the entries there". So is ilCroElin1's PacBio table (77 entries
  ahead), which 0.8.0 read. idAnoFune12's 10x table also has its index ahead of its entries, but
  only past the first 256 entries of a part, in a first prefix within the window read there, so
  0.8.0 read it as it is, as FastK does (the first entries of each prefix affected read with the
  prefix before). mmkt now decodes the first 4,096 entries of each part, which finds it, and
  refuses it: "entries 1291872707 and 1291872708 are out of order: the index is 70 entries ahead".
- *ToL-wide* (all 7,094 read tables opened again, 2026-12-31, with the 4,096-entry check): the
  same 1,063 tables mended for FK-34 with the same 6,438 entries; the five FK-50 tables open (2.5
  to 4.5 s, cold); refused: fDanRer4, ilCroElin1's PacBio table and idAnoFune12's 10x table (index
  ahead), ilMimTili1 and uyRhoBalt1 (part sizes).
- *Upstream:* fixed in 64572b9, before v1.0.0; nothing to report.

---

## mmkt-specific findings (from running mmkt on the same inputs)

- **M-1 stdin without -N**: `cat nl.fa | FastK(mmkt) -k21 -t1 -` writes `./-.hist`, `./-.ktab`,
  `./.-.ktab.1`. Recommend: require -N/--out when an input is `-` (error), or default to `stdin`.
- **M-2 shim hides errors**: compat.rs maps every open error to "Cannot open X"
  (Histex/Tabex/Profex, and the new Logex shim's "Cannot open table X"), losing mmkt's specific messages ("not a FastK histogram: ...",
  "part should hold N entries"). Recommend: keep FastK's first words, append the cause:
  `Histex: Cannot open X (not a FastK histogram: file too short)`. Exit codes unchanged.
- **M-3 -N suffixes**: see FK-22.
- **M-4 native `mmkt count` default k = 40** fails ("k must be in 5..=32"). Recommend no default
  (require -k) until u128 words land, or say so in --help.
- **M-5 -p:TABLE needs -k**: the shim passes the default 40, so `FastK -p:tab x.fa` without -k
  errors although the table records k. FastK does the same; recommend inferring k from the
  table when -k is absent (turns an error into the obvious result; native `profile` already does).
- **M-6 non-atomic rewrite**: write_ktab writes parts and then the stub, but the old stub stays
  in place while new parts are written; a kill (MEMLIMIT) mid-run leaves old stub + new partial
  parts, which ploidyspec's "skip if .ktab exists" accepts. Same for .hist/.prof. Recommend:
  remove the old stub (and .hist/.prof stub) first, write everything under temp names, rename
  parts then stub last (stub existence = complete table).
- **M-7 memory preflight**: engine 1 holds every input base in memory (Sequences arena) plus
  8 B/k-mer; for read sets this will be OOM-killed (TERM_MEMLIMIT) late. Recommend estimating
  from input sizes up front and failing with a clear message (or switching to engine 2) and
  reporting peak RSS with -v (FK-20).
- **M-8 Histogram length check**: FK-18.
- **M-9 Tabex -A empty**: FK-16.
