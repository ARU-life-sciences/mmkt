# mmkt fuzz and stress report

Tested: a copy of mmkt made for the run (`mmkt-fuzz`), taken on
2 Dec 2026 at 19:17 GMT (`COPIED_AT`), release build (snapshot in `bench/fuzz/snap`) and debug build
(`bench/fuzz/dsnap`, overflow checks on). Reference: FastK, Histex, Tabex, Profex and Logex in
`ref/FASTK`. Every repro below is a `run.sh` that builds its own inputs in a scratch directory
in the current directory (deleted on exit), runs both tools and prints both outputs; run it from
any writable directory. They use
the current build through `bench/bin` (override with `MMKT_SHIM_DIR=dir-of-FastK/Tabex/...-wrappers`;
the bugs below are fixed there, so the mmkt side shows the fixed behaviour) and FastK from `ref/FASTK`
(override with `FASTK_DIR`).

Bugs are ordered by severity as asked (wrong result > crash/panic > hang > bad error message), with
the practical impact weighed within each tier. FastK's own bugs found on the way are listed
separately at the end, since they are not mmkt's.

| id | severity | what | repro |
|----|----------|------|-------|
| S1 | wrong result | whitespace, control and non-ASCII bytes inside sequence lines are dropped instead of being non-bases | `repro/whitespace_in_sequence` |
| T1 | wrong result (low) | Tabex ranges ending before they start; a negative end index lists to the end of the table | `repro/tabex_reversed_range` |
| T2 | wrong result (low) | `Tabex -C TABLE ADDRESS` refused | `repro/tabex_check_with_address` |
| X1 | crash + data loss | Logex with an output named like an input table: input deleted/truncated, then SIGBUS | `repro/logex_output_overwrites_input` |
| K1 | crash | a .ktab stub with a non-monotone index is accepted; address lookups then abort (SIGABRT) | `repro/ktab_corrupt_index` |
| O1 | panic (debug builds only) | integer overflow on corrupted .hist/.pidx/.ktab values | `repro/corrupt_files_overflow` |
| A1 | panic (library API) | `profex()` and friends panic on out-of-range read numbers | harness `--only api` |
| H1 | hang / resource | absurd `-T` values are accepted: thousands of threads and part files, or an allocation abort | below |
| H2 | resource / bad message | Logex `-hL:H` with a huge H allocates 8 bytes per bin per assignment up front; on failure mmkt aborts (SIGABRT) where FastK reports `Out of memory` | `repro/logex_huge_hist_range` |
| L1 | accepts invalid input | Logex accepts whitespace between consecutive filters (`A[1-] [2-]`) | `repro/logex_space_between_filters` |
| E1 | bad error message | integer option errors print the value as the option name, drop FastK's `(N)` | `repro/int_option_error_text` |
| E2 | bad error message | `Histex -h<N>`: one value is not range-checked | `repro/histex_single_h_value` |
| E3 | bad error message | Profex: a bad read argument after good ones suppresses the good reads' output | `repro/profex_bad_read_after_good` |
| E4 | bad error message | Logex `-h`/`-H` errors lack FastK's leading blank line | `repro/logex_option_error_newline` |

Two fixes were tried in the copy (and then reverted, so the copy's `src/` is as copied):
`bench/fuzz/patches/robustness.diff` (K1, O1, A1, T1) and `bench/fuzz/patches/logex_filter_space.diff`
(L1). With `robustness.diff` applied, the parser harness ran 4,000,000 cases without a panic; with
`logex_filter_space.diff`, 80 strict Logex cases (spaces between filters allowed in the generator)
matched FastK.

## Wrong results

### S1: bytes outside `!`..`~` inside sequence lines are silently dropped

`run.sh` in `repro/whitespace_in_sequence` counts `>a\nacgttgcaagacgt<SEP>acgtacgttgcaag\n` at k=5
with SEP = space, tab, `\v`, NUL, `\x01` and `é` (2 bytes).

Expected (FastK): each such byte is a non-base. K-mers that span it are not counted and it takes a
profile position with count 0: profile `2 2 2 4 4 2 1 1 1 1 0 0 0 0 0 2 2 2 2 2 2 2 4 4 2`, 20 k-mer
instances. Actual (mmkt): the byte is removed and the bases either side are joined, adding k-mers that
are not in the input: profile `2 2 2 4 4 2 1 1 1 1 4 4 4 4 4 4 4 4 2 2 2 4 4 2` (one position
short), 24 instances. A line holding only whitespace inside a record is dropped entirely. The .hist,
.ktab and profiles all differ.

Source: mmft 0.6.2 `is_base` (`~/.cargo/registry/.../mmft-0.6.2/src/seq.rs:65`) keeps only bytes
`!`..=`~` and skips the rest; mmkt takes `rec.bases()` as is (`src/seqs.rs:62`), and the counting
and profiling paths use the same reader. This is not one of PLAN.md's deliberate differences (FK-19
says only that bytes >= 0x80 index FastK's tables with a negative index; FK-10 is about the `\r` of a
CRLF line end, which mmkt strips on purpose and should keep stripping). Fix: map such bytes inside a
line to a non-base (e.g. `N`) rather than dropping them, either through an mmft option or in mmkt's
reader, keeping the end-of-line `\r` strip. The differential fuzzer leaves whitespace out of its
generator so that it does not report this over and over (`fuzzlib.JUNK`).

### T1: Tabex ranges that end before they start; negative end indices

`repro/tabex_reversed_range/run.sh` (table of 18 5-mers):

| command | FastK | mmkt |
|---------|-------|------|
| `Tabex t 5-3`, `Tabex t 3-acg`, `Tabex t 3--1` | header, no k-mers | `Nothing found in range given !` |
| `Tabex -A t 5-3` | nothing | `Nothing found ...` on stderr |
| `Tabex t 3--2` | header, no k-mers | header and entries 3..17 |
| `Tabex t 3--1` (debug build) | | panic: attempt to add with overflow |

FastK prints "Nothing found" only when begin == end; when the end is before the begin its listing
loop runs zero times. mmkt tests `bidx >= eidx` (`src/table.rs:144`) and converts the index to u64
before adding 1 (`src/table.rs:213`: `d.0 as u64 + 1`), so `-2` becomes `u64::MAX` and the whole
tail of the table is listed. The fix (in `robustness.diff`) keeps indices signed, prints "Nothing
found" only for begin == end, and lists nothing for an end before the begin.

### T2: `Tabex -C` with an address is refused

`Tabex -C t 3-10` and `Tabex -C t acg`: FastK checks that part of the table (`Table is OK`); mmkt
exits 1 with `Tabex: -C option incompatible with all other options`. The check in
`src/bin/mmkt/compat.rs:268` includes `pos.len() > 1`; FastK's (Tabex.c) only looks at `-1`, `-A`
and `-t`. Dropping `|| pos.len() > 1` and passing the address to the check style fixes it.

## Crashes

### X1: Logex with an output named like one of its input tables destroys it and dies with SIGBUS

```
FastK -k17 -T2 -t1 -Nx a.fa; FastK -k17 -T2 -t1 -Ny b.fa      # either tool
Logex -T2 'x=A|+B' x y                                         # mmkt: Bus error, exit 135
```

`repro/logex_output_overwrites_input/run.sh`. Afterwards `x.ktab` is gone and `.x.ktab.1`, `.x.ktab.2`
are empty, so the input table is lost. The native `mmkt logex` does the same; `Logex -H` (no tables
written) is fine. FastK asks `Output table ./x.ktab already exists, continue?` on stdin.

Source: `src/logex.rs:654-667`: `begin_output` deletes the stub and `File::create` truncates each part
while the input `FastkTable` still has them memory-mapped (`src/fastk/ktab.rs:92`); the next read of
the mapping faults. Fix: refuse (with FastK-like wording) when an output stub or part is the same file
as an input's (compare canonical paths or device+inode), or write parts and stub under temporary names
and rename them into place after the merge (the old mappings then keep the old inodes). The same
check is worth adding wherever mmkt writes a table while reading one.

### K1: a corrupted .ktab index makes lookups read past a part (SIGABRT)

`repro/ktab_corrupt_index/run.sh` flips one bit of the stub's cumulative index (entry 15 gains 2^33),
then runs `Tabex t ac`: mmkt aborts (`index out of bounds: the len is 4 but the index is 4` at
`src/fastk/ktab.rs:152`, exit 134; release builds have `panic = "abort"`). FastK prints the header and
exits 0. The parser harness hit the same root cause at `src/fastk/ktab.rs:151`, `:152`, `:187` and
`:244` (out-of-range slices, subtraction underflow), through `Tabex` DNA addresses, `count_bits`
(profiles against a table) and `lower_bound` (Logex thread ranges).

`FastkTable::open` (`src/fastk/ktab.rs:57-113`) checks the stub size, the parts' sizes and that the
last index value equals the entry total, but not that the index never decreases, nor that each
prefix's entries lie inside one part, which `lower_bound`/`count_bits` assume. Fix (in
`robustness.diff`): reject an index that decreases or exceeds the total, or whose prefix straddles
two parts (FastK, Logex and mmkt never write one: their parts split at prefix boundaries).

### O1: integer overflow on corrupted values (debug builds only)

Release builds wrap, as FastK's C does, so these only matter with overflow checks on (debug builds,
tests, library users). `repro/corrupt_files_overflow/run.sh` makes each one and shows the debug
build's panic and the release exit status:

1. `.hist` bin of 2^62 k-mers, `Histex -k`: `src/hist.rs:197` (`self.h[i] *= f` in `toggle`).
2. two bins near `i64::MAX`, `Histex`: sums in `distinct()`/`instances()` (`src/hist.rs:175`, `:182`)
   and the report total (`src/hist.rs:341`); the fuzzer also hit `with_range`
   (`src/hist.rs:227-239`).
3. `.pidx` read count 2^61 + n, `Profex`: `20 + 8 * n as usize` (`src/profile.rs:470`). In release
   the product wraps and the check passes, harmlessly, since the ends are read from the file's data.
4. `.ktab` part entry count -1, `Tabex`: `n * ebyte as u64` (`src/fastk/ktab.rs:101`).

`robustness.diff` uses wrapping arithmetic for the histogram (matching FastK) and u128 size checks
for the other two.

### A1: library functions panic on out-of-range arguments

`profex(w, &profiles, &[(0, n)], ..)` underflows `r - 1` (`src/profile.rs:556`), and a range past the
last read hits the `assert!` in `Profiles::encoded` (`src/profile.rs:508`); `Table::entry` and
`FastkTable::entry` assert too. The CLI validates read numbers first, so only library users can reach
these. `robustness.diff` makes `profex` return an error for such ranges.

## Hangs and resource exhaustion

### H1: absurd thread counts are accepted

`-T` is parsed as an i64 and used as is. `FastK -T4294967297` (and `mmkt count -T` the same) tries to
allocate per-thread state and aborts with `memory allocation of 41 bytes failed` (exit 134) under a
4 GB `ulimit -v`, and ran past 60 s without one in the CLI fuzzer; `FastK -T2147483648` reports
`cannot start 2147483648 threads` (fine). Logex `-T65536` or `mmkt logex -T 32767` writes one
`.ktab.N` part per thread (65,536 files, which matters with the file quota) and allocates a
per-thread prefix array and histogram (512 KB + 256 KB per assignment at a 2-byte index), so 32,767
threads ran three CLI-fuzz jobs into their 2 GB LSF memory limit (`TERM_MEMLIMIT`). FastK parses -T
into an int (so `-T4294967297` means 1) and its Logex segfaults once file descriptors run out
(`-T300` with `ulimit -n 256`). Suggest refusing -T above a sane bound (e.g. 1024, or 4 x the cores)
with FastK-style wording. The CLI fuzzer now skips thread counts above 1024
(`known:huge-threads(skipped)`).

### H2: Logex `-hL:H` with a huge upper bound

Two CLI-fuzz jobs of the confirmation run hit their 2 GB LSF limit (one at 11.6 GB when killed).
Traced reruns pinned them to `Logex -h32767:4294967297 -T3 o=A-B o2=B-A t u` (seed 9009, case 1909)
and `Logex -h+3:99999999999 '.=A{-200}' t` (seed 9003, case 202). mmkt clamps the upper bound to
2^32-1 (`parse_logex_range`, `src/bin/mmkt/compat.rs:355`) and allocates (H-L+3) 8-byte bins per
assignment up front, in each worker and again for the merge (`src/logex.rs:646`, `:674`, `:739`).
The allocation is zeroed lazily, so the process grows as bins are touched, and the .hist it would
write is (H-L+1) x 8 bytes. FastK does the same for bounds up to 2^31-1: `-h1:10000000` at -T4 with
two assignments takes 627 MB in FastK and 705 MB in mmkt, and both write the same 80 MB .hist. Above
that FastK reads -h into an int, so `-h32767:4294967297` becomes 32767:1 and it says `Histogram range
is invalid` (FastK bug 8). When the allocation fails (under `ulimit -v`), FastK prints `Logex: Out of
memory (Allocating histogram)` (then segfaults, its own bug); mmkt aborts with Rust's `memory
allocation of 800000016 bytes failed` (SIGABRT, exit 134). `repro/logex_huge_hist_range/run.sh` shows
all three under a 4 GB `ulimit -v`.

Table entries never exceed 32767 (Logex caps them, Logex.c:1143), but the histogram takes the
expression's value unclipped, so a sum (`|+`, `&+`) of two counts can land in any bin up to 65534.
mmkt could keep bins only up to the largest value an expression can give and write the zero tail
when it writes the .hist (same bytes, bounded memory; done, see the k <= 64 results below),
allocate with `try_reserve_exact` and fail with FastK's message, and refuse an H beyond i32::MAX as
FastK effectively does. The CLI fuzzer now skips Logex ranges above 10^6
(`known:huge-hist-range(skipped)`).

## Bad error messages and accepted invalid input

### L1: Logex accepts whitespace between consecutive filters

`Logex -H 'm=A[1-] [2-]' t`: FastK `Expression syntax error (7): ... ^ Do not recognize this
operator`, exit 1; inside parentheses (`(A[1-] {20-})`) FastK says `(2) ... Expecting )`. mmkt accepts
both and applies both filters. A space before the first filter (`A [1-]`) is fine in both. Source:
`src/logex.rs:253`: `self.skip_space()` at the end of the filter loop body lets the loop see the next
`[`/`{`. Fix: `bench/fuzz/patches/logex_filter_space.diff` (skip the space once, after the loop);
tested on the repro and 80 strict fuzz cases.

### E1: integer option errors name the value, not the option

`repro/int_option_error_text/run.sh`: `FastK -kx a.fa` gives `FastK: -x is not an integer (K-mer
length)` where FastK says `FastK: -k 'x' argument is not an integer`; `Tabex -tt t` gives `-t is not
an integer (...)` (the value again); `-T0` gives `Number of threads must be positive` without FastK's
` (0)`. Same in Logex. Source: `positive()` in `src/bin/mmkt/compat.rs:95-101` formats `-{value}`;
it needs the option letter, and FastK's two messages (`ARG_POSITIVE` in gene_core.h).

### E2: `Histex -h<N>` with one value is not range-checked

`Histex -h40000 t` prints a histogram (FastK: `Histex: Histogram count 40000 is out of range`, exit 1);
`-h0` and `-h-3` give `Histogram range is invalid` (FastK: `Histogram count 0 is out of range`,
`... -3 ...`). Source: `parse_hist_range`, `src/bin/mmkt/compat.rs:195-208`, checks only the two-value
form.

### E3: Profex with a bad read argument after good ones

`Profex t 1 0`: FastK prints read 1's profile, then `Profex: Id 0 is out of range [1,1]`, exit 1 (the
error appears first on a terminal because stdout is buffered); mmkt prints only the error.
`Profex -A t 1 5-3` likewise. mmkt validates every argument before printing
(`src/bin/mmkt/compat.rs:284-310`). Arguably mmkt's behaviour is better; if kept, list it in PLAN.md's
deliberate differences.

### E4: Logex `-h`/`-H` option errors lack the leading blank line

`Logex -hx`, `-h0`, `-h3:2`: FastK's messages begin with `\n` (`\nLogex: Syntax of -h option
invalid ...`); mmkt's do not. The texts are otherwise identical. The Logex fuzzer compares error
text with whitespace normalised and logs these (`known:logex-error-whitespace`).

## FastK bugs found on the way (not mmkt's; candidates for notes/fastk_review.md)

Each has a repro in `repro/fastk_bugs/`; in all of them mmkt agrees with the naive model.

1. `prof_drops_last_empty_read`: `FastK -k9 -T1 -p` on a 130-record FASTA (217 kb) writes 129
   profiles: the final, empty record gets none. Removing any record hides it (it depends on the block
   layout); a gzipped FASTQ with a final empty read showed the same at -T >= 4 only. In the count
   fuzzer, FastK's profiles differed from the naive model in 886 of about 105,000 Profex comparisons
   (399 of 52,346, then 487 of 52,240 in the confirmation run) while mmkt's matched; those cases are counted as `fastk-bug:profiles`.
2. `relprof_last_kmer`: `FastK -k6 -p:ref` on the read `caactctat` gives `63 5 13 0`; the last k-mer
   (`atagag`, count 10 in the table) should give 10, as mmkt does.
3. `tabex_address_wrong_kmer`: on a 229,769-entry 14-mer table, `Tabex t 229749` prints
   `tttttaaaggcaaa` while the full listing has `tttctaaaggcaaa` at 229749; DNA-prefix addresses
   (`Tabex t tttct`) land on the same wrong k-mers. Only some indices near the end of the table
   (229,500..229,747 here) are affected; the k-mer prefix comes from the wrong index bucket
   (libfastk.c `GoTo_Kmer_Index`, the `inver` lookup). Seen 96 times in the count fuzzer (42, then 54).
4. `logex_empty_table_threads`: Logex at -T4 with one empty input table segfaults in about a third of
   runs and now and then writes a wrong table and histogram silently (20 runs: 6 crashes, 1 wrong);
   -T1 is stable. The Logex fuzzer now uses FastK's -T1 output as the reference whenever an input
   table is empty.
5. Logex segfaults on a top-level `#(...)` whose argument has a filter (`f=#(A[2-] |+ B)`);
   `compile_expression` returns a NULL table. The fuzzer reruns FastK with `(e)[1-]`.
6. Logex's `Output table ... already exists, continue?` prompt spins at 100% CPU forever when stdin
   is at end of file (e.g. `</dev/null`).
7. `logex_empty_filter`: an empty filter list (`A{}`, `A[]`) leaves FastK's range uninitialised
   (Logex.c `filter()` counts one range in its first pass and fills none in the second; valgrind
   flags `eval_expression`). In practice it acts as `{0}`/`[0]`, so `x=A{}` keeps the k-mers with no
   G or C; mmkt keeps nothing. Not an mmkt bug, but mmkt could reject `[]` and `{}` as syntax errors
   rather than silently produce an empty set. The Logex fuzzer skips such expressions
   (`fastk-ub:empty-filter`).
8. Integer options are parsed into an int: `-T4294967297` means `-T1`; Tabex indices are `%d`
   (`Tabex t 4294967297` lists entry 1). Logex with more threads than free file descriptors
   segfaults.

## What passed

All counts are cases (one generated input or command line), each with several comparisons.

| harness | cases | compared | result |
|---------|-------|----------|--------|
| `fuzz_count.py` (FastK vs mmkt, random inputs, k 5-32, -T 1-8, -t, -p, -p:TABLE) | 50,250 (26,318 + a confirmation run of 23,932 after the last harness fixes) | .hist bytes 37,871; .ktab stub, entries and (at -T1) part bytes 30,270; Histex 113,613, Tabex 151,350, Profex 109,850 text comparisons, each both ways round | only T1, E2, E3 (filtered as known; S1's bytes are kept out of the generator) and FastK bugs 1-3 |
| `fuzz_naive.py` (mmkt vs naive model on inputs FastK mishandles) | 14,400 (9,600 + 4,800) | .hist bytes, Tabex -A, Profex -A (-p and -p:TABLE, 7,050 relative) | clean |
| `fuzz_logex.py` (grammar fuzzer, 1-10 tables, -T, -h/-H, several assignments, invalid expressions) | 32,000 (19,200 + 12,800) | 95,962 Logex runs: 63,126 successful runs compared byte for byte (.hist, .ktab, parts, Tabex -A), 32,761 error runs compared on text | only L1 and E4 (known), FastK bugs 4, 5 and 7; harness artifacts fixed |
| `fuzz_cli.py` (random command lines, debug build) | 57,618 runs (26,000 + 31,618) | no signal, panic or hang | only H1, H2 and T1's debug overflow |
| `examples/fuzz_parsers.rs` (corrupted files, garbage sequences, random expressions; overflow checks on) | 9,000 unpatched; 4,000,000 with `robustness.diff` | no panic, hang or crash | unpatched: the K1, O1, A1, T1 sites only |
| valgrind memcheck, release binary | 26 runs (count -T1..8 with -p, -p:TABLE, gz, k5/k32, Histex/Tabex/Profex, Logex -T1..8 with 4 tables) | | clean |
| `stress.sh threads` (3M reads, 270 Mb) | mmkt -T1/8/32/48/52 (52 twice), k5, k31, k32, empty -t32767 table | vs FastK -T8 | all 43 checks pass; the two -T52 runs byte-identical |
| `stress.sh extremes` | 40 Mb of `a` (k21, k32, -p), 30 Mb of `ac` (k32, -p), 50 Mb random (k32, k5) | vs FastK | all 20 checks pass |
| `stress.sh logex10` | 4 assignments over 10 tables at -T1 and -T8 | byte for byte vs FastK | all 52 checks pass |
| `stress.sh big` | 11M reads of 30-150 bp (0.99 Gb, 4 gz files), k31 -t2, mmkt -T8 and -T32 | vs FastK -T8: .hist bytes, .ktab stub (bytes at equal -T) and entries | all 7 checks pass; FastK 26.1 s / 4.6 GB, mmkt 8.9 s / 6.8 GB at -T8 |

Memory, for information (max RSS, `stress.sh`): mmkt uses more than FastK on small or skewed inputs
(40 Mb homopolymer: 1.0 GB vs 98 MB; Logex over 10 small tables: 455 MB vs 12 MB; 3M reads at -T1:
3.1 GB vs 2.6 GB) and less on 50 Mb of random sequence (576 MB vs 868 MB). mmkt was faster in every
like-for-like stress run (e.g. 3M reads at k31: 7.8 s at -T8 vs FastK's 16.8 s).

## k up to 64 (2026-12-05)

The fuzzers now draw k from 5 to 64: half the cases above 32, and a quarter at the k where the code
or word type changes (5, 23/24, 31/32/33, 38/39/40, 63/64). `snapshot.sh` writes wrappers that run
`mmkt compat` (the binary no longer answers to FastK's names), and error texts are compared without
their leading program name. One run of each on the long-k build, seed = base + array index:

| harness | cases | compared | result |
|---------|-------|----------|--------|
| `fuzz_count.py`, 16 x 500 | 7,990 (and 10 where FastK itself failed, skipped) | .hist 5,933; .ktab 4,749; Histex 17,799, Tabex 23,745, Profex 17,752 text comparisons | no mmkt difference; FastK bugs FK-35 (207 Profex comparisons, 148 of them at k > 32) and FK-37 (18 Tabex addresses) |
| `fuzz_naive.py`, 16 x 250 | 4,000 (1,901 relative) | .hist, Tabex -A, Profex -A against the naive model | clean |
| `fuzz_logex.py`, 16 x 400 | 6,400; 19,277 runs, 12,748 successful runs compared byte for byte | .hist, .ktab, parts, Tabex -A | 8 .hist differences, all with `-hL:H` and H above 32767: an mmkt bug, below; otherwise only L1, E4 and FastK bugs 5 and 7 (FK-39, FK-41) |
| `fuzz_cli.py`, 8 x 1,500 (debug build) | 11,825 runs | no signal, panic or hang | clean |
| `examples/fuzz_parsers.rs`, 8 x 30,000 (overflow checks on) | 240,000 | no panic, hang or crash | one panic, below |

Alongside, `bench/validate/long_k.sh` compared files and text with FastK's at fixed k (one job,
Xeon Gold 6226R): counts at k 5, 21, 23, 24, 31, 32, 33, 34, 38, 39, 40, 47, 48, 56, 63 and 64 on a
5 Mb chromosome slice and at k 33, 39, 40 and 64 on 2,000 HiFi reads (-T1 and -T3, -t1 and -t3,
FastK's command line and `mmkt count` in memory and spilled at `--mem` 0.02 and 0.05: .hist, stub,
entries and the -T1 part, 240 settings); profiles at k 33, 38, 39, 40 and 64 (self and against chr1's
table, Profex -A, -z, -A -z and the report, native `mmkt profile` and `count -p --mem`); Logex
(25 expressions x 5 histogram options x -T1/-T3), Fastmerge (12 settings) and -c/-bc (5 modes x 5
inputs) at k 33, 40 and 64; and `windows_shared.sh` at k 40 (28 shared pairs, 4 window settings on a
chromosome). All the same.

Two mmkt bugs, both fixed with a regression test:

- **Logex histograms above 32767** (wrong result; not k-related, older than the long-k change). Logex
  clips the counts it writes to a table but bins the expression's value as it is, so `A |+ B` over
  two high counts falls in its own bin up to 65534. mmkt's workers kept bins only to 32768 and put such
  sums there (`Logex -T3 -H2:40000 'o=(A) |+ B'` at k 5: FastK has the sum 34048 in bin 34048, mmkt in
  bin 32768). Workers now keep bins up to the largest count an expression can give.
  `regress.rs::logex_sums_past_32767_are_binned`; the 8 fuzz cases now match.
- **`Table::prefix_range("")` at k 64** (debug panic): the empty prefix shifted a code left by all 128
  bits. `long_k.rs` now asks for the empty prefix at k 32 to 64.

FK-35 (`-p` drops the profiles of reads after the last read with a k-mer, in a later merge panel)
is hit far more often at large k because more of the fuzzer's reads are shorter than k: in case
s6011_c3 (k 63), 2,000 of 2,001 reads are shorter than k and FastK writes 1,024 profiles; mmkt writes
2,001, which match the naive model. FastK itself failed in 10 count cases (skipped); the 6 replayed
(seeds 6003, 6012, 6013) were all at k 6 with `-p` or `-p:TABLE`, ending in a segfault or glibc's
`double free or corruption` / `free(): invalid next size`: heap corruption in the profile code,
probably FK-36's overflow (k 6 gives high counts and large jumps between neighbours). No FastK bug
specific to k above 32 was found.

## Harnesses and how to run them

All live in `bench/fuzz/` (Rust harness: `examples/fuzz_parsers.rs`). Each Python fuzzer is
deterministic per (seed, case): `--seed S --start I --iters 1` replays case I, and `FUZZ_KEEP=1`
keeps its directory. Failing cases are logged to `<repro>/<fuzzer>_s<seed>_failures.log` and the
first few of each kind copied there (default `repro/auto`). `FUZZ_STRICT=1` turns off the filters for
the known bugs above. `FUZZ_TRACE=1` makes `fuzz_cli.py` log each command and the largest child
RSS so far to stderr (how H2 was found). `MMKT_SHIM_DIR` picks the mmkt build (a directory of FastK/Histex/Tabex/Profex/
Logex/Fastmerge wrappers that run `mmkt compat`; default `bench/bin`), `FASTK_DIR` the FastK build.

1. Build and freeze binaries: `cargo build --release && cargo build && bench/fuzz/snapshot.sh`
   (copies to `bench/fuzz/snap` and `bench/fuzz/dsnap`, so rebuilding does not disturb running jobs).
2. Differential fuzzing in LSF, 16 seeds each (seed = base + array index; node-local /tmp):
   ```
   bq -a 1-16 -m 2G -t 4h -J fuzz_count -- bench/fuzz/lsf_run.sh count 2000 1500
   bq -a 1-16 -m 2G -t 4h -J fuzz_naive -- bench/fuzz/lsf_run.sh naive 3000 600
   bq -a 1-16 -m 2G -t 4h -J fuzz_logex -- bench/fuzz/lsf_run.sh logex 4000 800
   bq -a 1-16 -m 2G -t 4h -J fuzz_cli   -- bench/fuzz/lsf_run.sh cli 5000 2000
   ```
   Locally (small): `python3 bench/fuzz/fuzz_count.py --seed 1 --iters 20 --work work/count`.
3. Parser robustness:
   ```
   cargo build --profile fuzz --example fuzz_parsers     # [profile.fuzz] in Cargo.toml
   bq -a 1-16 -m 2G -t 4h -J fuzz_parsers -- bench/fuzz/lsf_parsers.sh 100 250000
   target/fuzz/examples/fuzz_parsers --seed 1 --iters 5000 --dir work/parsers --only ktab
   ```
   About 350 cases a second per job on node-local /tmp. Panics are caught, grouped by source line and
   the first three of each copied to `repro/parsers/` with a `case.txt`; a watchdog reports hangs.
   On the current code it stops at the K1/O1/A1/T1 sites; apply `bench/fuzz/patches/robustness.diff`
   to look past them.
4. Stress: `bench/fuzz/stress.sh threads|extremes|big|logex10` (header has the bq lines; inputs from
   `bench/fuzz/gen_stress.py`).
5. Minimising: `bench/fuzz/minimise_records.py IN OUT -- CHECK` removes and shortens records while
   CHECK (exit 0 = still failing) holds.
