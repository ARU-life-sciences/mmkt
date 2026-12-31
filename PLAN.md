# mmkt: my minimal k-mer toolkit

A Rust k-mer counter and toolkit that gives the same results as FastK
(Gene Myers, https://github.com/thegenemyers/FASTK) and its companion tools
(Histex, Tabex, Profex, Logex, Fastmerge), faster, with a library API that
humans and agents can use directly. First customer: `ploidyspec`.

## What "the same output" means

The user's rule (2026-12-02): file formats and codecs may differ from FastK;
the results must be the same.

| Output | Contract |
|---|---|
| Histogram | Identical counts. Written in FastK's `.hist` format, byte for byte (it is 262 KB, simple, and read by GeneScope.FK, MerquryFK, Histex). |
| Table | The same set of canonical k-mers with the same counts (clipped at 32,767), in the same lexicographic order (a<c<g<t), with the same `-t` cutoff. |
| Profiles | The same count sequence for every input sequence (0 for k-mers with a non-acgt base; empty for sequences shorter than k). |
| Text tools | The `hist`/`table`/`profile`/`logic` commands print exactly what Histex/Tabex/Profex/Logex print (their `-A`, `-z` and default modes), so scripts that parse them keep working. |

Formats: mmkt reads FastK `.hist`/`.ktab`/`.prof` and writes two formats:
- `fastk`: FastK's on-disk layout, readable by every FastK tool. Used by the
  `mmkt compat` (below) and for validation, since FastK's own Tabex/Profex/Logex
  then read our files. With `-T1` it is byte-identical to FastK's.
- `native` (later): one file per table/profile set instead of 1+T / 1+2T
  hidden files (the team's Lustre file-count quota is ~99% full), compact
  sorted-k-mer coding, a prefix index for O(1) bucket lookup.

FastK semantics to keep (from its source):
- Canonical k-mer = lexicographic min of the k-mer and its reverse complement.
- Only a/c/g/t (either case) are bases; any k-mer touching anything else is
  skipped (and is 0 in a profile).
- Counts clip at 32,767. Histogram: entries 1..32767, entry 32767 = k-mers
  occurring >= 32767 times; header holds I(1) = U(1) and I(32767) = all
  instances of those clipped k-mers (true total, not clipped).
- `-t[N]`: table of k-mers with count >= N (stub records N). `-p` profiles,
  `-p:TABLE` relative profiles (then no histogram and no table).
- `-c` homopolymer compression, `-bc N` skip the first N bases of each read.
  Runs are of identical bytes (case-sensitive; N runs become one N), the
  prefix is taken from the compressed read, and profiles are of the changed
  reads (FK-27; done: `--hoco`, `--skip N`).
- `.ktab` index width: 3 bytes if > 0x4000000 k-mers and k >= 12, 2 if
  >= 0x40000 and k >= 8, else 1. Parts split only at first-byte boundaries.
- Profile codec: first count absolute (1 or 2 bytes), then first differences
  (1-byte runs of up to 63 zero diffs, 1-byte diffs for d in 1..31 and
  -30..-1, else 2-byte 15-bit two's complement), exactly as merge.c writes.

## How ploidyspec uses FastK today

- `FastK -k{15,23} -t1 -T{ceil(len/400Mb)} -N prefix -P dir chrom.fa`
  (one table per chromosome; T is almost always 1).
- `FastK -k15 -T1 -p:table -N root -P tmp window.fa` then `Profex -z root 1`
  (relative profile, binned along the sequence).
- `Histex -A prefix` (sum of column 2 = distinct k-mers).
- `Logex -H 'n=A &. B' ... tabA tabB ...` (pairwise shared k-mers, hist only).
- `Tabex -A -t{min} prefix` (marker k-mers at k=13).
- Many small per-window runs: process start-up and FastK's temp files on
  Lustre (`-P`) are a big part of the cost there.

## Where FastK spends time, and how mmkt avoids it

FastK is built for 50x read sets bigger than memory: it splits reads into
minimizer super-mers, writes NPARTS x T temp files, sorts super-mers, then a
"weighted k-mer" sort, then merges parts into the table and stitches profile
fragments from more temp files. For an assembly (each k-mer ~once) or anything
that fits in memory, all that disk traffic is overhead.

mmkt engine 1 (in memory, built first; covers ploidyspec entirely):
1. Read sequences with the `mmft` parser (mmap'd plain FASTA, threaded gzip).
2. Cut long sequences into chunks (overlap k-1) so every thread has work.
3. Pass 1: each chunk rolls canonical 2-bit k-mers and counts them per bucket
   (bucket = top B bits of the canonical k-mer, B ~ 8-16 chosen from size).
4. Prefix-sum chunk x bucket counts; pass 2 scatters k-mers straight into one
   array (8 B/k-mer, no reallocation, deterministic).
5. Each bucket (in parallel): LSD radix sort on the remaining 2k-B bits, count
   runs -> histogram, (k-mer, count) runs. Buckets are already in global order,
   so the table streams out with no merge.
6. Profiles: per-position counts by lookup into the bucketed table (prefix
   index + short search), or by carrying positions through the sort.

mmkt engine 2 (external memory, for read sets bigger than RAM): minimizer
super-mers binned to one temp file (not thousands), per-bin expand/sort/count,
k-way merge of bins for the table. Built after engine 1 is fast and exact.

Word sizes: u64 k-mers for k <= 32 first (ploidyspec uses 11-23), then u128
for k <= 64 (FastK's default k=40), behind one generic `Kmer` word trait.

## Library API

Settled 2026-12-02 (API tidy; the crate docs' "Conventions" section is the
reference):

```rust
use mmkt::{Counter, Table, TableOptions, ProfileOptions};

let counts = Counter::new(23)?.threads(8).count_file("chr1.fa")?;
counts.write_hist("out/chr1")?;
counts.write_table("out/chr1", &TableOptions { min_count: 2, ..Default::default() })?;
let t = Table::open("out/chr1")?.with_name("chr1");   // name for headers
t.write_profiles(&seqs, "out/asm", &ProfileOptions::default())?;
mmkt::shared::shared(&[t.clone(), u], &SharedOptions::default())?;
```

- Options are structs with `Default`; every parallel call's options have
  `threads` (0 = `default_threads()`), run on a pool of their own (only
  `Table::instances` uses rayon's current pool).
- Several tables = `&[Table]` (Table is an `Arc`, cheap to clone, named
  after its file unless `with_name`). Enrich normalisers are
  `EnrichOptions::norms` (empty/0 = the table's sum of counts).
- Counts `u16`; histogram frequencies `u32` (Logex `-h1:100000` writes
  hist files with high > 32767); indices and lengths `usize`; totals `u64`.
- Ranges: `RangeInclusive<u32>` for histogram ranges, `RangeBounds<usize>`
  for table slices, 0-based read indices for `print_profiles`. FastK's
  address syntax (Tabex/Profex) is parsed by the CLI only.
- No stderr or panics in the library on bad input: `Option` for
  `Table::entry` / `Profiles::encoded`, errors for out-of-range reads.
- `KmerCounts` is sealed (Counts, Table); the `fastk` layout module is
  private; `radix` is `#[doc(hidden)]` for examples/sortbench.rs.
- Table lists, `--norm` and `--pairs` files are CLI formats
  (src/bin/mmkt/lists.rs), not library API.

Principles: options structs, one error type with context (what file,
what is wrong), every public item documented with a runnable example,
outputs as plain iterators/structs (no globals), CLI is a thin layer.

## CLI

User's rule (2026-12-02): no FastK program names; every command is a
subcommand of `mmkt`, with a FastK mapping in `mmkt --help`, README.md and
the crate docs, and every help says what the command's example inputs are.
- `mmkt count` (FastK), `mmkt hist` (Histex), `mmkt table` (Tabex),
  `mmkt profile` (FastK -p:TABLE), `mmkt prof` (Profex), `mmkt combine`
  (Logex), `mmkt merge` (Fastmerge). Library: `print_hist`, `print_table`,
  `print_profiles`, `mmkt::combine` (no histex/tabex/profex/logex names).
- `mmkt enrich pair|matrix`: log2 ratios of normalised
  counts between tables, E = log2((a+α)/N_A) - log2((b+α)/N_B), over the
  union of the tables (absent = 0), streamed; filters on the larger count
  (`--min-max`), `a+b` and |E|; matrix mode over groups of homeologs for
  subgenome separation (src/enrich.rs; validated on Scalesia, below).
- `mmkt windows SEQS TABLE...` (-w, -s, --max-count, --sum): per window
  of each sequence, k-mer positions found in each table, from bulk profiles
  never written to disk. Replaces `FastK -p:TABLE` + `Profex -z` + binning
  (ploidyspec windowed.py profile_bins / window_counts), all tables at once.
- `mmkt shared TABLE...` (--max-count, --matrix shared|jaccard|containment|mash):
  distinct k-mers per table and shared by every pair, one streaming k-way
  merge. Replaces a Logex `A &. B` + Histex sum per pair (ploidyspec
  common.py run_logex_batch, whole_matrix.py).
- `mmkt matrix --kmers LIST|--kmer-table TABLE TABLE...`: the counts of a
  set of k-mers in each table, one row per k-mer (src/matrix.rs; per chunk
  of 64K k-mers a table is decoded over the chunk's range when that holds
  at most 16 entries a k-mer, else searched). For ploidyspec te-subgenomes'
  pass 2 (job_lookup: candidates' counts in every copy).
  `--reads [NAME=]FILES` (and `Counter::count_set`): the set counted
  straight from reads, no table (mmom's junction checks, 2026-12-10): one
  pass, the set in a hash index behind a 16-bit-a-k-mer filter, counts in
  atomics; read and rolled as count does, so count -t1 + matrix is the
  oracle (tests/list_matrix.rs).
- `mmkt build LIST -o PREFIX` (--counts, --min-count, --parts): a table from
  a k-mer list (src/list.rs), FastK's table of the same k-mers as FASTA
  records byte for byte (k21, k40 against FastK -t1 -T1; tests/list_matrix.rs
  against mmkt's counter at k 5-64). For painting windows by cluster
  markers (te-subgenomes job_paint) with `mmkt windows`.
- `mmkt compat count|hist|table|prof|combine|merge ARGS`: a FastK command
  line unchanged (FastK's argument syntax, defaults, outputs and message
  texts, prefixed `mmkt:`); `mmkt compat CMD --help` maps each FastK option
  to the native one. ploidyspec would switch by replacing program names.
  bench/bin holds FastK-named wrapper scripts around it, for the side-by-side
  compare scripts only (not installed).
- Native optional values need '=' (`-t=3`, `--hist=1:1000`) so they never
  swallow the next argument; `count -t3` is rewritten to `-t=3`.

## Phases

0. Reference: FastK built from source (ref/FASTK), bench data
   (ddMalSylv1 chr1 47 Mb, 5 Mb slice, whole 604 Mb genome), a compare
   script that diffs Histex/Tabex/Profex/Logex text output of FastK vs mmkt.
1. Core: k-mer coding, `.hist` read/write + Histex output, FastK `.ktab`
   read/write + Tabex output, in-memory counter (k <= 32), `count`/`hist`/
   `table` commands. Exact on test edge cases (N runs, lower case, IUPAC,
   reads < k, palindromes at even k, counts >= 32767, k = 5..32).
2. Speed: profile and tune engine 1 (bucket bits, write-combining scatter,
   radix digit width, u32 suffix words when 2k-B <= 32, I/O); beat FastK at
   -T1 and at full threads, at least 2x.
3. Profiles (`-p`, `-p:table`) + `profile` command; FastK-layout `.prof`.
4. Logex (expression parser and multi-table merge) + `merge`.
5. Shim binaries; switch ploidyspec over and check its outputs are unchanged.
6. u128 words (k <= 64); native formats; engine 2 for read sets;
   Python bindings if ploidyspec wants in-process counting. (SAM/BAM/CRAM
   input: done, with mmst. `-c`, `-bc`: done.)

## Status

See bottom of this file and `~/hub/projects/mmkt.md`.

- 2026-12-02: scoped; FastK source read (count/merge/table/libfastk/ex tools).
- 2026-12-02: phases 1-4 done except Fastmerge. Counting, .hist, .ktab,
  profiles (-p, -p:TABLE) and Logex (tables and histograms, all modulators,
  filters, `#`, error texts) match FastK byte for byte on bench/compare*.sh.
  LSF node (EPYC 7713), chr1 47 Mb, k=23, wall s FastK -> mmkt:
  count -t1 T1 6.4 -> 2.5, T4 3.5 -> 1.3; self -p T1 7.0 -> 4.8, T4 4.0 -> 1.9;
  -p:TABLE T1 9.2 -> 3.1, T4 4.9 -> 1.2. Whole genome (604 Mb) count:
  T1 82-86 -> 41-44, T4 50-51 -> 17.5 (but 6.7 GB vs 3.9-4.4 GB RSS).

- 2026-12-02 (later): memory and speed pass, Fastmerge, enrich.
  - Counter: u32 suffix words for k <= 23, one in-place round when it fits,
    input freed after the scatter, `--mem`/`-M` budget (rounds). Profiles:
    bucketed queries answered in place, branch-free probe, sequential replay.
    Streaming table readers release pages (merge/Logex RSS ~20 MB).
  - LSF node (EPYC 7713, busy), k=23, wall s FastK -> mmkt, results identical:
    chr1 count T1 6.99 -> 2.08, T4 3.83 -> 0.88, T16 2.25 -> 0.53;
    -p:TABLE T1 10.97 -> 3.19, T4 5.23 -> 1.57, T16 3.50 -> 0.67
    (RSS 734 -> 389 MB); self -p T1 7.51 -> 4.74, T16 2.95 -> 0.96 (733 -> 622 MB);
    genome (604 Mb) T1 83.6 -> 35.3, T4 39.1 -> 11.9, T16 26.7 -> 5.4,
    RSS 3.9-4.45 GB -> 3.77-3.92 GB. `-M2` gives the same histogram but
    no saving on an assembly (338M distinct k-mers: the output dominates).
  - Scaling: mmkt keeps gaining to 8-16 threads (count 3.9x at T16,
    -p:TABLE 5.0x at T8); FastK flattens after 4. The table write is
    Lustre-bound (~0.7-1 GB/s), the floor at high thread counts.
  - Merge chr1 + chr2 tables (63M k-mers): T1 5.2-5.5 -> 2.8-3.1 s,
    T4 2.2-3.3 -> 1.4-1.6 s, RSS 18-24 MB.
  - Fastmerge: identical to FastK's with >= 4 sources (stub, parts, hist;
    -T, -#, -S; bench/compare_merge.sh); FastK is wrong with 2-3 sources
    (FK-34) and drops k-mers below the largest table's first prefix (FK-33).
  - enrich: tests/enrich.rs checks a hand-computed case and a naive HashMap
    reference (k 7-32, pair and matrix, filters, trio groups, antisymmetry).
    bench/validate/scalesia.sh: GCA_947069175.1 k=13, pairs chr12-chr19,
    chr20-chr1, chr11-chr5; clustering splits {chr11,chr12,chr20} from
    {chr1,chr19,chr5} (75,468 k-mers, 10,907 absent somewhere; the
    tutorial's filter keeps 551); union of 29.9M k-mers in 1.8 s, 43 MB.

- 2026-12-02 (evening): `windows`, `shared`; fuzzing.
  - bench/validate/windows_shared.sh, 8 chromosomes, k=21, -T4, warm cache:
    `shared` equals Logex &. + Histex on all 28 pairs (4.8 s vs 6.3 s with
    one Logex call). bench/validate/shared_many.sh, 24 sequences: all 276
    pairs equal ploidyspec's batched Logex, which takes 50 Logex calls, 94.9 s
    at -T4 each; mmkt shared 15.2 s, 136 MB. `windows` equals FastK -p:TABLE + Profex -z + the awk bins on every
    window (100k/50k and 10k/3k, with and without a cap of 3): 1.6-2.0 s
    and 0.36 GB for two tables vs ~10-17 s and 0.73 GB per table.
  - Fuzz/stress agent (notes/fuzz_report.md; harness in bench/fuzz,
    examples/fuzz_parsers.rs): ~50k differential cases vs FastK, 14k vs a
    naive model, 32k Logex grammar cases, 58k CLI runs, 4M parser cases.
    mmkt bugs found and fixed: non-base bytes inside FASTA lines were skipped
    (S1, wrong k-mers), Tabex reversed/negative ranges (T1), Tabex -C with an
    address (T2), Logex/merge output = input destroyed the input (X1), a
    decreasing .ktab index crashed lookups (K1), overflow/assert panics on
    corrupt files and API ranges (O1, A1), unbounded -T (H1), Logex -hL:H
    with a huge H allocated per worker (H2), a space between Logex filters
    (L1), FastK's option error texts (E1-E4). Eight FastK bugs (FK-35..42).

- 2026-12-03: performance pass (plan: reports/perf_scope.pdf; results:
  reports/perf_results.pdf, logs in reports/perf_results/runs.txt).
  - Counting scans the input once, in fills of at most `--mem`; after any
    fill but the first, if a quarter of the merged k-mers were repeats, each
    bucket's counts become a hash table (8-byte slots: suffix bits and a
    count field, overflow carried to a side map; at most 7/8 full; own mmap)
    and fills shrink to 1 GB. Files are read in batches as they are counted
    (k-1 bases carried over a cut record). Reading parses chunks on all
    threads. Knobs: MMKT_HASH, MMKT_PACK, MMKT_LOAD, MMKT_HASHFILL,
    MMKT_STREAM, MMKT_RSS, MMKT_TIMING.
  - ddMalSylv1 HiFi 26.8 Gb, k31, T8: 131-148 s vs FastK 322 s (before:
    911 vs 436 at T7); peak 51 -> 16 GiB (FastK 9). Assembly 604 Mb k31:
    2.8-3.2x FastK at T1, 4.0-4.5x at T8. Logex 1.7-3.0x FastK (work units
    with stealing, pread streams, mapped stub). -p:TABLE with a small query
    against the reads table 0.6-4.1 s (was 6-15; FastK 36-49).
  - bench/validate/real_reads.sh on the final build (T7, node-13-27): all 51
    comparisons identical, the only DIFFs FastK's (FK-43, FK-24). Faster than
    FastK at every step (reads 1.7x, -p:TABLE 3.9-11x, -p 1.4x, Logex
    2.7-4.0x, Fastmerge 3.3x). Open: compat count's -M12 peaks at 24 GB on
    reads. (The assembly count+self -p peak of 11.2 GB is fixed, below.)
  - Not done: super-mer bins (breaks the bucket layout; hashing removed the
    repeat cost), 2-bit input (input no longer held), reusing the scatter
    between count and self -p (~3% at T1).

- 2026-12-03 (evening): self-profile memory; SAM/BAM/CRAM input.
  - The one-round sort left each bucket's unused tail resident (604 M k-mers,
    370 M distinct: 1.74 GiB) through the profile. Those pages are now given
    back after the sort (madvise; util::Buf::release): assembly count+self -p
    peak 11.24 -> 9.51-9.56 GiB, as 2067aeb (FastK 8.5); outputs identical
    (bench/perf/selfprof_mem.sh; mmkt_spm* in reports/perf_results/runs.txt).
  - SAM/BAM/CRAM read with mmst 0.2.2 (src/seqs/align.rs), sniffed by content;
    FastK's rules (see Deliberate differences); CRAM references from
    --reference, the @SQ UR file, or REF_PATH by M5 (as htslib). Decoded on
    its own thread, overlapping the count. tests/align.rs writes SAM, BGZF
    SAM, BAM and CRAM 3.0/3.1 and checks records, bases and counts against
    FASTA, plus REF_PATH and errors. New FastK bugs FK-44 (SAM), FK-45 (CRAM).
  - bench/perf/count_aln.sh, k31 -t1 T7, hist and table entries identical to
    FastK: ddMalSylv1 HiFi BAM (9 GB) 205 s vs FastK 275 s (mmkt on the
    FASTA copy 183 s; 23 GB peak, FastK 9); Hi-C CRAM, first 2 GB (4,120
    containers) 90 s vs 157 s. Before the overlap the BAM took 268 s:
    mmst's BAM reader inflates ~0.8 GB/s on 7 threads (note left for mmst).
  - mmst 0.2.2 (its faster BAM reader; it also turns on flate2's
    runtime_detection, without which zlib-rs inflated without AVX2, mmft's
    gzip reading included). Same node (node-14-20), both versions twice:
    decoding the BAM alone 54.0/52.1 -> 28.9/28.2 s (user 230 -> 165 s), the
    count 176/189 -> 167/171 s (user 994 -> 876 s), outputs identical. Peak
    22.9 -> 26.1 GB: mmst's own part is 0.6 GB (decoding alone 2.44 -> 3.01
    GB); the FASTA copy peaks at 24.8 GB, so the rest is probably where
    batches fall (not pinned down). FASTA.gz: no clear change (wall noise
    149 vs 192 s with equal user time). Logs: mmkt_mmst022, mmkt_bamphase,
    mmkt_readrss in reports/perf_results/runs.txt.

- 2026-12-04: FastK's `-c` and `-bc`.
  - `--hoco` and `--skip N` on `count` and `profile`; `-c` and `-bc<int>`
    in `mmkt compat count`, parsed as FastK parses them, with its messages.
    Library: `ReadOptions::{hoco, skip}`, `Counter::{hoco, skip}`,
    `Sequences::{hoco, skip}`.
  - Applied as sequences are read (src/seqs/xform.rs), in place (both only
    shorten), before a batch is cut, so every reader (whole and streamed,
    every format, stdin) and every consumer (count, -p, -p:TABLE, `mmkt
    profile`) sees the same sequences. A FASTA record cut across chunks or
    batches carries its run state; large arenas are changed on threads, in
    groups of whole records.
  - bench/compare_hoco.sh (k 5, 12, 21, 32; -T1, -T3; -c, -bc16, -c -bc16,
    -c -bc3, -bc0; wrapped FASTA, FASTQ, gzip, 25,000 reads, two FASTQ
    files together; mixed case, N runs, reads shorter than k and the
    prefix): 200 of 200 identical (.hist, stub, table entries, part at -T1,
    Tabex, -p through both Profex, -p:TABLE).
    chr1 in 10 kb records (47 Mb), k21 -T4: identical in memory and
    streamed (--mem 0.05), FastK 3.7-4.6 s, mmkt 1.6 s. SAM: identical
    except FK-47. New FastK bugs FK-46, FK-47.

- 2026-12-04 (later): a real memory budget, default --mem, streamed -p, the
  memory preflight (M-7).
  - `--mem` bounds all but the finished table: input batches, fill buffers
    and the counts so far. Hash tables take any number of slots and grow
    before each fill to hold the new k-mers the bucket's last fill
    predicts, as far as the budget allows; past it the counts are spilled
    (one temp file in --tmp, unlinked at once; per-bucket delta+LEB128
    runs written in parallel) and heap-merged at the end. glibc kept the
    freed per-bucket vectors resident (2 GiB over a 12 GiB budget, found
    by sampling RSS against the tables' size): `malloc_trim` after each
    fill (269 calls, 0.8 s).
  - Default --mem (and `compat -M`): 3/4 of the memory left (MemAvailable,
    cgroup room, RLIMIT_RSS - RSS, i.e. LSF's -M), 1-12 GB; a --mem above
    the memory left warns. `mmkt::{default_memory, memory_available}`.
  - M-7: the in-memory gather checks the counts fit; the spill merge
    checks its lower bound (each bucket's largest source) first and stops
    once more k-mers are merged than fit, estimating the total from the
    buckets done (chr1: 37.07-37.12M vs 37,082,344). The error gives the
    memory needed instead of the job being killed.
  - -p streams: the input is read again a batch at a time (--mem/24
    bases); PartWriter splits parts as FastK does; a record cut between
    batches repeats k-1 bases. In-memory counts answer profile queries
    through their own index, rebuilt at 4 k-mers a slot for profiling
    (a byte a k-mer), in prefetched groups of 32. Copying each bucket's
    k-mers out once a batch was the old way: 3.1 Gb of reads, lookup
    88 -> 24 s (a prefetch pipeline was slower: 32 s).
  - ddMalSylv1 HiFi (26.8 Gb gz, 888M distinct 31-mers), T7, node-14-22,
    identical .hist and table: --mem 12 160 s 11.7 GiB, --mem 4 267 s
    9.4 GiB (the finished table), FastK 375 s 8.9 GiB; count + -p (7
    parts) 536 s 15.6 GiB vs FastK -p 532 s 8.9 GiB. Before: 505d02b
    249 s 24.2 GiB (node-13-13); streamed -p with the old lookups 2514 s.
  - Checks: 149 tests; bench/compare.sh, compare_prof.sh, compare_hoco.sh
    all same; batched -p (chr1 at -M1 T1/T3, sample2k at --mem 0.05 T3)
    equal to FastK by Profex, -A and -z. Profile bytes can differ from
    FastK's where it splits a zero run (13+39 vs 52): README corrected.

- 2026-12-04 (evening): the table written as it is merged.
  - `Counter::count_files_to` (and `mmkt count` without -p): the spill
    merge goes bucket by bucket in windows of about --mem/8, each window's
    k-mers encoded in FastK's layout and written while the next merges
    (`fastk::ktab::KtabStream`), so the finished table is never held. The
    entry size depends on the index width FastK picks from the table's
    size, known only at the end: it is guessed from the least the table
    can hold (exact without spills) and the entries rewritten if wrong
    (tests force both ways). Several parts: all entries go to part 1, the
    later parts are copied out at the end.
  - Found on the way: with a cutoff (-t N > 1) and several parts, FastK
    splits the parts by every k-mer, not the ones kept (its split comes
    from the sort before the cutoff); both writers now do that (sample2k
    -T3 parts now byte-identical at -t2/-t5). FastK's split can still
    differ (sample2k -T7, chr1 k31 -t3 -T3): it is taken from its first
    sort partition's weighted k-mers, which mmkt does not have; help text
    corrected (byte for byte at -T1). Streamed tables vs FastK (chr1,
    sample2k; k21/31; -t1..5; T1/T3; --mem 0.05): stub, entries and
    Tabex -A the same. (A `Tabex LIST` check printed only errors on both
    sides; -A is the listing.)
  - The merge's windows are encoded in bulk (as write_ktab) and written
    while the next merges. 3.1 Gb subset (457M distinct), node-14-13,
    same .hist and table: --mem 2 61.5 s 4.78 GiB -> 58.2 s 2.50 GiB;
    --mem 4 54.2 s 4.72 -> 50.3 s 4.49; --mem 12 (no spill) 54.0 s 10.08
    -> 45.0 s 10.09 (no gather).
  - Full HiFi set, T7, node-11-5-3 (Xeon Gold 6242), one node for all:
    --mem 12 186 s 11.7 GiB, --mem 4 331 s 5.1, --mem 2 394 s 3.4, FastK
    407 s 8.9; -p --mem 12 754 s 15.5 (lookup 307 s; 157 s on the EPYC
    node) vs FastK -p 581 s 8.9. Same .hist/table as before; profiles' md5
    as before.
  - Still over budget at small --mem by 0.5 (subset) to 1.1-1.4 GiB (full
    set): reached while counting (switch to hash tables, first spill), not
    in the merge; the input batches, reader buffers and per-bucket
    bookkeeping are not all counted. Next: find and count them.
  - -p lookups are random reads into the table: slow where the cache is
    small (Xeon 6242: 22 MB L3). Sorting the queries and walking the table
    in order (as FastK) would make them cache-independent.

- 2026-12-05: count within --mem (05043f2).
  - Measured against what Budget holds (MMKT_RSS now also prints anon/file
    RSS, the heap's bytes in use and free, the Bufs' mappings, and @mem,
    @budget, @window lines), the excess had five sources: the reader's
    buffers in flight (0.13-0.15 GiB on 7 threads, not counted); every
    bucket switched to a hash table at once (freed heap pages kept
    resident); per-thread sort buffers sized for the biggest bucket seen
    (buckets differ 30-fold: 0.31 GiB at --mem 4) in spills and the merge;
    the merge's first window (9x its estimate at --mem 1); the program and
    stacks.
  - Now: the input held is the batch plus the heap the counts don't own
    (glibc mallinfo2, looked up at run time; 16 MB a thread without it,
    untested); 32 MiB RESERVE off the budget (also -p's); switch to hash
    in rounds of total/64 with a trim after each; a table's k-mers sorted
    in its own slots where a slot is a u64 (American flag passes, msd_sort
    under 16K); runs written and read 64 KiB at a time, merged k-mers
    encoded 64K at a time; first merge window one bucket a thread, later
    ones sized from bytes per source k-mer so far.
  - Subset (200k reads), k31 -t T7, same job and node, identical hist and
    table: node-14-11 (EPYC 7713) --mem 1 74.7 s 1.775 GiB -> 65.8 s
    1.049; --mem 2 61.4 s 2.558 -> 58.8 s 2.014; --mem 4 52.5 s 4.449 ->
    53.2 s 4.010. node-12-3-3 (Xeon 6226R, 2 reps): 2-8% faster, --mem 12
    10.09 -> 9.89 GiB.
  - Full set (EPYC; wall varies 310-495 s between nodes for one binary):
    --mem 2 3.46 -> 2.03 GiB (416 -> 414 s); --mem 4 5.1-5.3 -> 4.0-4.1
    GiB (four same-node pairs: 422 vs 426 s mean); --mem 12 12.00 GiB, now
    spilling once (the reader's buffers counted; 291 -> 270 s on one
    node). Same .hist and table md5s.
  - 154 tests (sorts_in_place, tables_sort_out_in_place; spill round trip
    covers streamed reads and merges). FastK at --mem 0.02-0.05 (chr1 k13,
    21, 31; sample2k k5, 21, 31; -t1-5; T1/T3): hist, stub, entries,
    Tabex -A the same. At such toy budgets the floor is ~140 MiB.
  - Not verified: no mallinfo2 (musl, glibc < 2.33); spills to slow
    disks; RESERVE's effect on -p. (Full set at --mem 1: see 2026-12-07.)

- 2026-12-05: count -p against the table on disk (4f01e0c).
  - count -p writes the table as it merges, then profiles the input
    against Table::open of it (the -p:TABLE path); with no table or a
    cutoff, a temp table of every k-mer in --tmp (deleted on drop).
    Input in one batch, stdin, MMKT_STREAM=0 keep the held counts.
  - Full set, k31 -t T7: EPYC node-13-24 762.6 s 15.55 GiB -> 584.3 s
    11.74 (FastK -p 568.6 s); Xeon node-11-4-2 714 -> 646 s.
  - One-node run of 4f01e0c for the README (node-11-2-4, Xeon Gold
    6242): --mem 12 244 s 12.0 GiB (spills once; hashadd and scatter
    26-40% slower than on node-11-5-3, so mostly the node), --mem 4 368 s
    4.0, --mem 2 403 s 2.0, FastK 426 s 8.9; -p --parts 7 --mem 12 760 s
    12.0 (lookup 312 s), -p --mem 4 920 s 4.0 (lookup 364 s), FastK -p
    723 s 8.9 (581 s on node-11-5-3). Same hist, table and profiles at
    both --mem.
  - Left: -p lookups on Intel (random reads, ~300 s of 760); -p small
    inputs on EPYC ~3% slower (96.6 -> 99.4 s subset).

- 2026-12-06: k 5 to 64 (1cb68c3, c9edbf1, b578f9f).
  - Codes are u64 to k32 and u128 above (sealed `Code`, chosen once by
    k); words below the bucket u32 to k23, u64 to k39 (63 bits under a
    u128 code), u128 from k40. Every command reads and writes k <= 64.
  - FastK the same at every k compared: bench/validate/long_k.sh (count
    at k 5-64 in memory and spilled, -T1/-T3, -t1/-t3; profiles, Logex,
    Fastmerge, -c/-bc at k 33/40/64; shared/windows at k40), fuzzing with
    k up to 64. Found: Logex binned |+/&+ sums past 32767 at 32768 (old,
    fixed); prefix_range("") at k64 (fixed). 167 tests.
  - Full set, 1cb68c3: k31 same .hist, table and profiles as 4f01e0c;
    k40 .hist = FastK's, EPYC node-13-12: --mem 12 539 s 12.6 GiB (FastK
    560 s 11.2), --mem 4 926 s 4.25, -p --mem 12 1546 s (lookup 462 s).
  - k39 in u64 words (c9edbf1, 2^15 buckets): subset, same node, against
    u128 words: --mem 12 -10% wall, -24% CPU, peak 12.1 vs 12.6 GiB; -p
    -5%; --mem 4 level on four nodes (a +20% seen first was node noise);
    --mem 2 10-26% faster. Spills there were more (18 vs 14) because a
    table needing to grow spills all while most are near empty (loads
    0.03-0.4); resizing tables after a spill (bench/out patch) cut spills
    2-4x but the doubling cost more than it saved: dropped.
  - 16-byte packed u128 slots at k >= 40 (b578f9f): key << cb | count
    in one u128, sorted in place for a spill (the 20-byte slots were
    copied out, uncounted, which put peaks ~5% over --mem). Subset,
    k40/48/64, ABBA on one node: wall -3 to -32%, CPU -6 to -29%, peak
    12.05 at --mem 12; full set k40: wall level, CPU -6 to -12%, spills
    15 -> 9, peak 12.04 GiB (hashadd 10-20% higher at full scale,
    unexplained).
  - Faster profiling (5daadba): a batch's queries in one round (to 2^15
    buckets; rounds 17 -> 6 at k40 --mem 12), the replay reading each
    k-mer's bucket noted by the scatter, u64 search keys where an
    entry's bytes fit (k <= 44), binary searches without branches.
    Profiles byte-identical. Subset, node-13-25 EPYC, -p --parts 7,
    against ce1333e (ABBA, 2 each): k31 --mem 12 134.6 -> 118.9 s
    (user -25%), --mem 4 128.5 -> 114.9; k40 --mem 12 223.6 -> 145.1 s
    (user -41%; lookup 51 -> 21 s, replay 27 -> 4), --mem 4 215.7 ->
    165.1. FastK -p wall varied 140-244 s between runs and nodes (user
    383-430 s): mmkt user k31 344 vs 398, k40 461 vs 383. Full set k40
    (agent, node-14-17): 1631 -> 1101 s, FastK 996. mmkt profile peak
    at --mem 12 up from ~6.5 to 10.6 GB at k >= 40.
  - mmft 0.7 (4082736): its parallel FASTQ parse judges records as its
    reader does, so the serial re-read of a failing FASTQ is gone and
    FASTQ from stdin is parsed in parallel.
  - mmft 0.7.1 (8cc8c5a): FASTA read with mmft::fasta_pieces; mmkt's own
    chunking and stitching gone (-200 lines), \r rule kept at cuts by
    Join. 200k HiFi reads (plain/gzip/BGZF) and a 605 Mb genome
    (plain/BGZF), k31 -T 7: outputs identical, read time the same
    (genome 1.22 vs 1.24 s plain, 1.42 vs 1.42 s BGZF, 10 runs each).
  - Full set at k48/k64: see 2026-12-07.

- 2026-12-07: CI; the full set at k48, k64 and --mem 1 (9359d9d).
  - CI (.github/workflows/ci.yml): build and test on Linux x86_64
    (release, debug), Linux aarch64 and macOS aarch64 (release), and
    `cargo check` with Rust 1.88. macOS build fixed (MAP_POPULATE,
    MADV_HUGEPAGE Linux-only; mincore's vector is i8 there): type-checked
    and clippy-clean for aarch64-apple-darwin here, not yet run.
  - bench/validate/full_k.sh: FastK -t1 against mmkt count -t at k48 and
    k64 (--mem 12 and 4), and k31 --mem 1 against the saved FastK k31
    table. Full set (26.8 Gb HiFi), ae311cf, node-13-25 (EPYC 7713), T7:
    hist, stub and entries identical in all five. Peaks (GiB, wall s):
    k48 --mem 12 12.00 (773; FastK 743, 11.32), --mem 4 4.03 (1067); k64
    --mem 12 12.04 (1069; FastK 838, 11.32), --mem 4 4.36 (1330); k31
    --mem 1 1.14 (799). 1.26 G distinct 48-mers, 1.59 G 64-mers.
  - Over --mem: k64 --mem 4 by 9%, k31 --mem 1 by 14% (the subset at
    --mem 1 was 1.049 GiB).
- 2026-12-07: count within --mem at small budgets and big k.
  - MMKT_RSS on the full set (node-14-12): both peaks in merge_out's
    first window, one bucket a thread whatever the budget left: buckets
    0-6 (A-rich, ~14x the mean) took 0.67 GB beside 3.2 GB of tables
    (k64 --mem 4), 0.17 beside 0.65 (k31 --mem 1); later windows came
    within 25% of their estimates. Also uncounted there: each run's
    reader buffer doubled to 128 KiB (`fill`), the spills' index (24 MB
    for 242 runs). In the fills, the tables passed their cap by up to
    0.11 GB: the reader's pooled buffers crept up by doubling (held 0.21
    -> 0.32 GB over a run) after the tables were sized.
  - Fixes: first windows sized as if every source k-mer were distinct,
    later ones from bytes per source k-mer so far; a window may take a
    bucket a thread where it fits in 80% of what the window being
    written leaves; run buffers PIECE + 32 bytes once; the spill index
    counted; pooled read buffers made a chunk's size at once; tables
    over their cap by total/64 spilled and made anew at 90% of it (each
    small step, 40 a run, cost 25%: pages fault in again); an empty
    spill skipped; RESERVE 32 MiB -> 64 MiB + 8 MiB a thread (the rest
    unbudgeted: ~40 MB program and stacks, mapped input pages, the
    reader working ahead: 45-90 MB past the budget at --mem 1).
  - Subset (200k reads), --mem 1, T7, same node, old ae311cf -> new,
    hist and entries identical: k31 0.963 -> 0.990 GiB, 107.3 -> 106.7
    s; k48 1.085 -> 0.932, 171.3 -> 184.9 s; k64 1.178 -> 0.946, 225.0
    -> 233.6 s (merge 77 -> 88 s: windows of the big buckets are
    smaller). 167 tests.
  - Full set, node-14-25 (EPYC 7713), T7: k64 --mem 4 732.5 s 3.883
    GiB (97.1%), entries = FastK's; k31 --mem 1 494.4 s 0.847 GiB
    (84.7%), hist/stub/entries = FastK's; k31 --mem 12 ABBA old 163.5,
    167.6 s (11.94, 11.97 GiB) vs new 167.5, 168.7 s (11.79, 11.78), all
    = FastK's (new 1.5% slower: cause not looked at).
  - Not verified with these fixes: k48 (4.03 GiB at --mem 4 before);
    -p at k40 --mem 4 peaks at 4.5 GiB on the subset, old and new alike
    (the -p agent's finding; profiling, not the count).

- 2026-12-08: profiling overlapped, and -p within --mem at k >= 40
  (fbe92d6, fc708be, b419b4f, ccc5950).
  - Three threads (fbe92d6): one reads the next batch while a second
    profiles the last on the pool and a third writes the profiles; two
    batches of input held, the profiled one's memory handed back to be
    read into. MMKT_OVERLAP=0: one step after another. Lookups
    (fc708be): each prefix's entry count passed to the search, the last
    searches of a group in one lockstep call (level on the full table).
  - -p at k >= 40 within --mem (b419b4f, ccc5950). Batches have 24 bytes
    a base of the budget; with 16-byte queries they took ~22, and the
    profiling 0.8-0.9 GiB besides: lookup buffers, the mapped program and
    input, and heap pages freed and touched again batch after batch,
    which glibc keeps (anon +0.03-0.07 GiB a batch, up to the heap's
    1.2-1.4 GiB free). In a count at k >= 40 the batch is now taken from
    the budget less 768 MiB, and the heap's free pages are given back
    (malloc_trim) after each batch. Subset (200k reads), --mem 4, the
    profiling's peak: k40 4.01 -> 3.45 GiB, k48 3.50, k64 4.26 -> 3.68;
    whole runs 4049-4089 MiB (the count's pass1), against main's
    4450-5037 MiB at k40/k64. Full set k40 --mem 4 (184 batches): 999 s,
    3954 MiB (profiling 3.80 GiB). b484fd9 (batches a 25th smaller at
    every k) moved nothing (4651 -> 4653 MiB). `mmkt profile` (no --mem)
    batches as before: the reserve cost it a pass over the table at k40.
  - Subset, ABBA (2 runs each), 946836a -> ccc5950, node-13-07, wall s:
    k31 --mem 12 69.8 -> 68.6, --mem 4 76.3 -> 77.0; k40 --mem 12 87.1
    -> 83.3, --mem 4 107.6 -> 107.1; k64 --mem 12 142.7 -> 147.7, --mem 4
    164.1 -> 162.3. Other nodes and steps: -5 to +3%. Within the noise;
    same .hist, table and profiles throughout. `mmkt profile` of the
    subset against the full set's table (ABBA, 4 runs each): k31 34.5 ->
    33.2 s, k40 46.8 -> 45.9 (+0.6 GB: two batches held).
  - Full set (26.8 Gb), -p --parts 7 --mem 12, T7, one run each, s:
    k40 node-13-07 666 -> 616 (FastK 505), node-14-08 682 -> 627 (529),
    node-14-23 658 -> 631-678 (549), node-14-10 881 -> 843 (727); k31
    node-14-08 414 -> 401 (FastK 573), node-14-10 556 -> 592 (1051).
    Peaks 11.80-11.98 GiB. Same .hist, table and profiles as main at k40
    --mem 4 and 12. So -p at k31 is 1.4-1.8x faster than FastK; at k40
    13-22% slower, its lookups of 16-byte keys being most of the gap.
  - Tried and dropped, on `mmkt profile` of the first 200k reads (3.1
    Gb) against the full set's k31 table (886M entries), EPYC 7713, T7
    (lookups 14.9 s, searches 69 thread-s): an index of slots into the
    table, one search a slot, 136-141 s wall against 45; slots by block
    19.6-20.2 s of lookups against 14.9, in place 17.5; prefetching the
    next search 70.4 against 69.3 thread-s; 8 lanes the same as 4; 16-64
    searches interleaved 85-88 against 69; the table's entries held in
    memory 101 against 69 (+3.4 GB); 2^15 buckets: lookups 14.1 against
    17.2 s, but scatter +3.6 s and replay +2.6 s.
  - Not verified: macOS (malloc_trim is Linux/glibc only; elsewhere the
    heap is not given back); -p at k48/k64 --mem 4 on the full set (see
    the next entry: over at k64).

- 2026-12-08: CI's Rust 1.88 check failed on an `if let` guard (from
  fbe92d6; rustc here is 1.100): a nested match (f1914d5). The other CI
  jobs passed, macOS aarch64 among them. `cargo clippy -- -W
  clippy::incompatible_msrv` finds no std calls newer than 1.88; 1.87
  cannot build mmst (let chains), so 1.88 itself is checked only by CI.
- 2026-12-08: -p on the full set at k48/k64, --mem 4 and 12 (f1914d5;
  bench/out/pcheck, node-14-23, EPYC). Entries = FastK's; .hist and
  profiles the same at --mem 4 and 12. Peaks (/usr/bin/time): k48 --mem
  4 4.017 GiB (100.4%), --mem 12 11.88; k64 --mem 4 4.498 GiB (112.5%),
  --mem 12 11.87. Count alone at k48 --mem 4 (08204e6, MMKT_RSS): 3.87
  GiB, so the excess is the profiling's (on the subset it peaked at 3.50
  and 3.68 GiB). Wall: k48 --mem 4 2371 s, --mem 12 1521 (p:lookup 1031
  and 537 s); k64 2486, 1350. At k > 44 lookups take 16-byte keys.
- 2026-12-08: count faster where it spills at k >= 40 (08204e6).
  - Subset (200k reads) phases, --mem 12 against k31: at k64 one spill
    (18 s) and the merge (33 against 12 s); at --mem 4 (14 spills, as the
    full set at --mem 12) spill 23 s and merge 33 of 95 s wall, perf:
    merge_streams 17%, write_pairs 11%, BinaryHeap::pop 4% of CPU against
    PackedAcc::add 10.5%. The spill's LEB128 varints of ~100-bit gaps
    took a step a byte.
  - Spill pairs of u128 words as a length byte (gap bytes 0-16; the count
    if 1-7, else it follows as a varint) and the gap's bytes, stored and
    loaded whole: 1-2 bytes a pair fewer. u32/u64 words keep varints
    (smaller for their gaps). merge_streams takes the runs through a tree
    of losers. switch_to_hash prefetches its inserts (19-20 -> 14-15 s at
    k48/k64 --mem 12 on the subset).
  - Subset ABBA, CPU (user s): codec, Xeon: k64 --mem 4 458-460 ->
    373-381, --mem 12 368-378 -> 336-337; tree and prefetch on top, EPYC:
    k48 --mem 4 393-430 -> 372-373, k64 --mem 4 412-442 -> 376-411, --mem
    12 393 -> 361-364. Outputs the same in every run. 171 tests.
  - Full set, --mem 12, node-13-15 (EPYC 7713), old (9b61e9c), new,
    FastK, new, old; entries and .hist = FastK's every time:
    k64 old 587, 519 s; new 484, 452; FastK 480 (user 3080/2832 -> 2463/
    2328, FastK 1455; merge 143/128 -> 75/70 s, 17 spills 127/116 ->
    111/102). k48 old 425, 446; new 384, 366; FastK 414 (merge 92/89 ->
    48/47). So the count is level with FastK at k64 and 9% faster at k48
    on this node, with 1.6x its CPU. Earlier gap (node-13-25, ae311cf):
    k64 1069 against 838, k48 773 against 743.

- 2026-12-08: -p within --mem 4 at k48/k64: a bucket's table entries
  read and searched in windows of whole index prefixes.
  - Where the memory went: on the subset (k64 -p --mem 4, MMKT_RSS) the
    reader working ahead (MMKT_OVERLAP=1 against 0) adds 0.25 GiB of
    heap-mm in p:pass1/p:scatter, but the peak there (4.08 GiB) is the
    count's, at a scatter before a spill. On the full set heap-mm grew
    by 0.7-1.0 GiB in each p:lookup: the first, A-rich buckets (~14x the
    mean, ~90 MB at k64) were read whole into a fresh buffer per thread
    each round.
  - TableLookup reads and answers a bucket a window of whole index
    prefixes at a time (LOOKUP_WINDOW, 256 KB; MMKT_LOOKUP_WINDOW), the
    planned runs clipped to each window. A big table has 3 index bytes:
    ~95 entries a prefix at k48, 512 prefixes (~0.5 MB) a bucket.
  - `mmkt profile` of the subset against the full set's tables, batches
    as for --mem 12 and (ulimit -m) --mem 4, EPYC 7713 (512 KB L2), lookup
    s and search thread-s: k48 8 MB 30/30, 131/133 -> 256 KB 27/26,
    117/111 (64 KB 26/28); at --mem 4 48/45 -> 39/41, search 197/184 ->
    139/148. k64 44/41 -> 34/35 (64 KB 34/33); at --mem 4 62/66 -> 50/48,
    wall 84/89 -> 71/69. Against 08204e6 (whole buckets), ABBA: k31 the
    same at --mem 12, lookup 23.3/23.7 -> 19.3/20.3 at --mem 4; k40 19.9/
    25.6 -> 16.6/20.5, at --mem 4 36.7/35.0 -> 26.8/26.2; peaks 0.3-0.45
    GB lower. Profiles the same in every run; 171 tests.
  - Full set, 8 MB windows, node-14-15 (before: 9b61e9c, node-14-23):
    k48 --mem 4 1403 s 3.908 GiB (2371 s 4.017), --mem 12 1112 s (1521);
    k64 --mem 4 1610 s 3.872 GiB (2486 s 4.498). p:lookup k48 441 s
    (1031) and 305 (537), k64 --mem 4 584. Entries = FastK's, .hist and
    profiles as before. The peak is now set by the count (trim), not the
    profiling. Faster too: no more ~90 MB buffers faulted in each round
    (read 445 -> 189 thread-s at k48 --mem 12).
  - The merge at --mem 1, subset ABBA, 9b61e9c against 08204e6: k48 wall
    140/152 -> 135/128 s, CPU 478/469 -> 390/377, merge 48/52 -> 34/36;
    k31 the same wall, CPU 285/288 -> 257/255.
  - Full set, k64 --mem 12: 1279 s (1350), checks as above.
  - Search lanes with the windows, `mmkt profile` as above, Xeon Gold 6242
    (node-10-8-3): 4 (the default) best: k48 search 128/134 thread-s, 2
    lanes 159, 8 lanes 167/177; k64 188/240, 251, 239/240; at --mem 4
    mixed (k48 200/217 against 232/204).
  - Full set against FastK -p on one node, Xeon Gold 6242 (node-10-4-3),
    8c1394f, mmkt -p --parts 7 --mem 12, s (GiB): k40 FastK 628 (11.2),
    mmkt 939 (11.9); k48 mmkt 1143, FastK 658 (11.3); k64 FastK 884,
    mmkt 1332. CPU 2.0-2.6x FastK's. .hist = FastK's each time. Of
    mmkt's time the count took 458/511/600 s and profiling 487/633/731
    (k48: lookup 391, scatter 123, pass 1 41, replay 40, encode and write
    37; lookup thread-s search 1707, group 642, read 204, plan 154).
    k64 -p --mem 4 1743 s, 3.873 GiB, profiles as before.
  - So at k >= 40 on Xeon, FastK's -p is 1.5-1.75x faster, and mmkt's
    count alone takes about as long as FastK's count and profiles
    together; faster lookups alone cannot close it (none at all would
    leave k48 at ~750 s). Closing it needs profiling as part of the count
    (as FastK does) or a faster count on Xeon.
  - Left: the count on 3 Gb at --mem 4 peaks at 3.97-4.00 GiB (a traced
    -p run 4.085, in its count): the reader's pool (up to 8 buffers of 4
    MiB a thread) fills while a batch is counted, and the budget sees the
    heap only between batches. Reserving the whole pool would take 0.3 GB
    from the counts (30% of --mem 1). The full set peaks at 97-98%.

- 2026-12-08: the heap given back on macOS too: trim_heap calls
  libSystem's malloc_zone_pressure_relief(NULL, 0) (every zone, all it
  can), where Linux calls glibc's malloc_trim. Not run here (no Mac; the
  C dependencies need Apple's toolchain to cross-check); CI's macOS
  aarch64 job builds and tests it.

- 2026-12-08: counting through super-mers, as FastK counts with -p
  (src/smer.rs; MMKT_SMER=1, for count -p and count to disk, any k).
  The k-mer-at-a-time count is about FastK's whole -p at k >= 40, and the
  lookups cost more on top, so here only the split goes over every
  k-mer: reads are cut into super-mers (runs of k-mers with one
  canonical 13-mer minimizer, least splitmix hash), each turned to its
  minimizer's strand and put in one of 4096 bins by it, written a 32 Mb
  chunk at a time to a temporary file, bin after bin, with a route per
  read (bin of each super-mer, runs of positions with non-acgt k-mers).
  Then a group of bins at a time (about half --mem: super-mers plus two
  copies of their counts, guessed at first as every k-mer distinct, then
  from the ratio seen): a bin's equal super-mers found by hashing, the
  k-mers of the distinct ones counted weighted by occurrences (sorted in
  sub-buckets by their top bits), so each bin has its k-mers' full
  counts; each distinct super-mer's profile encoded once, as stored and
  reversed, and copied per occurrence in input order (fragments). The
  bins' sorted counts go to the histogram and, by windows of 12 bits
  (radix sorted with the count in the word, k <= 62), to the table
  directly or through a run per group merged at the end. Profiles are
  put together read by read along the routes, a window of chunks at a
  time, fragments stitched to the bytes the whole profile encodes to.
  - Tests: the files equal the lookups' (hist, table parts, profile
    parts) at k 5-64 with tiny bins/chunks/batches/memory (many groups,
    reads cut across batches, N runs, short and all-N reads, repeats),
    with and without a table and profiles; stitching against whole
    encodings (long runs, 15-bit steps).
  - Full set k48 -p --mem 12 (Xeon Gold 6226R, node-12-5-4, 7 threads,
    an early build): 295 s, peak 8.1 GiB; split 115 s (655 thread-s, gzip
    reading included), bins 107 (501), table 36 (115), profiles 34 (145).
    Hist, entries (= FastK's) and profiles as before. (The lookups: 1112-
    1143 s on Xeon Gold 6242; FastK 658.)
  - At low coverage (20k reads, 0.3x) every k-mer is distinct and
    nothing is gained: 39 s against the lookups' 35 (-p), count alone 68
    against 21 before the table merge was reworked.
  - Same node against FastK (Xeon Gold 6226R, node-12-1-3, ea55db1, -t
    -p --parts 7 --mem 12 / FastK -t1 -p -T7): k40 328 s (5.8 GiB)
    against 729 (11.2), k48 368 (7.2) against 757 (11.3), k64 394 (8.2)
    against 800 (11.3). Hist and entries = FastK's. FastK's profile
    files differ from mmkt's (and the lookups') in bytes only: it writes
    some runs of equal counts as two run bytes (19 + 7) where mmkt writes
    one (26); the counts are the same (examples/profeq compares counts
    whatever the parts and encodings: 20k reads, k48, 13,695 of 20,000
    encoded differently, all counts equal).
  - The split (0270f76): every m-mer's key is a bijective 32-bit hash of
    the canonical m-mer then its strand bit, so the least key gives the
    minimizer and its strand at once; windows' least from block prefix
    and suffix minima (van Herk / Gil-Werman); four codes packed a byte
    at a time; chunk buffers reused. Single-thread (EPYC 7713, 20k reads)
    piece 13.3 -> 12.1-12.4 ns/base, chunk 16.4 -> 14.7-15.4 at k48: the
    window logic was not the cost (about 50 instructions a base remain).
  - Tables with -tN: each bin keeps only k-mers seen N times (its counts
    are whole), the dropped ones counted by first byte for FastK's part
    split, and all distinct ones for the index width (as the lookups'
    guess). Runs are no longer sorted per group (the final merge sorts
    each window anyway): 20k reads, --mem 1, add_group 7.0 -> 5.2 s.
  - Which way by default (count.rs use_smers; MMKT_SMER=1/0 forces):
    full set, 7 threads, --mem 12. Without profiles (Xeon 6226R): k21
    k-mer by k-mer 140 s, super-mers 274, FastK 399; k31 169, 192, 402;
    k40 379, 238, 422 (k-mer by k-mer slows above k32: 128-bit words).
    With profiles (Xeon 6242): k21 346 against 286; k31 436 against 248.
    On 3.1 Gb (3x) super-mers lose without profiles at every k (k40 59 s
    against 49) and tie with them at k21. So: with profiles from k21,
    without above k32. The super-mer split at k21 writes 1.55 bytes a
    base (super-mers of ~5 k-mers; 41.6 GB) and costs about the whole
    k-mer-by-k-mer count (807 thread-s against 784).
  - Minimizer length and bins (3.1 Gb, Xeon 6242): at k21 m9 instead of
    13 cut -p from 66.8 to 54.8 s and plain from 48.4 to 45.2; at k48 no
    gain (m9/m11 71-73 s against 68.6); 16384 bins instead of 4096: bins
    phase 19.7 -> 16.6 s at k21, no gain at k48. Kept m13, 4096 bins
    (MMKT_SMER_M, MMKT_SMER_BITS to try others).
  - Memory: at --mem 4 (full set, -p) k48 peaked at 4.85 GiB and k64 at
    6.06: the threads' memory for bins was not budgeted, it was kept
    through the table merge, and the merge's ranges were sized by entries
    only. Now groups (3/4 of --mem) count their super-mers, counts and
    the threads' memory on their biggest bins (every k-mer distinct until
    measured, then the most seen per super-mer byte, plus a quarter);
    memory kept from bigger bins goes back at each group; the bins' memory
    is freed before the merge, whose ranges are sized to 70% of --mem.
    20k reads at --mem 1: k48 0.88 GiB, k64 1.01. At --mem 12 groups are
    bigger: 3.1 Gb k48 peaks 9.2-9.5 GiB (6 before), 5% faster.
  - Temporary space (MMKT_TIMING's @temp): full set k48 -p --mem 4:
    super-mers 25.5 GB, routes 2.9, profile pieces 14.7, table runs 17.7
    (61 GB at once); k21 -p: 41.6, 10.7, 29.2, 5.1 (87 GB).
  - Left: a bin cannot be split, so a minimizer with a huge share of the
    input (a satellite making up much of a genome) would pass --mem;
    chunk and fragment indexes take 8 bytes a bin a chunk (4096 bins,
    32 Mb chunks: 26 MB for 26.8 Gb). Faster split (SIMD keys).
- 2026-12-09: super-mers against FastK, and held within --mem (b94320b).
  - Defaults against FastK, full set, one Xeon Gold 6242 node (f5dc94f;
    mmkt --mem 12 --parts 7 -T 7, FastK -T7): k31 -t 197 s against 497;
    -t -p k31 290 against 701, k40 284 against 861, k48 312 against 767,
    k64 353 against 717; peaks 6.1-8.0 GiB with -p against 8.9-11.3.
    Hist, entries and profile counts all = FastK's (14 checks).
  - --mem 4 overran at k64 (4.72 GiB) and --mem 1 at k31 (1.05):
    MMKT_RSS_GROUPS showed one bin (2493: 128 MB of super-mers, seen 1.9
    times each, slots 60% of its k-mers against 5-30%) taking 3.08 GiB
    against 2.10 planned (24 bytes a byte; at most 13 before it), the
    idle threads' scratches keeping 0.7 GiB, and 0.85 GiB of freed heap
    resident. Per bin (MMKT_BINLOG, 3.1 Gb): bytes a byte p99 20, k-mers
    a byte p99 17, neither bounds that bin; its slots, known once it is
    deduplicated, do (about 50 bytes a slot at k64, 35 at k31).
  - So a Gate: a group's n threads hold n shares of its per-thread
    estimate; a bin takes the shares its projected size needs once
    deduplicated, from free ones, else idle scratches' (given back,
    biggest first), else waits; with no other bin running it goes on.
    Scratches keep their memory until shares are wanted; the heap is
    trimmed at each group. Shrinking at every bin instead (gate1) did
    not cost time on 3.1 Gb either. Same EPYC 7713 node, full set, -t -p:
    k64 --mem 4 350 s, 3.67 GiB against 353 s, 4.72 GiB; k31 --mem 1
    346 s, 0.90 GiB against 361 s, 1.08 GiB. 3.1 Gb k48 --mem 12: 83-87 s against 84, peak
    8.1-8.5 GiB against 9.0-9.6.
  - The same runs take longer on the EPYC nodes than on Xeons (k64 --mem
    4: 350 s against 307 on a 6226R; system time 400+ s against 250).
- 2026-12-10: AVX2 split keys and the bins step's page faults.
  - Faults by site (perf -e page-faults with frame pointers, k48 --mem 2,
    3.1 Gb, 3 threads): 6.9M, 5.0M of them in the bins step. memmove 34%
    (14% the runs' encoding, the rest bins' vectors regrowing), the bins'
    pushes 24%, pread into the group's buffer 10%, add_group 6%: memory
    freed every group (and trimmed back to the OS) faulted in again.
  - AVX2: the m-mer keys of piece_acgt from the packed bases, 8 a loop
    (sllv/srl to pick each m-mer, cmpgt + blendv for the canonical one,
    mul_epu32 for the hash), behind is_x86_feature_detected; scalar
    otherwise. One thread, k64, 3.1 Gb: split 8.4-9.2 ns a base against
    10.0-10.4.
  - Reuse, tried four ways (5 old/new runs on 3.1 Gb, k31/k21 --mem 12,
    k48 --mem 2, k64 --mem 3; byte-identical each time). Spare run
    buffers kept in a pool took the peak from 5.3 to 7.7 GB at --mem 12:
    the writer's written buffers sat resident outside the gate's plan.
    The writer encoding the runs itself (no run copies) was slowest with
    few groups (k31 +14%): one thread. Kept: add_group encodes in parallel
    into the last group's buffers if written (else fresh, never waiting),
    and the gate counts the writer's buffers as pending until taken back;
    the bins take the last group's sorted vectors (largest first; reserving
    a bin's slots grew the heap, and the merge then peaked at 3.06 GiB at
    --mem 3); the group's super-mers are read into the same mapping (the
    plan has them until the runs are made). Bins faults on 3.1 Gb: -37%
    at k48, -27% at k64, about the same at k31/k21 (3 groups of unequal
    size reuse little); CPU time -4 to -15%.
  - Full set, 7 threads, --mem 12, EPYC 7713, two runs each: k48 166/162
    -> 150/148 s (sys 245/239 -> 204/201), k31 161/153 -> 155/150 s (sys
    242/227 -> 220/205); peaks 6.5-6.7 -> 7.2-7.3 GB (k48), 6.4 -> 8.2 GB
    (k31), the plan's raw + held + scratch now filled. Hist md5 equal.
- 2026-12-11: for mmom (hub note): peaks and depth, count_set over
  sequences in memory, table memory docs.
  - `Histogram::peaks`/`copy_depth`, `mmkt hist --peaks` (src/peaks.rs).
    The user chose a spacing fit over mmom's rule as it was, a GenomeScope-
    like model fit, or peaks only. Peaks: mmom's (smoothed over 5, local
    maxima over 9, >= 5% of the highest point past the valley, merged
    within 5) plus a 10% rise over the lowest point since the last peak.
    Depth: each peak taken as one copy, the higher ones put on multiples
    within d/5, d refitted; score = heights on multiples - heights on none
    - 1/4 a missing multiple.
  - Against GenomeScope 2 on 7,870 ToL k31 histograms (darwin, erga-bge,
    asg; packed by a local script), 6,242 with a full-model fit >= 90%:
    mmom's peaks gave a right depth (on one of GenomeScope's multiples of
    kcov, within 10%) for 87.3%, wrong for 793, none for 6; the 10% rise
    turns most wrong ones (a blip in the error tail, or a low-coverage
    bump swamping the genome's peak) into none: right 91.9% of the 95% with
    a peak, wrong 482, none 311 (a 5% rise 521/264, 20% 437/384, losing
    right ones). Tolerance 0.15-0.25: the same. Median ratio 0.980 (mode
    under GenomeScope's mean). Right by heterozygosity <=0.5/1/2/5/>5%:
    96/95/94/82/70%; GenomeScope ploidy 3-6: 86%. All copies (depth x
    highest multiple >= 1/4, mmom's rule) 73.6%, >= 1/10 75.5%: above ~2%
    heterozygosity the hom peak is under 1/4 or not seen.
  - count_set: sequences looked up in pieces of 64 kb + k - 1 (were whole
    records, so an assembly ran a chromosome a thread); Counter::
    count_set_seqs for sequences in memory. 604 Mb ddMalSylv1 assembly,
    1.5M k-mers, 7 threads (EPYC): k31 31.7 -> 11.8 s, k48 39.8 -> 9.5 s,
    0.38 GB; identical to count -t + matrix.
- 2026-12-14: the run log of mm-io 0.2 (`mmio::log`, mmkt the first mm*
  tool to take it), MSRV 1.91 for mmst 0.2.4, and two asks from mmom.
  The CLI flattens mmio's global `LogArgs` (-v/-vv, -q, --log FILE; the
  old per-command -v of count/profile/build/enrich now is this one) and
  calls `init` in main with each command's name, threads and main inputs
  (`log_info`); errors after it go to `run.fail` with the message alone
  (`e.to_string()`, as before: anyhow's `{:#}` would repeat `Error::Io`'s
  cause). `compat` runs without a run log: FastK's quiet stderr, and its
  -v still prints the old report. The library reports only progress and
  details, through `src/runlog.rs` (mmio behind the "cli" feature, nothing
  without it): "reading" (bases, in `read_files_batched`, no total because
  mmft opens the files itself, so compressed bytes can't be counted) and
  "counting super-mers" (bytes, added per bin as it finishes, so a run of
  few groups still moves). `Histogram::from_counts`; `count_set_seqs`
  takes its iterator in batches of `READ_BATCH` bases (the counts were
  already shared atomics, so nothing is summed). tests/runlog.rs.

## Deliberate differences from FastK

From the review in notes/fastk_review.md (FK-nn / M-n there); results are
otherwise identical. Regression tests: tests/regress.rs.

- Inputs FastK gets wrong are read correctly: no final newline (FK-04),
  CRLF (FK-10), `+name` FASTQ split by threads (FK-03), gz file counts that
  hang FastK (FK-05), type by content not suffix (FK-11). Mixed input
  types are allowed, and inputs are never deleted (FK-01). Inputs with no
  k-mer give valid empty outputs instead of a segfault (FK-06).
  Multi-line FASTQ is an error, not misparsed (FK-15).
- SAM, BAM and CRAM (read with mmst; FK-28): secondary and supplementary
  records are skipped in CRAM too (FastK keeps them there, FK-45c, so the
  same records count alike in all three formats); records without SEQ are
  skipped in SAM as in BAM, and one-letter names and records without tags
  are read (FastK stops, FK-44); CRAM 3.1, files of any number of
  containers, and reference-based CRAM (with `--reference`, the UR tag's
  file, or REF_PATH by M5, as htslib) are read (FastK fails or crashes,
  FK-45a/b). SAM bases keep FastK's
  table (N and most IUPAC letters read as `a`), so SAM counts match
  FastK's; in BAM and CRAM, N breaks k-mers, as in FastK. Not from stdin.
- No temp files (FK-02); a failed run never deletes earlier outputs (FK-07).
- Outputs are written so a stub on disk means a complete output: the old
  stub is removed first, parts written, the stub written last via rename
  (M-6); .hist is written via rename too.
- Logex never reads stdin and overwrites outputs (FK-08); a missing
  output directory is an error before any work (FK-09).
- `Tabex -A` / `mmkt table --ascii` on an empty range prints nothing to
  stdout (the "Nothing found" message goes to stderr) (FK-16).
- .hist files are length-checked on open (FK-18); `mmkt compat` errors keep FastK's
  first words and add the cause (M-2).
- Shim naming: reading stdin needs -N (M-1); -N with no file name or ending
  in .hist/.ktab/.prof is refused, as Fastmerge does (FK-22). `-p:TABLE`
  without -k takes k from the table (M-5).
- Native CLI: `-k` required (M-4); `--out x.ktab` drops the extension; one
  part file by default (file quota), `mmkt compat count` keeps one per thread;
  `-v` reports peak memory.
- Fastmerge (`mmkt merge`): every table starts at entry 0 (FK-33); sources
  are merged correctly whatever their number (FK-34); a summed count of
  exactly 32767 is clipped with `>=` as the counter does (FK-24); every
  part file is written even when a thread has fewer k-mers than parts; the
  sources' .hist files must all exist or all be missing (then the clipped
  instance count is low, with FastK's warning).
- Tables whose parts split a prefix (Fastmerge `-#`) are read correctly.
- Tables FastK counted before April 2021 (FK-50), which hold some k-mers in several
  consecutive entries with their count split, and the k-mers Fastmerge splits in two
  (FK-34), are read with one entry per k-mer, its counts added (capped at 32767), by
  every reader; writing such a table out gives a sound one (but for the few low-complexity
  k-mers FK-50 counted in a neighbour's entry, which are lost).
- Damaged inputs are refused with the reason rather than read: a .ktab
  whose index decreases (FastK lists garbage), parts of the wrong size.
- A Logex or merge output that is one of the input tables (same file) is
  refused (FastK asks, then destroys the input); `-T` above 4096 is refused.
- Logex workers keep histogram bins only up to the largest count an
  expression can give (a table's 65535, or the sum for `|+`/`&+`, which
  Logex bins past 32767: only table entries are clipped), so a huge
  `-hL:H` needs one histogram's memory; when even that fails it says
  FastK's "Out of memory (Allocating histogram)".
- `-c` and `-bc` (`--hoco`, `--skip`): FastK's results, except where its
  reader cuts a sequence. A record over 1 MB is cut into data blocks with a
  k-1 overlap and FastK skips the `-bc` prefix again at each cut, losing
  the N k-mers that start there (FK-46); mmkt skips it once per sequence.
  In SAM/BAM with `-c`, a read that does not fit the current data block is
  compressed twice, the second time with the stale tail of the
  uncompressed read after the NUL, whose k-mers are counted again (FK-47);
  mmkt compresses each read once.
- Still to do from the review: magic/version/checksum in native formats
  (M-7, the memory preflight, done 2026-12-04; a native format is optional
  now that tables default to one part and writes are atomic).
