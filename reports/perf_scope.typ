#import "@local/report:0.1.0": *

#show: report.with(
  title: "Where mmkt's next speed-ups are",
  subtitle: "Profiling scope against FastK v1.2, December 2026",
  abstract: [
    mmkt counts the _Malva sylvestris_ assembly (604 Mb) 1.8--2.5 times faster
    than FastK on one thread and 3.4--4.4 times faster on 16. On HiFi reads
    it is slower than FastK: 0.80× on a 3 Gb sample and 0.48× on the full
    26.8 Gb read set, which also used five times FastK's memory. With the
    real tables (888 M and 370 M entries, 7 threads), profiles are only
    1.2--1.5× faster than FastK and Logex is slower (0.66--0.89×), while
    Fastmerge is 3.8× faster. For counting reads there are two causes.
    Once the input is larger than mmkt's 4 GB sort budget, it rescans all
    of the input in every round: the full read set takes 51 rounds, and
    the rescans take about 510 of its 821 s at 8 threads. And about 97% of
    the k-mer instances in reads are repeats. FastK collapses repeated
    super-mers before its k-mer sort, so its cost per base falls as
    coverage rises, while mmkt sorts every instance. With 32 GB (7 rounds)
    mmkt counts the full set in 344 s, below FastK's 436 s, but its peak
    memory is 78 GB. The largest gains are therefore on reads: scan the
    input once and count repeats in hash tables, so that memory holds
    distinct k-mers rather than instances. On
    assemblies, the scatter and sort kernels and a few steps that stay serial
    at high thread counts (freeing memory, building the table index, reading
    the input) leave about another 1.5--2×. Profiling against a large table
    decodes the whole table even for a small query, and Logex hardly gains
    from threads. This report ranks these
    opportunities with the measurements behind them. Nothing has been
    changed in the code.
  ],
)

= What was measured

Four LSF jobs ran on AMD EPYC 7713 nodes, timed with `/usr/bin/time`, with mmkt's phase times from
`MMKT_TIMING=1`. The first three ran FastK v1.2 (`ref/FASTK`) and mmkt's FastK-compatible binary on the
same input, copied to node-local `/tmp`:

- `reports/perf_scope/t1.sh` (one thread, plus `perf`);
- `tn.sh` (4, 8 and 16 threads);
- `rounds.sh` (a 3 Gb random sample of the ddMalSylv1 HiFi reads, sort memory 4, 12 and 32 GB).

The fourth, `fullreads.sh`, ran `mmkt count` alone on the whole read set at 8 threads, with 4 and 32 GB of
sort memory, reading the gzipped reads from Lustre. The full-read-set comparison with FastK comes from
the validation job (`bench/validate/real_reads.sh`, 7 threads).
All raw output is in `reports/perf_scope/runs.txt`, and `tables.py` builds the tables below from it.
The inputs are the ddMalSylv1 hap1 assembly (GCA_965277935.2, 711 sequences, 604.5 Mb), its first two
chromosomes (47.3 and 37.8 Mb), and the PacBio HiFi read set (1.84 M reads, 26.8 Gb).

#figure(
  tsv-table(read("perf_scope/head.tsv")),
  caption: [FastK against mmkt, wall-clock seconds and peak resident memory. Speed-up is FastK's time over
    mmkt's. Assembly counts write a table with every count (`-t1`). "-p:assembly table" profiles chr1
    against the assembly's table. Logex computes `A &. B` with a histogram only.],
) <tab-head>

@tab-head shows the pattern. Counting an assembly, and profiling against a table, are 3.4--4.4×
faster at 4--16 threads. Single-threaded counting, self-profiles, Fastmerge and Logex are 1.2--2×
faster. Logex is slower than FastK at 16 threads. Counting reads is slower than FastK at any thread
count.

The validation job ran every FastK program on the real data at 7 threads, with tables and outputs on
Lustre (@tab-real). Its outputs matched FastK's. There were two exceptions, and both are FastK's: a
FastK table part over 2 GiB loses 4,087 bytes (FK-43 in `notes/fastk_review.md`), and Fastmerge
leaves the instances of k-mers whose summed count is exactly 32,767 out of the top bin of its
histogram (a deliberate difference documented in `src/merge.rs`). The timings show that at real scale
mmkt's lead is smaller than on chromosomes. Profiles against the reads table are 1.2--1.5× faster, and
Logex is slower than FastK. Only Fastmerge keeps a large lead.

#figure(
  tsv-table(read("perf_scope/real.tsv")),
  caption: [The real data at 7 threads (validation job, `bench/validate/real_reads.sh`): the reads table
    has 888 M entries, the assembly's 370 M; k = 31. Wall-clock seconds and peak resident memory.],
) <tab-real>

= Reads: the case that matters most

FastK is mostly run on reads, and there mmkt loses. FastK's cost per base falls with coverage. It
takes 140 ns per base on the assembly at one thread, but 51 ns on the 3 Gb read sample. It distributes
super-mers (runs of k-mers that share a minimizer), sorts them, and merges identical ones with a weight
before it sorts k-mers. Reads that overlap the same locus give identical super-mers, so most of the sort
is avoided. mmkt sorts every k-mer instance, and costs the same per instance whatever the coverage: about
20 ns to scatter and 31--40 ns to sort at one thread. The full read set has 26.8 G instances but only
0.89 G distinct k-mers (3.3%, from FastK's histogram; 0.41 G are seen once). So 97% of mmkt's
sorting there handles repeats.

#figure(
  tsv-table(read("perf_scope/phases.tsv")),
  caption: [mmkt's time by phase (seconds). Scatter and sort are summed over rounds. Write is the table
    (index, parts and stub). Other is wall time not inside a phase: reading the input, freeing memory,
    and exit. For the full read set, reading (30--34 s, from `count -v`) is left out of Other. Sys is
    kernel CPU time over all threads, mostly page faults.],
) <tab-phases>

The second cost is rounds, and on the full read set it is the larger one. With the default 4 GB of sort
memory, the k31 words of the full set (26.8 G × 8 bytes) need 51 rounds. Each round rescans the whole
input held in memory and keeps only its own buckets. `fullreads.sh` measured the cost at 8 threads
(@tab-phases). With 32 GB the count took 7 rounds and the scatter 135 s; with 4 GB it took 51 rounds and
586 s. Each extra round costs about 10.3 s, or 82 CPU seconds (3.1 ns per base), so the 50 rescans after
the first take about 510 s, 62% of the 821 s. The sort is the smaller cost (175 s). Rescans grow with
the square of the input size, because rounds grow with the input and each round reads all of it. A base
costs more than twice as much to rescan at 8 threads as on the 3 Gb sample at one thread (1.4 ns), which
suggests that the rescans are limited by memory bandwidth once threads share it. Holding the input also
costs memory: one byte per base, 27 GB of the 48 GB peak.

At this scale more memory helps. With `--mem 32` the full set took 344 s at 8 threads, 2.4× faster than
with 4 GB and less than FastK's 436 s in the validation job (7 threads on another node, so only roughly
comparable), but its peak was 78 GB against FastK's 8.9 GB. On the 3 Gb sample at one thread the same
change cut the rounds from 6 to 1 and made the run slower (190 → 229 s): the sort went from 93 to 141 s
and sys time from 17 to 38 s, because one fresh 24 GB buffer has to be faulted in page by page and has
poor locality. So the buffer size trades rescans against a cold sort, and the best size depends on the
input. The design to aim for scans the input once and reuses a small, warm working buffer.

`mmkt compat count` defaults to 4 GB, although its usage line shows FastK's `-M<int(12)>`, so the
validation job gave FastK 12 GB and mmkt 4 GB. At 12 GB the full set would take about 17 rounds instead
of 51, which at 10.3 s a round saves roughly 350 s, for about 8 GB more peak memory (an estimate from the
two measured settings). That is a one-line change, but it trades memory for time, so it is a choice about
defaults rather than a fix.

#note(title: "Three ways to fix reads")[
  *Count repeats in a hash after the scatter (moderate effort; output unchanged).* Count a bucket that is
  mostly repeats in a small open-addressing hash table, then sort only its distinct k-mers. Keep the radix
  sort for buckets that are mostly distinct, such as assemblies; a sample of each bucket's first few
  thousand k-mers is enough to choose. The hash costs a few ns per instance, and on the full set the sort
  would handle 3--4% of the instances. This takes most of the 145--175 s sort but leaves the rescans,
  because the rounds are still planned from instances.

  *Scan the input once, counting into the hash tables (moderate to large effort).* Turn the rounds around:
  instead of every round reading all of the input for a range of buckets, each fill of a small, reused
  scatter buffer takes the next range of input chunks for all buckets. Pass 1 already counts every
  chunk's words per bucket, so the fills can be laid out as now. When a fill is full, each thread adds its
  buckets' words to their hash tables, and the buffer is used again. The tables hold distinct k-mers, about
  14 GB for the full set's 0.89 G at 16 bytes each, so memory follows the distinct k-mers and not the
  instances, and the input is read once and need not be held (27 GB less). Only if the tables exceed the
  budget would the buckets be split into rounds, and with tables of distinct k-mers that is a few rounds,
  not 51. At the end each table is sorted and written as now. This removes most of the 510 s of rescans
  and most of the sort, and the scatter (about 73 s in one round at 8 threads) becomes the main cost.

  *One pass into super-mer bins (large effort).* Write minimizer super-mers, 2-bit packed, into bins held
  in memory or on node-local disk. Count each bin in the same reused buffer, then merge the bins' sorted
  distinct k-mers into the prefix-ordered table. This is FastK's phase 3; the merge handles only 0.89 G
  distinct k-mers, not 26.8 G instances. Compared with the hash design it also cuts the scatter traffic
  about eightfold, because a super-mer of about 10 k-mers takes about 10 bytes instead of 80, and it
  allows FastK's super-mer collapsing.

  Profiles still need positions, so `-p` would keep the current path in all three.
]

A smaller step is to pack the held input to 2 bits per base, keeping a list of the runs of non-ACGT
bytes that break k-mers (27 → 7 GB on the full set). That makes each rescan read a quarter of the bytes,
which matters if the rescans are limited by bandwidth. It does not change how the rescans grow, and the
one-scan design would make it unnecessary.

Reading the input is also slow on reads. `count -v` reports 30--34 s to read the full set at 8 threads,
while `mmft stats -j8` parses the same gzipped file in 8.0 s (job 408239). mmkt decompresses on at most
8 threads and appends records on one; reading as mmft does, or overlapping the reading with pass 1,
would save about 25 s.

= Assemblies: the scatter and sort kernels

At one thread, sorting takes 47--52% of the time and the scatter 23--26% (@tab-phases). Per k-mer, the
scatter costs 14 ns at k23 and 18 ns at k31, and the sort 25 ns (32-bit words) and 40 ns (64-bit). Both
are well above what radix partitioning and radix sorting reach on this hardware (a few ns per key). Under
`perf`, `leaf_sort` takes 19--23% of the cycles. The scatter closure takes 11--22% and `Runs::feed`
6--9%. The chr1 k31 count runs at 1.54 instructions per cycle, with 236 instructions, 153 cycles and
1.7 branch misses per k-mer.

*Scatter.* The write-combining lines are flushed with normal stores, so every 64-byte line is read from
memory before it is overwritten. Non-temporal (streaming) stores avoid that read and keep the bucket data
out of the cache. Prefetch batching is used only above 4,096 buckets, so the k31 scatter (exactly 4,096
buckets) runs without it. In rounds, the in-range test is a branch; the branch-free `MMKT_DISCARD` path
exists but is not the default. At k23 the scatter stops scaling at 8 threads (1.27 s at T8, 1.29 s at
T16), while k31 keeps scaling (1.60 → 0.88 s). k23 uses 2#super[14] write streams, and their combining
lines (1 MB per thread) are twice Zen 3's 512 KB L2. Fewer streams for k23, or a two-pass scatter, should
fix that. These are small, local changes that can be benchmarked one at a time. 1.5--2× on the scatter
would save 10--13% of single-thread time.

*Sort.* Each leaf sorts by one 13-bit digit and then finishes with an insertion sort. With about one key
per digit value that is near-linear, but its loop exit is unpredictable, which fits the 1.7 branch misses
per k-mer. Options: a second, shorter radix digit before the finish, a branch-free finish, and folding
the `Runs` count into the last pass. At k31 the 64-bit words double the bytes moved. Inside a bucket the
top 12 bits are known, so 50 bits remain, and 6-byte words would carry them. 1.3--2× on the sort would
save 12--25% of single-thread time.

*k31 rounds on an assembly.* The 604 Mb assembly needs two rounds at k31 (604 M × 8 bytes > 4 GB). The
second round rescans the input (2.5 s at one thread), every count is copied out, and the peak memory is
8.8--9.1 GB against FastK's 4.6--6.0 GB. A default nearer 6 GB would make it one round. The read sample
at one thread showed that a larger buffer is not automatically faster, so this needs a measurement before the default
changes.

= Serial steps at many threads

At 16 threads mmkt counts the assembly in about 6 s. Of that, 1.2--1.7 s is outside any phase and
1.2--1.4 s is spent writing the table, and neither shrinks with more threads (@tab-phases). These are
the cheapest gains in this report.

*Freeing memory.* At k31 the "hist" phase takes about 1 s at every thread count. It includes dropping
the 5 GB of round buffers (`buf`, `rcs`), which the kernel frees serially. Dropping large buffers on a
background thread while the table is written would save about 0.9 s at T16 k31 (15%), for about an
hour's work. The process exit still frees the rest, and the kernel does that before the wall clock stops.

*Writing the table.* `w:index` (0.5 s at T8--T16) flattens the units' prefix runs into a 16 M-entry
index and prefix-sums it on one thread. `w:stub` (0.25--0.3 s) copies the 128 MB index into a byte
vector before writing it. Both can be done in parallel or written straight from the index. The native
single-file table on Lustre is also slow (@tab-write): writing its parts takes 2.5--3.3 s, against
0.75--1.05 s for one file per thread, because a single file sits on one storage target. Striping the
output file over several targets, or writing several part files by default, would fix it.

#figure(
  tsv-table(read("perf_scope/write.tsv")),
  caption: [Counting the assembly with and without writing the table (wall seconds). "T parts" is the
    FastK-compatible layout with one part file per thread; "1 part" is `mmkt count -t`'s default. The
    last two columns are the `w:parts` phase alone.],
) <tab-write>

*Reading the input.* At T16 the time outside phases (1.2--1.7 s) is mostly reading. `mmft stats -j1`
parses the gzipped assembly in 1.6 s, and `mmft stats -j8` the whole read set in 8.0 s, where mmkt
takes 30--34 s. mmkt decompresses on at most 8 threads and appends records on one. Overlapping the
reading with pass 1, chunk by chunk, would hide most of the rest. Adding a `read` phase to `MMKT_TIMING` should come first (`count -v` already reports
it).

*Page faults.* Every buffer is a fresh anonymous mapping, so the kernel zeroes each page on first touch.
Sys time is 6--19 s per count and grows with threads (k31: 12.4 s at T4, 19.0 s at T16). Fewer, reused
buffers help here: one round instead of two, and the round buffer reused when the table is encoded.
`MAP_POPULATE` and transparent huge pages were tried earlier and did not help on these nodes.

= Profiles and table operations

*`-p:TABLE` reads and decodes the whole table.* Every bucket's slice of the table is decoded, however
few query k-mers fall in it. Profiling 2,000 reads (29 Mb) against the 888 M-entry reads table (6.2 GB)
takes 18.5 s at 7 threads (FastK 27.5 s). Counting the query's own k-mers would take well under a second.
For chr1 against the assembly's table, the lookup stops scaling at 8 threads (1.30 s at T8, 1.36 s at
T16). Probing the memory-mapped table through its prefix index would touch only the entries asked for.
For 2,000 reads that is still most of the table's 4 KB pages, so the saving would be the decoding, not
the reading. For one contig or a few hundred reads, it would remove most of the time. First, measure
how the 18.5 s splits between reading the table from Lustre and decoding it.

*Self-profiles (`-p`) are 1.5--1.7× faster than FastK at one thread*, and 1.21× for the whole
assembly at 7 threads (41.3 against 49.9 s), less than counting is. After
counting, mmkt repeats pass 1 and the scatter for the lookups (0.68 of 4.36 s at k23). The pass-1 layout
can be reused outright. Keeping an unsorted copy of the scattered words would also save the second
scatter, at the cost of one word per k-mer of memory. The lookup itself (`answer_in_place`, 24% of the
cycles) is the other target.

*Logex* is slower than FastK on the real tables (49.1 against 43.8 s for four expressions, 20.2 against
13.4 s for one; peak memory 3.3 against 1.0 GB, mostly mapped table pages), and on the assembly it
barely scales: 4.1, 2.8 and 2.5 s at 4, 8 and 16 threads against FastK's 5.1, 2.8 and 2.1. Each
thread gets one range cut at the largest table's quantiles, so the slowest range sets the time. Cutting
four to eight ranges per thread is a one-line experiment. Opening the table is serial: it parses the
128 MB index from the stub and checks that it never decreases. Logex needs a `perf` profile at 16
threads before anything else.

= Ranked plan

#figure(
  table(
    columns: 5,
    align: (left, left, left, left, left),
    table.header[*Change*][*Where it helps*][*Expected gain*][*Effort*][*Evidence*],
    [`compat count` sort memory 12 GB by default, as its usage line says], [reads], [about −350 s of 821 on the full set (51 → 17 rounds), for about 8 GB more], [trivial], [#solid 10.3 s a round],
    [Scan the input once, counting repeats in hash tables], [reads, any k-mer set with coverage], [most of the 510 s of rescans and the 145--175 s sort on the full set; input not held (−27 GB). A first step, the hash after the scatter, takes the sort only], [moderate--large], [#caveat estimate],
    [Probe `-p:TABLE` through the index], [small query, big table], [most of the 18.5 s for small queries], [moderate], [#tent to measure],
    [Profile Logex; more ranges per thread], [Logex on big tables, T8--T16], [from 0.66--0.89× to above parity], [small to start], [#tent to profile],
    [Read the input as mmft does, overlapped with pass 1], [reads; many threads], [about −25 s on the full set; up to −1 s at T16 on the assembly], [small--moderate], [#solid mmft 8 s vs 30--34 s],
    [Free big buffers on a background thread], [k31, many threads], [−0.9 s at T16 (15%)], [small], [#solid],
    [Parallel table index and stub], [all counts, many threads], [−0.5 s at T16 (8%)], [small], [#solid],
    [Stripe or split native tables on Lustre], [`mmkt count -t` on Lustre], [−2 s at T16], [small], [#solid],
    [One pass into super-mer bins], [large read sets], [after the hash design, mostly the scatter's traffic (about 73 s at 8 threads on the full set)], [large], [#caveat estimate],
    [Scatter: streaming stores, batching, fewer k23 streams], [every count and profile], [10--13% at T1; k23 scaling past T8], [small--moderate], [#tent to test],
    [Sort: second digit, branch-free finish, fused runs], [every count], [12--25% at T1], [moderate], [#tent to test],
    [2-bit packed input], [reads, while rounds rescan], [27 → 7 GB held; faster rescans if they are bandwidth-bound; not needed after the one-scan design], [moderate], [#tent],
    [Self -p: reuse the layout and scattered words], [`-p`], [up to 16% at T1], [moderate], [#solid],
  ),
  caption: [Opportunities, roughly in order of value. "Expected gain" is an estimate from the phase times,
    not a measurement of the change.],
) <tab-plan>

The first four items deal with the places where mmkt is slower than FastK or only slightly faster at
real scale: counting reads, profiling against a big table, and Logex. The first is a choice about
defaults: it trades 8 GB of memory for about 350 s on the full read set. The second is the change most
likely to put mmkt ahead of FastK on reads while lowering its memory, because both of the costs it
removes grow with coverage, and its tables (about 14 GB) replace the 27 GB of held input. The rescans are its larger part, which the 3 Gb sample did not
show; only the full read set did. Reading the input as mmft does would save about 25 s on the full set, going by the two measured read times.
Freeing buffers in the background and the parallel table index are cheap, and together they take
about 1.4 s, or 23%, off a 16-thread k31 count of the assembly. The kernel work (scatter, sort) needs benchmarks that
run each variant on the same node, because the gains are per k-mer and get lost in noise between nodes.
Every change has to keep the outputs byte-identical to FastK. The `compare*.sh` scripts, the fuzz and
stress suites, and `bench/validate/real_reads.sh` already check that.
