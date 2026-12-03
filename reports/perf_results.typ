#import "@local/report:0.1.0": *

#show: report.with(
  title: "mmkt after the performance pass",
  subtitle: "Results of the ranked plan in perf_scope, December 2026",
  abstract: [
    The scope report (`reports/perf_scope.pdf`) found mmkt slower than FastK v1.2 where it matters
    most: on the full _Malva sylvestris_ HiFi read set (26.8 Gb) it took 911 s to FastK's 436 s and
    five times the memory. After this pass mmkt counts that read set in 131 s at 8 threads, against
    322 s for FastK on the same node (2.5× faster), with identical histograms and tables. It now reads
    the input in batches as it counts, and counts repeated k-mers in hash tables once they dominate,
    so it never holds the input and never rescans it. Streaming and smaller hash tables took its peak
    memory on the reads from 51 to 16 GiB, at the same speed; FastK's is 9 GiB, because it never holds
    all the distinct k-mers at once. The assembly (604 Mb) is
    counted 2.8--3.2 times faster than FastK on one thread and 4.0--4.5 times faster on eight, and
    17--58% faster than the last commit. Profiling a small query against the reads table, which
    decoded the whole table before, takes 0.6--4.1 s instead of 6--15 s (36--49 s for FastK).
    Logex is 1.7--3.0 times faster than FastK and uses less memory. On the full validation, which runs
    every FastK program mmkt replaces on the real data, all 51 comparisons are identical to FastK's,
    and mmkt is faster than FastK at every step.
    Every output was checked byte for byte against FastK's.
  ],
)

= What was done

The scope ranked thirteen changes in its plan. Ten were made, and one more
that the profiling suggested along the way (reading a table's index in parallel). Three were left
out, for the reasons in @sec-left. @tab-kernels gives the gain of each change that can be measured on
its own, each as a before-and-after pair from one job on one node. The changes that alter the counting
engine as a whole (one scan, hash tables, streaming) are measured on the read set and the assembly in the
sections that follow.

#figure(
  tsv-table(read("perf_results/kernels.tsv")),
  caption: [Single changes, before and after, from one job each (AMD EPYC 7713 nodes). A range is
    over the repeats. "Write" is the time to write the table's part files (`w:parts`).],
) <tab-kernels>

The sort change removes a quadratic case rather than making the common case faster. The last step
of mmkt's radix sort sorted a whole leaf at once with an insertion sort, which is fast when every slot
of the leaf's histogram holds a few keys. In an assembly's repeats one slot can hold thousands, and then
the insertion sort moves each key past all of them. It now sorts the leaf in one insertion pass only
when no slot holds more than 16 keys, and otherwise each slot on its own. The scatter writes each
bucket's full 64-byte lines with non-temporal stores, so the buckets' lines no longer evict each other
from the cache. The table writer gives each thread one contiguous run of at least 8 MB instead of
interleaving them, which Lustre locks far less. The reader parses chunks of the input on all threads
and copies them into place in parallel, as mmft does. The other changes are not in the table:
`compat count` sorts in 12 GB by default as FastK's `-M` does (@sec-mem); big buffers are freed on a
background thread; the table index is built in parallel; and a table's index is read in parallel
pieces when it is opened (@tab-open).

= Reads: one scan, hash tables and streaming

The scope found two costs on reads. With the default 4 GB of sort memory, the full read set took 51
rounds, and each round rescanned the whole input held in memory. And 97% of the k-mer instances in
reads are repeats, which mmkt sorted one by one. Both are gone. The input is now scanned once, in fills
of at most a buffer's worth of k-mers. Each fill is scattered into 4,096 buckets, and each bucket is
sorted and merged into that bucket's counts so far. After any fill but the first, if at least a quarter
of the merged k-mers were already there, every bucket's counts move into an open-addressing hash table
(linear probing; @sec-readmem gives its layout), and later fills are added to the tables unsorted. At the end each table is sorted once, by a radix sort of its distinct k-mers only. The
reader hands the counter batches of about a buffer's worth of bases, and reuses the same memory for
the next batch. A record cut at a batch's end carries its last k − 1 bases into the next batch, so
every k-mer is in exactly one batch. Input that never fills a batch (an assembly with a large enough
buffer) takes the old in-memory path unchanged.

#figure(
  tsv-table(read("perf_results/reads.tsv")),
  caption: [The full ddMalSylv1 HiFi read set (1.84 M reads, 26.8 Gb, gzip, read from Lustre), k = 31,
    8 threads, all four runs in one job on one node, the table written with every count (`-t1`).
    Peak resident memory in GiB. All four histograms are identical, and so are mmkt's three tables.
    These runs came before the memory changes of @sec-readmem, which brought mmkt's peak to 16 GiB.],
) <tab-reads>

@tab-reads shows the result. mmkt takes 131 s where FastK takes 322 s. Holding the input or not
makes no difference to the time, but streaming halves the peak memory, from 51 to 25 GB. A 12 GB
sort buffer, which helped when every round rescanned the input, is now slightly slower than 4 GB and
uses 12 GB more. Of the 131 s, the scatter takes 42 s, adding to the hash tables 40 s, the final
sort of the tables 14 s, reading and pass 1 (sizing each batch's buckets) 17 s, and writing the table 7 s.

== Memory on reads <sec-readmem>

Streaming left mmkt at 25 GB on the read set, against FastK's 9 GB. Nearly all of it was the hash
tables: 888 M distinct k-mers in 12-byte slots (a 64-bit key and a 32-bit count), in tables that double
when three-quarters full. Four changes took the peak to 16 GiB at the same speed (@tab-memory).
A slot is now one 64-bit word: the k-mer's bits below the bucket's prefix (50 at k31 with 4,096
buckets) and a count in the bits left (14). When a count would overflow its field, all but 1 is carried
to a small side table, which a very common k-mer touches once in 16 K adds, and the carries are added
back after the bucket's final sort, so every count stays exact. The tables now double only when 7/8
full: most adds in reads find their k-mer already there, which linear probing finds within a cache
line or two even that full. Each table has a mapping of its own, so that turning a bucket's table into
its part of the final table returns the memory at once (from the heap, freed blocks of this size were
kept, and the peak moved to the end of the count). And once the counter hashes, the fill buffer
shrinks to 1 GB and is freed before the tables are built: a hash table takes a fill unsorted, so
only the number of fills changes, while the full buffer is kept for inputs that are sorted whole.
The switch to hash tables is also now considered after every fill rather than only after the second:
with `--mem 1` the second fill had found too few repeats, and the count stayed sorted and took twice
as long.

#figure(
  tsv-table(read("perf_results/memory.tsv")),
  caption: [The hash tables' memory on the full read set, 8 threads, `--mem 4` unless given; each node's
    rows are from one job (two repeats where a range is given). Peak resident memory in GiB from the
    process's own high-water mark, and the phase by whose end it was reached. Every run gave the same
    histogram and table.],
) <tab-memory>

Most of the 16 GiB is the tables at their fullest (888 M k-mers at 9--18 bytes each, so 8--15 GiB),
with the 1 GB fill and the batch being read. FastK stays under 9 GiB because it never holds all the
distinct k-mers at once: it distributes the input to temporary files on disk and sorts and writes
them a part at a time. mmkt holds them because its counts are an object in memory (the library's
`Counts`), written afterwards; the final counts alone take 8.3 GiB here.

= Assemblies

#figure(
  tsv-table(read("perf_results/asm.tsv")),
  caption: [The ddMalSylv1 assembly (604.5 Mb, gzip, on node-local disk), table with every count
    (`-t`), `--mem 8`. The first pair compares the last commit (2067aeb) with now in one job; the second
    compares FastK with now in another (so the two "now" columns come from different nodes). Faster of
    two repeats; one repeat of one job stalled on its node and is described in `runs.txt`.
    Peak memory in GiB.],
) <tab-asm>

The assembly gains less than the reads, because its time was never in rescans or repeats. The gain
over the last commit (@tab-asm) comes mostly from the sort change at k31 and from the scatter, reader
and writer at both k. mmkt is now 2.8--3.2 times faster than FastK on one thread and 4.0--4.5 times
faster on eight, using a little less memory at k23 and about the same at k31.

== The sort buffer on an assembly <sec-mem>

#figure(
  tsv-table(read("perf_results/mem.tsv")),
  caption: [The assembly at k31 (604 M k-mers), with 4 and 12 GB of sort memory: faster of two
    repeats, peak memory in GiB, identical outputs.],
) <tab-mem>

The buffer size matters more on an assembly than on reads, and the other way round (@tab-mem). At
k31 the assembly's 604 M k-mers need 4.8 GB as 8-byte words. With 12 GB they are sorted in place in one
round, in 31 s on one thread and 5.5 GB. With mmkt's native default of 4 GB they take two fills and a
merge: 40 s and 10.8 GB, twice the memory for a smaller buffer. `compat count` now uses FastK's default
of 12 GB, so it takes the fast path on assemblies of this size, at a cost of 6 s and 12 GB on the full
read set. The native `mmkt count` keeps 4 GB, which is right for reads but not for an assembly of
this size at k31. Whether to change that default is a choice between the two, left open.

= Profiles against a table

#figure(
  tsv-table(read("perf_results/ptab.tsv")),
  caption: [`-p:TABLE` against the reads table (888 M entries, 5 GB), 3 threads, with the table's pages
    cached (warm) or dropped (cold). Faster of two repeats. Every profile is identical to FastK's,
    through Profex.],
) <tab-ptab>

Profiling against a table used to decode the whole table, whatever the size of the query. It now groups
the query's k-mers by the table's index prefix and searches only the entries under each prefix, reading
them with `pread` when few are needed and through the page cache when many are. A single read against
the reads table takes 0.6 s with the table cached and 4 s from disk, where it took 6 and 13 s, and FastK
takes 37--43 s (@tab-ptab). The whole assembly against the same table takes 28 s instead of 104 s.

#figure(
  tsv-table(read("perf_results/open.tsv")),
  caption: [Profiling a 10 kb query against the assembly's k31 table (370 M entries, 16 M index
    entries), before and after reading the index in parallel. Faster of three repeats; peak memory in MB.],
) <tab-open>

For small queries the time left is mostly opening the table. Its stub holds an index of 16 M entries
(128 MB) for a table this size, which was read whole and then copied into place. It is now read in
4 MB pieces on all threads straight into the index, and checked in parallel, which takes a 10 kb query
from 0.43 to 0.26 s on one thread and from 0.32 to 0.10 s on eight (@tab-open).

= Logex <sec-logex>

#figure(
  tsv-table(read("perf_results/logex.tsv")),
  caption: [Logex on the real tables (reads 888 M entries, assembly 370 M, k = 31): "cached" with the
    tables on node-local disk and in the page cache (one job, node-13-22), "Lustre" with the tables
    read from Lustre after their pages were evicted and the outputs written there (another job,
    node-13-13, variants in random order). Faster of two repeats; peak memory in MB. Every histogram,
    stub and part is identical to FastK's.],
) <tab-logex>

Logex was slower than FastK at real scale (0.66--0.89× in the scope) and hardly gained from threads.
Profiling showed four causes: the merge loop walked the expression tree for every k-mer (16--20% of
cycles); reading through the tables' mappings cost page faults and `madvise` TLB shootdowns (about a
quarter of the time in the kernel); the per-thread ranges were unbalanced (18.6--30.9 s at 4 threads,
the slowest thread changing between runs); and every thread kept a 128 MB index per output (3.3 GB).
Each output part's range, still cut as FastK's Logex cuts it, is now split at prefixes into units of
about a million entries. A worker runs its own part's units in order, so it reads straight through as
FastK's thread does, then takes units from the part with the most left. Units write their slices of one
shared index per output, and their entries with `pwrite` once the units before them are placed. Tables
are read with `pread` into each stream's own buffer through descriptors of its own, and each expression
is folded, for each pattern of which tables hold a k-mer, into a constant, one table's count, one
operation, or the tree; two tables get a merge loop of their own. On Lustre, cutting the ranges into
units needed about 850 lookups that each faulted pages in, about 3 s of a 7 s run; the cuts now come
from the index alone. Logex is now 2.1--3.0 times faster than FastK on cached tables and 1.7--2.3
times faster on Lustre, scales to 16 threads, and uses less memory than FastK (@tab-logex).

= The real data at 7 threads <sec-real>

`bench/validate/real_reads.sh` runs every FastK program that mmkt replaces on the ddMalSylv1 read set
and assembly, FastK and mmkt in the same job, and compares the outputs byte for byte: 51 comparisons
of tables, histograms, Histex, Tabex, Profex and Logex output, Fastmerge, and MerquryFK and
GenomeScope run on each tool's reads table. On the final build all 51 are identical, as they were
on 2067aeb. The two differences it reports are FastK's own and the same as before: FastK's one-part
assembly table at k31 is over 2 GiB and loses 4,087 bytes (FK-43), so mmkt refuses to read it, and
Fastmerge leaves a k-mer whose summed count is exactly 32,767 out of the top histogram bin (FK-24).

#figure(
  tsv-table(read("perf_results/real.tsv")),
  caption: [`bench/validate/real_reads.sh` at 7 threads, k = 31, on 2067aeb (first three time columns)
    and on the final build (the rest), each run one job on one node. "Now" is `mmkt compat`, FastK's
    command lines, except the second row. Peak resident memory of the final run in GB. MerquryFK is
    FastK's program in both columns, run on FastK's and on mmkt's table.],
) <tab-real>

The two runs were on different nodes, so only the ratios within a run compare (@tab-real). The
final run's node was much busier: FastK's Logex, the same binary on the same tables, took 153 s
against 44 s, and MerquryFK on FastK's own table 223 s against 162 s. Its absolute times are
therefore slower than in the sections above (the read count took 259 s, against 131--148 s at 8
threads on the benchmark nodes), and ratios between steps run minutes apart carry that noise. Even so
mmkt is faster than FastK at every step it replaces: 1.7 times on the read count (where it was 2.1
times slower), 3.9 and 11 times on profiles against the reads table, 1.4 times on the self-profile,
2.7--4.0 times on Logex (where it was slower) and 3.3 times on Fastmerge. MerquryFK took 341 s on
mmkt's table against 223 s on FastK's; on 2067aeb the same pair took 166 and 162 s, and the tables
differ only in their number of parts, which points to the node's load rather than the table.

Two memory figures stand out. With FastK's command line the read count uses FastK's `-M12` default
and peaks at 24 GB, most likely in the first fills, which use the whole 12 GB buffer before the switch
to hash tables; `mmkt count` with its 4 GB default peaks at 16 GB. And counting and self-profiling the
assembly peaked at 11.2 GB, against 9.5 GB on 2067aeb and 8.5 GB for FastK. Sampling the resident
memory through each phase (`bench/perf/selfprof_mem.sh`, jobs mmkt_spm and mmkt_spm2 in runs.txt)
put the extra memory in the sort. The new one-round sort leaves each bucket's distinct k-mers at the
start of the bucket's share of the sort buffer, and the rest of every bucket, 234 million words of 8
bytes (604 million k-mers, 370 million distinct), stayed resident until the end of the profile.
Handing those pages back to the system once the sort is done (`madvise`) brings the peak back to
that of 2067aeb: 9.51 and 9.56 GiB in two repeats, against 11.26 and 11.23 GiB before the change and
9.54 and 9.52 GiB for 2067aeb on the same node, with the same outputs. The run in @tab-real predates
this change.

= What was left out, and what is left <sec-left>

Three of the scope's changes were not made. Super-mer bins (scattering runs of k-mers that share a
minimizer, as FastK does) would have broken the bucket-ordered layout that the rest of mmkt reads
directly, and the hash tables now remove the repeat cost that super-mers were meant to avoid. A 2-bit
packed input would have reduced the 27 GB of input held during rounds, but the input is no longer
held. And reusing the layout and scattered words between the count and the self-profile of the same
input (`-p`) would need the counted sequences to carry an identity that proves they are the same; it
would save about 3% on one thread.

What is left, in order of value: memory on reads, which is now 16 GiB against FastK's 9 GiB and
cannot go much below the 8.3 GiB of the counts held in memory (@sec-readmem); freeing the last big
buffers, which still takes a few seconds at the end of a large count; `windows`, which still parses
its input on one thread (it decodes gzip on four, and its inputs are mostly chromosome-scale); and
the table reader for profiles, which opens each part file again for every search.

= How it was checked

Every change kept mmkt's outputs byte-identical to FastK's. On the final build, `bench/compare.sh`
(chr1 and chr1 + chr2, k21 and k31, 1 and 4 threads) found the histogram, stub, entries and parts
the same, and `bench/compare_prof.sh` found every Profex output the same for self and relative profiles.
The test suite gained three tests: batched reading keeps every k-mer window exactly once for every
input format, compression, thread count and batch size, with errors the same as reading whole; counting
files in batches of about 128 K bases gives the same histogram and table bytes as counting them in
memory, for FASTA with records cut across batches, FASTQ, several files, k17 and k31, and 1 and 3
threads; and corrupt table stubs are refused. Every timing above compares outputs too: all runs of
one input gave the same histogram and table checksums. All raw output is in
`reports/perf_results/runs.txt`, and `collect.py` builds the tables from it.
