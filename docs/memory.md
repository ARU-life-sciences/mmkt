# Memory and temporary files

How `mmkt count` keeps within its memory budget, the two ways it counts, and what that costs in time and memory. The first section is the short version.

## In short

`mmkt count` never holds its input whole. It keeps within `--mem GB`, which by default is three quarters of the memory left, between 1 and 12 GB; under LSF, "memory left" means what's left of the job's `-M`. What doesn't fit goes to `--tmp DIR` (default `$TMPDIR`). Temporary files are deleted as soon as they are opened, so none is left behind, however a run ends.

mmkt counts in one of two ways, whichever is faster for the job:
- **Through super-mers, as FastK does.** It uses this with profiles from k 21, and above k 32. Its temporary files take about a byte per base of input, plus room to merge the table and, with profiles, their pieces.
- **K-mer by k-mer.** It spills sorted runs to disk and merges them at the end.

The one exception to the budget is a single super-mer bin that needs more than the budget: mmkt still counts it, on its own. The sections below explain both ways and give measurements.

## The budget

`mmkt count` never holds its input whole, and keeps within a memory budget: `--mem GB` (`-M` in `mmkt compat count`). Without it, the budget is three quarters of the memory left, at least 1 GB and at most 12 GB. "The memory left" is the free memory, or what a batch job may still use if that is less (under LSF, the job's `-M`). Temporary files go to `--tmp DIR` (`-P` in `mmkt compat count`; default `$TMPDIR`) and are deleted as soon as they are opened, so none is left behind however a count ends. There are two ways of counting, and mmkt picks the faster one for the job.

## Counting through super-mers

With `-p` from k 21, and without it above k 32, mmkt counts as FastK does. The input is read once and cut into super-mers, runs of consecutive k-mers that share a minimizer (the least of their 13-mers in a hashed order), and these are written to `--tmp` in 4096 bins by minimizer, so that all copies of a k-mer land in one bin. The bins are then counted a group at a time, each group as big as the budget allows once its super-mers, its counts and the threads' work are counted: equal super-mers are found and counted once, weighted by how often they occur, and with `-p` each distinct super-mer is profiled once. The table is merged from the groups a window of k-mers at a time and written as it is merged, and the profiles are put together read by read from their super-mers' pieces. This needs room in `--tmp`: about a byte a base of input for the super-mers (1.5 at k 21), as much as the table for its merge, and with `-p` the profiles' pieces. For 26.8 Gb of HiFi reads that came to 61 GB at k48 with `-t -p`, and 87 GB at k21.

## Counting k-mer by k-mer

Otherwise mmkt counts k-mer by k-mer, as it reads a batch at a time. The budget covers the input batches, the buffers and the counts so far. When the counts would pass their share, they are written as sorted runs to `--tmp`. At the end the runs are merged a window of k-mers at a time, and the table is written as they are merged, so a count takes about its budget however big its table. With `-p` the input is then read again, a batch at a time, and profiled against the table on disk, so the profiles take about the budget too. Without a table, or with a cutoff, a table of every k-mer is written to `--tmp` for this, as big as such a table, and deleted at the end. Only input that fits in one batch, or comes from stdin, is profiled against counts held in memory; if those cannot fit in the memory left, mmkt stops with a message giving the memory it needs, rather than being killed part of the way through. Profiles are written a batch at a time.

## Which way is faster

Counting k-mer by k-mer is faster without profiles up to k 32, where a k-mer fits a 64-bit word, and at low coverage, where few super-mers repeat. Through super-mers, profiles cost little more than the count, and at high coverage above k 32 the count is faster too. On the read set below, without profiles, k-mer by k-mer took 140 s at k21, 169 s at k31 and 379 s at k40, and through super-mers 274, 192 and 238 s; with profiles, k-mer by k-mer took 346 s at k21 and 436 s at k31, and through super-mers 286 and 248 s (December 2026). `MMKT_SMER=1` or `MMKT_SMER=0` makes mmkt count one way or the other.

## Measured on HiFi reads

These are runs of version f5dc94f on 26.8 Gb of PacBio HiFi reads (gzipped FASTA; 888 million distinct 31-mers), with 7 threads on one Intel Xeon Gold 6242 node: mmkt with its defaults (there `--mem 12`) and `--parts 7`, FastK with `-T7` (December 2026). Every run gave FastK's histogram and table, and those with `-p` profiles with FastK's counts. FastK writes some runs of equal counts as two bytes where mmkt writes one, so the profile files themselves differ.

| Run | mmkt (s) | FastK (s) | mmkt peak (GiB) | FastK peak (GiB) |
|---|---:|---:|---:|---:|
| k31, table (`-t`), counted k-mer by k-mer | 197 | 497 | 11.8 | 8.9 |
| k31, table and profiles (`-t -p`) | 290 | 701 | 6.9 | 8.9 |
| k40, `-t -p` | 284 | 861 | 6.3 | 11.2 |
| k48, `-t -p` | 312 | 767 | 6.1 | 11.3 |
| k64, `-t -p` | 353 | 717 | 8.0 | 11.3 |

Counting k-mer by k-mer fills its budget before it spills, hence its peak at k31.

## Keeping within the budget

The count keeps within `--mem`, the program and the reader's buffers included. Counting k-mer by k-mer on this read set, k31 at `--mem 1` peaked at 0.85 GiB and at `--mem 12` at 11.8 GiB; some 64 MB, and 8 MB a thread, of the budget are kept for memory it does not track (the program, the threads' stacks, the pages of a file being read). Through super-mers, with `-t -p` on an AMD EPYC 7713 node, k64 at `--mem 4` peaked at 3.67 GiB (350 s) and k31 at `--mem 1` at 0.90 GiB (346 s); a quarter of the budget is kept for what it does not track. A bin whose super-mers rarely repeat takes more memory than its size suggests: here one of the 4096 bins, 128 MB of super-mers seen 1.9 times each on average, took 3.1 GiB at k64, 24 bytes a byte against at most 13 for the bins before it. So the threads take the memory a bin needs in shares once its distinct super-mers are known, and wait for each other when the memory runs short; before version b94320b, k64 at `--mem 4` peaked at 4.72 GiB in 353 s on the same node, and k31 at `--mem 1` at 1.08 GiB in 361 s. A single bin that needs more than the budget is still counted, on its own.

## Earlier versions

Before mmkt counted through super-mers by default (version f5dc94f, December 2026), it profiled by looking every k-mer up again in the table: on the Xeon node above, k31 with `-t -p --mem 12` took 760 s against FastK's 723 s, and at k40, k48 and k64, 939, 1143 and 1332 s against FastK's 628, 658 and 884 s. Before version 05043f2 the program and the reader's buffers were not counted in the budget, before the table was written as it was merged a `--mem 4` count peaked at 9.4 GiB, and before the budget (version 505d02b) a count took 24 GiB. Times on these shared nodes vary from run to run, and more between nodes: the AMD node took 350 s for k64 `-t -p --mem 4`, where a Xeon Gold 6226R node had taken 307 s.
