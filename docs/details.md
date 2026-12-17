# K-mers, inputs, the run log and provenance

What mmkt counts as a k-mer, how it reads its inputs, and what it writes besides its data. The [README](../README.md) has the short version.

## K-mers and inputs

mmkt follows FastK's rules for k-mers:
- only `a`, `c`, `g` and `t` (either case) are bases, and a k-mer that touches any other character is skipped;
- a k-mer and its reverse complement count as one k-mer, kept in the lexicographically smaller (canonical) form;
- counts stop at 32,767;
- k is 5 to 64.

`--hoco` compresses each run of one letter to a single letter before counting (FastK's `-c`). `--skip N` ignores the first N bases of every sequence (FastK's `-bc`).

From SAM, BAM and CRAM, mmkt counts what FastK counts. It skips secondary and supplementary records and takes every other record as stored, unmapped reads included. Mapped reads in a CRAM need its reference. Give it with `--reference ref.fa`; otherwise mmkt looks where samtools does, in the header's `@SQ UR:` file and in `REF_PATH`.

## Run log and provenance

Data goes to stdout. The run log goes to stderr, in the same form as in the other mm* tools:

```text
mmkt 0.6.0 count · started 2026-12-14 09:12:40 UTC · 8 threads · reads.fq.gz (12.4 GB)
mmkt [0:00:00] counting 31-mers
mmkt [0:01:30] reading  37% · 4.6 of 12.4 GB · 51 MB/s · about 2m33s left
mmkt [0:04:02] counting super-mers  61% · 9.1 of 15.0 GB · 120 MB/s · about 50s left
mmkt [0:05:10] 1.21 G distinct 31-mers, 26.8 G instances: wrote reads.hist, reads.ktab
mmkt done in 5m10s · CPU 38m14s (7.4 cores) · peak memory 11.8 GB
```

On a terminal, progress lines are redrawn in place; to a file or pipe, such as an LSF log, one is written every 30 seconds. The reading line counts input bytes as stored on disk, so for gzip, BGZF, zstd, BAM and CRAM it counts the compressed bytes. That gives the share read and the time left, except when reading from stdin or a pipe. The last line gives the time, CPU and peak memory; use the peak to size a job's memory. To change how much is logged:
- `-q`, `-v` and `-vv` set the level for one run, and `MM_LOG=quiet|verbose|debug` sets it for a whole pipeline;
- `--log FILE` keeps a full log in FILE;
- `mmkt compat` stays as quiet as FastK.

When `table`, `prof`, `shared`, `windows`, `enrich` or `matrix` writes text to a file, the file starts with a provenance line, `#mm {...}`. It records mmkt's version and git commit, the command line, and each input's size and fingerprint. Text sent to a pipe or the terminal never gets the line, and `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out. To read these files in pandas, pass `comment="#"`. `mmkt hist` never writes the line, because GenomeScope stops at a `#` line.

