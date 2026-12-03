//! Sequences held in memory: all bases of all records in one arena.

use std::path::{Path, PathBuf};

use crate::{Error, Result};

mod align;
mod par;

/// Where [`Sequences::read_files_batched`] hands its batches.
pub(crate) struct Batcher<'f> {
    /// bases per batch (about: a batch is handed over once it has as many)
    pub(crate) target: usize,
    /// bases of a record cut at a batch's end that the next batch repeats
    pub(crate) overlap: usize,
    /// takes a batch, and gives back a set whose memory is used again
    pub(crate) sink: &'f mut (dyn FnMut(Sequences) -> anyhow::Result<Sequences> + Send),
    /// records (or pieces of records) handed over so far
    pub(crate) handed: usize,
}

impl Batcher<'_> {
    /// Hands `s` over; returns the set to read into next, emptied.
    fn hand_over(&mut self, s: Sequences) -> anyhow::Result<Sequences> {
        self.handed += s.ends.len();
        let mut back = (self.sink)(s)?;
        back.bases.clear();
        back.ends.clear();
        Ok(back)
    }
}

/// How [`Sequences::read_files_with`] reads.
#[derive(Clone, Debug, Default)]
pub struct ReadOptions {
    /// Threads (0 = [`default_threads`](crate::default_threads)).
    pub threads: usize,
    /// The reference FASTA (plain, gzip, or BGZF; read through its `.fai`
    /// if it has one, else into memory) that CRAM files' mapped reads are
    /// stored against. Without one, as samtools finds it: the file named by
    /// a CRAM header's `@SQ UR:` tags, if it exists, or else the copies
    /// named by its `@SQ M5:` tags in `REF_PATH`'s local directories.
    pub reference: Option<PathBuf>,
}

/// A set of sequences (reads, contigs, chromosomes) in input order, held
/// in one block of memory: the input of [`Counter::count`](crate::Counter::count),
/// [`Counts::write_profiles`](crate::Counts::write_profiles) and
/// [`Table::write_profiles`](crate::Table::write_profiles).
///
/// Records keep their bases as read (any case, any letters); counting
/// treats only a/c/g/t as bases. Names are not kept: FastK does not use
/// them ([`windows`](crate::windows) reads names itself).
///
/// ```
/// use mmkt::Sequences;
/// let mut s = Sequences::new();
/// s.push(b"ACGTN");
/// s.push(b"gg");
/// assert_eq!(s.len(), 2);
/// assert_eq!(s.get(1), b"gg");
/// assert_eq!(s.total_bases(), 7);
///
/// // or collected from anything that gives byte strings
/// let t: Sequences = ["ACGT", "GG"].into_iter().collect();
/// assert_eq!(t.iter().collect::<Vec<_>>(), [b"ACGT".as_slice(), b"GG"]);
/// ```
#[derive(Clone, Debug, Default)]
pub struct Sequences {
    bases: Vec<u8>,
    ends: Vec<usize>,
}

impl Sequences {
    /// An empty set.
    pub fn new() -> Sequences {
        Sequences::default()
    }

    /// Appends one sequence.
    pub fn push(&mut self, seq: &[u8]) {
        self.bases.extend_from_slice(seq);
        self.ends.push(self.bases.len());
    }

    /// Reads every record of FASTA, FASTQ or GenBank/EMBL files (plain,
    /// gzip, BGZF or zstd, detected from the bytes; `-` is stdin), in order,
    /// on `threads` threads (0 = [`default_threads`](crate::default_threads)):
    /// BGZF is inflated and parsed by the same workers, and the bases are
    /// copied into place in parallel.
    /// Inside a FASTA sequence line, every byte but the line break is kept,
    /// as FastK reads it: a space or tab breaks k-mers rather than being
    /// skipped.
    ///
    /// Here `lane1.fq.gz` and `lane2.fq.gz` are one sample's reads from two
    /// sequencing lanes (gzipped FASTQ).
    ///
    /// ```no_run
    /// # fn main() -> mmkt::Result<()> {
    /// let reads = mmkt::Sequences::read_files(&["lane1.fq.gz", "lane2.fq.gz"], 8)?;
    /// println!("{} reads, {} bases", reads.len(), reads.total_bases());
    /// # Ok(()) }
    /// ```
    pub fn read_files<P: AsRef<Path>>(paths: &[P], threads: usize) -> Result<Sequences> {
        Sequences::read_files_with(paths, &ReadOptions { threads, reference: None })
    }

    /// [`read_files`](Sequences::read_files) with [`ReadOptions`]: for
    /// CRAM, the reference its mapped reads are stored against.
    ///
    /// ```no_run
    /// # fn main() -> mmkt::Result<()> {
    /// use mmkt::{ReadOptions, Sequences};
    /// let opts = ReadOptions { threads: 8, reference: Some("asm.fa".into()) };
    /// let reads = Sequences::read_files_with(&["hic.cram"], &opts)?;
    /// # Ok(()) }
    /// ```
    pub fn read_files_with<P: AsRef<Path>>(paths: &[P], opts: &ReadOptions) -> Result<Sequences> {
        let mut s = Sequences::new();
        for p in paths {
            s.read_file_with(p.as_ref(), opts.threads, opts.reference.as_deref(), None)?;
        }
        Ok(s)
    }

    /// Appends every record of one file.
    pub fn read_file(&mut self, path: impl AsRef<Path>, threads: usize) -> Result<()> {
        self.read_file_with(path.as_ref(), threads, None, None)
    }

    /// Reads files as [`read_files`](Sequences::read_files) does, but hands
    /// each batch of about `b.target` bases to `b.sink` as it fills, and
    /// returns the last batch. A batch may end inside a record: the next
    /// batch then starts with the record's last `b.overlap` bases again, so
    /// that with an overlap of k - 1 every k-mer is in exactly one batch
    /// (right for counting, not for profiles).
    pub(crate) fn read_files_batched<P: AsRef<Path>>(
        paths: &[P],
        threads: usize,
        reference: Option<&Path>,
        b: &mut Batcher,
    ) -> Result<Sequences> {
        let mut s = Sequences::new();
        for p in paths {
            s.read_file_with(p.as_ref(), threads, reference, Some(b))?;
            if s.bases.len() >= b.target {
                // between files: whole records only
                s = b.hand_over(s).map_err(|e| Error::Input { path: p.as_ref().to_path_buf(), source: e })?;
            }
        }
        Ok(s)
    }

    fn read_file_with(&mut self, path: &Path, threads: usize, reference: Option<&Path>, batch: Option<&mut Batcher>) -> Result<()> {
        let input = |e: anyhow::Error| Error::Input { path: path.to_path_buf(), source: e };
        let stdin = path == Path::new("-");
        let size = match stdin {
            true => None,
            false => match std::fs::metadata(path) {
                Ok(md) => Some(md.len()),
                // the OS's message ("No such file or directory"), not ErrorKind's
                Err(e) => return Err(Error::io(path, e)),
            },
        };
        let threads = crate::util::threads_or_default(threads);
        // SAM, BAM and CRAM, told by their first bytes (not from stdin)
        if !stdin && let Some(kind) = align::sniff(path).map_err(input)? {
            return align::read(self, path, kind, threads, reference, batch).map_err(input);
        }
        // in batches even on one thread, so that memory stays bounded
        let res = if (threads > 1 || batch.is_some()) && size.is_none_or(|n| n >= par::MIN_SIZE) {
            par::read_file(self, path, stdin, size, threads, batch)
        } else {
            if let Some(n) = size {
                // a guess that saves regrowing the arena for plain input
                self.bases.reserve(n as usize);
            }
            mmft::open_with_threads(path, threads.clamp(1, 8)).and_then(|mut r| self.append(&mut r))
        };
        res.map_err(|e| match stdin {
            // a parse error at the start of stdin may be an alignment file
            true if e.to_string().contains("at byte 0") => {
                input(anyhow::anyhow!("{e:#} (SAM, BAM and CRAM are read only from files, not stdin)"))
            }
            _ => input(e),
        })
    }

    /// Appends the rest of `r`'s records, one at a time on this thread.
    fn append(&mut self, r: &mut mmft::Reader) -> anyhow::Result<()> {
        self.append_skipping(r, 0)
    }

    /// [`append`](Sequences::append) after passing over `skip` records.
    fn append_skipping(&mut self, r: &mut mmft::Reader, skip: usize) -> anyhow::Result<()> {
        for _ in 0..skip {
            if r.next()?.is_none() {
                return Ok(());
            }
        }
        while let Some(rec) = r.next()? {
            push_bases(&rec, &mut self.bases);
            self.ends.push(self.bases.len());
        }
        Ok(())
    }

    /// Number of sequences.
    pub fn len(&self) -> usize {
        self.ends.len()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    /// Sequence `i` (0-based).
    pub fn get(&self, i: usize) -> &[u8] {
        &self.bases[self.start(i)..self.ends[i]]
    }

    /// Total bases over all sequences.
    pub fn total_bases(&self) -> usize {
        self.bases.len()
    }

    /// Every sequence in order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[u8]> + '_ {
        (0..self.len()).map(|i| self.get(i))
    }

    #[inline]
    pub(crate) fn start(&self, i: usize) -> usize {
        if i == 0 { 0 } else { self.ends[i - 1] }
    }

    pub(crate) fn arena(&self) -> &[u8] {
        &self.bases
    }
}

/// Appends a record's sequence as FastK reads it: every byte of the
/// sequence lines but the line breaks (and a `\r` before one, for CRLF
/// files), so spaces, tabs, control and non-ASCII bytes inside a line are
/// non-bases that break k-mers, not skipped (mmft's `bases()` skips them,
/// as samtools does). FASTQ sequences are one line already; GenBank/EMBL
/// reach here converted to FASTA.
pub(crate) fn push_bases(rec: &mmft::Record, out: &mut Vec<u8>) {
    let raw = rec.seq;
    if rec.qual.is_some() {
        out.extend_from_slice(raw);
        return;
    }
    // drop the record's trailing line ends and blank lines
    let mut end = raw.len();
    while end > 0 && matches!(raw[end - 1], b'\n' | b'\r') {
        end -= 1;
    }
    let raw = &raw[..end];
    out.reserve(raw.len());
    // runs of bases found 8 bytes at a time; of the other bytes, only `\n`
    // and a `\r` before one are dropped
    let mut i = 0;
    while let Some(j) = mmft::seq::find_non_base(&raw[i..]) {
        out.extend_from_slice(&raw[i..i + j]);
        let at = i + j;
        let b = raw[at];
        if b != b'\n' && !(b == b'\r' && raw.get(at + 1) == Some(&b'\n')) {
            out.push(b);
        }
        i = at + 1;
    }
    out.extend_from_slice(&raw[i..]);
}

impl<S: AsRef<[u8]>> FromIterator<S> for Sequences {
    fn from_iter<I: IntoIterator<Item = S>>(iter: I) -> Sequences {
        let mut s = Sequences::new();
        for x in iter {
            s.push(x.as_ref());
        }
        s
    }
}
