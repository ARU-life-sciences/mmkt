//! Sequences held in memory: all bases of all records in one arena.

use std::path::Path;

use crate::{Error, Result};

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
    /// decompressing on up to `threads` threads (at most 8 are used).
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
        let mut s = Sequences::new();
        for p in paths {
            s.read_file(p.as_ref(), threads)?;
        }
        Ok(s)
    }

    /// Appends every record of one file.
    pub fn read_file(&mut self, path: impl AsRef<Path>, threads: usize) -> Result<()> {
        let path = path.as_ref();
        let input = |e: anyhow::Error| Error::Input { path: path.to_path_buf(), source: e };
        if path != Path::new("-")
            && let Err(e) = std::fs::metadata(path)
        {
            // the OS's message ("No such file or directory"), not ErrorKind's
            return Err(Error::io(path, e));
        }
        if let Ok(md) = std::fs::metadata(path) {
            // a guess that saves regrowing the arena for plain input
            self.bases.reserve(md.len() as usize);
        }
        let mut r = mmft::open_with_threads(path, crate::util::threads_or_default(threads).clamp(1, 8)).map_err(input)?;
        while let Some(rec) = r.next().map_err(input)? {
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
