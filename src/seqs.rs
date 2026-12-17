//! Sequences held in memory: all bases of all records in one arena.

use std::path::{Path, PathBuf};

use crate::runlog::{Progress, Unit};
use crate::{Error, Result};

mod align;
mod par;
mod xform;

pub(crate) use xform::Xform;

/// Where [`Sequences::read_files_batched`] hands its batches.
pub(crate) struct Batcher<'f> {
    /// bases per batch (about: a batch is handed over once it has as many)
    pub(crate) target: usize,
    /// bases per batch after the first (the first decides whether the
    /// input is counted in one round; later ones are held beside the counts)
    pub(crate) then: usize,
    /// bases of a record cut at a batch's end that the next batch repeats
    pub(crate) overlap: usize,
    /// takes a batch, and whether its last record is cut (goes on in the
    /// next batch, which starts with its last `overlap` bases again), and
    /// gives back a set whose memory is used again
    pub(crate) sink: &'f mut (dyn FnMut(Sequences, bool) -> anyhow::Result<Sequences> + Send),
    /// records (or pieces of records) handed over so far
    pub(crate) handed: usize,
}

impl Batcher<'_> {
    /// Hands `s` over (`cut`: its last record goes on in the next batch);
    /// returns the set to read into next, emptied.
    fn hand_over(&mut self, s: Sequences, cut: bool) -> anyhow::Result<Sequences> {
        self.handed += s.ends.len();
        self.target = self.then;
        let mut back = (self.sink)(s, cut)?;
        back.bases.clear();
        back.ends.clear();
        // a first batch bigger than the rest: its pages would stay resident
        if back.bases.capacity() > 2 * self.target + (1 << 20) {
            back.bases.shrink_to(self.target + self.target / 4);
            back.ends.shrink_to_fit();
        }
        Ok(back)
    }
}

/// Whole records and their bases, from the batches a [`Batcher`] hands
/// over, in which a record may be cut into pieces.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Tally {
    pub(crate) records: u64,
    pub(crate) bases: u64,
    /// bases the next batch repeats, if the last one was cut
    keep: Option<usize>,
}

impl Tally {
    /// Notes the next batch (`cut` as [`Batcher::sink`] is told; `overlap`
    /// as the batcher's).
    pub(crate) fn note(&mut self, s: &Sequences, cut: bool, overlap: usize) {
        let (mut records, mut bases) = (s.len() as u64, s.total_bases() as u64);
        if let Some(k) = self.keep.take() {
            // the first record goes on from the last batch
            records = records.saturating_sub(1);
            bases -= k as u64;
        }
        if cut && !s.is_empty() {
            self.keep = Some(s.get(s.len() - 1).len().min(overlap));
        }
        self.records += records;
        self.bases += bases;
    }
}

/// The progress line of reading `paths`, "reading", in the run log of a
/// program that has one ([`crate::runlog`]): the bytes read from the files
/// (compressed bytes, for compressed input), so its total is their sizes
/// on disk, unknown if one is stdin or not a file (a pipe).
pub(crate) fn reading<P: AsRef<Path>>(paths: &[P]) -> Progress {
    let size = |p: &Path| match p == Path::new("-") {
        true => None,
        false => std::fs::metadata(p).ok().filter(|m| m.is_file()).map(|m| m.len()),
    };
    let total = paths.iter().map(|p| size(p.as_ref())).sum::<Option<u64>>();
    Progress::new("reading", total, Unit::Bytes)
}

/// Makes a batch read with no overlap ([`Sequences::for_each_batch`]) one
/// of whole records: `carry`, the bases so far of a record cut at the last
/// batch's end, goes before its first record (the rest of that record),
/// and if this batch is `cut` its last record is taken out into `carry`.
fn whole_records(s: &mut Sequences, cut: bool, carry: &mut Option<Vec<u8>>) {
    let n = s.ends.len();
    if cut && n == 1 {
        // the batch is one piece of a record that goes on
        carry.get_or_insert_with(Vec::new).extend_from_slice(&s.bases);
        s.bases.clear();
        s.ends.clear();
        return;
    }
    let held = if cut && n > 1 {
        let start = s.ends[n - 2];
        let piece = s.bases[start..].to_vec();
        s.bases.truncate(start);
        s.ends.pop();
        Some(piece)
    } else {
        None
    };
    if let Some(c) = carry.take() {
        if s.ends.is_empty() {
            // (no rest came: the record was whole)
            s.push(&c);
        } else {
            let m = c.len();
            s.bases.splice(0..0, c);
            for e in &mut s.ends {
                *e += m;
            }
        }
    }
    *carry = held;
}

/// How [`Sequences::read_files_with`] reads.
///
/// `hoco` and `skip` change each sequence as it is read, as FastK's `-c` and
/// `-bc` do, so that counts and profiles are of the changed sequences: with
/// both, `AAACCGGTTA` and `skip: 2` give `GTA` (compressed to `ACGTA`, then
/// `AC` skipped), and `GGGG` gives an empty sequence (`G`, skipped).
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-readopts", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{ReadOptions, Sequences};
/// std::fs::write(dir.join("r.fa"), ">a\nAAACCGGTTA\n>b\nGGGG\n")?;
/// let opts = ReadOptions { hoco: true, skip: 2, ..Default::default() };
/// let s = Sequences::read_files_with(&[dir.join("r.fa")], &opts)?;
/// assert_eq!(s.iter().collect::<Vec<_>>(), [b"GTA".as_slice(), b""]);
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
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
    /// Homopolymer-compress every sequence (FastK's `-c`): each run of one
    /// letter becomes one letter, so `AAAACGG` reads as `ACG`. As FastK
    /// does, runs are of identical bytes: case matters (`AaAa` is not a
    /// run), and a run of `N`s becomes one `N`. See
    /// [`Sequences::hoco`].
    pub hoco: bool,
    /// Ignore the first `skip` bases of every sequence, such as bar codes
    /// (FastK's `-bc`). With `hoco`, they are the first bases of the
    /// compressed sequence, as in FastK. A sequence of `skip` bases or fewer
    /// is read as empty (it keeps its place, with an empty profile). See
    /// [`Sequences::skip`].
    pub skip: usize,
}

impl ReadOptions {
    /// The change made to each sequence.
    pub(crate) fn xform(&self) -> Xform {
        Xform { hoco: self.hoco, skip: self.skip }
    }
}

/// A set of sequences (reads, contigs, chromosomes) in input order, held
/// in one block of memory: the input of [`Counter::count`](crate::Counter::count),
/// [`Counts::write_profiles`](crate::Counts::write_profiles) and
/// [`Table::write_profiles`](crate::Table::write_profiles).
///
/// Records keep their bases as read (any case, any letters), unless read
/// with [`ReadOptions::hoco`] or [`ReadOptions::skip`]; counting treats only
/// a/c/g/t as bases. Names are not kept: FastK does not use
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
    /// skipped. In a program with a run log (mm-io's `mmio::log`), the
    /// files' bytes read show on a progress line, "reading".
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
        Sequences::read_files_with(paths, &ReadOptions { threads, ..Default::default() })
    }

    /// [`read_files`](Sequences::read_files) with [`ReadOptions`]: for
    /// CRAM, the reference its mapped reads are stored against; FastK's
    /// homopolymer compression and bar-code prefix.
    ///
    /// ```no_run
    /// # fn main() -> mmkt::Result<()> {
    /// use mmkt::{ReadOptions, Sequences};
    /// let opts = ReadOptions { threads: 8, reference: Some("asm.fa".into()), ..Default::default() };
    /// let reads = Sequences::read_files_with(&["hic.cram"], &opts)?;
    /// # Ok(()) }
    /// ```
    pub fn read_files_with<P: AsRef<Path>>(paths: &[P], opts: &ReadOptions) -> Result<Sequences> {
        let progress = reading(paths);
        let mut s = Sequences::new();
        for p in paths {
            s.read_file_with(p.as_ref(), opts, None, &progress)?;
        }
        progress.finish();
        Ok(s)
    }

    /// Appends every record of one file.
    pub fn read_file(&mut self, path: impl AsRef<Path>, threads: usize) -> Result<()> {
        let progress = reading(&[path.as_ref()]);
        self.read_file_with(path.as_ref(), &ReadOptions { threads, ..Default::default() }, None, &progress)?;
        progress.finish();
        Ok(())
    }

    /// Homopolymer-compresses every sequence in place, as FastK's `-c` does
    /// to what it reads (and [`ReadOptions::hoco`] as files are read): each
    /// run of one byte becomes one byte. Runs are of identical bytes, so
    /// case matters, and a run of `N`s becomes one `N`. FastK compresses
    /// before it skips a bar-code prefix: call this before
    /// [`skip`](Sequences::skip).
    ///
    /// ```
    /// use mmkt::Sequences;
    /// let mut s: Sequences = ["AAAACGGT", "AaAaNNNNTT"].into_iter().collect();
    /// s.hoco();
    /// assert_eq!(s.iter().collect::<Vec<_>>(), [b"ACGT".as_slice(), b"AaAaNT"]);
    /// ```
    pub fn hoco(&mut self) {
        self.transform(Xform { hoco: true, skip: 0 });
    }

    /// Drops the first `n` bases of every sequence in place, as FastK's
    /// `-bc` ignores bar codes (and [`ReadOptions::skip`] as files are
    /// read); a sequence of `n` bases or fewer becomes empty and keeps its
    /// place.
    ///
    /// ```
    /// use mmkt::Sequences;
    /// let mut s: Sequences = ["ACGTACGTAC", "ACG"].into_iter().collect();
    /// s.skip(4);
    /// assert_eq!(s.iter().collect::<Vec<_>>(), [b"ACGTAC".as_slice(), b""]);
    /// assert_eq!(s.len(), 2);
    /// ```
    pub fn skip(&mut self, n: usize) {
        self.transform(Xform { hoco: false, skip: n });
    }

    /// Applies `xf` to every sequence (as FastK treats FASTA records).
    fn transform(&mut self, xf: Xform) {
        let mut run = xf.start(true);
        xf.apply_arena(&mut self.bases, &mut self.ends, 0, &mut run, true, 1);
    }

    /// Reads files as [`read_files`](Sequences::read_files) does, but hands
    /// each batch of about `b.target` bases to `b.sink` as it fills, and
    /// returns the last batch. A batch may end inside a record: the next
    /// batch then starts with the record's last `b.overlap` bases again, so
    /// that with an overlap of k - 1 every k-mer is in exactly one batch
    /// (right for counting, not for profiles). The sequences are changed as
    /// `opts` says before they are cut, so each batch holds pieces of the
    /// changed sequences.
    ///
    /// The bytes read show on a progress line, "reading" (see [`reading`]).
    pub(crate) fn read_files_batched<P: AsRef<Path>>(paths: &[P], opts: &ReadOptions, b: &mut Batcher) -> Result<Sequences> {
        let progress = reading(paths);
        let mut s = Sequences::new();
        for p in paths {
            s.read_file_with(p.as_ref(), opts, Some(&mut *b), &progress)?;
            if s.bases.len() >= b.target {
                // between files: whole records only
                s = b.hand_over(s, false).map_err(|e| Error::Input { path: p.as_ref().to_path_buf(), source: e })?;
            }
        }
        progress.finish();
        Ok(s)
    }

    /// Reads sequence files as [`read_files_with`](Sequences::read_files_with)
    /// does, a batch of whole records at a time: `f` is given each batch in
    /// turn and returns `Ok(true)` to go on or `Ok(false)` to stop reading.
    /// A batch holds whole records, in the files' order, never pieces of
    /// one, so it suits work on whole reads (placing them, say); the
    /// sequences are changed as `opts` says (`hoco`, `skip`). Every input
    /// [`read_files_with`](Sequences::read_files_with) reads is read:
    /// FASTA, FASTQ and GenBank/EMBL, plain or compressed, stdin (`-`), and
    /// SAM, BAM and CRAM.
    ///
    /// A batch has about `bases` bases. FASTA and FASTQ are read `bases` at
    /// a time and the record cut there starts the next batch, whole, so a
    /// batch is `bases` give or take a record (a record longer than `bases`
    /// is held whole). SAM, BAM and CRAM batches end where mmst's decoding does,
    /// after about 4 MiB of SAM text, 128 KB of compressed BAM, or a CRAM
    /// container, so a batch can be bigger by that much and a small SAM or
    /// CRAM file is one batch.
    ///
    /// `f` runs on the calling thread. FASTA and FASTQ are read while it
    /// waits, so one batch is held; SAM, BAM and CRAM go on decoding the
    /// next batch while `f` runs, so two are. Its error stops the reading
    /// and is returned as it is; an error reading the files is returned as
    /// `E::from` it (`anyhow::Error` takes it).
    ///
    /// ```
    /// # fn main() -> anyhow::Result<()> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-feb", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{ReadOptions, Sequences};
    /// std::fs::write(dir.join("r.fa"), ">a\nACGTACGTAC\n>b\nGG\n>c\nTTTTTTTTTTTTTTTT\n")?;
    /// let mut batches = Vec::new();
    /// Sequences::for_each_batch(&[dir.join("r.fa")], &ReadOptions::default(), 8, |b| {
    ///     batches.push(b.iter().map(|s| s.to_vec()).collect::<Vec<_>>());
    ///     Ok::<_, anyhow::Error>(true)
    /// })?;
    /// // whole records, however the batches fall
    /// let all: Vec<Vec<u8>> = batches.concat();
    /// assert_eq!(all, [b"ACGTACGTAC".to_vec(), b"GG".to_vec(), b"TTTTTTTTTTTTTTTT".to_vec()]);
    /// // stopping after the first batch
    /// let mut n = 0;
    /// Sequences::for_each_batch(&[dir.join("r.fa")], &ReadOptions::default(), 8, |_| {
    ///     n += 1;
    ///     Ok::<_, anyhow::Error>(false)
    /// })?;
    /// assert_eq!(n, 1);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn for_each_batch<P, E, F>(paths: &[P], opts: &ReadOptions, bases: usize, mut f: F) -> std::result::Result<(), E>
    where
        P: AsRef<Path>,
        E: From<Error> + Send,
        F: FnMut(&Sequences) -> std::result::Result<bool, E> + Send,
    {
        // read with no overlap, so that the pieces of a record cut at a
        // batch's end add up to it; the piece is held back and put before
        // the rest of its record, which starts the next batch
        let mut carry: Option<Vec<u8>> = None;
        let (mut stopped, mut failed) = (false, None);
        let mut give = |s: &mut Sequences, cut: bool| -> bool {
            whole_records(s, cut, &mut carry);
            if s.is_empty() {
                return true;
            }
            match f(s) {
                Ok(go) => {
                    stopped = !go;
                    go
                }
                Err(e) => {
                    failed = Some(e);
                    false
                }
            }
        };
        let res = {
            let mut sink = |mut s: Sequences, cut: bool| -> anyhow::Result<Sequences> {
                if give(&mut s, cut) { Ok(s) } else { Err(anyhow::anyhow!("stopped")) }
            };
            let target = bases.max(1);
            let mut b = Batcher { target, then: target, overlap: 0, sink: &mut sink, handed: 0 };
            Sequences::read_files_batched(paths, opts, &mut b)
        };
        let res = res.map(|mut last| {
            give(&mut last, false);
        });
        if let Some(e) = failed {
            return Err(e);
        }
        if stopped {
            return Ok(());
        }
        res.map_err(E::from)
    }

    fn read_file_with(&mut self, path: &Path, opts: &ReadOptions, batch: Option<&mut Batcher>, progress: &Progress) -> Result<()> {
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
        let threads = crate::util::threads_or_default(opts.threads);
        let xf = opts.xform();
        // SAM, BAM and CRAM, told by their first bytes (not from stdin)
        if !stdin && let Some(kind) = align::sniff(path).map_err(input)? {
            return align::read(self, path, kind, threads, opts.reference.as_deref(), xf, batch, progress).map_err(input);
        }
        // in batches even on one thread, so that memory stays bounded
        let res = if (threads > 1 || batch.is_some()) && size.is_none_or(|n| n >= par::MIN_SIZE) {
            par::read_file(self, path, stdin, size, threads, xf, batch, progress)
        } else {
            if let Some(n) = size {
                // a guess that saves regrowing the arena for plain input
                self.bases.reserve(n as usize);
            }
            progress.opener(threads.clamp(1, 8)).open(path).and_then(|mut r| self.append(&mut r, xf))
        };
        res.map_err(|e| match stdin {
            // a parse error at the start of stdin may be an alignment file
            true if e.to_string().contains("at byte 0") => {
                input(anyhow::anyhow!("{e:#} (SAM, BAM and CRAM are read only from files, not stdin)"))
            }
            _ => input(e),
        })
    }

    /// Appends the rest of `r`'s records, one at a time on this thread,
    /// each changed by `xf`.
    fn append(&mut self, r: &mut mmft::Reader, xf: Xform) -> anyhow::Result<()> {
        while let Some(rec) = r.next()? {
            let at = self.bases.len();
            push_bases(&rec, &mut self.bases);
            xf.record(&mut self.bases, at, true);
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

    /// Bytes the set holds (its capacity).
    pub(crate) fn heap_bytes(&self) -> usize {
        self.bases.capacity() + self.ends.capacity() * std::mem::size_of::<usize>()
    }
}

/// Appends a record's sequence as FastK reads it: every byte of the
/// sequence lines but the line breaks (and a `\r` before one, for CRLF
/// files), so spaces, tabs, control and non-ASCII bytes inside a line are
/// non-bases that break k-mers, not skipped (mmft's `bases()` skips them,
/// as samtools does). FASTQ sequences are one line already; GenBank/EMBL
/// reach here converted to FASTA.
pub(crate) fn push_bases(rec: &mmft::Record, out: &mut Vec<u8>) {
    let raw = rec.raw;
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
