//! Reading one file's records on several threads.
//!
//! mmft cuts the decompressed input into chunks at arbitrary bytes (BGZF
//! jobs, each inflated by the worker that then reads it; pieces of a
//! mapped plain file; reads of a stream: plain gzip, which mmft inflates on
//! several threads, or stdin) and hands each worker the pieces of the FASTA
//! records in its chunk ([`mmft::fasta_pieces`]), settling the headers a
//! cut splits. A worker turns its pieces into the bytes they add to the
//! arena, by FastK's rules (see [`super::push_bases`]; [`Pieces`]). The
//! calling thread joins them in order ([`Join`]), settling what a piece
//! can't know alone: a `\r` before a `\n` across a cut, and the `\r`s
//! dropped from the end of a record that ends in a later piece. It then
//! hands each chunk's bytes to a copier thread, which writes them at their
//! place in the arena ([`Placer`]), so that the arena's pages are faulted
//! in on every thread. FASTQ is cut and parsed by [`mmft::fastq_records`]
//! and placed the same way.
//!
//! FastK's `-c` and `-bc` ([`Xform`]) are applied to the arena's bytes
//! once they are placed ([`Pending`]): before a batch is handed over, and
//! at the end of the file. A FASTA record a batch ends inside is changed up
//! to the cut, and the rest of it later with the state carried over, so the
//! batches hold pieces of the changed record (whose last k - 1 bases start
//! the next batch).

use std::path::Path;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Condvar, Mutex};

use anyhow::Result;
use mmft::io::input::Compression;
use mmft::{Format, Reader};

use super::xform::Run;
use super::{Batcher, Sequences, Xform};
use crate::util::SyncPtr;

/// The bytes placed in the arena but not yet changed by an [`Xform`].
struct Pending {
    xf: Xform,
    /// bytes below this are changed
    done: usize,
    /// records ending at `ends[..rec]` are changed
    rec: usize,
    /// the state of the record at `done`
    run: Run,
    threads: usize,
}

impl Pending {
    /// For the records appended to `seqs` from now on; `None` if `xf`
    /// changes nothing.
    fn new(xf: Xform, seqs: &Sequences, threads: usize) -> Option<Pending> {
        (!xf.is_identity()).then(|| Pending { xf, done: seqs.bases.len(), rec: seqs.ends.len(), run: xf.start(true), threads })
    }

    /// Changes the bytes placed since the last call: `bases[done..]`, the
    /// records ending at `ends[rec..]`, and after them the bytes so far of
    /// a record not yet ended, whose state is kept.
    fn catch_up(&mut self, bases: &mut Vec<u8>, ends: &mut [usize]) {
        self.xf.apply_arena(bases, &mut ends[self.rec..], self.done, &mut self.run, true, self.threads);
        self.done = bases.len();
        self.rec = ends.len();
    }
}

/// Files smaller than this are read on one thread: starting the threads
/// costs more than they save. In unit tests every file but an empty one
/// is read on several.
#[cfg(not(test))]
pub(super) const MIN_SIZE: u64 = 1 << 20;
#[cfg(test)]
pub(super) const MIN_SIZE: u64 = 1;

/// Bytes per chunk of a mapped file or a stream as mmft cuts them (BGZF is
/// cut into its inflate jobs, about 2 MiB): what a batch may run past its
/// target by.
const CHUNK: usize = 4 << 20;

/// Appends the records of `path` (`stdin`: standard input; `size`: the
/// file's size) to `seqs` on `threads` (> 1) threads, each changed by `xf`;
/// with `batch`, hands over each batch as it fills (see
/// [`Sequences::read_files_batched`]). The bytes read are added to
/// `progress`.
pub(super) fn read_file(
    seqs: &mut Sequences,
    path: &Path,
    stdin: bool,
    size: Option<u64>,
    threads: usize,
    xf: Xform,
    mut batch: Option<&mut Batcher>,
    progress: &crate::runlog::Progress,
) -> Result<()> {
    let comp = if stdin { None } else { Some(mmft::io::input::file_compression(path)?) };
    // BGZF is read again from its start by the workers, so the reader that
    // finds the format needn't inflate ahead on many threads; plain gzip is
    // inflated by the reader's own threads
    let reader_threads = if comp == Some(Compression::Bgzf) { 1 } else { threads };
    let mut r = progress.opener(reader_threads).open(path)?;
    let Some(format) = r.peek_format()? else {
        return Ok(());
    };
    if r.flat_file().is_some() {
        // GenBank/EMBL, converted to FASTA on one thread anyway
        return seqs.append(&mut r, xf);
    }
    if let (Some(n), Some(c)) = (size, comp) {
        // a guess at the bases (plain DNA gzips 4-6 fold); more room is
        // made as needed
        let n = n as usize;
        let n = if c == Compression::Plain { n } else { n.saturating_mul(4) };
        // in batches, at most a batch (and the chunks past it)
        seqs.bases.reserve(batch.as_ref().map_or(n, |b| n.min(b.target + 2 * CHUNK)));
    }
    let (bases, ends) = (seqs.bases.len(), seqs.ends.len());
    let mut pending = Pending::new(xf, seqs, threads);
    let res = match format {
        Format::Fasta => fasta(seqs, &mut r, threads, &mut batch, &mut pending),
        // mmft's parallel parse judges a record as its reader does, and
        // says where a malformed one starts (since mmft 0.7)
        Format::Fastq => fastq(seqs, &mut r, threads, &mut batch, &mut pending),
        // a format mmft adds later: one record at a time
        _ => return seqs.append(&mut r, xf),
    };
    if res.is_err() {
        // keep the records read whole, as when reading in turn
        let keep = if seqs.ends.len() > ends { seqs.ends[seqs.ends.len() - 1] } else { bases };
        seqs.bases.truncate(keep);
        return res;
    }
    if let Some(p) = &mut pending {
        p.catch_up(&mut seqs.bases, &mut seqs.ends);
    }
    Ok(())
}

/// Appends the rest of `r`'s FASTA records, cut into pieces and read by
/// mmft on `threads` threads ([`mmft::fasta_pieces`]).
fn fasta(seqs: &mut Sequences, r: &mut Reader, threads: usize, batch: &mut Option<&mut Batcher>, pending: &mut Option<Pending>) -> Result<()> {
    let Sequences { bases, ends } = seqs;
    placing(bases, threads, |pl, pool| {
        let mut j = Join::default();
        mmft::fasta_pieces(
            r,
            threads,
            || (),
            || Pieces { out: pool.take(), marks: Vec::new() },
            |_, o: &mut Pieces, p| o.add(p.head.is_some(), p.raw, p.last),
            |o| {
                for o in small(o) {
                    j.take(o, pl, ends);
                    flush(pl, ends, j.open, batch, pending)?;
                }
                Ok(true)
            },
        )
    })
}

/// A worker's output as it is joined: whole, but for unit tests.
#[cfg(not(test))]
#[inline(always)]
fn small(o: Pieces) -> [Pieces; 1] {
    [o]
}

/// In unit tests, a worker's output in outputs of 1000 bytes at most, each
/// joined and handed over on its own: mmft's chunks are 4 MiB, so that small
/// files are handed over in many batches, records cut by them.
#[cfg(test)]
fn small(o: Pieces) -> Vec<Pieces> {
    let mut v = Vec::new();
    let mut s = 0;
    for m in &o.marks {
        let mut a = s;
        loop {
            let b = m.end.min(a + 1000);
            let (first, end) = (a == s, b == m.end);
            let piece = Mark {
                end: b - a,
                cr: if end { m.cr } else { 0 },
                head: m.head && first,
                last: m.last && end,
                nl_first: m.nl_first && first,
                cr_last: if end { m.cr_last } else { false },
                empty: m.empty,
            };
            v.push(Pieces { out: o.out[a..b].to_vec(), marks: vec![piece] });
            if end {
                break;
            }
            a = b;
        }
        s = m.end;
    }
    v
}

/// A worker's FASTQ chunk: its reads' bases, and where each ends.
struct Reads {
    bases: Vec<u8>,
    ends: Vec<usize>,
}

/// Appends the rest of `r`'s FASTQ records, parsed by mmft on `threads`
/// threads.
fn fastq(seqs: &mut Sequences, r: &mut Reader, threads: usize, batch: &mut Option<&mut Batcher>, pending: &mut Option<Pending>) -> Result<()> {
    let Sequences { bases, ends } = seqs;
    placing(bases, threads, |pl, pool| {
        mmft::fastq_records(
            r,
            threads,
            || (),
            || Reads { bases: pool.take(), ends: Vec::new() },
            |_, o: &mut Reads, rec| {
                o.bases.extend_from_slice(rec.seq);
                o.ends.push(o.bases.len());
            },
            |o| {
                ends.extend(o.ends.iter().map(|&e| pl.len + e));
                pl.put(o.bases, 0);
                flush(pl, ends, false, batch, pending)?;
                Ok(true)
            },
        )
    })
}

/// When reading in batches, hands the arena over once it holds a batch:
/// the records ended so far, and the bytes of the open record (if `open`)
/// as a record of its own, whose last `overlap` bytes start the next batch.
/// The bytes are changed first (`pending`), the open record's up to the
/// cut. The stitching goes on as before: it notes record ends by where the
/// arena has got to.
fn flush(pl: &mut Placer, ends: &mut Vec<usize>, open: bool, batch: &mut Option<&mut Batcher>, pending: &mut Option<Pending>) -> Result<()> {
    let Some(b) = batch else { return Ok(()) };
    if pl.len < b.target {
        return Ok(());
    }
    pl.busy.wait();
    // SAFETY: every byte below `len` has been written (no copies in flight)
    unsafe { pl.arena.set_len(pl.len) };
    if let Some(p) = pending.as_mut() {
        p.catch_up(pl.arena, ends);
        pl.len = pl.arena.len();
    }
    let last = ends.last().copied().unwrap_or(0);
    let cut = open && pl.len > last;
    if cut {
        ends.push(pl.len);
    }
    let keep = if cut { (pl.len - last).min(b.overlap) } else { 0 };
    let tail = pl.arena[pl.len - keep..].to_vec();
    let full = Sequences { bases: std::mem::take(pl.arena), ends: std::mem::take(ends) };
    let back = match b.hand_over(full, cut) {
        Ok(back) => back,
        Err(e) => {
            // the arena went with the batch: the placer holds nothing now
            // (its drop sets the arena's length to `len`)
            pl.len = 0;
            return Err(e);
        }
    };
    *pl.arena = back.bases;
    *ends = back.ends;
    pl.arena.extend_from_slice(&tail);
    pl.len = pl.arena.len();
    if let Some(p) = pending.as_mut() {
        // the tail is changed already; the open record's state goes on
        p.done = pl.len;
        p.rec = ends.len();
    }
    Ok(())
}

/// A worker's FASTA output: the bytes of its pieces of records by FastK's
/// rules (see [`super::push_bases`]): `\n`s dropped, and a `\r` before
/// one; a piece's `\r`s at its end left off (whether they are kept depends
/// on what follows: [`Join`]).
struct Pieces {
    out: Vec<u8>,
    marks: Vec<Mark>,
}

/// A piece of a record in [`Pieces::out`]: its bytes end at `end` (and
/// start where the piece before ends).
#[derive(Clone, Copy, Debug)]
struct Mark {
    end: usize,
    /// `\r`s that ended the piece's bytes, left off `out`
    cr: usize,
    /// the record's first piece / its last
    head: bool,
    last: bool,
    /// the piece's raw bytes start with `\n` (so a `\r` that ended the
    /// piece before came before one), end with `\r`, are empty
    nl_first: bool,
    cr_last: bool,
    empty: bool,
}

impl Pieces {
    /// Adds a piece of a record: its raw bytes (line breaks and all),
    /// whether it is the record's first piece and whether its last.
    fn add(&mut self, head: bool, raw: &[u8], last: bool) {
        let start = self.out.len();
        self.out.reserve(raw.len());
        let mut ls = 0;
        while let Some(k) = find_nl(&raw[ls..]) {
            let le = ls + k;
            // a `\r` before the `\n` in an earlier piece is the joining's
            let e = if le > ls && raw[le - 1] == b'\r' { le - 1 } else { le };
            self.out.extend_from_slice(&raw[ls..e]);
            ls = le + 1;
        }
        self.out.extend_from_slice(&raw[ls..]);
        let full = self.out.len();
        strip_cr(&mut self.out, start);
        self.marks.push(Mark {
            end: self.out.len(),
            cr: full - self.out.len(),
            head,
            last,
            nl_first: raw.first() == Some(&b'\n'),
            cr_last: raw.last() == Some(&b'\r'),
            empty: raw.is_empty(),
        });
    }
}

/// Drops the `\r`s at the end of `out`, down to `floor`.
fn strip_cr(out: &mut Vec<u8>, floor: usize) {
    let mut t = out.len();
    while t > floor && out[t - 1] == b'\r' {
        t -= 1;
    }
    out.truncate(t);
}

/// Position of the first `\n` in `s`.
#[inline]
fn find_nl(s: &[u8]) -> Option<usize> {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: SSE2 is part of x86_64
    unsafe {
        find_nl_sse2(s)
    }
    #[cfg(not(target_arch = "x86_64"))]
    s.iter().position(|&b| b == b'\n')
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
#[inline]
fn find_nl_sse2(s: &[u8]) -> Option<usize> {
    use std::arch::x86_64::*;
    let (p, n) = (s.as_ptr(), s.len());
    let nl = _mm_set1_epi8(b'\n' as i8);
    // `\n`s in the 16 bytes at `i` (inside `s`), as a mask
    macro_rules! eq {
        ($i:expr) => {
            // SAFETY: the callers keep `$i + 16 <= n`
            _mm_cmpeq_epi8(unsafe { _mm_loadu_si128(p.add($i).cast()) }, nl)
        };
    }
    let mut i = 0;
    while i + 64 <= n {
        let (a, b, c, d) = (eq!(i), eq!(i + 16), eq!(i + 32), eq!(i + 48));
        if _mm_movemask_epi8(_mm_or_si128(_mm_or_si128(a, b), _mm_or_si128(c, d))) != 0 {
            let all = _mm_movemask_epi8(a) as u32 as u64
                | (_mm_movemask_epi8(b) as u32 as u64) << 16
                | (_mm_movemask_epi8(c) as u32 as u64) << 32
                | (_mm_movemask_epi8(d) as u32 as u64) << 48;
            return Some(i + all.trailing_zeros() as usize);
        }
        i += 64;
    }
    while i + 16 <= n {
        let m = _mm_movemask_epi8(eq!(i));
        if m != 0 {
            return Some(i + m.trailing_zeros() as usize);
        }
        i += 16;
    }
    s[i..].iter().position(|&b| b == b'\n').map(|k| i + k)
}

/// Joins [`Pieces`] in input order: the state of the record being read.
#[derive(Default)]
struct Join {
    /// a record's first piece has been seen, and its last not yet
    open: bool,
    /// `\r`s at the end of the open record's bytes, withheld: written if
    /// more of its bytes follow, dropped if it ends
    cr: usize,
    /// its raw bytes so far end with a `\r` (the last withheld; dropped if
    /// a `\n` comes next)
    cr_last: bool,
}

impl Join {
    fn take(&mut self, p: Pieces, pl: &mut Placer, ends: &mut Vec<usize>) {
        let Pieces { out, marks } = p;
        // out[from..] is yet to be placed; the piece's bytes start at `s`
        let (mut from, mut s) = (0, 0);
        for m in &marks {
            if m.head {
                debug_assert!(!self.open, "a record starts before the last ended");
                *self = Join { open: true, ..Join::default() };
            }
            if !m.empty {
                if self.cr_last && m.nl_first {
                    // the `\r` that ended the raw bytes came before a `\n`
                    self.cr = self.cr.saturating_sub(1);
                }
                if m.end > s {
                    // more bytes: the `\r`s withheld before them are kept
                    // (written after the bytes before them: copied, unless
                    // this is the output's first piece, as it nearly always is)
                    if self.cr > 0 {
                        if s > from {
                            let mut b = pl.pool.take();
                            b.extend_from_slice(&out[from..s]);
                            pl.put(b, 0);
                            from = s;
                        }
                        pl.put_cr(self.cr);
                    }
                    self.cr = 0;
                }
                self.cr += m.cr;
                self.cr_last = m.cr_last;
            }
            if m.last {
                ends.push(pl.len + m.end - from);
                *self = Join::default();
            }
            s = m.end;
        }
        pl.put(out, from);
    }
}

/// Byte buffers handed back for reuse, so that each chunk doesn't cost
/// fresh pages (and the faults of touching them).
struct Pool {
    bufs: Mutex<Vec<Vec<u8>>>,
    keep: usize,
}

impl Pool {
    fn new(keep: usize) -> Pool {
        Pool { bufs: Mutex::new(Vec::new()), keep }
    }

    /// A buffer with room for a chunk's bytes, made at once: grown by
    /// doubling as a chunk's pieces were added, the buffers crept up towards
    /// twice a chunk each, and the reader's memory with them, after a
    /// count's tables were sized beside it (0.21 -> 0.32 GB over a count at
    /// --mem 1 on 7 threads).
    fn take(&self) -> Vec<u8> {
        let mut b = self.bufs.lock().unwrap().pop().unwrap_or_default();
        b.reserve_exact(CHUNK);
        b
    }

    fn give(&self, mut b: Vec<u8>) {
        b.clear();
        let mut v = self.bufs.lock().unwrap();
        if v.len() < self.keep {
            v.push(b);
        }
    }
}

/// Copies in flight.
#[derive(Default)]
struct Busy {
    n: Mutex<usize>,
    idle: Condvar,
}

impl Busy {
    fn start(&self) {
        *self.n.lock().unwrap() += 1;
    }

    fn done(&self) {
        let mut n = self.n.lock().unwrap();
        *n -= 1;
        if *n == 0 {
            self.idle.notify_all();
        }
    }

    fn wait(&self) {
        let mut n = self.n.lock().unwrap();
        while *n > 0 {
            n = self.idle.wait(n).unwrap();
        }
    }
}

/// A chunk's bytes `buf[from..]`, to be copied to `dst` in the arena.
struct Job {
    buf: Vec<u8>,
    from: usize,
    dst: SyncPtr<u8>,
}

/// Maps in the whole pages of `p..p + n` (fresh arena memory) with one
/// call instead of a page fault each: a fifth less kernel time, and a
/// tenth less read time, for the 27 GB arena of a HiFi read set (AMD EPYC
/// 7713, Linux 5.15). Advice only: kernels before 5.14 refuse it, and the
/// copy faults the pages in instead.
fn populate(p: *mut u8, n: usize) {
    #[cfg(target_os = "linux")]
    {
        const MADV_POPULATE_WRITE: libc::c_int = 23;
        const PAGE: usize = 4096;
        let (s, e) = ((p as usize).next_multiple_of(PAGE), (p as usize + n) & !(PAGE - 1));
        if e > s {
            // SAFETY: advice on whole pages inside memory this process owns
            // (the arena's capacity), which only writes their contents (zeros)
            unsafe { libc::madvise(s as *mut libc::c_void, e - s, MADV_POPULATE_WRITE) };
        }
    }
    #[cfg(not(target_os = "linux"))]
    let _ = (p, n);
}

impl Job {
    fn run(self, pool: &Pool) {
        let n = self.buf.len() - self.from;
        populate(self.dst.0, n);
        // SAFETY: the placer gave `dst..dst + n` to this job alone, inside
        // the arena's capacity, which isn't reallocated while copies are in
        // flight
        unsafe { std::ptr::copy_nonoverlapping(self.buf.as_ptr().add(self.from), self.dst.0, n) };
        pool.give(self.buf);
    }
}

/// Puts chunks' bytes in the arena, one after another, each copied there
/// by a copier thread (or on this thread, if there are none).
struct Placer<'a> {
    arena: &'a mut Vec<u8>,
    /// bytes placed: the arena's length once the copies are done
    len: usize,
    tx: Option<SyncSender<Job>>,
    busy: &'a Busy,
    pool: &'a Pool,
}

impl Placer<'_> {
    /// Makes room for `n` more bytes. Growing may move the arena, so it
    /// waits for the copies first.
    fn room(&mut self, n: usize) {
        if self.arena.capacity() - self.len < n {
            self.busy.wait();
            // SAFETY: every byte below `len` has been written
            unsafe { self.arena.set_len(self.len) };
            self.arena.reserve(n);
        }
    }

    /// Places `k` `\r`s, written here.
    fn put_cr(&mut self, k: usize) {
        if k > 0 {
            self.room(k);
            // SAFETY: inside the capacity, past every placed byte
            unsafe { self.arena.as_mut_ptr().add(self.len).write_bytes(b'\r', k) };
            self.len += k;
        }
    }

    /// Places `buf[from..]`.
    fn put(&mut self, buf: Vec<u8>, from: usize) {
        let n = buf.len() - from;
        if n == 0 {
            self.pool.give(buf);
            return;
        }
        self.room(n);
        // SAFETY: inside the capacity (just made room)
        let dst = SyncPtr(unsafe { self.arena.as_mut_ptr().add(self.len) });
        self.len += n;
        let job = Job { buf, from, dst };
        match &self.tx {
            Some(tx) => {
                self.busy.start();
                tx.send(job).expect("copier threads run until the placer is done");
            }
            None => job.run(self.pool),
        }
    }
}

impl Drop for Placer<'_> {
    /// Waits for the copies; the arena then holds every byte placed.
    fn drop(&mut self) {
        // the copiers stop once the channel is empty and closed
        self.tx = None;
        self.busy.wait();
        // SAFETY: every byte below `len` has been written
        unsafe { self.arena.set_len(self.len) };
    }
}

/// A copier thread: runs jobs until the placer is done.
fn copier(rx: &Mutex<Receiver<Job>>, pool: &Pool, busy: &Busy) {
    loop {
        let job = rx.lock().unwrap().recv();
        let Ok(job) = job else { return };
        job.run(pool);
        busy.done();
    }
}

/// Runs `f` with a [`Placer`] into `arena` whose copies run on `threads`
/// copier threads (on the calling thread if `threads` is 1), and a pool of
/// buffers for chunks' bytes; returns once every copy is done.
fn placing<R>(arena: &mut Vec<u8>, threads: usize, f: impl FnOnce(&mut Placer, &Pool) -> R) -> R {
    // as many copiers as workers: faulting the arena's pages in costs about
    // as much as inflating and parsing (half as many: no faster at 8 threads,
    // 3% slower at 4)
    let copiers = if threads > 1 { threads } else { 0 };
    let pool = Pool::new(8 * threads);
    let busy = Busy::default();
    let (tx, rx) = sync_channel::<Job>(2 * threads);
    let rx = Mutex::new(rx);
    std::thread::scope(|sc| {
        for _ in 0..copiers {
            sc.spawn(|| copier(&rx, &pool, &busy));
        }
        let mut pl = Placer { len: arena.len(), arena, tx: (copiers > 0).then_some(tx), busy: &busy, pool: &pool };
        f(&mut pl, &pool)
        // `pl` is dropped here, before the scope joins the copiers
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The records of FASTA text as the one-record-at-a-time reader gives
    /// them (the reference).
    fn serial(text: &[u8]) -> Sequences {
        let mut s = Sequences::new();
        let mut r = Reader::new(std::io::Cursor::new(text.to_vec()));
        s.append(&mut r, Xform::default()).unwrap();
        s
    }

    /// The same records in pieces as [`mmft::fasta_pieces`] makes them,
    /// cut at `cuts` (sorted offsets into the records' raw bytes, end to
    /// end), each cut starting a worker's output; a record that ends at a
    /// cut gets an empty last piece in an output of its own, as the calling
    /// thread makes. Joined, with the copies on `threads` threads.
    fn chunked(text: &[u8], cuts: &[usize], threads: usize) -> Sequences {
        let mut r = Reader::new(std::io::Cursor::new(text.to_vec()));
        let mut raws = Vec::new();
        while let Some(rec) = r.next().unwrap() {
            raws.push(rec.raw.to_vec());
        }
        let mut s = Sequences::new();
        let Sequences { bases, ends } = &mut s;
        placing(bases, threads, |pl, pool| {
            let mut j = Join::default();
            let new = || Pieces { out: pool.take(), marks: Vec::new() };
            let mut o = new();
            let mut at = 0;
            for raw in &raws {
                let (mut from, mut head) = (0, true);
                loop {
                    match cuts.iter().find(|&&c| c > at + from && c <= at + raw.len()) {
                        Some(&c) => {
                            let e = c - at;
                            o.add(head, &raw[from..e], false);
                            j.take(std::mem::replace(&mut o, new()), pl, ends);
                            (from, head) = (e, false);
                            if e == raw.len() {
                                o.add(false, b"", true);
                                j.take(std::mem::replace(&mut o, new()), pl, ends);
                                break;
                            }
                        }
                        None => {
                            o.add(head, &raw[from..], true);
                            break;
                        }
                    }
                }
                at += raw.len();
            }
            j.take(o, pl, ends);
            assert!(!j.open);
        });
        s
    }

    fn same(a: &Sequences, b: &Sequences, what: &str) {
        assert_eq!(a.ends, b.ends, "{what}: record ends");
        assert!(a.bases == b.bases, "{what}: bases {:?} vs {:?}", String::from_utf8_lossy(&a.bases), String::from_utf8_lossy(&b.bases));
    }

    const TEXTS: &[&[u8]] = &[
        b">a\nACGT\nAC\n>b\nGG\n",
        b">a desc\r\nACGT\r\nAC\r\n>b\r\nGG\r\n",
        b">a\nAC\r\r\nGT\r\r\n\r\n>b\n\r\n>c\r\nA\rC\n",
        b">a\n>b\n>c\nA",
        b">a\nAC GT\tN\n\n\nTT\n>b x>y\nA>C\n >d\nG",
        b">only a header",
        b">a\r",
        b">a\nACGT\r",
        b">a\nACGT\r\r\r",
        b">a\n\r\r\r\n>b\n\r\rA\n\r",
        b"\n\n  >a\nAC\n",
        b">a\n@b\n+\nII\n",
    ];

    #[test]
    fn any_cuts_give_the_serial_records() {
        for text in TEXTS {
            let want = serial(text);
            // every single cut, and every pair of cuts
            for i in 0..=text.len() {
                same(&chunked(text, &[i], 1), &want, &format!("{:?} cut at {i}", String::from_utf8_lossy(text)));
                for j in i..=text.len() {
                    same(&chunked(text, &[i, j], 1), &want, &format!("{:?} cut at {i}, {j}", String::from_utf8_lossy(text)));
                }
            }
            // every byte a chunk, copies on threads
            let all: Vec<usize> = (0..=text.len()).collect();
            same(&chunked(text, &all, 3), &want, &format!("{:?} in bytes", String::from_utf8_lossy(text)));
        }
    }

    /// A small deterministic generator.
    fn next(s: &mut u64) -> u64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *s >> 33
    }

    #[test]
    fn random_text_and_cuts() {
        let alphabet = b"ACGTNacgt\n\n\n\r\r> \t@+";
        let mut s = 7u64;
        for case in 0..3000 {
            let len = 1 + next(&mut s) as usize % 200;
            let mut text = vec![b'>'];
            text.extend((0..len).map(|_| alphabet[next(&mut s) as usize % alphabet.len()]));
            let want = serial(&text);
            let k = next(&mut s) as usize % 12;
            let mut cuts: Vec<usize> = (0..k).map(|_| next(&mut s) as usize % (text.len() + 1)).collect();
            cuts.sort();
            same(&chunked(&text, &cuts, 1 + case % 3), &want, &format!("case {case}: {:?} cut at {cuts:?}", String::from_utf8_lossy(&text)));
        }
    }

    #[test]
    fn newlines_found_at_any_offset() {
        let mut v = vec![b'A'; 300];
        assert_eq!(find_nl(&v), None);
        for i in 0..v.len() {
            v[i] = b'\n';
            for from in 0..=i.min(70) {
                assert_eq!(find_nl(&v[from..]), Some(i - from));
            }
            v[i] = b'A';
        }
    }

    /// A gzip member with stored (uncompressed) deflate blocks: plain gzip
    /// that isn't BGZF.
    fn gzip(data: &[u8]) -> Vec<u8> {
        let mut crc = !0u32;
        for &b in data {
            crc ^= b as u32;
            for _ in 0..8 {
                crc = if crc & 1 == 1 { (crc >> 1) ^ 0xedb8_8320 } else { crc >> 1 };
            }
        }
        let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];
        let chunks: Vec<&[u8]> = data.chunks(65535).collect();
        for (i, c) in chunks.iter().enumerate() {
            out.push((i + 1 == chunks.len()) as u8);
            out.extend((c.len() as u16).to_le_bytes());
            out.extend((!(c.len() as u16)).to_le_bytes());
            out.extend(*c);
        }
        out.extend((!crc).to_le_bytes());
        out.extend((data.len() as u32).to_le_bytes());
        out
    }

    /// `text` written plain, as plain gzip and as BGZF, under `d`.
    fn write_all(d: &Path, name: &str, text: &[u8]) -> Vec<std::path::PathBuf> {
        let (plain, gz, bgz) = (d.join(name), d.join(format!("{name}.gz")), d.join(format!("{name}.bgz.gz")));
        std::fs::write(&plain, text).unwrap();
        std::fs::write(&gz, gzip(text)).unwrap();
        let mut out = mmft::Out::open(&bgz, 2).unwrap();
        out.put(text).unwrap();
        out.finish().unwrap();
        vec![plain, gz, bgz]
    }

    fn read(paths: &[std::path::PathBuf], threads: usize) -> crate::Result<Sequences> {
        Sequences::read_files(paths, threads)
    }

    fn options(threads: usize, xf: Xform) -> crate::ReadOptions {
        crate::ReadOptions { threads, hoco: xf.hoco, skip: xf.skip, ..Default::default() }
    }

    /// FastK's `-c` and `-bc` in the combinations tested.
    const XFORMS: [Xform; 4] = [
        Xform { hoco: false, skip: 0 },
        Xform { hoco: true, skip: 0 },
        Xform { hoco: false, skip: 16 },
        Xform { hoco: true, skip: 3 },
    ];

    /// `s` with each record changed by `xf` on its own (the reference for
    /// reading with `xf`).
    fn changed(s: &Sequences, xf: Xform) -> Sequences {
        let mut out = Sequences::new();
        for r in s.iter() {
            let mut b = r.to_vec();
            let mut run = xf.start(true);
            let w = xf.apply(&mut run, &mut b, 0, r.len(), 0);
            out.push(&b[..w]);
        }
        out
    }

    /// FASTA of homopolymer runs (1 to 40 of a letter, mixed case, N runs),
    /// wrapped at any width, so that runs cross line ends, chunks and
    /// batches.
    fn runs_text(s: &mut u64, bases: usize) -> Vec<u8> {
        let mut t = Vec::new();
        while t.len() < bases {
            t.extend_from_slice(format!(">h{}\n", t.len()).as_bytes());
            let len = if next(s).is_multiple_of(4) { next(s) as usize % 40 } else { next(s) as usize % 30_000 };
            let width = 7 + next(s) as usize % 70;
            let crlf = next(s).is_multiple_of(5);
            let mut seq = Vec::new();
            while seq.len() < len {
                let c = b"ACGTacgtNA"[next(s) as usize % 10];
                seq.extend(std::iter::repeat_n(c, 1 + (next(s) as usize % 40) * (next(s) as usize % 2)));
            }
            for line in seq.chunks(width) {
                t.extend_from_slice(line);
                t.extend_from_slice(if crlf { b"\r\n" } else { b"\n" });
            }
        }
        t
    }

    /// FASTA with long one-line records, wrapped ones with `\n` or `\r\n`
    /// line ends, blank lines, empty records and odd bytes, after some
    /// blank lines.
    fn fasta_text(s: &mut u64, bases: usize) -> Vec<u8> {
        let mut t = b"\n \r\n\n".to_vec();
        while t.len() < bases {
            t.extend_from_slice(format!(">r{} x\ty", t.len()).as_bytes());
            let crlf = next(s) % 4 == 0;
            t.extend_from_slice(if crlf { b"\r\n" } else { b"\n" });
            let len = match next(s) % 10 {
                0 => 0,
                1..=4 => 1 + next(s) as usize % 30_000,
                _ => 1 + next(s) as usize % 3000,
            };
            let width = if next(s) % 3 == 0 { usize::MAX } else { 50 + next(s) as usize % 40 };
            let mut col = 0;
            for _ in 0..len {
                let r = next(s) % 1000;
                t.push(match r {
                    0 => b'\r',
                    1 => b' ',
                    2 => b'\t',
                    3..=20 => b'N',
                    21..=40 => b'a',
                    _ => b"ACGT"[r as usize % 4],
                });
                col += 1;
                if col == width {
                    t.extend_from_slice(if crlf { b"\r\n" } else { b"\n" });
                    col = 0;
                }
            }
            if next(s) % 8 == 0 {
                t.extend_from_slice(b"\r\r\n\n");
            } else if col > 0 || len == 0 {
                t.extend_from_slice(if crlf { b"\r\n" } else { b"\n" });
            }
        }
        // and a last record without a final line end
        t.extend_from_slice(b">last\nACGTAC\r");
        t
    }

    fn fastq_text(s: &mut u64, bases: usize) -> Vec<u8> {
        let mut t = Vec::new();
        while t.len() < bases {
            let len = 1 + next(s) as usize % 20_000;
            let crlf = next(s) % 4 == 0;
            let nl: &[u8] = if crlf { b"\r\n" } else { b"\n" };
            t.extend_from_slice(format!("@q{}", t.len()).as_bytes());
            t.extend_from_slice(nl);
            t.extend((0..len).map(|_| b"ACGTN"[next(s) as usize % 5]));
            t.extend_from_slice(nl);
            t.extend_from_slice(if next(s) % 2 == 0 { b"+" } else { b"+name" });
            t.extend_from_slice(nl);
            t.extend((0..len).map(|_| b"@I#5"[next(s) as usize % 4]));
            t.extend_from_slice(nl);
        }
        t
    }

    /// Reading on several threads gives what reading in turn gives, and
    /// with `-c`/`-bc` the records read in turn, each changed on its own.
    fn compare(paths: &[std::path::PathBuf], what: &str) {
        let plain = read(paths, 1);
        for xf in XFORMS {
            let want = plain.as_ref().map(|s| changed(s, xf));
            let threads: &[usize] = if xf.is_identity() { &[2, 3, 8] } else { &[1, 2, 8] };
            for &threads in threads {
                let tag = format!("{what} on {threads} threads, {xf:?}");
                match (&want, Sequences::read_files_with(paths, &options(threads, xf))) {
                    (Ok(w), Ok(g)) => same(&g, w, &tag),
                    (Err(w), Err(g)) => assert_eq!(g.to_string(), w.to_string(), "{tag}"),
                    (w, g) => panic!("{tag}: {:?} vs {:?}", w.as_ref().err(), g.err()),
                }
            }
        }
    }

    #[test]
    fn files_of_every_kind_read_as_in_turn() {
        // under target/, not the system temp dir (node-local /tmp on the farm)
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-seqs-par-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let s = &mut 11u64;
        let fa = write_all(&d, "a.fa", &fasta_text(s, 5 << 20));
        let fq = write_all(&d, "b.fq", &fastq_text(s, 3 << 20));
        let runs = write_all(&d, "h.fa", &runs_text(s, 2 << 20));
        for f in fa.iter().chain(&fq).chain(&runs) {
            compare(std::slice::from_ref(f), &f.display().to_string());
        }
        // several files in order, of any kinds
        compare(&[fa[2].clone(), fq[0].clone(), fa[1].clone(), fq[2].clone()], "four files");
        // FASTQ that mmft's parallel parse and its one-record reader judged
        // apart before mmft 0.7: a `\r` inside a sequence line (an error),
        // and two at its end (not)
        let mut odd = fastq_text(s, 1 << 20);
        odd.extend_from_slice(b"@x\nAC\rGT\n+\nIIII\n");
        compare(&write_all(&d, "odd1.fq", &odd), "\\r inside a line");
        let mut odd = fastq_text(s, 1 << 20);
        odd.extend_from_slice(b"@x\nACGT\r\r\n+\nIIIII\n@y\nA\n+\nI\n");
        compare(&write_all(&d, "odd2.fq", &odd), "\\r\\r at a line end");
        // malformed FASTQ, and empty and blank files
        let mut bad = fastq_text(s, 1 << 20);
        bad.extend_from_slice(b"@x\nACGT\n+\nIII\n");
        compare(&write_all(&d, "bad.fq", &bad), "unequal lengths");
        compare(&write_all(&d, "empty", b""), "empty");
        compare(&write_all(&d, "blank", b"\n\n \r\n"), "blank");
        compare(&write_all(&d, "notfasta", b"ACGT\n"), "not FASTA");
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// Every window of `k` bases (a/c/g/t, any case) in `s`'s records, counted.
    fn windows(s: &Sequences, k: usize, into: &mut std::collections::HashMap<Vec<u8>, usize>) {
        for r in s.iter() {
            for w in r.windows(k) {
                if w.iter().all(|b| b"ACGTacgt".contains(b)) {
                    *into.entry(w.to_ascii_uppercase()).or_insert(0) += 1;
                }
            }
        }
    }

    /// The records of batches put back together: a cut record's pieces
    /// joined less the bases each next piece repeats.
    #[derive(Default)]
    struct Stitched {
        records: Vec<Vec<u8>>,
        open: Option<(Vec<u8>, usize)>,
        tally: crate::seqs::Tally,
    }

    impl Stitched {
        fn take(&mut self, b: &Sequences, cut: bool, overlap: usize) {
            self.tally.note(b, cut, overlap);
            for i in 0..b.len() {
                let piece = b.get(i);
                let mut rec = match self.open.take() {
                    Some((mut r, keep)) => {
                        assert_eq!(&r[r.len() - keep..], &piece[..keep], "a piece starts with the last one's end");
                        r.extend_from_slice(&piece[keep..]);
                        r
                    }
                    None => piece.to_vec(),
                };
                if cut && i + 1 == b.len() {
                    let keep = piece.len().min(overlap);
                    self.open = Some((std::mem::take(&mut rec), keep));
                } else {
                    self.records.push(rec);
                }
            }
        }
    }

    /// Reads `paths` in batches of about `target` bases with an overlap of
    /// `k - 1`, each sequence changed by `xf`: the windows of all batches,
    /// how many were handed over, and the records stitched together.
    fn batched(
        paths: &[std::path::PathBuf],
        threads: usize,
        xf: Xform,
        target: usize,
        k: usize,
    ) -> crate::Result<(std::collections::HashMap<Vec<u8>, usize>, usize, Stitched)> {
        let mut got = std::collections::HashMap::new();
        let mut batches = 0;
        let mut st = Stitched::default();
        let mut sink = |b: Sequences, cut: bool| -> Result<Sequences> {
            windows(&b, k, &mut got);
            st.take(&b, cut, k - 1);
            batches += 1;
            Ok(b)
        };
        let mut b = Batcher { target, then: target / 2 + 1, overlap: k - 1, sink: &mut sink, handed: 0 };
        let last = Sequences::read_files_batched(paths, &options(threads, xf), &mut b)?;
        windows(&last, k, &mut got);
        st.take(&last, false, k - 1);
        assert!(st.open.is_none(), "the last batch ends its records");
        Ok((got, batches, st))
    }

    #[test]
    fn batches_hold_every_window_once() {
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-seqs-batch-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let s = &mut 23u64;
        let fa = write_all(&d, "a.fa", &fasta_text(s, 1 << 20));
        let fq = write_all(&d, "b.fq", &fastq_text(s, 1 << 20));
        let mut odd = fastq_text(s, 300_000);
        odd.extend_from_slice(b"@x\nACGT\r\r\n+\nIIIII\n@y\nACGTACGTAC\n+\nIIIIIIIIII\n");
        let odd = write_all(&d, "odd.fq", &odd);
        let mut bad = fastq_text(s, 300_000);
        bad.extend_from_slice(b"@x\nACGT\n+\nIII\n");
        let bad = write_all(&d, "bad.fq", &bad);
        let small = write_all(&d, "c.fa", b">s\nACGTACGTTTGACCA\n>t\nGGGGCCCCAAAATTTT\n");
        let runs = write_all(&d, "h.fa", &runs_text(s, 1 << 20));
        let mut sets: Vec<(Vec<std::path::PathBuf>, String)> =
            fa.iter().chain(&fq).chain(&odd).chain(&bad).chain(&runs).map(|f| (vec![f.clone()], f.display().to_string())).collect();
        sets.push((vec![fa[2].clone(), small[0].clone(), fq[1].clone(), fa[0].clone(), small[1].clone()], "five files".into()));
        for (paths, what) in &sets {
            let whole = read(paths, 1);
            for xf in XFORMS {
                // -c and -bc change each record before it is cut: the windows
                // are those of the changed records, each once
                let threads: &[usize] = if xf.is_identity() { &[1, 2, 3, 8] } else { &[1, 3] };
                for k in [5usize, 21] {
                    let mut want = std::collections::HashMap::new();
                    if let Ok(w) = &whole {
                        windows(&changed(w, xf), k, &mut want);
                    }
                    for &threads in threads {
                        for target in [5_000usize, 70_000] {
                            let tag = format!("{what}, k {k}, {threads} threads, batches of {target}, {xf:?}");
                            match (&whole, batched(paths, threads, xf, target, k)) {
                                (Ok(w), Ok((got, n, st))) => {
                                    assert!(got == want, "{tag}: windows differ");
                                    let w = changed(w, xf);
                                    let recs: Vec<&[u8]> = (0..w.len()).map(|i| w.get(i)).collect();
                                    assert!(st.records.iter().map(|r| r.as_slice()).eq(recs.iter().copied()), "{tag}: records stitched back differ");
                                    assert_eq!((st.tally.records, st.tally.bases), (w.len() as u64, w.total_bases() as u64), "{tag}: tally");
                                    // (a stream's first read can hold a whole small file)
                                    assert!(n >= 1 || paths.iter().all(|p| p.ends_with("c.fa")), "{tag}: no batch handed over");
                                }
                                (Err(w), Err(g)) => assert_eq!(g.to_string(), w.to_string(), "{tag}"),
                                (w, g) => panic!("{tag}: {:?} vs {:?}", w.as_ref().err(), g.err()),
                            }
                        }
                    }
                }
            }
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn whole_record_batches() {
        // Sequences::for_each_batch: batches of whole records, whatever the
        // batch size (1 base cuts nearly every record, many times), the
        // threads, -c and -bc: together the records read whole; and a
        // reading error as reading whole gives it
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-seqs-whole-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let s = &mut 29u64;
        let fa = write_all(&d, "a.fa", &fasta_text(s, 1 << 19));
        let fq = write_all(&d, "b.fq", &fastq_text(s, 1 << 19));
        let mut odd = fastq_text(s, 100_000);
        odd.extend_from_slice(b"@x\nACGT\r\r\n+\nIIIII\n@y\nACGTACGTAC\n+\nIIIIIIIIII\n@z\n\n+\n\n");
        let odd = write_all(&d, "odd.fq", &odd);
        let mut bad = fastq_text(s, 100_000);
        bad.extend_from_slice(b"@x\nACGT\n+\nIII\n");
        let bad = write_all(&d, "bad.fq", &bad);
        let small = write_all(&d, "c.fa", b">s\nACGTACGTTTGACCA\n>t\n>u\nGGGGCCCCAAAATTTT\n");
        let runs = write_all(&d, "h.fa", &runs_text(s, 1 << 19));
        let mut sets: Vec<(Vec<std::path::PathBuf>, String)> =
            fa.iter().chain(&fq).chain(&odd).chain(&bad).chain(&small).chain(&runs).map(|f| (vec![f.clone()], f.display().to_string())).collect();
        sets.push((vec![fa[2].clone(), small[0].clone(), fq[1].clone(), fa[0].clone(), small[1].clone()], "five files".into()));
        for (paths, what) in &sets {
            let whole = read(paths, 1);
            for xf in XFORMS {
                let threads: &[usize] = if xf.is_identity() { &[1, 3, 8] } else { &[1, 3] };
                for &threads in threads {
                    for target in [1usize, 777, 5_000, 70_000, 1 << 30] {
                        let tag = format!("{what}, {threads} threads, batches of {target}, {xf:?}");
                        let (mut got, mut sizes) = (Vec::new(), Vec::new());
                        let res = Sequences::for_each_batch(paths, &options(threads, xf), target, |b| {
                            assert!(!b.is_empty(), "{tag}: an empty batch");
                            sizes.push(b.total_bases());
                            got.extend(b.iter().map(|r| r.to_vec()));
                            Ok::<_, crate::Error>(true)
                        });
                        match (&whole, res) {
                            (Ok(w), Ok(())) => {
                                let w = changed(w, xf);
                                assert!(got.iter().map(|r| r.as_slice()).eq(w.iter()), "{tag}: records differ");
                                if target == 1 << 30 {
                                    assert_eq!(sizes.len(), 1, "{tag}: one batch");
                                }
                            }
                            (Err(w), Err(g)) => assert_eq!(g.to_string(), w.to_string(), "{tag}"),
                            (w, g) => panic!("{tag}: {:?} vs {:?}", w.as_ref().err(), g.err()),
                        }
                    }
                }
            }
        }
        // stopping, and the caller's error returned as it is (each stops
        // the parallel reader at a hand-over, which once left its arena's
        // length past its capacity)
        let mut n = 0;
        Sequences::for_each_batch(&fa[..1], &options(3, XFORMS[0]), 5_000, |_| {
            n += 1;
            Ok::<_, crate::Error>(n < 3)
        })
        .unwrap();
        assert_eq!(n, 3);
        let e = Sequences::for_each_batch(&fq[..1], &options(3, XFORMS[0]), 5_000, |_| Err::<bool, _>(anyhow::anyhow!("mine"))).unwrap_err();
        assert_eq!(e.to_string(), "mine");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    #[cfg(feature = "cli")]
    fn reading_counts_every_byte_once() {
        // the run log's "reading" line: the bytes read from each file, each
        // once, whatever reads them (one thread, the parallel reader, BGZF's
        // workers, batches), so a file read through is its size on disk
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-seqs-progress-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let s = &mut 31u64;
        let mut files = write_all(&d, "a.fa", &fasta_text(s, 1 << 19));
        files.extend(write_all(&d, "b.fq", &fastq_text(s, 1 << 19)));
        files.extend(write_all(&d, "c.fa", b">s\nACGTACGTTTGACCA\n"));
        std::fs::write(d.join("empty.fa"), b"").unwrap();
        files.push(d.join("empty.fa"));
        for f in &files {
            let size = std::fs::metadata(f).unwrap().len();
            for threads in [1, 4] {
                for target in [None, Some(5_000usize)] {
                    let tag = format!("{}, {threads} threads, batches {target:?}", f.display());
                    let p = crate::runlog::Progress::new("reading", None, crate::runlog::Unit::Bytes);
                    let mut sink = |b: Sequences, _cut: bool| -> Result<Sequences> { Ok(b) };
                    let mut b = target.map(|t| Batcher { target: t, then: t, overlap: 20, sink: &mut sink, handed: 0 });
                    Sequences::new().read_file_with(f, &options(threads, XFORMS[0]), b.as_mut(), &p).unwrap();
                    assert_eq!(p.done(), size, "{tag}");
                }
            }
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn grows_the_arena_while_copying() {
        // many chunks into an arena with no room, copied on 4 threads
        let mut text = Vec::new();
        for i in 0..3000 {
            text.extend_from_slice(format!(">r{i}\n").as_bytes());
            text.extend(std::iter::repeat_n(b"ACGTTGCA"[i % 8], 1 + i % 97));
            text.extend_from_slice(if i % 5 == 0 { b"\r\n" } else { b"\n" });
        }
        let cuts: Vec<usize> = (1..text.len()).step_by(37).collect();
        same(&chunked(&text, &cuts, 4), &serial(&text), "3000 records");
    }
}
