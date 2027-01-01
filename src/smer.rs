//! Counting through super-mers, as FastK counts with `-p` (what
//! [`Counter::count_files_profiled_to`](crate::Counter::count_files_profiled_to)
//! runs from k 21, and [`Counter::count_files_to`](crate::Counter::count_files_to)
//! above k 32; `MMKT_SMER=1/0` forces either way).
//!
//! Counting k-mer by k-mer costs about what FastK's whole `-p` costs at
//! k >= 40, and looking every k-mer of the input up again to profile it
//! costs more. Here, as in FastK, only the first step goes over every
//! k-mer:
//! 1. split: every sequence is cut into super-mers, runs of k-mers that
//!    share a minimizer (the canonical m-mer of least hash in the k-mer).
//!    Each is turned to its minimizer's strand and put in one of 4096 bins
//!    by its minimizer, so that every occurrence of a k-mer, on either
//!    strand, lands in the same bin. A chunk of input at a time is written
//!    to a temporary file, bin after bin, with its route: for each read,
//!    the bin of each super-mer in turn, and the runs of k-mers that touch
//!    a non-acgt base.
//! 2. bins, as many at a time as the memory allows (each group planned
//!    from its bins' sizes, then held to that by a [`Gate`] as each bin's
//!    distinct super-mers become known): a bin's equal
//!    super-mers are found (a hash table) and the k-mers of the distinct
//!    ones counted, each weighted by its super-mer's occurrences, which
//!    gives the bin's k-mers their counts in full. Each distinct
//!    super-mer's profile is encoded once and copied for each occurrence,
//!    in input order (its fragments). The bin's counts, in order, go to the
//!    histogram and, merged with the other bins', to the table.
//! 3. the table is merged from the groups of bins, and the profiles put
//!    together read by read from the fragments, in the order the routes
//!    give.
//!
//! With `MMKT_TIMING` each step's time is printed, and the temporary files'
//! sizes; `MMKT_RSS_GROUPS` prints each group's plan against its peak
//! memory (resetting the process's peak), and `MMKT_BINLOG` every bin's
//! size, k-mers, records, distinct super-mers and slots, and memory.

use std::fs::File;
use std::ops::Range;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::{Condvar, Mutex};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

use rayon::prelude::*;

use crate::error::IoContext;
use crate::fastk::ktab::KtabStream;
use crate::hist::{Histogram, MAX_COUNT};
use crate::kmer::{with_code, Code, ENCODE};
use crate::profile::{PartWriter, encode_profile};
use crate::scatter::Phases;
use crate::seqs::{Batcher, Sequences, Tally};
use crate::{Error, ReadOptions, Result, TableOptions};

/// `MMKT_TIMING`'s finer clocks: wall time, or for the `+` ones time
/// summed over threads, printed at the end as `@t` lines (seconds).
static CLOCKS: [AtomicU64; 22] = [const { AtomicU64::new(0) }; 22];
const CLOCK_NAMES: [&str; 22] = [
    "split:wait", "split:take", "split:chunks+", "read:wait",
    "bins:par", "bins:busy+", "bins:gate+", "bins:dedup+",
    "add:copy", "add:encode", "add:write", "add:wait",
    "fin:compute", "fin:append", "fin:wait", "fin:finish",
    "asm:read", "asm:stitch", "asm:combine", "asm:write+",
    "close+", "trim",
];
#[derive(Clone, Copy)]
enum Ck {
    SplitWait, SplitTake, SplitChunks, ReadWait,
    BinsPar, BinsBusy, GateWait, BinsDedup,
    AddCopy, AddEncode, AddWrite, AddWait,
    FinCompute, FinAppend, FinWait, FinFinish,
    AsmRead, AsmStitch, AsmCombine, AsmWrite,
    Close, Trim,
}

/// Adds the time since `t0` to clock `c`; returns now.
fn tick(c: Ck, t0: std::time::Instant) -> std::time::Instant {
    let now = std::time::Instant::now();
    CLOCKS[c as usize].fetch_add((now - t0).as_nanos() as u64, Relaxed);
    now
}

fn print_clocks() {
    for (c, n) in CLOCKS.iter().zip(CLOCK_NAMES) {
        let v = c.swap(0, Relaxed);
        if v > 0 {
            eprintln!("  @t {n} {:.2}", v as f64 / 1e9);
        }
    }
}

/// Most k-mers in a super-mer (7 bits of its record's first byte).
const MAX_N: usize = 127;
/// Length of the minimizers (odd, so no m-mer is its own reverse complement).
const M_LEN: usize = 13;
/// Route tokens: a bin below `GAP`; `GAP | (n - 1)` for `n` positions
/// with no k-mer; `END` after a piece of a read.
const GAP: u16 = 0x8000;
const MAX_GAP: usize = 0x7fff;
const END: u16 = 0xffff;

/// How the engine runs (all but `k` set from the environment, for tests
/// and comparisons).
#[derive(Clone, Debug)]
pub(crate) struct Params {
    pub(crate) k: usize,
    pub(crate) memory: usize,
    pub(crate) temp: PathBuf,
    /// bins are `1 << bbits` (1 to 15 bits)
    pub(crate) bbits: u32,
    /// minimizer length (at most k and 16)
    pub(crate) m: usize,
    /// bases per chunk of input (the unit the files are written in)
    pub(crate) chunk: usize,
    /// bases per batch read
    pub(crate) batch: usize,
}

impl Params {
    /// The engine's settings for `k` within `memory`, temporary files in
    /// `temp`: 4096 bins, minimizers of 13 bases, chunks of 32 Mb, batches
    /// of an eighth of the memory (64 Mb to 1 Gb). `MMKT_SMER_BITS`,
    /// `MMKT_SMER_M`, `MMKT_SMER_CHUNK` and `MMKT_SMER_BATCH` change them.
    pub(crate) fn new(k: usize, memory: usize, temp: PathBuf) -> Params {
        let env = |v: &str, d: usize| std::env::var(v).ok().and_then(|s| s.parse().ok()).unwrap_or(d);
        Params {
            k,
            memory,
            temp,
            bbits: env("MMKT_SMER_BITS", 12).clamp(1, 15) as u32,
            m: env("MMKT_SMER_M", M_LEN).clamp(1, 16).min(k),
            chunk: env("MMKT_SMER_CHUNK", 32 << 20).max(1),
            batch: env("MMKT_SMER_BATCH", (memory / 8).clamp(64 << 20, 1 << 30)).max(1),
        }
    }
}

/// Counts the k-mers of `paths` and writes their histogram, their table
/// if `table` is given, and with `profiles` (parts) every read's profile,
/// as [`Counter::count_files_profiled_to`](crate::Counter::count_files_profiled_to)
/// and [`Counter::count_files_to`](crate::Counter::count_files_to) do, on
/// `pool`.
pub(crate) fn count_profiled<P: AsRef<Path>>(
    p: &Params,
    pool: &rayon::ThreadPool,
    paths: &[P],
    read: &ReadOptions,
    prefix: &Path,
    table: Option<&TableOptions>,
    profiles: Option<usize>,
) -> Result<Histogram> {
    with_code!(p.k, C => run::<C, P>(p, pool, paths, read, prefix, table, profiles))
}

fn run<C: Code, P: AsRef<Path>>(
    p: &Params,
    pool: &rayon::ThreadPool,
    paths: &[P],
    read: &ReadOptions,
    prefix: &Path,
    table: Option<&TableOptions>,
    profiles: Option<usize>,
) -> Result<Histogram> {
    let k = p.k;
    let mut ph = Phases::new();
    let sp = Split { k, m: p.m, bbits: p.bbits };
    let sm = Temp::create(&p.temp, "smer")?;
    let rt = profiles.map(|_| Temp::create(&p.temp, "route")).transpose()?;
    let (chunks, tally, kmers) = split_files(&sp, p, pool, paths, read, &sm, rt.as_ref())?;
    ph.mark("s:split");

    let fr = profiles.map(|_| Temp::create(&p.temp, "frag")).transpose()?;
    let mut tables = table.map(|t| TableOut::<C>::new(k, t.min_count, t.parts, &p.temp, p.memory));
    let mut bins = Bins::<C>::new(&sp, &chunks, kmers);
    let (hist, frags) = pool.install(|| bins.count(p, &sm, fr.as_ref(), prefix, tables.as_mut()))?;
    // (the threads' memory for bins goes back before the table's merge)
    drop(bins);
    let t0 = std::time::Instant::now();
    crate::util::trim_heap();
    tick(Ck::Trim, t0);
    if std::env::var_os("MMKT_TIMING").is_some() {
        // the temporary files at their largest, GB
        let gb = |t: Option<&Temp>| t.map_or(0.0, |t| t.size() as f64 / 1e9);
        let runs = tables.as_ref().and_then(|t| t.runs.as_ref());
        eprintln!("  @temp smer {:.2} route {:.2} frag {:.2} runs {:.2}", gb(Some(&sm)), gb(rt.as_ref()), gb(fr.as_ref()), gb(runs));
    }
    // (the super-mers', table runs' and profile pieces' files are closed
    // while the next steps go on)
    let mut closing = vec![sm.close_later()];
    ph.mark("s:bins");
    if let Some(t) = tables {
        closing.extend(pool.install(|| t.finish(prefix))?);
        ph.mark("s:table");
    }

    if let (Some(parts), Some(fr), Some(rt)) = (profiles, &fr, &rt) {
        let mut w = PartWriter::new(prefix, k, parts, tally.records, tally.bases)?;
        pool.install(|| assemble(&sp, p, &chunks, &frags, fr, rt, &mut w))?;
        w.finish()?;
        ph.mark("s:prof");
    }
    hist.write(prefix)?;
    for c in closing {
        c.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
    }
    if std::env::var_os("MMKT_TIMING").is_some() {
        print_clocks();
    }
    Ok(hist)
}

// ---------------------------------------------------------------------
// temporary files

/// A temporary file, nameless from the moment it is made, written at its
/// end from any thread.
struct Temp {
    file: File,
    path: PathBuf,
    end: AtomicU64,
}

impl Temp {
    fn create(dir: &Path, what: &str) -> Result<Temp> {
        let pid = std::process::id();
        for i in 0..1000 {
            let path = dir.join(format!(".mmkt-{what}.{pid}.{i}"));
            match std::fs::OpenOptions::new().read(true).write(true).create_new(true).open(&path) {
                Ok(file) => {
                    // the open file keeps its space until it is closed
                    let _ = std::fs::remove_file(&path);
                    return Ok(Temp { file, path, end: AtomicU64::new(0) });
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(Error::io(&path, e)),
            }
        }
        Err(Error::Invalid(format!("cannot make a temporary file in {}: too many there already", dir.display())))
    }

    /// Writes `b` after what has been written; returns where.
    fn append(&self, b: &[u8]) -> Result<u64> {
        let off = self.end.fetch_add(b.len() as u64, Relaxed);
        self.file.write_all_at(b, off).at(&self.path)?;
        Ok(off)
    }

    fn read(&self, off: u64, out: &mut [u8]) -> Result<()> {
        self.file.read_exact_at(out, off).at(&self.path)
    }

    /// Reserves `n` bytes after what has been written (or reserved), to be
    /// written later; returns where.
    fn reserve(&self, n: u64) -> u64 {
        self.end.fetch_add(n, Relaxed)
    }

    /// Another handle on the file, and its name, for another thread.
    fn handle(&self) -> Result<(File, PathBuf)> {
        Ok((self.file.try_clone().at(&self.path)?, self.path.clone()))
    }

    /// Bytes written.
    fn size(&self) -> u64 {
        self.end.load(Relaxed)
    }

    /// Closes the file on a thread of its own: the file system frees a
    /// big file's blocks as it is closed, which takes seconds (ext4: about
    /// a second for 10 GB) that other work can go on through.
    fn close_later(self) -> std::thread::JoinHandle<()> {
        std::thread::spawn(move || {
            let t0 = std::time::Instant::now();
            drop(self);
            tick(Ck::Close, t0);
        })
    }
}

// ---------------------------------------------------------------------
// hashing

/// A bijection of `u64` (splitmix64's finish).
#[inline(always)]
fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// The order of canonical m-mers (of at most 16 bases): murmur3's
/// finish, a bijection of `u32`, so distinct m-mers never tie.
#[inline(always)]
fn mmer_hash(x: u32) -> u32 {
    let mut x = x ^ 0x9e37_79b9;
    x ^= x >> 16;
    x = x.wrapping_mul(0x85eb_ca6b);
    x ^= x >> 13;
    x = x.wrapping_mul(0xc2b2_ae35);
    x ^ (x >> 16)
}

const _: () = assert!(M_LEN <= 16);


/// A record's hash, its orientation bit left out.
#[inline]
fn record_hash(r: &[u8]) -> u64 {
    let mut h = ((r[0] & 0x7f) as u64) ^ ((r.len() as u64) << 8) ^ 0x243f_6a88_85a3_08d3;
    let mut it = r[1..].chunks_exact(8);
    for x in &mut it {
        h = (h ^ u64::from_le_bytes(x.try_into().unwrap())).wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(27);
    }
    let rest = it.remainder();
    if !rest.is_empty() {
        let mut t = [0u8; 8];
        t[..rest.len()].copy_from_slice(rest);
        h = (h ^ u64::from_le_bytes(t)).wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(27);
    }
    mix(h)
}

// ---------------------------------------------------------------------
// 1. split

/// How sequences are cut into super-mers.
#[derive(Clone, Copy, Debug)]
struct Split {
    k: usize,
    m: usize,
    bbits: u32,
}

/// A chunk of input as written: its super-mers, bin after bin (`lens[b]`
/// bytes of bin `b`), and its route.
struct Chunk {
    sm_off: u64,
    lens: Vec<u32>,
    route_off: u64,
    route_len: u64,
    /// k-mers in each bin (summed over the chunks once split, then empty)
    kmers: Vec<u32>,
}

impl Split {
    #[cfg(test)]
    fn new(k: usize, bbits: u32) -> Split {
        let m = M_LEN.min(k);
        Split { k, m, bbits }
    }

    fn bins(&self) -> usize {
        1 << self.bbits
    }

    /// Bytes of the record of a super-mer of `n` k-mers: a byte with `n`
    /// (and in its top bit whether it is the reverse complement of the
    /// input), then its `n + k - 1` bases, four to a byte, the first in the
    /// top bits.
    #[inline(always)]
    fn rec_len(&self, n: usize) -> usize {
        1 + (n + self.k + 2) / 4
    }

    /// The bin of a canonical minimizer (given as its hash).
    #[inline(always)]
    fn bin_of(&self, minimizer: u64) -> u16 {
        (mix(minimizer ^ 0x5851_f42d_4c95_7f2d) >> (64 - self.bbits)) as u16
    }

    /// The key of an m-mer, `canon` (canonical) or with `rc` its reverse
    /// complement in the sequence: its hash, then `rc`. Distinct m-mers'
    /// keys never tie, and a window's least key gives its minimizer and
    /// that minimizer's strand.
    #[inline(always)]
    fn key(canon: u64, rc: bool) -> u64 {
        ((mmer_hash(canon as u32) as u64) << 1) | rc as u64
    }

    /// Cuts `seq` into super-mers (k-mers with the same least m-mer key,
    /// at most [`MAX_N`]), appending their records, each after its bin
    /// (u16), to `tagged` and their bins and gaps to `route`.
    fn piece(&self, seq: &[u8], pk: &mut Packed, tagged: &mut Vec<u8>, sizes: &mut [u64], route: &mut Vec<u8>) {
        if seq.len() < self.k {
            return;
        }
        pk.load(seq);
        // (reads are mostly all acgt: those take the shorter way)
        if pk.codes.iter().fold(0u8, |a, &c| a | c) < 4 {
            self.piece_acgt(pk, tagged, sizes, route);
        } else {
            self.piece_any(pk, tagged, sizes, route);
        }
    }

    /// [`Split::piece`] of a sequence of a, c, g and t only, loaded in `pk`:
    /// what [`Split::piece_any`] gives, without tracking other bases.
    fn piece_acgt(&self, pk: &mut Packed, tagged: &mut Vec<u8>, sizes: &mut [u64], route: &mut Vec<u8>) {
        let (k, m) = (self.k, self.m);
        let len = pk.codes.len();
        let (w, nk, nm) = (k - m + 1, len - k + 1, len - m + 1);
        let (keys, pre, suf) = (&mut pk.keys, &mut pk.pre, &mut pk.suf);
        keys.resize(nm, 0);
        pre.resize(nm, 0);
        suf.resize(nm, 0);
        // every m-mer's key, from the packed bases
        mmer_keys(&pk.fwd, &pk.rc, len, m, keys);
        // the least from each m-mer's block's start to it, a block of w at a time
        for (kb, pb) in keys.chunks(w).zip(pre.chunks_mut(w)) {
            let mut least = u64::MAX;
            for (&key, px) in kb.iter().zip(pb.iter_mut()) {
                least = least.min(key);
                *px = least;
            }
        }
        // the least from each m-mer to the end of its block
        for (sb, kb) in suf.chunks_mut(w).zip(keys.chunks(w)) {
            let mut least = u64::MAX;
            for (x, &y) in sb.iter_mut().zip(kb).rev() {
                least = least.min(y);
                *x = least;
            }
        }
        let pk = &*pk;
        // the super-mer so far: first k-mer, k-mers (0: none), key
        let (mut first, mut n, mut cur) = (0usize, 0usize, 0u64);
        for (i, (&s, &p)) in pk.suf[..nk].iter().zip(&pk.pre[w - 1..w - 1 + nk]).enumerate() {
            let v = s.min(p);
            if v == cur && n > 0 && n < MAX_N {
                n += 1;
            } else {
                if n > 0 {
                    self.emit(pk, (first, n, cur), tagged, sizes, route);
                }
                (first, n, cur) = (i, 1, v);
            }
        }
        self.emit(pk, (first, n, cur), tagged, sizes, route);
    }

    /// [`Split::piece`] of any sequence loaded in `pk`: runs of k-mers that
    /// touch a base other than a, c, g and t go to the route as gaps.
    fn piece_any(&self, pk: &mut Packed, tagged: &mut Vec<u8>, sizes: &mut [u64], route: &mut Vec<u8>) {
        let (k, m) = (self.k, self.m);
        let len = pk.codes.len();
        let (w, nk) = (k - m + 1, len - k + 1);
        let mmask = (1u64 << (2 * m)) - 1;
        let rsh = 2 * (m as u32 - 1);
        // every m-mer's key (MAX with a non-acgt base), and the least of
        // the keys from the start of its block of w (van Herk, Gil and
        // Werman: a window's least is that of its first m-mer's block to
        // its end and of its last m-mer's block to it)
        let (keys, pre, suf) = (&mut pk.keys, &mut pk.pre, &mut pk.suf);
        let nm = len - m + 1;
        keys.resize(nm, 0);
        pre.resize(nm, 0);
        let (mut fwd, mut rev, mut run) = (0u64, 0u64, 0usize);
        for &c in &pk.codes[..m - 1] {
            let c = c as u64;
            run = if c > 3 { 0 } else { run + 1 };
            fwd = ((fwd << 2) | (c & 3)) & mmask;
            rev = (rev >> 2) | ((3 ^ (c & 3)) << rsh);
        }
        let (mut least, mut t) = (u64::MAX, 0usize);
        for ((&c, kx), px) in pk.codes[m - 1..].iter().zip(keys.iter_mut()).zip(pre.iter_mut()) {
            let c = c as u64;
            run = if c > 3 { 0 } else { run + 1 };
            fwd = ((fwd << 2) | (c & 3)) & mmask;
            rev = (rev >> 2) | ((3 ^ (c & 3)) << rsh);
            let rc = rev < fwd;
            let key = if run >= m { Split::key(if rc { rev } else { fwd }, rc) } else { u64::MAX };
            *kx = key;
            least = if t == 0 { key } else { least.min(key) };
            *px = least;
            t += 1;
            if t == w {
                t = 0;
            }
        }
        // the least from each m-mer to the end of its block
        suf.clear();
        suf.resize(keys.len(), 0);
        for (sb, kb) in suf.chunks_mut(w).zip(keys.chunks(w)) {
            let mut least = u64::MAX;
            for (x, &y) in sb.iter_mut().zip(kb).rev() {
                least = least.min(y);
                *x = least;
            }
        }
        let pk = &*pk;
        let (codes, pre, suf) = (&pk.codes, &pk.pre, &pk.suf);
        // 1 + the last non-acgt base so far
        let mut bad = 0usize;
        for (j, &c) in codes[..k - 1].iter().enumerate() {
            if c > 3 {
                bad = j + 1;
            }
        }
        // the super-mer so far: first k-mer, k-mers, key
        let mut cur: Option<(usize, usize, u64)> = None;
        let mut gap = 0usize;
        for (i, ((&c, &s), &p)) in codes[k - 1..].iter().zip(&suf[..nk]).zip(&pre[w - 1..w - 1 + nk]).enumerate() {
            if c > 3 {
                bad = i + k;
            }
            if bad > i {
                if let Some(c) = cur.take() {
                    self.emit(pk, c, tagged, sizes, route);
                }
                gap += 1;
                continue;
            }
            if gap > 0 {
                push_gap(route, gap);
                gap = 0;
            }
            let v = s.min(p);
            match &mut cur {
                Some((_, n, key)) if *key == v && *n < MAX_N => *n += 1,
                _ => {
                    if let Some(c) = cur.take() {
                        self.emit(pk, c, tagged, sizes, route);
                    }
                    cur = Some((i, 1, v));
                }
            }
        }
        if let Some(c) = cur.take() {
            self.emit(pk, c, tagged, sizes, route);
        }
        if gap > 0 {
            push_gap(route, gap);
        }
    }

    #[inline]
    fn emit(&self, codes: &Packed, (i, n, key): (usize, usize, u64), tagged: &mut Vec<u8>, sizes: &mut [u64], route: &mut Vec<u8>) {
        let flip = key & 1 == 1;
        // (the hash of the minimizer, a function of it)
        let bin = self.bin_of(key >> 1);
        tagged.extend_from_slice(&bin.to_le_bytes());
        tagged.push(((flip as u8) << 7) | n as u8);
        let nb = n + self.k - 1;
        if flip {
            extract(&codes.rc, codes.codes.len() - i - nb, nb, tagged);
        } else {
            extract(&codes.fwd, i, nb, tagged);
        }
        sizes[bin as usize] += self.rec_len(n) as u64;
        route.extend_from_slice(&bin.to_le_bytes());
    }

    /// Cuts records `rs` of a batch into super-mers and writes them, bin
    /// after bin, and their route. `keep`: the batch's first record goes on
    /// from the last batch, whose last `keep` bases it repeats; `cut`: its
    /// last record goes on in the next.
    /// (With buffers from `bufs`, given back when done.)
    #[allow(clippy::too_many_arguments)]
    fn chunk(&self, s: &Sequences, rs: Range<usize>, keep: Option<usize>, cut: bool, sm: &Temp, rt: Option<&Temp>, bufs: &Mutex<Vec<ChunkBufs>>) -> Result<Chunk> {
        let mut b = bufs.lock().unwrap().pop().unwrap_or_default();
        let res = self.chunk_with(s, rs, keep, cut, sm, rt, &mut b);
        bufs.lock().unwrap().push(b);
        res
    }

    #[allow(clippy::too_many_arguments)]
    fn chunk_with(&self, s: &Sequences, rs: Range<usize>, keep: Option<usize>, cut: bool, sm: &Temp, rt: Option<&Temp>, bufs: &mut ChunkBufs) -> Result<Chunk> {
        let nb = self.bins();
        let bases: usize = rs.clone().map(|r| s.get(r).len()).sum();
        let ChunkBufs { pk: codes, tagged, route, recs } = bufs;
        // records take about a byte a base at k >= 40 (super-mers of ~(k - 11) / 2
        // k-mers), more at small k
        tagged.clear();
        tagged.reserve(bases + bases / 2 + 64);
        let mut sizes = vec![0u64; nb];
        route.clear();
        route.reserve(bases / 8 + 64);
        for r in rs {
            let seq = s.get(r);
            let repeat = if r == 0 { keep.unwrap_or(0) } else { 0 };
            let goes_on = cut && r + 1 == s.len();
            put_varint(route, (((seq.len() - repeat) as u64) << 1) | goes_on as u64);
            self.piece(seq, codes, tagged, &mut sizes, route);
            route.extend_from_slice(&END.to_le_bytes());
        }
        // the records in bin order
        let mut at = Vec::with_capacity(nb);
        let mut total = 0usize;
        for &x in &sizes {
            at.push(total);
            total += x as usize;
        }
        recs.clear();
        recs.resize(total, 0);
        let mut kmers = vec![0u32; nb];
        let mut i = 0;
        while i < tagged.len() {
            let b = u16::from_le_bytes([tagged[i], tagged[i + 1]]) as usize;
            let n = (tagged[i + 2] & 0x7f) as usize;
            kmers[b] += n as u32;
            let l = self.rec_len(n);
            recs[at[b]..at[b] + l].copy_from_slice(&tagged[i + 2..i + 2 + l]);
            at[b] += l;
            i += 2 + l;
        }
        let sm_off = sm.append(recs)?;
        let route_off = match rt {
            Some(rt) => rt.append(route)?,
            None => 0,
        };
        Ok(Chunk { sm_off, lens: sizes.iter().map(|&x| x as u32).collect(), route_off, route_len: route.len() as u64, kmers })
    }
}

/// The 8 bytes at `at`, big-endian: 32 bases packed four to a byte.
#[inline(always)]
fn be64(p: &[u8], at: usize) -> u64 {
    u64::from_be_bytes(p[at..at + 8].try_into().unwrap())
}

/// Every m-mer's key ([`Split::key`]): `keys[t]` for the m-mer at `t` of a
/// sequence of `n` bases, all a/c/g/t, read from its packed bases `fwd` and
/// their reverse complement `rc` ([`Packed`]), 8 at a time with AVX2.
fn mmer_keys(fwd: &[u8], rc: &[u8], n: usize, m: usize, keys: &mut [u64]) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2
        let done = unsafe { mmer_keys_avx2(fwd, rc, n, m, keys) };
        return mmer_keys_from(fwd, rc, n, m, keys, done);
    }
    mmer_keys_from(fwd, rc, n, m, keys, 0)
}

/// [`mmer_keys`] from m-mer `from` on, one at a time.
fn mmer_keys_from(fwd: &[u8], rc: &[u8], n: usize, m: usize, keys: &mut [u64], from: usize) {
    let sh = 64 - 2 * m as u32;
    for (t, key) in keys.iter_mut().enumerate().skip(from) {
        let f = (be64(fwd, t >> 2) << (2 * (t & 3))) >> sh;
        // its reverse complement starts n - m - t bases into rc
        let a = n - m - t;
        let r = (be64(rc, a >> 2) << (2 * (a & 3))) >> sh;
        let rcf = r < f;
        *key = Split::key(if rcf { r } else { f }, rcf);
    }
}

/// [`mmer_keys`] 8 m-mers at a time, while 8 are left; returns how many
/// it did (a multiple of 8). Each lane holds an m-mer in 64 bits, where
/// AVX2's 32x32-bit multiply is cheap.
///
/// # Safety
/// The CPU has AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn mmer_keys_avx2(fwd: &[u8], rc: &[u8], n: usize, m: usize, keys: &mut [u64]) -> usize {
    use std::arch::x86_64::*;
    let groups = keys.len() / 8;
    // SAFETY: AVX2 is there; the stores are to keys[8g..8g + 8], g < groups
    unsafe {
        let sh = _mm_cvtsi32_si128(64 - 2 * m as i32);
        let (lo, hi) = (_mm256_setr_epi64x(0, 2, 4, 6), _mm256_setr_epi64x(8, 10, 12, 14));
        let low32 = _mm256_set1_epi64x(0xffff_ffff);
        let one = _mm256_set1_epi64x(1);
        let seed = _mm256_set1_epi64x(0x9e37_79b9);
        let (c1, c2) = (_mm256_set1_epi64x(0x85eb_ca6b), _mm256_set1_epi64x(0xc2b2_ae35));
        // mmer_hash in each lane's low 32 bits, then the key
        let key = |f: __m256i, r: __m256i| {
            let rcf = _mm256_cmpgt_epi64(f, r);
            let mut x = _mm256_xor_si256(_mm256_blendv_epi8(f, r, rcf), seed);
            x = _mm256_xor_si256(x, _mm256_srli_epi64::<16>(x));
            x = _mm256_and_si256(_mm256_mul_epu32(x, c1), low32);
            x = _mm256_xor_si256(x, _mm256_srli_epi64::<13>(x));
            x = _mm256_and_si256(_mm256_mul_epu32(x, c2), low32);
            x = _mm256_xor_si256(x, _mm256_srli_epi64::<16>(x));
            _mm256_or_si256(_mm256_slli_epi64::<1>(x), _mm256_and_si256(rcf, one))
        };
        let out = keys.as_mut_ptr() as *mut __m256i;
        for g in 0..groups {
            let t0 = 8 * g;
            // m-mers t0..t0 + 8 start in the 8 bytes at t0 / 4
            let x = _mm256_set1_epi64x(be64(fwd, t0 >> 2) as i64);
            let fa = _mm256_srl_epi64(_mm256_sllv_epi64(x, lo), sh);
            let fb = _mm256_srl_epi64(_mm256_sllv_epi64(x, hi), sh);
            // their reverse complements start at a - j in rc (j = 0..8),
            // all in the 8 bytes from (a - 7) / 4
            let a = n - m - t0;
            let at = (a - 7) >> 2;
            let y = _mm256_set1_epi64x(be64(rc, at) as i64);
            let d = _mm256_set1_epi64x(2 * (a - 4 * at) as i64);
            let ra = _mm256_srl_epi64(_mm256_sllv_epi64(y, _mm256_sub_epi64(d, lo)), sh);
            let rb = _mm256_srl_epi64(_mm256_sllv_epi64(y, _mm256_sub_epi64(d, hi)), sh);
            _mm256_storeu_si256(out.add(2 * g), key(fa, ra));
            _mm256_storeu_si256(out.add(2 * g + 1), key(fb, rb));
        }
    }
    8 * groups
}

/// An empty buffer for `n` bytes of runs: of the spares with room, the
/// one with least, unless it has twice as much; else a new one.
fn spare_run(spare: &Mutex<Vec<Vec<u8>>>, n: usize) -> Vec<u8> {
    let mut sp = spare.lock().unwrap();
    let i = (0..sp.len()).filter(|&i| (n..=2 * n).contains(&sp[i].capacity())).min_by_key(|&i| sp[i].capacity());
    match i {
        Some(i) => {
            let mut v = sp.swap_remove(i);
            v.clear();
            v
        }
        None => {
            drop(sp);
            Vec::with_capacity(n)
        }
    }
}

/// A spare bin's counts' vectors: the one with most room (a group's bins
/// are counted biggest first), else new.
fn spare_sorted<C: Code>(spare: &Mutex<Vec<Sorted<C>>>) -> Sorted<C> {
    let mut pool = spare.lock().unwrap();
    let i = (0..pool.len()).max_by_key(|&i| pool[i].keys.capacity());
    i.map(|i| pool.swap_remove(i)).unwrap_or_else(Sorted::new)
}

/// A thread's buffers for [`Split::chunk`], kept from chunk to chunk.
#[derive(Default)]
struct ChunkBufs {
    pk: Packed,
    tagged: Vec<u8>,
    route: Vec<u8>,
    recs: Vec<u8>,
}

/// A sequence's base codes (4 for a non-acgt base), and its bases packed
/// four to a byte from the top bits, as they are and reverse complemented
/// (non-acgt bases as any), each followed by 16 zero bytes; and room for
/// its m-mers' keys.
#[derive(Default)]
struct Packed {
    codes: Vec<u8>,
    fwd: Vec<u8>,
    rc: Vec<u8>,
    keys: Vec<u64>,
    pre: Vec<u64>,
    suf: Vec<u64>,
}

impl Packed {
    fn load(&mut self, seq: &[u8]) {
        self.codes.clear();
        self.codes.extend(seq.iter().map(|&b| ENCODE[b as usize]));
        let (codes, n) = (&self.codes, self.codes.len());
        // four codes (the first in the low byte) to a byte, the first in
        // its top bits; and four complemented, the last in the top bits
        let fwd4 = |x: u32| {
            let x = x & 0x0303_0303;
            ((x << 6) | (x >> 4) | (x >> 14) | (x >> 24)) as u8
        };
        let rc4 = |x: u32| {
            let x = !x & 0x0303_0303;
            ((x >> 18) | (x >> 12) | (x >> 6) | x) as u8
        };
        let f = &mut self.fwd;
        f.clear();
        f.reserve(n / 4 + 17);
        let mut it = codes.chunks_exact(4);
        f.extend((&mut it).map(|q| fwd4(u32::from_le_bytes([q[0], q[1], q[2], q[3]]))));
        let tail = it.remainder();
        if !tail.is_empty() {
            let mut q = [0u8; 4];
            q[..tail.len()].copy_from_slice(tail);
            // (bases past the end as a)
            f.push(fwd4(u32::from_le_bytes(q)) & (0xffu8 << (2 * (4 - tail.len()))));
        }
        f.extend_from_slice(&[0; 16]);
        let r = &mut self.rc;
        r.clear();
        r.reserve(n / 4 + 17);
        let mut it = codes.rchunks_exact(4);
        r.extend((&mut it).map(|q| rc4(u32::from_le_bytes([q[0], q[1], q[2], q[3]]))));
        let tail = it.remainder();
        if !tail.is_empty() {
            // the first bases, the last of the reverse complement
            let mut b = 0u8;
            for (t, &c) in tail.iter().rev().enumerate() {
                b |= ((3 ^ c) & 3) << (6 - 2 * t);
            }
            r.push(b);
        }
        r.extend_from_slice(&[0; 16]);
    }
}

/// Appends bases `a..a + nb` of `p` (packed four to a byte from the top
/// bits, then at least 9 zero bytes) packed from the top bits, the bits
/// past the last base clear.
#[inline]
fn extract(p: &[u8], a: usize, nb: usize, out: &mut Vec<u8>) {
    let ob = nb.div_ceil(4);
    let s = 2 * (a & 3) as u32;
    let src = &p[a >> 2..];
    let start = out.len();
    let mut t = 0;
    while t < ob {
        let x = u64::from_be_bytes(src[t..t + 8].try_into().unwrap());
        let v = if s == 0 { x } else { (x << s) | (src[t + 8] as u64 >> (8 - s)) };
        out.extend_from_slice(&v.to_be_bytes());
        t += 8;
    }
    out.truncate(start + ob);
    let spare = 4 * ob - nb;
    if spare > 0 {
        *out.last_mut().unwrap() &= 0xffu8 << (2 * spare);
    }
}

/// Appends `s`'s bases (all a/c/g/t), or their reverse complement, four
/// to a byte, the first in the top bits.
#[cfg(test)]
fn pack(s: &[u8], flip: bool, out: &mut Vec<u8>) {
    let (mut b, mut t) = (0u8, 0u32);
    let mut put = |c: u8| {
        b |= c << (6 - 2 * t);
        t += 1;
        if t == 4 {
            out.push(b);
            b = 0;
            t = 0;
        }
    };
    if flip {
        for &x in s.iter().rev() {
            put(3 - ENCODE[x as usize]);
        }
    } else {
        for &x in s {
            put(ENCODE[x as usize]);
        }
    }
    if t > 0 {
        out.push(b);
    }
}

fn push_gap(route: &mut Vec<u8>, mut g: usize) {
    while g > 0 {
        let t = g.min(MAX_GAP);
        route.extend_from_slice(&(GAP | (t - 1) as u16).to_le_bytes());
        g -= t;
    }
}

fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push(v as u8 | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn get_varint(b: &[u8], i: &mut usize) -> u64 {
    let (mut v, mut s) = (0u64, 0u32);
    loop {
        let x = b[*i];
        *i += 1;
        v |= ((x & 0x7f) as u64) << s;
        if x < 0x80 {
            return v;
        }
        s += 7;
    }
}

/// Reads `paths` in batches and cuts them into super-mers, chunk by chunk
/// on `pool`, while the next batch is read; returns the chunks, in input
/// order, and the reads and bases read.
/// Also returns the k-mers in each bin.
fn split_files<P: AsRef<Path>>(sp: &Split, p: &Params, pool: &rayon::ThreadPool, paths: &[P], read: &ReadOptions, sm: &Temp, rt: Option<&Temp>) -> Result<(Vec<Chunk>, Tally, Vec<u64>)> {
    let overlap = p.k - 1;
    let mut chunks = Vec::new();
    let mut kmers = vec![0u64; sp.bins()];
    let mut tally = Tally::default();
    let mut keep: Option<usize> = None;
    let bufs = Mutex::new(Vec::new());
    let mut take = |s: &Sequences, cut: bool| -> Result<()> {
        tally.note(s, cut, overlap);
        let mut ranges = Vec::new();
        let (mut a, mut acc) = (0usize, 0usize);
        for r in 0..s.len() {
            acc += s.get(r).len();
            if acc >= p.chunk {
                ranges.push(a..r + 1);
                a = r + 1;
                acc = 0;
            }
        }
        if a < s.len() {
            ranges.push(a..s.len());
        }
        let k0 = keep;
        let done: Vec<Chunk> = pool.install(|| {
            ranges
                .into_par_iter()
                .map(|rs| {
                    let t0 = std::time::Instant::now();
                    let c = sp.chunk(s, rs, k0, cut, sm, rt, &bufs);
                    tick(Ck::SplitChunks, t0);
                    c
                })
                .collect::<Result<_>>()
        })?;
        for mut c in done {
            for (t, &x) in kmers.iter_mut().zip(&c.kmers) {
                *t += x as u64;
            }
            c.kmers = Vec::new();
            chunks.push(c);
        }
        keep = if cut && !s.is_empty() { Some(s.get(s.len() - 1).len().min(overlap)) } else { None };
        Ok(())
    };
    read_overlapped(paths, read, p.batch, overlap, &mut take)?;
    Ok((chunks, tally, kmers))
}

/// Reads `paths` in batches of about `batch` bases on this thread and
/// hands each, and whether its last record goes on in the next, to `take`
/// on another, which works on one batch while the next is read.
fn read_overlapped<P: AsRef<Path>>(paths: &[P], read: &ReadOptions, batch: usize, overlap: usize, take: &mut (dyn FnMut(&Sequences, bool) -> Result<()> + Send)) -> Result<()> {
    std::thread::scope(|sc| {
        let (btx, brx) = std::sync::mpsc::sync_channel::<(Sequences, bool)>(0);
        let (ftx, frx) = std::sync::mpsc::sync_channel::<Sequences>(1);
        // the memory the reader fills while the first batch is taken
        let _ = ftx.send(Sequences::new());
        let worker = sc.spawn(move || -> Result<()> {
            let mut t = std::time::Instant::now();
            while let Ok((s, cut)) = brx.recv() {
                t = tick(Ck::SplitWait, t);
                take(&s, cut)?;
                t = tick(Ck::SplitTake, t);
                let _ = ftx.try_send(s);
            }
            Ok(())
        });
        let to = &btx;
        let mut sink = move |s: Sequences, cut: bool| -> anyhow::Result<Sequences> {
            to.send((s, cut)).map_err(|_| anyhow::anyhow!("stopped"))?;
            let t0 = std::time::Instant::now();
            let r = frx.recv().map_err(|_| anyhow::anyhow!("stopped"));
            tick(Ck::ReadWait, t0);
            r
        };
        let res = Sequences::read_files_batched(paths, read, &mut Batcher { target: batch, then: batch, overlap, sink: &mut sink, handed: 0 });
        drop(sink);
        let res = res.map(|last| {
            let _ = btx.send((last, false));
        });
        drop(btx);
        let taken = worker.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
        // the worker's own error first (the reader only sees it stop)
        taken?;
        res?;
        Ok(())
    })
}

// ---------------------------------------------------------------------
// 2. bins

/// Where a bin's fragments are: from `off` in the fragment file, `lens[c]`
/// bytes for chunk `c`.
#[derive(Default)]
struct Frags {
    off: u64,
    lens: Vec<u32>,
}

/// A k-mer of a distinct super-mer: its slot (position among the distinct
/// super-mers' k-mers) and its super-mer's occurrences.
#[derive(Clone, Copy, Default)]
struct Pair<C> {
    x: C,
    slot: u32,
    w: u32,
}

/// One thread's memory for a bin, kept from bin to bin.
struct Scratch<C> {
    /// equal super-mers: (top 32 bits of hash, id + 1), 0 empty
    table: Vec<u64>,
    hashes: Vec<u64>,
    /// the distinct super-mers' records (their orientation bit clear), at `uoff`
    arena: Vec<u8>,
    uoff: Vec<u32>,
    weight: Vec<u32>,
    /// bit 0: an occurrence as stored, bit 1: one reversed
    orient: Vec<u8>,
    /// each occurrence: id, reversed in the top bit
    occ: Vec<u32>,
    /// occurrences up to the end of each chunk
    occ_ends: Vec<u32>,
    /// each distinct super-mer's first slot (and the end)
    first: Vec<u32>,
    xs: Vec<C>,
    pairs: Vec<Pair<C>>,
    prof: Vec<u16>,
    enc: Vec<u8>,
    /// each distinct super-mer's encoded profile in `enc` (offset, length),
    /// as stored and reversed
    encs: Vec<[(u32, u8); 2]>,
    rev: Vec<u16>,
    frag: Vec<u8>,
    hist: Vec<u64>,
    clipped: u64,
}

impl<C: Code> Scratch<C> {
    fn new() -> Scratch<C> {
        Scratch {
            table: Vec::new(),
            hashes: Vec::new(),
            arena: Vec::new(),
            uoff: Vec::new(),
            weight: Vec::new(),
            orient: Vec::new(),
            occ: Vec::new(),
            occ_ends: Vec::new(),
            first: Vec::new(),
            xs: Vec::new(),
            pairs: Vec::new(),
            prof: Vec::new(),
            enc: Vec::new(),
            encs: Vec::new(),
            rev: Vec::new(),
            frag: Vec::new(),
            hist: vec![0; MAX_COUNT as usize + 1],
            clipped: 0,
        }
    }

    /// Bytes in use (`cap`: held) by the vectors.
    fn bytes(&self, cap: bool) -> usize {
        fn b<T>(v: &Vec<T>, cap: bool) -> usize {
            (if cap { v.capacity() } else { v.len() }) * std::mem::size_of::<T>()
        }
        b(&self.table, cap)
            + b(&self.hashes, cap)
            + b(&self.arena, cap)
            + b(&self.uoff, cap)
            + b(&self.weight, cap)
            + b(&self.orient, cap)
            + b(&self.occ, cap)
            + b(&self.occ_ends, cap)
            + b(&self.first, cap)
            + b(&self.xs, cap)
            + b(&self.pairs, cap)
            + b(&self.prof, cap)
            + b(&self.enc, cap)
            + b(&self.encs, cap)
            + b(&self.rev, cap)
            + b(&self.frag, cap)
    }

    /// The distinct super-mers' k-mers (slots), once deduplicated.
    fn slots(&self) -> usize {
        self.uoff.iter().map(|&o| (self.arena[o as usize] & 0x7f) as usize).sum()
    }

    /// About the bytes these vectors will hold once a deduplicated bin of
    /// `ns` slots is counted and its fragments made (what they hold already,
    /// where more).
    fn projected(&self, ns: usize) -> u64 {
        fn m<T>(v: &Vec<T>, n: usize) -> usize {
            v.capacity().max(n) * std::mem::size_of::<T>()
        }
        let (nu, occ) = (self.uoff.len(), self.occ.len());
        let enc = ns + 2 * nu;
        (m(&self.table, 0)
            + m(&self.hashes, 0)
            + m(&self.arena, 0)
            + m(&self.uoff, 0)
            + m(&self.weight, 0)
            + m(&self.orient, 0)
            + m(&self.occ, 0)
            + m(&self.occ_ends, 0)
            + m(&self.first, nu + 1)
            + m(&self.xs, ns)
            + m(&self.pairs, ns)
            + m(&self.prof, ns)
            + m(&self.enc, enc)
            + m(&self.encs, nu)
            + m(&self.rev, 0)
            + m(&self.frag, occ + enc / nu.max(1) * occ)) as u64
    }

    /// Gives back the memory a bin took (all but the histogram).
    fn shrink(&mut self) {
        let hist = std::mem::take(&mut self.hist);
        let clipped = self.clipped;
        *self = Scratch::new();
        self.hist = hist;
        self.clipped = clipped;
    }

    /// Finds the distinct super-mers of a bin's records, `segs` (one per
    /// chunk, in order).
    fn dedup<'a>(&mut self, sp: &Split, segs: impl Iterator<Item = &'a [u8]>, bytes: usize) {
        let cap = (bytes / 64).next_power_of_two().max(1024);
        self.table.clear();
        self.table.resize(cap, 0);
        self.hashes.clear();
        self.arena.clear();
        self.uoff.clear();
        self.weight.clear();
        self.orient.clear();
        self.occ.clear();
        self.occ_ends.clear();
        let mut mask = cap - 1;
        for seg in segs {
            let mut i = 0;
            while i < seg.len() {
                let hdr = seg[i];
                let l = sp.rec_len((hdr & 0x7f) as usize);
                let rec = &seg[i..i + l];
                let h = record_hash(rec);
                let tag = h >> 32;
                let mut q = h as usize & mask;
                let id = loop {
                    let e = self.table[q];
                    if e == 0 {
                        let id = self.uoff.len() as u32;
                        self.table[q] = (tag << 32) | (id as u64 + 1);
                        self.hashes.push(h);
                        self.uoff.push(self.arena.len() as u32);
                        self.arena.push(hdr & 0x7f);
                        self.arena.extend_from_slice(&rec[1..]);
                        self.weight.push(0);
                        self.orient.push(0);
                        break id;
                    }
                    if e >> 32 == tag {
                        let id = (e as u32) - 1;
                        let o = self.uoff[id as usize] as usize;
                        if self.arena[o] == hdr & 0x7f && self.arena[o + 1..o + l] == rec[1..] {
                            break id;
                        }
                    }
                    q = (q + 1) & mask;
                };
                self.weight[id as usize] += 1;
                self.orient[id as usize] |= 1 << (hdr >> 7);
                self.occ.push(id | ((hdr as u32 >> 7) << 31));
                if self.uoff.len() * 2 > self.table.len() {
                    mask = self.grow();
                }
                i += l;
            }
            self.occ_ends.push(self.occ.len() as u32);
        }
    }

    /// Doubles the table of distinct super-mers; returns its mask.
    fn grow(&mut self) -> usize {
        let cap = self.table.len() * 2;
        let mask = cap - 1;
        self.table.clear();
        self.table.resize(cap, 0);
        for (id, &h) in self.hashes.iter().enumerate() {
            let mut q = h as usize & mask;
            while self.table[q] != 0 {
                q = (q + 1) & mask;
            }
            self.table[q] = ((h >> 32) << 32) | (id as u64 + 1);
        }
        mask
    }

    /// Counts the k-mers of the distinct super-mers, each weighted by its
    /// occurrences: every slot's profile value goes to `prof`, the counts
    /// to the histogram and, in order, to `keys`/`counts` if given, those
    /// at least the count given. Returns the distinct k-mers.
    fn count(&mut self, sp: &Split, mut out: Option<(&mut Sorted<C>, u16)>) -> u64 {
        let k = sp.k;
        let nu = self.uoff.len();
        self.first.clear();
        let mut slots = 0u32;
        for u in 0..nu {
            self.first.push(slots);
            slots += (self.arena[self.uoff[u] as usize] & 0x7f) as u32;
        }
        self.first.push(slots);
        let ns = slots as usize;
        if let Some((s, _)) = &mut out {
            s.reset();
        }
        // every slot's k-mer
        self.xs.clear();
        self.xs.reserve(ns);
        for u in 0..nu {
            let o = self.uoff[u] as usize;
            let n = (self.arena[o] & 0x7f) as usize;
            let xs = &mut self.xs;
            kmers_of::<C>(&self.arena[o + 1..], n + k - 1, k, |x| xs.push(x));
        }
        // into sub-buckets by their top bits, each small enough to sort in
        // cache, in order
        let kbits = 2 * k as u32;
        let sbits = (ns / 2048).next_power_of_two().trailing_zeros().min(kbits).min(16);
        let top = |x: C| if sbits == 0 { 0 } else { (x >> (kbits - sbits)).index() };
        let nsb = 1usize << sbits;
        let mut at = vec![0u32; nsb + 1];
        for &x in &self.xs {
            at[top(x) + 1] += 1;
        }
        for b in 0..nsb {
            at[b + 1] += at[b];
        }
        let bounds = at.clone();
        self.pairs.clear();
        self.pairs.resize(ns, Pair::default());
        for u in 0..nu {
            let w = self.weight[u];
            for s in self.first[u]..self.first[u + 1] {
                let x = self.xs[s as usize];
                let b = top(x);
                self.pairs[at[b] as usize] = Pair { x, slot: s, w };
                at[b] += 1;
            }
        }
        self.prof.clear();
        self.prof.resize(ns, 0);
        let mut distinct = 0u64;
        for b in 0..nsb {
            let sl = &mut self.pairs[bounds[b] as usize..bounds[b + 1] as usize];
            sl.sort_unstable_by_key(|p| p.x);
            let mut a = 0;
            while a < sl.len() {
                let x = sl[a].x;
                let (mut e, mut n) = (a, 0u64);
                while e < sl.len() && sl[e].x == x {
                    n += sl[e].w as u64;
                    e += 1;
                }
                let c = n.min(MAX_COUNT as u64) as u16;
                for p in &sl[a..e] {
                    self.prof[p.slot as usize] = c;
                }
                self.hist[c as usize] += 1;
                distinct += 1;
                if c == MAX_COUNT {
                    self.clipped += n;
                    // its true count, if the table keeps it
                    if let Some((s, least)) = &mut out
                        && c >= *least
                    {
                        s.over.push((x.to_u128(), n));
                    }
                }
                if let Some((s, least)) = &mut out {
                    if c >= *least {
                        s.keys.push(x);
                        s.counts.push(c);
                    } else {
                        s.dropped[(x >> (kbits - 8)).index()] += 1;
                    }
                }
                a = e;
            }
        }
        distinct
    }

    /// Encodes each distinct super-mer's profile, as stored and reversed
    /// as its occurrences need, then appends every occurrence's (its
    /// fragment: length byte, then the encoding) to `frag`; returns the
    /// fragments' bytes for each chunk.
    fn fragments(&mut self) -> Vec<u32> {
        let nu = self.uoff.len();
        self.enc.clear();
        self.encs.clear();
        for u in 0..nu {
            let v = &self.prof[self.first[u] as usize..self.first[u + 1] as usize];
            let mut e = [(0u32, 0u8); 2];
            if self.orient[u] & 1 != 0 {
                let o = self.enc.len();
                encode_profile(v, &mut self.enc);
                e[0] = (o as u32, (self.enc.len() - o) as u8);
            }
            if self.orient[u] & 2 != 0 {
                self.rev.clear();
                self.rev.extend(v.iter().rev());
                let o = self.enc.len();
                encode_profile(&self.rev, &mut self.enc);
                e[1] = (o as u32, (self.enc.len() - o) as u8);
            }
            self.encs.push(e);
        }
        self.frag.clear();
        let mut lens = Vec::with_capacity(self.occ_ends.len());
        let mut i = 0usize;
        for &end in &self.occ_ends {
            let f0 = self.frag.len();
            for &o in &self.occ[i..end as usize] {
                let (off, len) = self.encs[(o & 0x7fff_ffff) as usize][(o >> 31) as usize];
                self.frag.push(len);
                self.frag.extend_from_slice(&self.enc[off as usize..off as usize + len as usize]);
            }
            lens.push((self.frag.len() - f0) as u32);
            i = end as usize;
        }
        lens
    }
}

/// Bits of the windows the table is merged in: 4096 of them, or every
/// k-mer for k < 6.
fn window_bits(k: usize) -> u32 {
    (2 * k as u32).min(12)
}

/// Calls `f` with the canonical k-mers of `nb` bases packed four to a byte.
#[inline]
fn kmers_of<C: Code>(packed: &[u8], nb: usize, k: usize, mut f: impl FnMut(C)) {
    let mask = C::mask(k);
    let shift = 2 * (k as u32 - 1);
    let (mut fwd, mut rev) = (C::default(), C::default());
    for q in 0..nb {
        let c = ((packed[q >> 2] >> (6 - 2 * (q & 3))) & 3) as u64;
        fwd = ((fwd << 2) | C::from_u64(c)) & mask;
        rev = (rev >> 2) | (C::from_u64(3 - c) << shift);
        if q + 1 >= k {
            f(fwd.min(rev));
        }
    }
}

/// A group's memory for its threads' work, in `n` shares of `big` bytes.
/// A scratch holds the shares its memory needs, and keeps its memory
/// between bins until the shares are wanted: a bin that will need more
/// than its scratch holds takes free shares, else those of idle scratches
/// (their memory given back, the biggest first), else waits for running
/// bins to finish; with no other bin running it goes ahead anyway.
struct Gate {
    st: Mutex<GateState>,
    cv: Condvar,
    n: usize,
    big: u64,
}

struct GateState {
    used: usize,
    running: usize,
}

impl Gate {
    /// Takes shares until the caller holds `want` (it holds `*held`), and
    /// gives back idle scratches' memory while more than `n` are held.
    fn take<C: Code>(&self, held: &mut usize, want: usize, pool: &Mutex<Vec<Scratch<C>>>) {
        let mut st = self.st.lock().unwrap();
        loop {
            if st.used > self.n || (*held < want && st.used == self.n) {
                // the biggest idle scratch's memory
                let freed = {
                    let mut pool = pool.lock().unwrap();
                    match pool.iter_mut().filter(|sc| sc.bytes(true) > 0).max_by_key(|sc| sc.bytes(true)) {
                        Some(sc) => {
                            let s = self.shares(sc.bytes(true) as u64);
                            sc.shrink();
                            s
                        }
                        None => 0,
                    }
                };
                if freed > 0 {
                    st.used -= freed;
                    continue;
                }
            }
            if *held >= want {
                break;
            }
            let free = self.n.saturating_sub(st.used);
            if free > 0 {
                let t = free.min(want - *held);
                st.used += t;
                *held += t;
                continue;
            }
            if st.running <= 1 {
                st.used += want - *held;
                *held = want;
                break;
            }
            st.running -= 1;
            st = self.cv.wait(st).unwrap();
            st.running += 1;
        }
    }

    /// The shares `bytes` take (none for none).
    fn shares(&self, bytes: u64) -> usize {
        bytes.div_ceil(self.big.max(1)) as usize
    }
}

/// The bins' counting: bins in groups, as many as the memory allows.
struct Bins<'a, C> {
    sp: &'a Split,
    chunks: &'a [Chunk],
    /// every bin's bytes, and the mean, and its k-mers
    bytes: Vec<u64>,
    kmers: Vec<u64>,
    /// time reading the groups' super-mers (for MMKT_TIMING)
    read_ns: AtomicU64,
    /// the most a thread's memory for a bin has been, per byte of its
    /// super-mers, in thousandths (0 until a bin has been done)
    sigma: AtomicU64,
    mean: u64,
    scratch: Mutex<Vec<Scratch<C>>>,
    /// the super-mers' bytes counted, for the run log's progress line
    progress: Option<crate::runlog::Progress>,
}

/// A bin's counts, in order, for the table, and where each window of
/// them starts (and the end).
struct Sorted<C> {
    keys: Vec<C>,
    counts: Vec<u16>,
    bounds: Vec<u32>,
    /// distinct k-mers, those under the table's least count too
    distinct: u64,
    /// those under it, by first byte (the table's parts are split by all)
    dropped: Vec<u64>,
    /// the k-mers kept at [`MAX_COUNT`] (codes), with their true counts
    over: Vec<(u128, u64)>,
}

impl<C: Code> Sorted<C> {
    fn new() -> Sorted<C> {
        Sorted { keys: Vec::new(), counts: Vec::new(), bounds: Vec::new(), distinct: 0, dropped: vec![0; 256], over: Vec::new() }
    }

    /// Emptied, keeping its memory for the next bin (every group's vectors
    /// fresh and grown a step at a time were about a third of the bins'
    /// page faults). Not sized for the bin's slots: those are k-mers with
    /// their repeats, and the heap grew from the room left over.
    fn reset(&mut self) {
        self.keys.clear();
        self.counts.clear();
        self.bounds.clear();
        self.distinct = 0;
        self.dropped.iter_mut().for_each(|d| *d = 0);
        self.over.clear();
    }

    /// Notes where the windows of `tb` bits start, the counts all in.
    fn index(&mut self, k: usize, tb: u32) {
        let sh = 2 * k as u32 - tb;
        let nw = 1usize << tb;
        self.bounds.clear();
        self.bounds.reserve(nw + 1);
        for (i, &x) in self.keys.iter().enumerate() {
            let w = (x >> sh).index();
            while self.bounds.len() <= w {
                self.bounds.push(i as u32);
            }
        }
        self.bounds.resize(nw + 1, self.keys.len() as u32);
    }
}

impl<'a, C: Code> Bins<'a, C> {
    fn new(sp: &'a Split, chunks: &'a [Chunk], kmers: Vec<u64>) -> Bins<'a, C> {
        let mut bytes = vec![0u64; sp.bins()];
        for c in chunks {
            for (b, &l) in bytes.iter_mut().zip(&c.lens) {
                *b += l as u64;
            }
        }
        let mean = bytes.iter().sum::<u64>() / bytes.len() as u64;
        Bins { sp, chunks, bytes, kmers, mean, scratch: Mutex::new(Vec::new()), read_ns: AtomicU64::new(0), sigma: AtomicU64::new(0), progress: None }
    }

    /// Counts every bin, writing the fragments to `fr` and the counts to
    /// `table` if given; returns the histogram and where each bin's
    /// fragments are.
    fn count(&mut self, p: &Params, sm: &Temp, fr: Option<&Temp>, prefix: &Path, mut table: Option<&mut TableOut<C>>) -> Result<(Histogram, Vec<Frags>)> {
        let nb = self.sp.bins();
        let mut frags: Vec<Frags> = (0..nb).map(|_| Frags::default()).collect();
        // a group's super-mers, its counts for the table (two copies at
        // most, `per` bytes a k-mer) and the memory of the threads working
        // on its biggest bins take about 3/4 of the memory. Its counts are
        // guessed from its k-mers (every one distinct) until a group has
        // been counted, then from its super-mers' bytes, `rho` times as
        // many as the most seen so far, with a quarter to spare; a thread's
        // memory likewise ([`Bins::scratch_for`])
        let budget = (p.memory as f64 * 0.75) as u64;
        let per = if table.is_some() { 2 * (C::BYTES as u64 + 2) } else { 0 };
        let threads = rayon::current_num_threads() as u64;
        let mut rho: Option<f64> = None;
        let held = |raw: u64, kmers: u64, rho: Option<f64>| -> u64 {
            let worst = kmers * per;
            rho.map_or(worst, |r| ((r * raw as f64) as u64).min(worst))
        };
        let (mut b0, mut groups) = (0, 0);
        let (start, mut table_s) = (std::time::Instant::now(), 0f64);
        // MMKT_RSS_GROUPS: each group's plan against its peak (the peak is
        // reset at each group, so the process's own peak is lost)
        let rss = std::env::var_os("MMKT_RSS_GROUPS").is_some();
        let hwm = || -> f64 {
            let st = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
            st.lines().find(|l| l.starts_with("VmHWM:")).and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok()).unwrap_or(0.0) / 1048576.0
        };
        let reset = || {
            let _ = std::fs::write("/proc/self/clear_refs", "5");
        };
        // bins' counts' vectors the table has written, for the next bins
        let spare = table.as_ref().map(|t| t.spare_sorted.clone()).unwrap_or_default();
        // the groups' super-mers, read into the same pages each time (the
        // plan has a group's super-mers until its counts are in runs)
        let mut gbuf = crate::util::Buf::<u8>::zeroed(0);
        self.progress = Some(crate::runlog::Progress::new("counting super-mers", Some(self.bytes.iter().sum()), crate::runlog::Unit::Bytes));
        while b0 < nb {
            groups += 1;
            // (less the last group's runs' buffers)
            let budget = budget.saturating_sub(table.as_ref().map_or(0, |t| t.pending()));
            let mut b1 = b0 + 1;
            let (mut raw, mut kmers) = (self.bytes[b0], self.kmers[b0]);
            let mut big = self.scratch_for(b0);
            while b1 < nb {
                let (r, x) = (raw + self.bytes[b1], kmers + self.kmers[b1]);
                let g = big.max(self.scratch_for(b1));
                if r + held(r, x, rho) + threads.min((b1 + 1 - b0) as u64) * g > budget {
                    break;
                }
                (raw, kmers, big) = (r, x, g);
                b1 += 1;
            }
            // the heap's free memory goes back (glibc keeps it resident, and
            // the bins' biggest vectors, mapped on their own, cannot use it);
            // the scratches' memory goes back as the group needs it ([`Gate`])
            let t0 = std::time::Instant::now();
            crate::util::trim_heap();
            tick(Ck::Trim, t0);
            let sum = raw;
            let whole = b0 == 0 && b1 == nb;
            if rss {
                reset();
            }
            // (as many spares as bins, the biggest: each bin takes one)
            {
                let mut sp = spare.lock().unwrap();
                if sp.len() > b1 - b0 {
                    sp.sort_unstable_by_key(|s| std::cmp::Reverse(s.keys.capacity()));
                    sp.truncate(b1 - b0);
                }
            }
            let sorted = self.group(b0..b1, big, sm, fr, &mut frags[b0..b1], table.as_ref().map(|t| t.min_count), &spare, &mut gbuf)?;
            // (those this group's bins did not take)
            spare.lock().unwrap().clear();
            let g = |b: u64| b as f64 / (1u64 << 30) as f64;
            if rss {
                let sc = self.scratch.get_mut().unwrap();
                let (cap, len): (u64, u64) = sc.iter().map(|s| (s.bytes(true) as u64, s.bytes(false) as u64)).fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
                let held_now: u64 = sorted.iter().map(|s| (s.keys.capacity() * C::BYTES + s.counts.capacity() * 2 + s.bounds.capacity() * 4) as u64).sum();
                let n = threads.min((b1 - b0) as u64);
                eprintln!(
                    "  @group {groups} bins {b0}..{b1} plan raw {:.3} held {:.3} {n}x{:.3} = {:.3} of {:.3}; hwm {:.3} sorted {:.3} scratch {} cap {:.3} len {:.3} sigma {} rho {:.2} | {}",
                    g(raw),
                    g(held(raw, kmers, rho)),
                    g(big),
                    g(raw + held(raw, kmers, rho) + n * big),
                    g(budget),
                    hwm(),
                    g(held_now),
                    sc.len(),
                    g(cap),
                    g(len),
                    self.sigma.load(Relaxed),
                    rho.unwrap_or(-1.0),
                    crate::util::mem_parts()
                );
                reset();
            }
            if let Some(t) = table.as_deref_mut() {
                // (the counts are copied in window order before the bins' go)
                let held: u64 = sorted.iter().map(|s| s.keys.len() as u64 * per).sum();
                if sum > 0 {
                    let r = 1.25 * held as f64 / sum as f64;
                    rho = Some(rho.map_or(r, |x| x.max(r)));
                }
                let t0 = std::time::Instant::now();
                t.add_group(sorted, whole, prefix)?;
                table_s += t0.elapsed().as_secs_f64();
                if rss {
                    eprintln!("  @group {groups} add_group hwm {:.3} | {}", hwm(), crate::util::mem_parts());
                }
            }
            b0 = b1;
        }
        if let Some(p) = self.progress.take() {
            p.finish();
        }
        crate::runlog::detail!("super-mers counted in {groups} groups of {nb} bins, the largest bin {:.1} MB", self.bytes.iter().max().copied().unwrap_or(0) as f64 / 1e6);
        if std::env::var_os("MMKT_TIMING").is_some() {
            let read = self.read_ns.load(Relaxed) as f64 / 1e9;
            let all = start.elapsed().as_secs_f64();
            let big = self.bytes.iter().max().copied().unwrap_or(0);
            eprintln!("  @bins groups {groups} read {read:.1} bins {:.1} table {table_s:.1} s; largest bin {:.1} MB, mean {:.1}", all - read - table_s, big as f64 / 1e6, self.mean as f64 / 1e6);
        }
        let mut unique = vec![0u64; MAX_COUNT as usize + 1];
        let mut clipped = 0u64;
        for s in self.scratch.get_mut().unwrap().iter() {
            for (u, h) in unique.iter_mut().zip(&s.hist) {
                *u += h;
            }
            clipped += s.clipped;
        }
        Ok((Histogram::from_unique(self.sp.k, &unique, clipped), frags))
    }

    /// About the memory a thread takes for bin `b`: the most seen per byte
    /// of super-mers, with a quarter to spare, but no more than with every
    /// k-mer distinct and every super-mer of one k-mer.
    fn scratch_for(&self, b: usize) -> u64 {
        let (raw, kmers) = (self.bytes[b], self.kmers[b]);
        let recs = raw / (1 + self.sp.k as u64 / 4);
        let worst = 2 * raw + (C::BYTES + std::mem::size_of::<Pair<C>>() + 10) as u64 * kmers + 80 * recs;
        match self.sigma.load(Relaxed) {
            0 => worst,
            s => (raw * s * 5 / 4000).min(worst),
        }
    }

    /// Reads bins `bs`' super-mers and counts them, a bin a thread.
    /// With `sorted` (the table's least count), also returns the bins'
    /// counts in order.
    #[allow(clippy::too_many_arguments)]
    fn group(&self, bs: Range<usize>, big: u64, sm: &Temp, fr: Option<&Temp>, frags: &mut [Frags], sorted: Option<u16>, spare: &Mutex<Vec<Sorted<C>>>, gbuf: &mut crate::util::Buf<u8>) -> Result<Vec<Sorted<C>>> {
        let (b0, b1) = (bs.start, bs.end);
        let nb = b1 - b0;
        let nc = self.chunks.len();
        // each chunk's slice of the group, and each bin's place in it
        let mut offs = vec![0u32; nc * nb];
        let mut src = Vec::with_capacity(nc);
        let mut base = Vec::with_capacity(nc);
        let mut total = 0usize;
        for (c, ch) in self.chunks.iter().enumerate() {
            let pre: u64 = ch.lens[..b0].iter().map(|&x| x as u64).sum();
            let mut acc = 0u32;
            for b in b0..b1 {
                offs[c * nb + b - b0] = acc;
                acc += ch.lens[b];
            }
            src.push((ch.sm_off + pre, acc as usize));
            base.push(total);
            total += acc as usize;
        }
        let t0 = std::time::Instant::now();
        // the last group's buffer if it is big enough, its pages past this
        // group's given back (fresh pages for every group were a tenth of
        // the bins' page faults)
        if gbuf.len() < total {
            // (the old one unmapped first)
            *gbuf = crate::util::Buf::zeroed(0);
            *gbuf = crate::util::Buf::zeroed(total);
        } else {
            let n = gbuf.len();
            gbuf.release(std::slice::from_ref(&(total..n)));
        }
        let buf = &mut gbuf[..total];
        {
            let mut rest = &mut buf[..];
            let mut jobs = Vec::with_capacity(nc);
            for &(off, len) in &src {
                let (a, r) = rest.split_at_mut(len);
                jobs.push((off, a));
                rest = r;
            }
            jobs.into_par_iter().with_max_len(1).try_for_each(|(off, a)| sm.read(off, a))?;
        }
        self.read_ns.fetch_add(t0.elapsed().as_nanos() as u64, Relaxed);
        let binlog = std::env::var_os("MMKT_BINLOG").is_some();
        let n = rayon::current_num_threads().min(nb);
        let mut gate = Gate { st: Mutex::new(GateState { used: 0, running: 0 }), cv: Condvar::new(), n, big };
        gate.st.get_mut().unwrap().used = self.scratch.lock().unwrap().iter().map(|sc| gate.shares(sc.bytes(true) as u64)).sum();
        let buf = &*buf;
        // the largest bins first, so that no thread is left with one at the end
        let mut order: Vec<usize> = (b0..b1).collect();
        order.sort_by_key(|&b| std::cmp::Reverse(self.bytes[b]));
        let tpar = std::time::Instant::now();
        let done: Vec<(usize, Frags, Option<Sorted<C>>)> = order
            .into_par_iter()
            .with_max_len(1)
            .map(|b| -> Result<(usize, Frags, Option<Sorted<C>>)> {
                let tb = std::time::Instant::now();
                // the idle scratch holding the most memory
                let mut sc = {
                    let mut pool = self.scratch.lock().unwrap();
                    let i = (0..pool.len()).max_by_key(|&i| pool[i].bytes(true));
                    i.map(|i| pool.swap_remove(i)).unwrap_or_else(Scratch::new)
                };
                let mut held = gate.shares(sc.bytes(true) as u64);
                gate.st.lock().unwrap().running += 1;
                let tg = std::time::Instant::now();
                gate.take(&mut held, 1, &self.scratch);
                let mut gated = tg.elapsed();
                let td = std::time::Instant::now();
                let segs = (0..nc).map(|c| {
                    let o = base[c] + offs[c * nb + b - b0] as usize;
                    &buf[o..o + self.chunks[c].lens[b] as usize]
                });
                sc.dedup(self.sp, segs, self.bytes[b] as usize);
                let tg = tick(Ck::BinsDedup, td);
                let want = gate.shares(sc.projected(sc.slots())).max(1);
                gate.take(&mut held, want, &self.scratch);
                gated += tg.elapsed();
                let mut s = sorted.map(|_| spare_sorted(spare));
                let distinct = sc.count(self.sp, s.as_mut().map(|s| (s, sorted.unwrap_or(1).max(1))));
                if let Some(s) = &mut s {
                    s.distinct = distinct;
                    s.index(self.sp.k, window_bits(self.sp.k));
                }
                let (off, lens) = match fr {
                    Some(fr) => {
                        let lens = sc.fragments();
                        (fr.append(&sc.frag)?, lens)
                    }
                    None => (0, Vec::new()),
                };
                if binlog {
                    eprintln!("  @bin {b} raw {} kmers {} occ {} uniq {} slots {} used {} cap {}", self.bytes[b], self.kmers[b], sc.occ.len(), sc.uoff.len(), sc.xs.len().max(sc.pairs.len()), sc.bytes(false), sc.bytes(true));
                }
                let ratio = (sc.bytes(false) as u64 * 1000) / self.bytes[b].max(1);
                self.sigma.fetch_max(ratio, Relaxed);
                if let Some(p) = &self.progress {
                    p.add(self.bytes[b]);
                }
                // the scratch keeps its memory, and the shares it needs
                let keep = gate.shares(sc.bytes(true) as u64);
                self.scratch.lock().unwrap().push(sc);
                {
                    let mut st = gate.st.lock().unwrap();
                    st.used = st.used + keep - held;
                    st.running -= 1;
                }
                gate.cv.notify_all();
                CLOCKS[Ck::GateWait as usize].fetch_add(gated.as_nanos() as u64, Relaxed);
                CLOCKS[Ck::BinsBusy as usize].fetch_add((tb.elapsed() - gated).as_nanos() as u64, Relaxed);
                Ok((b, Frags { off, lens }, s))
            })
            .collect::<Result<_>>()?;
        tick(Ck::BinsPar, tpar);
        let mut out: Vec<Option<Sorted<C>>> = (0..nb).map(|_| None).collect();
        for (b, f, s) in done {
            frags[b - b0] = f;
            out[b - b0] = s;
        }
        Ok(out.into_iter().flatten().collect())
    }
}

// ---------------------------------------------------------------------
// the table

/// The table, merged from the groups' sorted counts: directly if there is
/// one group, else through runs on disk.
struct TableOut<C> {
    k: usize,
    min_count: u16,
    parts: usize,
    /// window bits: a window is the k-mers with the same top `tb` bits
    tb: u32,
    /// where the runs go, made when a second group comes
    temp: PathBuf,
    /// the memory the final merge may take
    memory: usize,
    runs: Option<Temp>,
    /// where each group's windows start in `runs` (and its end)
    groups: Vec<Vec<u64>>,
    /// distinct k-mers so far (those under `min_count` too), and those
    /// under it by first byte
    n: u64,
    dropped: [u64; 256],
    direct: bool,
    /// the thread writing the runs, which takes a group's while the next
    /// is counted
    writer: Option<RunWriter>,
    /// bytes of runs' buffers held by the writer, or written and not yet
    /// taken back
    pending: u64,
    /// the last group's bins' counts' vectors, once in runs, for the next
    /// group's bins
    spare_sorted: std::sync::Arc<Mutex<Vec<Sorted<C>>>>,
    /// the true counts of the k-mers kept at [`MAX_COUNT`], from the groups
    /// so far (codes, in no order), for the side file
    over: Vec<(u128, u64)>,
}

/// A group's runs, where they go and their pieces in order.
type RunBatch = (u64, Vec<Vec<u8>>);

/// Empties `v`, with room for `n` items: if it has less, in an allocation
/// of just that, the old freed first (a vector grown a step at a time
/// leaves the steps' blocks resident in glibc's heaps).
/// Says if it had to.
fn room<T>(v: &mut Vec<T>, n: usize) -> bool {
    v.clear();
    let less = v.capacity() < n;
    if less {
        *v = Vec::new();
        v.reserve_exact(n);
    }
    less
}

/// Appends the run entries of k-mers `ks` with counts `cs`: the k-mer's
/// low `kb` bytes, big-endian, then the count, little-endian.
fn put_entries<C: Code>(ks: &[C], cs: &[u16], kb: usize, out: &mut Vec<u8>) {
    let eb = kb + 2;
    out.reserve(ks.len() * eb + C::BYTES);
    // the k-mer's low kb bytes to the top of a code
    let sh = 8 * (C::BYTES - kb) as u32;
    // SAFETY: ks.len() entries of eb bytes are written after the length,
    // each by a store of a whole code that may run up to C::BYTES bytes
    // past it: within the reserved ks.len() * eb + C::BYTES.
    unsafe {
        let p0 = out.as_mut_ptr().add(out.len());
        let mut p = p0;
        for (&x, &c) in ks.iter().zip(cs) {
            (x << sh).store_be(p);
            (p.add(kb) as *mut [u8; 2]).write_unaligned(c.to_le_bytes());
            p = p.add(eb);
        }
        out.set_len(out.len() + ks.len() * eb);
    }
}

/// A thread's buffers for merging the runs of a range of windows, each
/// mapped on its own: the runs' bytes, their k-mers and counts, and room
/// to sort a window.
struct FinBufs<C: Copy> {
    raw: crate::util::Buf<u8>,
    ks: crate::util::Buf<C>,
    cs: crate::util::Buf<u16>,
    buf: crate::util::Buf<C>,
    tmp: crate::util::Buf<C>,
}

impl<C: Code> FinBufs<C> {
    /// For a range of `n` entries at most (of `kb` bytes of k-mer in a run).
    fn new(n: usize, kb: usize, sort: bool) -> FinBufs<C> {
        use crate::util::Buf;
        let s = if sort { n } else { 0 };
        FinBufs { raw: Buf::zeroed(n * (kb + 2)), ks: Buf::zeroed(n), cs: Buf::zeroed(n), buf: Buf::zeroed(s), tmp: Buf::zeroed(s) }
    }
}

struct RunWriter {
    tx: std::sync::mpsc::SyncSender<RunBatch>,
    back: Mutex<std::sync::mpsc::Receiver<Vec<Vec<u8>>>>,
    thread: std::thread::JoinHandle<Result<()>>,
}

impl RunWriter {
    /// Starts a thread writing batches to `file` (a handle on `path`), one
    /// at a time, handing each batch's buffers back once written.
    fn start(file: File, path: PathBuf) -> RunWriter {
        let (tx, rx) = std::sync::mpsc::sync_channel::<RunBatch>(0);
        let (btx, back) = std::sync::mpsc::channel();
        let thread = std::thread::spawn(move || -> Result<()> {
            for (mut at, pieces) in rx {
                let t0 = std::time::Instant::now();
                for b in &pieces {
                    file.write_all_at(b, at).at(&path)?;
                    at += b.len() as u64;
                }
                let _ = btx.send(pieces);
                tick(Ck::AddWrite, t0);
            }
            Ok(())
        });
        RunWriter { tx, back: Mutex::new(back), thread }
    }

    /// The buffers of the batches written since last asked.
    fn written(&self) -> Vec<Vec<u8>> {
        self.back.lock().unwrap().try_iter().flatten().collect()
    }

    /// Hands a batch over once the one before is written; an error if the
    /// thread stopped on one.
    fn send(&mut self, batch: RunBatch) -> Result<()> {
        if self.tx.send(batch).is_err() {
            // (the thread's error)
            let RunWriter { tx, thread, .. } = std::mem::replace(self, RunWriter::done());
            drop(tx);
            thread.join().unwrap_or_else(|e| std::panic::resume_unwind(e))?;
        }
        Ok(())
    }

    /// Waits for every batch to be written.
    fn finish(self) -> Result<()> {
        drop(self.tx);
        self.thread.join().unwrap_or_else(|e| std::panic::resume_unwind(e))
    }

    /// A writer that has stopped.
    fn done() -> RunWriter {
        let (tx, _) = std::sync::mpsc::sync_channel(0);
        let (_, back) = std::sync::mpsc::channel();
        RunWriter { tx, back: Mutex::new(back), thread: std::thread::spawn(|| Ok(())) }
    }
}

impl<C: Code> TableOut<C> {
    fn new(k: usize, min_count: u16, parts: usize, temp: &Path, memory: usize) -> TableOut<C> {
        let tb = window_bits(k);
        TableOut {
            k,
            min_count,
            parts,
            tb,
            temp: temp.to_path_buf(),
            memory,
            runs: None,
            groups: Vec::new(),
            n: 0,
            dropped: [0; 256],
            direct: false,
            writer: None,
            pending: 0,
            spare_sorted: Default::default(),
            over: Vec::new(),
        }
    }

    fn windows(&self) -> usize {
        1 << self.tb
    }

    /// The k-mers by first byte from those of each window (window `w` has
    /// `per_window(w)`), if each window is within a first byte.
    fn by_first_byte(&self, per_window: impl Fn(usize) -> u64) -> Option<[u64; 256]> {
        let sh = self.tb.checked_sub(8)?;
        let mut f = [0u64; 256];
        for w in 0..self.windows() {
            f[w >> sh] += per_window(w);
        }
        Some(f)
    }

    /// Bytes of runs' buffers with the writer, or written and not yet
    /// taken back.
    fn pending(&self) -> u64 {
        self.pending
    }

    /// Bytes of a k-mer in a run (its bits, big-endian).
    fn kb(&self) -> usize {
        (2 * self.k).div_ceil(8)
    }

    /// Sorts window `w`'s counts (distinct k-mers) in place: with a
    /// k-mer's bits below the window and its count in one word, by mmkt's
    /// radix sort, if they fit (k <= 62 here), else as pairs.
    fn sort_window(&self, w: usize, ks: &mut [C], cs: &mut [u16], buf: &mut Vec<C>, tmp: &mut Vec<C>) {
        if self.radix_sorted() {
            for v in [&mut *buf, &mut *tmp] {
                room(v, ks.len());
                v.resize(ks.len(), C::default());
            }
        }
        self.sort_window_in(w, ks, cs, buf, tmp);
    }

    /// Whether [`TableOut::sort_window_in`] sorts by radix (in its room).
    fn radix_sorted(&self) -> bool {
        2 * self.k as u32 - self.tb + 16 <= C::BITS
    }

    /// [`TableOut::sort_window`] with room to sort of the window's length
    /// in `buf` and `tmp` (none needed if not [`TableOut::radix_sorted`]).
    fn sort_window_in(&self, w: usize, ks: &mut [C], cs: &mut [u16], buf: &mut [C], tmp: &mut [C]) {
        let low = 2 * self.k as u32 - self.tb;
        if self.radix_sorted() {
            let lmask = !(!C::default() << low);
            for ((b, &x), &c) in buf.iter_mut().zip(ks.iter()).zip(cs.iter()) {
                *b = ((x & lmask) << 16) | C::from_u64(c as u64);
            }
            crate::radix::msd_sort(buf, tmp, low + 16);
            let top = C::from_u64(w as u64) << low;
            for ((x, c), &p) in ks.iter_mut().zip(cs.iter_mut()).zip(buf.iter()) {
                *x = top | (p >> 16);
                *c = p.to_u64() as u16;
            }
        } else {
            let mut v: Vec<(C, u16)> = ks.iter().copied().zip(cs.iter().copied()).collect();
            v.sort_unstable_by_key(|e| e.0);
            for ((x, c), e) in ks.iter_mut().zip(cs.iter_mut()).zip(v) {
                (*x, *c) = e;
            }
        }
    }

    /// Takes a group of bins' counts, sorted: with `whole` (one group)
    /// written to the table at once, else as a run, window after window
    /// (each window's k-mers in any order).
    fn add_group(&mut self, mut sorted: Vec<Sorted<C>>, whole: bool, prefix: &Path) -> Result<()> {
        let nw = self.windows();
        // where each window starts
        let mut start = vec![0usize; nw + 1];
        for s in &sorted {
            for w in 0..nw {
                start[w + 1] += (s.bounds[w + 1] - s.bounds[w]) as usize;
            }
        }
        for w in 0..nw {
            start[w + 1] += start[w];
        }
        // (the table's index is sized from all distinct k-mers, as counting
        // k-mer by k-mer does)
        let distinct: u64 = sorted.iter().map(|s| s.distinct).sum();
        self.n += distinct;
        for s in &mut sorted {
            for (t, &x) in self.dropped.iter_mut().zip(&s.dropped) {
                *t += x;
            }
            self.over.append(&mut s.over);
        }
        let t0 = std::time::Instant::now();
        let ranges = window_ranges(&start, 4 * rayon::current_num_threads());
        if whole {
            return self.add_whole(sorted, &start, &ranges, distinct, prefix, t0);
        }
        if self.runs.is_none() {
            let runs = Temp::create(&self.temp, "runs")?;
            let (file, path) = runs.handle()?;
            self.writer = Some(RunWriter::start(file, path));
            self.runs = Some(runs);
        }
        // the last group's buffers if written (fresh pages for each group's
        // runs were a fifth of the bins' page faults), else new ones
        let spare = self.writer.as_ref().unwrap().written();
        self.pending -= spare.iter().map(|b| b.capacity() as u64).sum::<u64>();
        let spare = Mutex::new(spare);
        // each range of windows' run straight from the bins' counts: a
        // window's from each bin in turn (runs are sorted when merged)
        let kb = self.kb();
        let bytes: Vec<Vec<u8>> = ranges
            .par_iter()
            .map(|r| {
                let (a, b) = (start[r.start], start[r.end]);
                // (room for put_entries' last store)
                let mut v = spare_run(&spare, (b - a) * (kb + 2) + C::BYTES);
                for w in r.clone() {
                    for s in &sorted {
                        let (lo, hi) = (s.bounds[w] as usize, s.bounds[w + 1] as usize);
                        put_entries(&s.keys[lo..hi], &s.counts[lo..hi], kb, &mut v);
                    }
                }
                v
            })
            .collect();
        drop(spare);
        // the bins' counts' vectors, for the next group's bins
        self.spare_sorted.lock().unwrap().extend(sorted);
        let t0 = tick(Ck::AddEncode, t0);
        // the windows in order, one after another, written while the next
        // group is counted
        let len: u64 = bytes.iter().map(|b| b.len() as u64).sum();
        let off = self.runs.as_ref().unwrap().reserve(len);
        self.groups.push(start.iter().map(|&x| off + (x * (kb + 2)) as u64).collect());
        self.pending += bytes.iter().map(|b| b.capacity() as u64).sum::<u64>();
        let w = self.writer.as_mut().unwrap();
        w.send((off, bytes))?;
        // (the last group's buffers, if written only now)
        let late = w.written();
        self.pending -= late.iter().map(|b| b.capacity() as u64).sum::<u64>();
        tick(Ck::AddWait, t0);
        Ok(())
    }

    /// [`TableOut::add_group`] of the only group: the bins' counts
    /// gathered window by window, each window sorted, and the table
    /// written from them at once.
    fn add_whole(&mut self, sorted: Vec<Sorted<C>>, start: &[usize], ranges: &[Range<usize>], distinct: u64, prefix: &Path, t0: std::time::Instant) -> Result<()> {
        let n = start[start.len() - 1];
        let mut ks = vec![C::default(); n];
        let mut cs = vec![0u16; n];
        {
            let (mut kr, mut cr) = (&mut ks[..], &mut cs[..]);
            let mut jobs = Vec::with_capacity(ranges.len());
            for r in ranges {
                let l = start[r.end] - start[r.start];
                let (ka, kb) = kr.split_at_mut(l);
                let (ca, cb) = cr.split_at_mut(l);
                jobs.push((r.clone(), ka, ca));
                (kr, cr) = (kb, cb);
            }
            let sorted = &sorted;
            jobs.into_par_iter().for_each_init(
                || (Vec::new(), Vec::new()),
                |(buf, tmp), (r, ka, ca)| {
                    let base = start[r.start];
                    let mut at: Vec<usize> = (r.clone()).map(|w| start[w] - base).collect();
                    for s in sorted {
                        for w in r.clone() {
                            let (lo, hi) = (s.bounds[w] as usize, s.bounds[w + 1] as usize);
                            let o = at[w - r.start];
                            ka[o..o + hi - lo].copy_from_slice(&s.keys[lo..hi]);
                            ca[o..o + hi - lo].copy_from_slice(&s.counts[lo..hi]);
                            at[w - r.start] += hi - lo;
                        }
                    }
                    for w in r.clone() {
                        let (a, b) = (start[w] - base, start[w + 1] - base);
                        self.sort_window(w, &mut ka[a..b], &mut ca[a..b], buf, tmp);
                    }
                },
            );
        }
        drop(sorted);
        let t0 = tick(Ck::AddCopy, t0);
        self.direct = true;
        let mut out = KtabStream::create(prefix, self.k, self.min_count, self.parts, distinct)?;
        out.given_also(&self.dropped);
        if let Some(f) = self.by_first_byte(|w| (start[w + 1] - start[w]) as u64) {
            out.split_now(&f)?;
        }
        let enc = out.encoder();
        let chunks: Vec<_> = ranges
            .par_iter()
            .map(|r| {
                let (a, b) = (start[r.start], start[r.end]);
                let (mut bytes, mut runs) = (Vec::new(), Vec::new());
                enc.encode(&ks[a..b], &cs[a..b], &mut bytes, &mut runs);
                (bytes, runs)
            })
            .collect();
        let t0 = tick(Ck::AddEncode, t0);
        out.append(&chunks)?;
        let entries = out.finish()?;
        crate::over::Overflow::from_pairs(self.k, std::mem::take(&mut self.over)).write_beside(prefix, self.min_count, entries)?;
        tick(Ck::AddWrite, t0);
        Ok(())
    }

    /// Writes the table from the runs (when there was more than one group):
    /// a batch of window ranges at a time, merged on the threads while a
    /// thread of its own writes the batch before. Returns the thread
    /// closing the runs' file.
    fn finish(mut self, prefix: &Path) -> Result<Option<std::thread::JoinHandle<()>>> {
        if self.direct {
            return Ok(None);
        }
        let Some(runs) = &self.runs else { return Ok(None) };
        // every run written
        let t0 = std::time::Instant::now();
        if let Some(w) = self.writer.take() {
            w.finish()?;
        }
        *self.spare_sorted.lock().unwrap() = Vec::new();
        let t0 = tick(Ck::AddWait, t0);
        // (the last runs, freed once written, go back: the merge's buffers
        // are mapped on their own and would not use their room)
        crate::util::trim_heap();
        tick(Ck::Trim, t0);
        let mut out = KtabStream::create(prefix, self.k, self.min_count, self.parts, self.n)?;
        out.given_also(&self.dropped);
        let enc = out.encoder();
        let (kb, nw) = (self.kb(), self.windows());
        let eb = (kb + 2) as u64;
        // windows a batch, about the same entries in each
        let total: Vec<usize> = (0..=nw).map(|w| self.groups.iter().map(|g| ((g[w] - g[0]) / eb) as usize).sum()).collect();
        if let Some(f) = self.by_first_byte(|w| (total[w + 1] - total[w]) as u64) {
            out.split_now(&f)?;
        }
        // a thread's range takes, an entry, its bytes read and written
        // (and written again while the next batch is merged), the k-mer
        // and count, and twice the k-mer to sort: all threads' within
        // about 70% of the memory
        let threads = rayon::current_num_threads();
        let per = 3 * (kb + 2) + 3 * C::BYTES + 2;
        let most = ((self.memory as f64 * 0.7) as usize / (threads * per)).max(1);
        // (ranges of `most` entries at most, but for a window bigger alone,
        // so that a thread's kept buffers take nearly every range)
        let ranges = window_ranges_within(&total, most.min(total[nw].div_ceil(16 * threads)).max(1));
        // the threads' buffers and the batches' bytes, once written, are
        // kept for the next batch (a fresh page costs a fault, and a batch
        // takes about as much as the one before)
        let pool: Mutex<Vec<FinBufs<C>>> = Mutex::new(Vec::new());
        let most_bytes = most * enc.entry_bytes() + 2 * C::BYTES;
        let rss = std::env::var_os("MMKT_RSS").is_some();
        let spare: Mutex<Vec<Vec<u8>>> = Mutex::new(Vec::new());
        let out = std::thread::scope(|sc| -> Result<KtabStream> {
            let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<crate::fastk::ktab::Chunk>>(0);
            let spare = &spare;
            let writer = sc.spawn(move || -> Result<KtabStream> {
                for chunks in rx {
                    let t0 = std::time::Instant::now();
                    out.append(&chunks)?;
                    // (only the vectors of the planned size are kept)
                    spare.lock().unwrap().extend(chunks.into_iter().map(|(b, _)| b).filter(|b| b.capacity() == most_bytes));
                    tick(Ck::FinAppend, t0);
                }
                Ok(out)
            });
            let merged = (|| -> Result<()> {
                for rs in ranges.chunks(threads) {
                    let t0 = std::time::Instant::now();
                    let chunks: Vec<_> = rs
                        .par_iter()
                        .map(|r| -> Result<_> {
                            // (a range within a thread's plan takes its kept
                            // buffers; a bigger one, from a big window, its own)
                            let n = total[r.end] - total[r.start];
                            let kept = n <= most;
                            let sort = self.radix_sorted();
                            let mut fb = match kept {
                                true => pool.lock().unwrap().pop().unwrap_or_else(|| FinBufs::new(most, kb, sort)),
                                false => FinBufs::new(n, kb, sort),
                            };
                            let FinBufs { raw, ks, cs, buf, tmp } = &mut fb;
                            // each group's windows `r`, read at once
                            let mut parts = Vec::with_capacity(self.groups.len());
                            let mut at = 0usize;
                            for g in &self.groups {
                                let l = (g[r.end] - g[r.start]) as usize;
                                runs.read(g[r.start], &mut raw[at..at + l])?;
                                parts.push(at);
                                at += l;
                            }
                            let mut t = [0u8; 16];
                            let mut i = 0;
                            for w in r.clone() {
                                let a = i;
                                for (g, &p) in self.groups.iter().zip(&parts) {
                                    let (lo, hi) = ((g[w] - g[r.start]) as usize, (g[w + 1] - g[r.start]) as usize);
                                    for e in raw[p + lo..p + hi].chunks_exact(kb + 2) {
                                        t[C::BYTES - kb..C::BYTES].copy_from_slice(&e[..kb]);
                                        // SAFETY: t holds 16 bytes, at least C::BYTES
                                        ks[i] = unsafe { C::load_be(t.as_ptr()) };
                                        cs[i] = u16::from_le_bytes([e[kb], e[kb + 1]]);
                                        i += 1;
                                    }
                                }
                                let m = if sort { i - a } else { 0 };
                                self.sort_window_in(w, &mut ks[a..i], &mut cs[a..i], &mut buf[..m], &mut tmp[..m]);
                            }
                            let need = n * enc.entry_bytes() + 2 * C::BYTES;
                            let mut bytes = match need <= most_bytes {
                                true => spare.lock().unwrap().pop().unwrap_or_else(|| Vec::with_capacity(most_bytes)),
                                false => Vec::with_capacity(need),
                            };
                            bytes.clear();
                            let mut rs = Vec::new();
                            enc.encode(&ks[..n], &cs[..n], &mut bytes, &mut rs);
                            if kept {
                                let mut p = pool.lock().unwrap();
                                if p.len() < threads {
                                    p.push(fb);
                                }
                            }
                            Ok((bytes, rs))
                        })
                        .collect::<Result<_>>()?;
                    let t0 = tick(Ck::FinCompute, t0);
                    if rss {
                        let mib = |b: usize| b as f64 / (1u64 << 20) as f64;
                        let fb: usize = pool.lock().unwrap().iter().map(|f| f.raw.len() + (f.ks.len() + f.buf.len() + f.tmp.len()) * C::BYTES + f.cs.len() * 2).sum();
                        let sp: usize = spare.lock().unwrap().iter().map(|b| b.capacity()).sum();
                        let now: usize = chunks.iter().map(|(b, _)| b.capacity()).sum();
                        let n: usize = rs.iter().map(|r| total[r.end] - total[r.start]).sum();
                        eprintln!("  @fin entries {n} pool {:.0} spare {:.0} batch {:.0} MiB | {}", mib(fb), mib(sp), mib(now), crate::util::mem_parts());
                    }
                    // (the writer stopped on an error, which its join gives)
                    let sent = tx.send(chunks);
                    tick(Ck::FinWait, t0);
                    if sent.is_err() {
                        break;
                    }
                }
                Ok(())
            })();
            drop(tx);
            let out = writer.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
            merged?;
            out
        })?;
        let closing = self.runs.take().map(Temp::close_later);
        let t0 = std::time::Instant::now();
        let entries = out.finish()?;
        // the true counts of the k-mers kept at the cap, beside the table
        crate::over::Overflow::from_pairs(self.k, std::mem::take(&mut self.over)).write_beside(prefix, self.min_count, entries)?;
        tick(Ck::FinFinish, t0);
        Ok(closing)
    }
}

/// Windows cut into about `parts` ranges of about equal entries (`start`:
/// where each window starts, and the end).
fn window_ranges(start: &[usize], parts: usize) -> Vec<Range<usize>> {
    let nw = start.len() - 1;
    let total = start[nw].max(1);
    let mut out = Vec::new();
    let mut a = 0;
    for p in 1..=parts {
        let goal = total * p / parts;
        let mut b = a;
        while b < nw && (start[b] < goal || b == a) {
            b += 1;
        }
        if p == parts {
            b = nw;
        }
        if b > a {
            out.push(a..b);
            a = b;
        }
    }
    if a < nw {
        out.push(a..nw);
    }
    out
}

/// Windows cut into ranges of at most `most` entries each, but for a
/// window of more on its own (`start`: where each window starts, and the
/// end).
fn window_ranges_within(start: &[usize], most: usize) -> Vec<Range<usize>> {
    let nw = start.len() - 1;
    let mut out = Vec::new();
    let mut a = 0;
    while a < nw {
        let mut b = a + 1;
        while b < nw && start[b + 1] - start[a] <= most {
            b += 1;
        }
        out.push(a..b);
        a = b;
    }
    out
}

// ---------------------------------------------------------------------
// 3. the profiles

/// A read's encoded profile put together from encoded pieces, to the bytes
/// [`encode_profile`] gives the whole.
#[derive(Default)]
struct Stitch {
    out: Vec<u8>,
    /// the last value so far
    last: u16,
    /// where the last token starts if it is a run
    tail: Option<usize>,
}

impl Stitch {
    /// Appends `f`, an encoded profile.
    fn push(&mut self, f: &[u8]) {
        if f.is_empty() {
            return;
        }
        let (v1, mut i) = if f[0] < 0x80 { (f[0] as u16, 1) } else { ((((f[0] & 0x7f) as u16) << 8) | f[1] as u16, 2) };
        if self.out.is_empty() {
            self.out.extend_from_slice(f);
            self.last = v1;
            self.tail = None;
            self.scan(i);
            return;
        }
        if v1 == self.last {
            // the last run goes on through `f`'s first value and its runs
            let mut e = 1usize;
            while i < f.len() && f[i] < 0x40 {
                e += f[i] as usize;
                i += 1;
            }
            if let Some(t) = self.tail.take() {
                e += self.out[t] as usize;
                self.out.truncate(t);
            }
            let q = (e - 1) / 63;
            self.out.extend(std::iter::repeat_n(63u8, q));
            self.tail = Some(self.out.len());
            self.out.push((e - 63 * q) as u8);
        } else {
            let d = v1.wrapping_sub(self.last) as i16;
            if (-31..=31).contains(&d) {
                self.out.push(0x40 | (d as u8 & 0x3f));
            } else {
                let d = d as u16;
                self.out.push(0x80 | (d >> 8) as u8);
                self.out.push(d as u8);
            }
            self.last = v1;
            self.tail = None;
        }
        if i < f.len() {
            let at = self.out.len();
            self.out.extend_from_slice(&f[i..]);
            self.scan(at);
        }
    }

    /// Follows the tokens from `at` to the end: the last value, and
    /// whether the last token is a run.
    fn scan(&mut self, mut at: usize) {
        let b = &self.out;
        while at < b.len() {
            let x = b[at];
            if x < 0x40 {
                self.tail = Some(at);
                at += 1;
            } else if x < 0x80 {
                self.last = self.last.wrapping_add((((x << 2) as i8) >> 2) as i16 as u16);
                self.tail = None;
                at += 1;
            } else {
                // a difference modulo 2^15 (counts are below it)
                let d = (((x & 0x7f) as u16) << 8) | b[at + 1] as u16;
                self.last = self.last.wrapping_add(d) & 0x7fff;
                self.tail = None;
                at += 2;
            }
        }
    }

    /// Appends `n` positions with no k-mer (count 0).
    fn zeros(&mut self, n: usize) {
        let mut f = vec![0u8];
        let r = n - 1;
        if r > 0 {
            let q = (r - 1) / 63;
            f.extend(std::iter::repeat_n(63u8, q));
            f.push((r - 63 * q) as u8);
        }
        self.push(&f);
    }
}

/// A piece of a read's profile: its encoding, its new bases, and whether
/// the read goes on in the next piece.
type Piece = (Vec<u8>, u64, bool);

/// Puts the profiles together, read by read, from the fragments as the
/// routes give them, a window of chunks at a time, and writes them: a
/// window's on a thread of its own while the next is put together.
fn assemble(sp: &Split, p: &Params, chunks: &[Chunk], frags: &[Frags], fr: &Temp, rt: &Temp, w: &mut PartWriter) -> Result<()> {
    std::thread::scope(|sc| {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<(Vec<u8>, usize)>>(0);
        let writer = sc.spawn(move || -> Result<()> {
            for group in rx {
                let t0 = std::time::Instant::now();
                w.push_group(&group)?;
                tick(Ck::AsmWrite, t0);
            }
            Ok(())
        });
        // (the writer stopped on an error, which its join gives)
        let put = assemble_into(sp, p, chunks, frags, fr, rt, &mut |g| tx.send(g).is_ok());
        drop(tx);
        writer.join().unwrap_or_else(|e| std::panic::resume_unwind(e))?;
        put
    })
}

/// [`assemble`]'s windows, each read's profile handed to `put` in order, a
/// window at a time (until `put` says to stop).
fn assemble_into(sp: &Split, p: &Params, chunks: &[Chunk], frags: &[Frags], fr: &Temp, rt: &Temp, put: &mut dyn FnMut(Vec<(Vec<u8>, usize)>) -> bool) -> Result<()> {
    let nb = sp.bins();
    let nc = chunks.len();
    let mut cursor: Vec<u64> = frags.iter().map(|f| f.off).collect();
    let mut open: Option<(Stitch, u64)> = None;
    // a window's fragments, their pieces and profiles, and the window
    // before's profiles being written: about 4/6 of the memory
    let limit = (p.memory / 6).max(1 << 20) as u64;
    let mut c0 = 0;
    while c0 < nc {
        // a window of chunks whose fragments take about `limit`
        let mut c1 = c0;
        let mut bytes = 0u64;
        while c1 < nc && (c1 == c0 || bytes < limit) {
            bytes += frags.iter().map(|f| f.lens[c1] as u64).sum::<u64>();
            c1 += 1;
        }
        // each bin's fragments for the window
        let t0 = std::time::Instant::now();
        let lens: Vec<usize> = frags.iter().map(|f| f.lens[c0..c1].iter().map(|&l| l as usize).sum()).collect();
        let mut buf = vec![0u8; lens.iter().sum()];
        let mut wbase = Vec::with_capacity(nb);
        {
            let mut rest = &mut buf[..];
            let mut jobs = Vec::with_capacity(nb);
            let mut acc = 0usize;
            for b in 0..nb {
                let (a, r) = rest.split_at_mut(lens[b]);
                jobs.push((cursor[b], a));
                rest = r;
                cursor[b] += lens[b] as u64;
                wbase.push(acc);
                acc += lens[b];
            }
            jobs.into_par_iter().with_min_len(16).try_for_each(|(off, a)| if a.is_empty() { Ok(()) } else { fr.read(off, a) })?;
        }
        let t0 = tick(Ck::AsmRead, t0);
        // where each chunk's fragments start in each bin
        let mut starts = Vec::with_capacity(c1 - c0);
        let mut at = wbase.clone();
        for c in c0..c1 {
            starts.push(at.clone());
            for b in 0..nb {
                at[b] += frags[b].lens[c] as usize;
            }
        }
        let buf = &buf;
        let pieces: Vec<Vec<Piece>> = (c0..c1)
            .into_par_iter()
            .with_max_len(1)
            .map(|c| -> Result<Vec<Piece>> {
                let ch = &chunks[c];
                let mut route = vec![0u8; ch.route_len as usize];
                rt.read(ch.route_off, &mut route)?;
                let mut cur = starts[c - c0].clone();
                Ok(stitch_chunk(&route, buf, &mut cur))
            })
            .collect::<Result<_>>()?;
        let t0 = tick(Ck::AsmStitch, t0);
        let mut group = Vec::new();
        for ps in pieces {
            for (e, bases, goes_on) in ps {
                match open.take() {
                    None if !goes_on => group.push((e, bases as usize)),
                    None => {
                        let mut st = Stitch::default();
                        st.push(&e);
                        open = Some((st, bases));
                    }
                    Some((mut st, b)) => {
                        st.push(&e);
                        if goes_on {
                            open = Some((st, b + bases));
                        } else {
                            group.push((st.out, (b + bases) as usize));
                        }
                    }
                }
            }
        }
        tick(Ck::AsmCombine, t0);
        if !put(group) {
            return Ok(());
        }
        c0 = c1;
    }
    if let Some((st, b)) = open {
        put(vec![(st.out, b as usize)]);
    }
    Ok(())
}

/// The pieces of reads of a chunk's route, their fragments taken from
/// `buf`, bin `b`'s next at `cur[b]`.
fn stitch_chunk(route: &[u8], buf: &[u8], cur: &mut [usize]) -> Vec<Piece> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < route.len() {
        let h = get_varint(route, &mut i);
        let mut st = Stitch::default();
        loop {
            let t = u16::from_le_bytes([route[i], route[i + 1]]);
            i += 2;
            if t == END {
                break;
            }
            if t >= GAP {
                st.zeros((t - GAP) as usize + 1);
            } else {
                let o = cur[t as usize];
                let l = buf[o] as usize;
                st.push(&buf[o + 1..o + 1 + l]);
                cur[t as usize] = o + 1 + l;
            }
        }
        out.push((st.out, h >> 1, h & 1 == 1));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::decode_profile;

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 33
    }

    #[test]
    fn stitching_gives_the_encoding_of_the_whole() {
        let mut seed = 7u64;
        for round in 0..3000 {
            let n = 1 + lcg(&mut seed) as usize % 400;
            // runs and small and large steps, and long runs (> 63)
            let mut v = Vec::with_capacity(n);
            let mut c = (lcg(&mut seed) % 40) as u16;
            while v.len() < n {
                match lcg(&mut seed) % 6 {
                    0 => c = (lcg(&mut seed) % 0x7fff) as u16,
                    1 | 2 => c = (c as i32 + (lcg(&mut seed) % 9) as i32 - 4).clamp(0, 0x7fff) as u16,
                    _ => {}
                }
                let r = if round % 7 == 0 { 1 + lcg(&mut seed) as usize % 200 } else { 1 + lcg(&mut seed) as usize % 5 };
                v.extend(std::iter::repeat_n(c, r.min(n - v.len())));
            }
            let mut whole = Vec::new();
            encode_profile(&v, &mut whole);
            let mut st = Stitch::default();
            let mut i = 0;
            while i < n {
                let j = (i + 1 + lcg(&mut seed) as usize % 130).min(n);
                if v[i..j].iter().all(|&x| x == 0) && lcg(&mut seed) % 2 == 0 {
                    st.zeros(j - i);
                } else {
                    let mut e = Vec::new();
                    encode_profile(&v[i..j], &mut e);
                    st.push(&e);
                }
                i = j;
            }
            assert_eq!(st.out, whole, "round {round}: {v:?}");
            let mut d = Vec::new();
            decode_profile(&st.out, &mut d).unwrap();
            assert_eq!(d, v);
        }
    }

    /// Reads of a random genome with errors, either strand, N runs, reads
    /// shorter than k, an all-N read, tandem repeats and a read longer
    /// than a batch, as FASTA.
    fn reads(seed: &mut u64) -> String {
        let g: Vec<u8> = (0..4000).map(|_| b"ACGT"[lcg(seed) as usize % 4]).collect();
        let mut fa = String::new();
        let rc = |s: &[u8]| -> Vec<u8> {
            s.iter().rev().map(|&b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x }).collect()
        };
        for r in 0..300 {
            let len = match r % 20 {
                0 => 1 + lcg(seed) as usize % 12,
                1 => 3000,
                _ => 30 + lcg(seed) as usize % 500,
            };
            let a = lcg(seed) as usize % (g.len() - len);
            let mut s = g[a..a + len].to_vec();
            for b in s.iter_mut() {
                match lcg(seed) % 400 {
                    0 => *b = b"ACGT"[lcg(seed) as usize % 4],
                    1 => *b = b'N',
                    2 => *b = b'a',
                    _ => {}
                }
            }
            if r % 37 == 5 {
                let at = lcg(seed) as usize % len;
                let n = (1 + lcg(seed) as usize % 80).min(len - at);
                s[at..at + n].fill(b'N');
            }
            if r % 3 == 1 {
                s = rc(&s);
            }
            if r == 7 {
                s = b"NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN".to_vec();
            }
            if r % 50 == 9 {
                s = b"AT".repeat(100 + r);
                s.extend_from_slice(&b"A".repeat(200));
                s.extend_from_slice(&g[..300]);
            }
            fa.push_str(&format!(">r{r}\n{}\n", String::from_utf8(s).unwrap()));
        }
        fa
    }

    /// Every file under `dir`, name and bytes, sorted.
    fn files(dir: &Path) -> Vec<(String, Vec<u8>)> {
        let mut v: Vec<_> = std::fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap())
            .filter(|e| e.file_name() != "r.fa")
            .map(|e| (e.file_name().to_string_lossy().into_owned(), std::fs::read(e.path()).unwrap()))
            .collect();
        v.sort();
        v
    }

    #[test]
    fn same_files_as_counting_kmer_by_kmer() {
        let base = std::env::temp_dir().join(format!("mmkt-smer-{}", std::process::id()));
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let read = ReadOptions { threads: 2, ..Default::default() };
        let mut seed = 11u64;
        for (case, &(k, bbits, memory, min_count, parts)) in
            [(5, 2, 1 << 30, 1, 1), (12, 3, 1 << 16, 2, 3), (21, 4, 1 << 30, 1, 2), (31, 4, 1 << 14, 1, 1), (33, 5, 1 << 20, 3, 4), (40, 6, 1 << 15, 1, 1), (48, 4, 1 << 30, 2, 2), (57, 7, 1 << 17, 1, 3), (64, 4, 1 << 15, 1, 1)]
                .iter()
                .enumerate()
        {
            // (and a k-mer past the cap, for the side file of true counts)
            let fa = reads(&mut seed) + &format!(">big\n{}\n", "A".repeat(40_000));
            let (a, b) = (base.join(format!("a{case}")), base.join(format!("b{case}")));
            for d in [&a, &b] {
                std::fs::create_dir_all(d).unwrap();
                std::fs::write(d.join("r.fa"), &fa).unwrap();
            }
            let topts = TableOptions { min_count, parts, threads: 2 };
            let popts = crate::ProfileOptions { parts, threads: 2 };
            let ha = crate::Counter::new(k).unwrap().threads(2).smers(false).count_files_profiled_to(&[a.join("r.fa")], a.join("r"), Some(&topts), &popts).unwrap();
            // minimizers of 13 bases, 9, and 16 (even: some are their own
            // reverse complement)
            let m = [M_LEN, 9, 16][case % 3].min(k);
            let p = Params { k, memory, temp: b.clone(), bbits, m, chunk: 700, batch: 2500 };
            let hb = count_profiled(&p, &pool, &[b.join("r.fa")], &read, &b.join("r"), Some(&topts), Some(parts)).unwrap();
            assert_eq!(ha, hb, "k {k}");
            let (fa_, fb) = (files(&a), files(&b));
            assert_eq!(fa_.iter().map(|f| &f.0).collect::<Vec<_>>(), fb.iter().map(|f| &f.0).collect::<Vec<_>>(), "k {k}");
            for (x, y) in fa_.iter().zip(&fb) {
                assert!(x.1 == y.1, "k {k}: {} differs", x.0);
            }
            assert!(fb.iter().any(|f| f.0 == ".r.ktab.over"), "k {k}: no side file");
            // without a table: the histogram and profiles alone
            let c = base.join(format!("c{case}"));
            std::fs::create_dir_all(&c).unwrap();
            std::fs::write(c.join("r.fa"), &fa).unwrap();
            let hc = count_profiled(&p, &pool, &[c.join("r.fa")], &read, &c.join("r"), None, Some(parts)).unwrap();
            assert_eq!(ha, hc, "k {k}");
            let fc = files(&c);
            for (x, y) in fa_.iter().filter(|f| !f.0.contains("ktab")).zip(&fc) {
                assert!(x.0 == y.0 && x.1 == y.1, "k {k}: {} differs", x.0);
            }
            // a table without profiles
            let d = base.join(format!("d{case}"));
            std::fs::create_dir_all(&d).unwrap();
            std::fs::write(d.join("r.fa"), &fa).unwrap();
            let hd = count_profiled(&p, &pool, &[d.join("r.fa")], &read, &d.join("r"), Some(&topts), None).unwrap();
            assert_eq!(ha, hd, "k {k}");
            let fd = files(&d);
            let want: Vec<_> = fa_.iter().filter(|f| !f.0.contains("prof") && !f.0.contains("pidx")).collect();
            assert_eq!(want.len(), fd.len(), "k {k}");
            for (x, y) in want.iter().zip(&fd) {
                assert!(x.0 == y.0 && x.1 == y.1, "k {k}: {} differs", x.0);
            }
        }
        std::fs::remove_dir_all(&base).unwrap();
    }

    #[test]
    fn extract_matches_packing_base_by_base() {
        let mut seed = 5u64;
        let mut pk = Packed::default();
        for _ in 0..300 {
            let len = 1 + lcg(&mut seed) as usize % 300;
            let s: Vec<u8> = (0..len).map(|_| b"ACGTNacgt"[lcg(&mut seed) as usize % 9]).collect();
            pk.load(&s);
            for _ in 0..20 {
                let a = lcg(&mut seed) as usize % len;
                let nb = 1 + lcg(&mut seed) as usize % (len - a);
                let part = &s[a..a + nb];
                if part.iter().any(|&b| ENCODE[b as usize] > 3) {
                    continue;
                }
                let (mut want, mut got) = (Vec::new(), Vec::new());
                pack(part, false, &mut want);
                extract(&pk.fwd, a, nb, &mut got);
                assert_eq!(got, want);
                want.clear();
                got.clear();
                pack(part, true, &mut want);
                extract(&pk.rc, len - a - nb, nb, &mut got);
                assert_eq!(got, want);
            }
        }
    }

    /// Times the split's steps on `MMKT_SPLIT_FA` (one thread):
    /// `cargo test --release --lib split_speed -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn split_speed() {
        let Some(path) = std::env::var_os("MMKT_SPLIT_FA") else { return };
        let s = Sequences::read_files_with(&[path], &ReadOptions::default()).unwrap();
        let bases = s.total_bases() as f64;
        for k in [48, 64] {
            let sp = Split::new(k, 12);
            let mut pk = Packed::default();
            let t = std::time::Instant::now();
            for r in 0..s.len() {
                pk.load(s.get(r));
            }
            let load = t.elapsed().as_secs_f64();
            let (mut tagged, mut sizes, mut route) = (Vec::with_capacity(s.total_bases() * 2), vec![0u64; 4096], Vec::new());
            let t = std::time::Instant::now();
            for r in 0..s.len() {
                sp.piece(s.get(r), &mut pk, &mut tagged, &mut sizes, &mut route);
            }
            let piece = t.elapsed().as_secs_f64();
            let dir = std::env::temp_dir();
            let (sm, rt) = (Temp::create(&dir, "t").unwrap(), Temp::create(&dir, "t").unwrap());
            let t = std::time::Instant::now();
            let c = sp.chunk(&s, 0..s.len(), None, false, &sm, Some(&rt), &Mutex::new(Vec::new())).unwrap();
            let chunk = t.elapsed().as_secs_f64();
            eprintln!(
                "k{k}: load {:.1} piece (incl. load) {:.1} chunk {:.1} ns/base; {:.2} bytes/base, {} super-mers",
                load * 1e9 / bases,
                piece * 1e9 / bases,
                chunk * 1e9 / bases,
                tagged.len() as f64 / bases,
                route.len() / 2
            );
            drop(c);
        }
    }

    /// The m-mer keys 8 at a time (AVX2) are those one at a time, and
    /// those of rolling the m-mer along.
    #[test]
    fn mmer_keys_three_ways() {
        let mut seed = 9u64;
        for round in 0..3000 {
            let m = 1 + round % 16;
            let n = m + lcg(&mut seed) as usize % 200;
            let s: Vec<u8> = (0..n).map(|_| b"ACGT"[lcg(&mut seed) as usize % 4]).collect();
            let mut pk = Packed::default();
            pk.load(&s);
            let nm = n - m + 1;
            let (mut a, mut b) = (vec![0u64; nm], vec![0u64; nm]);
            mmer_keys(&pk.fwd, &pk.rc, n, m, &mut a);
            mmer_keys_from(&pk.fwd, &pk.rc, n, m, &mut b, 0);
            assert_eq!(a, b, "round {round}, m {m}, n {n}");
            let mmask = (1u64 << (2 * m)) - 1;
            let (mut fwd, mut rev) = (0u64, 0u64);
            for (i, &c) in pk.codes.iter().enumerate() {
                let c = c as u64;
                fwd = ((fwd << 2) | c) & mmask;
                rev = (rev >> 2) | ((3 ^ c) << (2 * (m as u32 - 1)));
                if i + 1 >= m {
                    let rc = rev < fwd;
                    assert_eq!(a[i + 1 - m], Split::key(if rc { rev } else { fwd }, rc), "round {round}, m {m}, at {}", i + 1 - m);
                }
            }
        }
    }

    /// Reads of a, c, g and t only cut the same either way.
    #[test]
    fn acgt_reads_cut_as_any() {
        let mut seed = 5u64;
        for round in 0..2000 {
            let k = [5usize, 13, 21, 31, 32, 33, 48, 63, 64][round % 9];
            let m = [1usize, 5, 9, 11, 13, 16][(round / 9) % 6].min(k);
            let sp = Split { k, m, bbits: 6 };
            let len = match round % 4 {
                0 => k + lcg(&mut seed) as usize % 3,
                1 => k + lcg(&mut seed) as usize % 300,
                _ => k + lcg(&mut seed) as usize % 3000,
            };
            let mut s: Vec<u8> = (0..len).map(|_| b"ACGTacgt"[lcg(&mut seed) as usize % 8]).collect();
            // low complexity: repeats of a short unit, so ties and long super-mers
            if round % 5 == 0 {
                let unit: Vec<u8> = (0..1 + lcg(&mut seed) as usize % 6).map(|_| b"ACGT"[lcg(&mut seed) as usize % 4]).collect();
                let a = lcg(&mut seed) as usize % len;
                for (i, x) in s[a..].iter_mut().enumerate() {
                    *x = unit[i % unit.len()];
                }
            }
            let run = |f: fn(&Split, &mut Packed, &mut Vec<u8>, &mut [u64], &mut Vec<u8>)| {
                let (mut pk, mut tagged, mut sizes, mut route) = (Packed::default(), Vec::new(), vec![0u64; 64], Vec::new());
                pk.load(&s);
                f(&sp, &mut pk, &mut tagged, &mut sizes, &mut route);
                (tagged, sizes, route)
            };
            assert!(run(Split::piece_acgt) == run(Split::piece_any), "round {round}, k {k}, m {m}, {}", String::from_utf8_lossy(&s));
        }
    }

    #[test]
    fn records_round_trip() {
        let sp = Split::new(21, 4);
        let mut seed = 3u64;
        for _ in 0..200 {
            let n = 1 + lcg(&mut seed) as usize % MAX_N;
            let s: Vec<u8> = (0..n + 20).map(|_| b"ACGT"[lcg(&mut seed) as usize % 4]).collect();
            for flip in [false, true] {
                let mut out = Vec::new();
                pack(&s, flip, &mut out);
                assert_eq!(out.len() + 1, sp.rec_len(n));
                let mut got = Vec::new();
                kmers_of::<u64>(&out, s.len(), 21, |x| got.push(x));
                let mut want = Vec::new();
                crate::kmer::for_each_canonical::<u64>(&s, 21, |_, x| want.push(x));
                if flip {
                    want.reverse();
                }
                assert_eq!(got, want);
            }
        }
    }
}
