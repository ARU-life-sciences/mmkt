//! Shared machinery of the in-memory engines: cutting the input into
//! chunks, and scattering values into buckets.

use crate::Sequences;

/// Byte ranges of the arena that are processed as independent sequences.
pub(crate) type Seg = (usize, usize);

/// Cuts sequences into segments of at most `target + k - 1` bases
/// (consecutive pieces of one sequence overlap by k-1), and groups them
/// into chunks of about `target` k-mers. Also returns the number of k-mer
/// positions (an upper bound on the k-mers counted).
pub(crate) fn plan(seqs: &Sequences, k: usize, target: usize) -> (Vec<Seg>, Vec<std::ops::Range<usize>>, u64) {
    let mut segs = Vec::new();
    let mut chunks = Vec::new();
    let (mut first, mut acc, mut kmers) = (0usize, 0usize, 0u64);
    for i in 0..seqs.len() {
        let (s, e) = (seqs.start(i), seqs.start(i) + seqs.get(i).len());
        if e - s < k {
            continue;
        }
        kmers += (e - s - k + 1) as u64;
        let mut pos = s;
        loop {
            let room = target.saturating_sub(acc).max(1);
            let end = if e - pos > room + k - 1 { pos + room + k - 1 } else { e };
            segs.push((pos, end));
            acc += end - pos + 1 - k;
            if acc >= target {
                chunks.push(first..segs.len());
                first = segs.len();
                acc = 0;
            }
            if end == e {
                break;
            }
            pos = end + 1 - k;
        }
    }
    if first < segs.len() {
        chunks.push(first..segs.len());
    }
    (segs, chunks, kmers)
}

/// Phase timer, printing to stderr when `MMKT_TIMING` is set: each phase's
/// time, then (`@cpu`) its time and the process's CPU time meanwhile (user
/// and system, all threads'), so how many threads were busy, and (`@sys`)
/// the user and system time apart and the page faults (minor, major).
pub(crate) struct Phases(Option<(std::time::Instant, [f64; 4])>);
impl Phases {
    pub(crate) fn new() -> Phases {
        Phases(std::env::var_os("MMKT_TIMING").map(|_| (std::time::Instant::now(), usage())))
    }
    pub(crate) fn mark(&mut self, what: &str) {
        if let Some((t, c)) = self.0 {
            let (wall, u) = (t.elapsed().as_secs_f64(), usage());
            let d: Vec<f64> = u.iter().zip(&c).map(|(a, b)| a - b).collect();
            eprintln!("  {what:<10} {wall:7.3}s");
            eprintln!("  @cpu {what} {wall:.3} {:.3}", d[0] + d[1]);
            eprintln!("  @sys {what} user {:.3} sys {:.3} minflt {} majflt {}", d[0], d[1], d[2], d[3]);
            if std::env::var_os("MMKT_RSS").is_some() {
                // resident and peak memory at the end of the phase, GiB
                let st = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
                let kb = |f: &str| st.lines().find(|l| l.starts_with(f)).and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok()).unwrap_or(0.0);
                eprintln!("  @rss {what} {:.2} {:.2}", kb("VmRSS:") / 1048576.0, kb("VmHWM:") / 1048576.0);
                eprintln!("  @mem {what} {}", crate::util::mem_parts());
            }
            self.0 = Some((std::time::Instant::now(), usage()));
        }
    }

    /// Starts the next phase now without ending one (the time since the
    /// last mark is another timer's).
    pub(crate) fn skip(&mut self) {
        if self.0.is_some() {
            self.0 = Some((std::time::Instant::now(), usage()));
        }
    }
}

/// The process's user and system time so far (seconds), and its minor and
/// major page faults.
fn usage() -> [f64; 4] {
    // SAFETY: getrusage writes the struct given.
    let mut u: libc::rusage = unsafe { std::mem::zeroed() };
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut u) } != 0 {
        return [0.0; 4];
    }
    let s = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 * 1e-6;
    [s(u.ru_utime), s(u.ru_stime), u.ru_minflt as f64, u.ru_majflt as f64]
}

pub(crate) fn env_bits(name: &str) -> Option<u32> {
    std::env::var(name).ok().and_then(|v| v.parse().ok())
}

/// Software write-combining scatter: values are staged per bucket in a
/// cache line and written out a line at a time, so each bucket's
/// destination is touched once per line instead of once per value. `N`
/// values of `T` fill a line (8 `u64`, 4 `u128`).
///
/// A bucket's line buffer mirrors a 64-byte line of the destination: slot
/// `i` goes to the line's `i`th value. The first line of a bucket's region
/// may start part-way (`lo`), and is written with normal stores; every
/// later full line is aligned and written with non-temporal stores, which
/// skip reading the line first (about 15% off the scatter; `MMKT_NT=0`
/// turns them off).
pub(crate) struct Combiner<T: Copy + Default, const N: usize> {
    lines: Vec<Line<T, N>>,
    fill: Vec<u8>,
    /// First slot of the current line that belongs to the bucket (only the
    /// first line can start part-way).
    lo: Vec<u8>,
    /// Index in `dst` of the current line's slot 0 (wrapping: it may lie
    /// before the region, or before `dst`, for a first line).
    off: Vec<usize>,
    /// How far a bucket's offset moves per line: N, or 0 for the discard
    /// bucket (its lines all land on the same N scratch slots).
    step: Vec<usize>,
    dst: *mut T,
    stream: bool,
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Line<T: Copy, const N: usize>([T; N]);

impl<T: Copy + Default, const N: usize> Combiner<T, N> {
    /// `off[b]`: where bucket `b`'s next value goes in `dst`; plus a
    /// discard bucket `off.len()` whose values go to the N scratch slots at
    /// `dst + scratch` (callers may push there what they skip, without a
    /// branch).
    pub(crate) fn with_discard(mut off: Vec<usize>, dst: *mut T, scratch: usize) -> Self {
        off.push(scratch);
        let nb = off.len();
        let mut step = vec![N; nb];
        step[nb - 1] = 0;
        let sz = std::mem::size_of::<T>();
        let lined = sz * N == 64 && 64 % sz == 0;
        let stream = lined && cfg!(target_arch = "x86_64") && nt_stores();
        let mut lo = vec![0u8; nb];
        let mut fill = vec![0u8; nb];
        if lined {
            for b in 0..nb - 1 {
                // the slot of the region's first value within its 64-byte line
                let l = ((dst as usize).wrapping_add(off[b] * sz) % 64) / sz;
                lo[b] = l as u8;
                fill[b] = l as u8;
                off[b] = off[b].wrapping_sub(l);
            }
        }
        Combiner { lines: vec![Line([T::default(); N]); nb], fill, lo, step, off, dst, stream }
    }

    #[inline(always)]
    pub(crate) fn push(&mut self, b: usize, x: T) {
        // SAFETY: b < nb (callers pass a bucket index), and offsets come from
        // pass-1 counts, so each line's slots lo.. land in the caller's own
        // space.
        unsafe {
            let f = *self.fill.get_unchecked(b) as usize;
            let line = self.lines.get_unchecked_mut(b);
            *line.0.get_unchecked_mut(f) = x;
            if f == N - 1 {
                let o = self.off.get_unchecked_mut(b);
                let lo = *self.lo.get_unchecked(b) as usize;
                let step = *self.step.get_unchecked(b);
                if lo == 0 && step == N && self.stream {
                    stream_line(line.0.as_ptr() as *const u8, self.dst.add(*o) as *mut u8);
                } else {
                    std::ptr::copy_nonoverlapping(line.0.as_ptr().add(lo), self.dst.add(o.wrapping_add(lo)), N - lo);
                    *self.lo.get_unchecked_mut(b) = 0;
                }
                *o = o.wrapping_add(step);
                *self.fill.get_unchecked_mut(b) = 0;
            } else {
                *self.fill.get_unchecked_mut(b) = f as u8 + 1;
            }
        }
    }

    /// Pushes a batch of (bucket, value) pairs, prefetching their lines
    /// first so the cache misses of many buckets overlap.
    #[inline]
    pub(crate) fn push_batch(&mut self, batch: &[(u32, T)]) {
        for &(b, _) in batch {
            crate::util::prefetch(self.lines.as_ptr().wrapping_add(b as usize));
        }
        for &(b, x) in batch {
            self.push(b as usize, x);
        }
    }

    pub(crate) fn finish(self) {
        for b in 0..self.off.len() {
            if self.step[b] == 0 {
                continue;
            }
            let (lo, f) = (self.lo[b] as usize, self.fill[b] as usize);
            if f > lo {
                // SAFETY: as in push.
                unsafe { std::ptr::copy_nonoverlapping(self.lines[b].0.as_ptr().add(lo), self.dst.add(self.off[b].wrapping_add(lo)), f - lo) };
            }
        }
        if self.stream {
            // non-temporal stores are weakly ordered: drain them before the
            // values are read elsewhere
            #[cfg(target_arch = "x86_64")]
            // SAFETY: a fence.
            unsafe {
                std::arch::x86_64::_mm_sfence()
            };
        }
    }
}

/// Whether the scatter writes full lines with non-temporal stores (unless
/// `MMKT_NT=0`; read once).
fn nt_stores() -> bool {
    static NT: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *NT.get_or_init(|| std::env::var_os("MMKT_NT").is_none_or(|v| v != "0"))
}

/// Writes the 64 bytes at `src` (64-aligned) to `dst` (64-aligned) with
/// non-temporal stores.
#[inline(always)]
unsafe fn stream_line(src: *const u8, dst: *mut u8) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: the caller passes 64-aligned lines; SSE2 is baseline x86_64.
    unsafe {
        use std::arch::x86_64::*;
        let s = src as *const __m128i;
        let d = dst as *mut __m128i;
        _mm_stream_si128(d, _mm_load_si128(s));
        _mm_stream_si128(d.add(1), _mm_load_si128(s.add(1)));
        _mm_stream_si128(d.add(2), _mm_load_si128(s.add(2)));
        _mm_stream_si128(d.add(3), _mm_load_si128(s.add(3)));
    }
    #[cfg(not(target_arch = "x86_64"))]
    // SAFETY: as above.
    unsafe {
        std::ptr::copy_nonoverlapping(src, dst, 64)
    };
}
