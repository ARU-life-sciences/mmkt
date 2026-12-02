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

/// Phase timer, printing to stderr when `MMKT_TIMING` is set.
pub(crate) struct Phases(Option<std::time::Instant>);
impl Phases {
    pub(crate) fn new() -> Phases {
        Phases(std::env::var_os("MMKT_TIMING").map(|_| std::time::Instant::now()))
    }
    pub(crate) fn mark(&mut self, what: &str) {
        if let Some(t) = self.0 {
            eprintln!("  {what:<10} {:7.3}s", t.elapsed().as_secs_f64());
            self.0 = Some(std::time::Instant::now());
        }
    }
}

pub(crate) fn env_bits(name: &str) -> Option<u32> {
    std::env::var(name).ok().and_then(|v| v.parse().ok())
}

/// Software write-combining scatter: values are staged per bucket in a
/// cache line and written out a line at a time, so each bucket's
/// destination is touched once per line instead of once per value. `N`
/// values of `T` fill a line (8 `u64`, 4 `u128`).
pub(crate) struct Combiner<T: Copy + Default, const N: usize> {
    lines: Vec<Line<T, N>>,
    fill: Vec<u8>,
    off: Vec<usize>,
    /// How far a bucket's offset moves per line: N, or 0 for the discard
    /// bucket (its lines all land on the same N scratch slots).
    step: Vec<usize>,
    dst: *mut T,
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
        Combiner { lines: vec![Line([T::default(); N]); nb], fill: vec![0; nb], step, off, dst }
    }

    #[inline(always)]
    pub(crate) fn push(&mut self, b: usize, x: T) {
        // SAFETY: b < nb (callers pass a bucket index), and offsets come from
        // pass-1 counts, so each line lands in the caller's own space.
        unsafe {
            let f = *self.fill.get_unchecked(b) as usize;
            let line = self.lines.get_unchecked_mut(b);
            *line.0.get_unchecked_mut(f) = x;
            if f == N - 1 {
                let o = self.off.get_unchecked_mut(b);
                std::ptr::copy_nonoverlapping(line.0.as_ptr(), self.dst.add(*o), N);
                *o += *self.step.get_unchecked(b);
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
            let f = self.fill[b] as usize;
            // SAFETY: as in push.
            unsafe { std::ptr::copy_nonoverlapping(self.lines[b].0.as_ptr(), self.dst.add(self.off[b]), f) };
        }
    }
}
