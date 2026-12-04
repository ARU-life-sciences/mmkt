//! FastK's `-c` (homopolymer compression) and `-bc` (a prefix of each
//! sequence ignored, for bar codes), applied to sequences as they are read.
//!
//! As FastK (io.c `ADD` and `homo_compress`, split.c `s += BC_PREFIX`):
//! - compression collapses each run of one byte to one byte. It works on the
//!   bytes as read, so it is case-sensitive (`AaAa` is not a run) and a run
//!   of `N`s (or of any other byte) becomes one;
//! - the prefix is taken from the compressed sequence: `-c -bc3` on
//!   `AAACCGGTT` drops `ACG` and leaves `T`; a sequence no longer than the
//!   prefix is left empty (an empty profile);
//! - FASTA and FASTQ are compressed as FastK parses them, comparing each
//!   byte with the last one kept, which is 0 at a record's start (so leading
//!   NUL bytes are dropped); SAM, BAM and CRAM records are compressed whole,
//!   keeping their first byte whatever it is.
//!
//! Both only shorten a sequence, so they run in place: on a record cut into
//! pieces (a FASTA record over several chunks or batches) with the state
//! carried from one piece to the next ([`Run`]), giving what the whole
//! record gives.

/// What a reader does to each sequence; the default changes nothing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Xform {
    /// Collapse runs of one byte to one (FastK `-c`).
    pub(crate) hoco: bool,
    /// Drop the first `skip` bytes, after compression (FastK `-bc`).
    pub(crate) skip: usize,
}

/// No byte kept yet, for compressing alignment records: their first byte
/// is always kept.
const NONE: u16 = 256;

/// The state of one record part-way through [`Xform::apply`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Run {
    /// the last byte kept by compression ([`NONE`]: none yet)
    last: u16,
    /// bytes kept by compression so far, counted up to the prefix's length
    seen: usize,
}

/// Bytes below which [`Xform::apply_arena`] runs on one thread (small in
/// unit tests, so that their small inputs take the parallel path).
#[cfg(not(test))]
const PAR_MIN: usize = 4 << 20;
#[cfg(test)]
const PAR_MIN: usize = 64;

impl Xform {
    /// Whether every sequence is left as it is.
    pub(crate) fn is_identity(&self) -> bool {
        !self.hoco && self.skip == 0
    }

    /// The state at a record's start: FASTA and FASTQ (`text`) as FastK's
    /// parser starts one (last byte 0), alignment records with no byte yet.
    pub(crate) fn start(&self, text: bool) -> Run {
        Run { last: if text { 0 } else { NONE }, seen: 0 }
    }

    /// Transforms `buf[r..e]`, the next bytes of a record in state `run`,
    /// writing the result from `w` (`w <= r`) on; returns where it ends.
    pub(crate) fn apply(&self, run: &mut Run, buf: &mut [u8], r: usize, e: usize, mut w: usize) -> usize {
        debug_assert!(w <= r && r <= e && e <= buf.len());
        let mut i = r;
        if self.hoco {
            let mut last = run.last;
            while i < e && run.seen < self.skip {
                let c = buf[i] as u16;
                if c != last {
                    last = c;
                    run.seen += 1;
                }
                i += 1;
            }
            // every byte written, kept only if it differs from the last
            // (w <= i, so no byte is overwritten before it is read)
            while i < e {
                let c = buf[i];
                buf[w] = c;
                w += usize::from(c as u16 != last);
                last = c as u16;
                i += 1;
            }
            run.last = last;
        } else {
            let drop = (self.skip - run.seen).min(e - i);
            run.seen += drop;
            i += drop;
            buf.copy_within(i..e, w);
            w += e - i;
        }
        w
    }

    /// Changes the one whole record at `buf[at..]` (`text` as for
    /// [`start`](Xform::start)), shortening `buf`.
    pub(crate) fn record(&self, buf: &mut Vec<u8>, at: usize, text: bool) {
        if !self.is_identity() {
            let mut run = self.start(text);
            let n = buf.len();
            let w = self.apply(&mut run, buf, at, n, at);
            buf.truncate(w);
        }
    }

    /// Transforms the bytes of `bases` from `from` on, in place: the records
    /// ending at `ends` (positions in `bases`, each at least `from`), then
    /// the bytes after the last of them, the start of a record not yet
    /// ended. `run` is the state of the record at `from`, and is left as
    /// that of the record not yet ended; `text` is as for
    /// [`start`](Xform::start). `ends` are rewritten and `bases` truncated
    /// to the transformed bytes. Records are shared out over `threads`
    /// threads when there are many bytes.
    pub(crate) fn apply_arena(&self, bases: &mut Vec<u8>, ends: &mut [usize], from: usize, run: &mut Run, text: bool, threads: usize) {
        let n = bases.len();
        debug_assert!(ends.iter().all(|&e| (from..=n).contains(&e)));
        let groups = if threads > 1 && n - from >= PAR_MIN { threads.min(ends.len() + 1) } else { 1 };
        if groups <= 1 {
            let w = self.records(bases, 0, from, n, ends, run, text);
            bases.truncate(w);
            return;
        }
        // groups of whole records of about equal bytes, group g holding the
        // records ending at ends[bounds[g]..bounds[g + 1]]; the last also
        // holds the bytes after the last end. Each is transformed in place
        // on a thread of its own, then moved down to follow the one before.
        let per = (n - from).div_ceil(groups);
        let mut bounds = vec![0usize];
        for g in 1..groups {
            // cut after the first record that ends at or past g * per
            let at = ends.partition_point(|&e| e < from + g * per) + 1;
            if at > bounds[bounds.len() - 1] && at <= ends.len() {
                bounds.push(at);
            }
        }
        let groups = bounds.len();
        bounds.push(ends.len());
        let starts: Vec<usize> = (0..groups).map(|g| if bounds[g] == 0 { from } else { ends[bounds[g] - 1] }).collect();
        let mut runs: Vec<Run> = (0..groups).map(|g| if g == 0 { *run } else { self.start(text) }).collect();
        let mut lens = vec![0usize; groups];
        {
            // disjoint pieces of `bases` and `ends`, one per group
            let mut rest = &mut bases[from..];
            let mut rest_ends = &mut ends[..];
            std::thread::scope(|sc| {
                for (g, (r, len)) in runs.iter_mut().zip(lens.iter_mut()).enumerate() {
                    let s = starts[g];
                    let e = starts.get(g + 1).copied().unwrap_or(n);
                    let (piece, tail) = std::mem::take(&mut rest).split_at_mut(e - s);
                    rest = tail;
                    let (es, et) = std::mem::take(&mut rest_ends).split_at_mut(bounds[g + 1] - bounds[g]);
                    rest_ends = et;
                    sc.spawn(move || *len = self.records(piece, s, s, e, es, r, text) - s);
                }
            });
        }
        // move each group's bytes down after the one before
        let mut w = starts[0] + lens[0];
        for g in 1..groups {
            let s = starts[g];
            bases.copy_within(s..s + lens[g], w);
            for e in &mut ends[bounds[g]..bounds[g + 1]] {
                *e = *e - s + w;
            }
            w += lens[g];
        }
        bases.truncate(w);
        *run = runs[groups - 1];
    }

    /// [`apply_arena`](Xform::apply_arena) on one thread, over `buf`, which
    /// holds the bytes from position `base` on: the records between `from`
    /// and `n` ending at `ends` (positions); returns the end position.
    #[allow(clippy::too_many_arguments)]
    fn records(&self, buf: &mut [u8], base: usize, from: usize, n: usize, ends: &mut [usize], run: &mut Run, text: bool) -> usize {
        let (mut r, mut w) = (from - base, from - base);
        for e in ends.iter_mut() {
            w = self.apply(run, buf, r, *e - base, w);
            r = *e - base;
            *e = base + w;
            *run = self.start(text);
        }
        base + self.apply(run, buf, r, n - base, w)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// FastK's compression and prefix on one whole record, as its C code
    /// does them (the reference).
    fn fastk(x: &Xform, seq: &[u8], text: bool) -> Vec<u8> {
        let mut out = Vec::new();
        if x.hoco {
            // io.c ADD (text) or homo_compress (alignment records)
            let mut last: Option<u8> = if text { Some(0) } else { None };
            for &c in seq {
                if Some(c) != last {
                    out.push(c);
                    last = Some(c);
                }
            }
        } else {
            out = seq.to_vec();
        }
        // split.c: s += BC_PREFIX
        out.split_off(x.skip.min(out.len()))
    }

    fn whole(x: &Xform, seq: &[u8], text: bool) -> Vec<u8> {
        let mut b = seq.to_vec();
        let mut run = x.start(text);
        let w = x.apply(&mut run, &mut b, 0, seq.len(), 0);
        b.truncate(w);
        b
    }

    #[test]
    fn as_fastk_by_hand() {
        let c = Xform { hoco: true, skip: 0 };
        assert_eq!(whole(&c, b"AAAACCCGGTTTAaAaCCNNNNGGTACGTTTTTT", true), b"ACGTAaAaCNGTACGT");
        assert_eq!(whole(&c, b"acgtacgtaaccggtt", true), b"acgtacgtacgt");
        assert_eq!(whole(&c, b"", true), b"");
        // a FASTA record's leading NULs go (FastK's last byte starts at 0);
        // an alignment record keeps its first byte
        assert_eq!(whole(&c, b"\0\0AC\0\0", true), b"AC\0");
        assert_eq!(whole(&c, b"\0\0AC\0\0", false), b"\0AC\0");
        let cb = Xform { hoco: true, skip: 3 };
        assert_eq!(whole(&cb, b"AAACCGGTT", true), b"T");
        assert_eq!(whole(&cb, b"AAACCGG", true), b"");
        let b = Xform { hoco: false, skip: 3 };
        assert_eq!(whole(&b, b"AAACCGGTT", true), b"CCGGTT");
        assert_eq!(whole(&b, b"AC", true), b"");
        assert!(Xform::default().is_identity() && !b.is_identity() && !c.is_identity());
    }

    fn next(s: &mut u64) -> u64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *s >> 33
    }

    /// Records with runs, mixed case, N runs and NULs.
    fn record(s: &mut u64) -> Vec<u8> {
        let len = next(s) as usize % 40;
        let mut r = Vec::new();
        while r.len() < len {
            let c = b"ACGTacgtNN\0"[next(s) as usize % 11];
            r.extend(std::iter::repeat_n(c, 1 + next(s) as usize % 4));
        }
        r
    }

    #[test]
    fn pieces_give_the_whole() {
        let mut s = 3u64;
        for case in 0..4000 {
            let x = Xform { hoco: case % 3 != 0, skip: [0, 1, 2, 5, 16][case % 5] };
            let text = case % 2 == 0;
            let seq = record(&mut s);
            let want = fastk(&x, &seq, text);
            assert_eq!(whole(&x, &seq, text), want, "{x:?} on {seq:?}");
            // cut anywhere into pieces, the state carried between them
            let mut b = seq.clone();
            let mut run = x.start(text);
            let (mut r, mut w) = (0, 0);
            while r < seq.len() {
                let e = (r + next(&mut s) as usize % 5).min(seq.len());
                w = x.apply(&mut run, &mut b, r, e, w);
                r = e;
            }
            b.truncate(w);
            assert_eq!(b, want, "{x:?} on {seq:?} in pieces");
        }
    }

    #[test]
    fn arenas_in_groups_as_records_one_by_one() {
        let mut s = 5u64;
        for case in 0..600 {
            let x = Xform { hoco: case % 3 != 0, skip: [0, 1, 4, 30][case % 4] };
            let text = case % 2 == 1;
            // a record already transformed in part (before `from`), whole
            // records, and an open one
            let recs: Vec<Vec<u8>> = (0..next(&mut s) % 30).map(|_| record(&mut s)).collect();
            let open = record(&mut s);
            let head = record(&mut s);
            let mut bases = b"done".to_vec();
            let from = bases.len();
            let mut ends = Vec::new();
            for r in &recs {
                bases.extend_from_slice(r);
                ends.push(bases.len());
            }
            bases.extend_from_slice(&open);
            // the first record goes on from a state `head` left
            let mut run0 = x.start(text);
            let mut hb = head.clone();
            x.apply(&mut run0, &mut hb, 0, head.len(), 0);
            for threads in [1, 2, 3, 8] {
                let (mut b, mut e, mut run) = (bases.clone(), ends.clone(), run0);
                x.apply_arena(&mut b, &mut e, from, &mut run, text, threads);
                // the reference: each record on its own
                let mut want = b"done".to_vec();
                let mut want_ends = Vec::new();
                let mut st = run0;
                let all: Vec<&Vec<u8>> = recs.iter().chain([&open]).collect();
                for (i, r) in all.iter().enumerate() {
                    let mut rb = r.to_vec();
                    let w = x.apply(&mut st, &mut rb, 0, r.len(), 0);
                    want.extend_from_slice(&rb[..w]);
                    if i < recs.len() {
                        want_ends.push(want.len());
                        st = x.start(text);
                    }
                }
                assert_eq!(b, want, "case {case}, {threads} threads");
                assert_eq!(e, want_ends, "case {case}, {threads} threads");
                assert_eq!(run, st, "case {case}, {threads} threads: the open record's state");
            }
        }
    }
}
