//! Maximal scoring segments of a stream of scores (Ruzzo and Tompa 1999),
//! for cutting a per-position track into the stretches where a signal holds.
//!
//! Give every position a score, positive where the signal is there and
//! negative where it is not; the maximal segments are the stretches whose
//! scores add up to more than any stretch that overlaps them, found in one
//! pass over the scores (linear time). [`Segmenter`] takes the scores one
//! position at a time and so finds segments across the pieces a long
//! sequence is read in. A segment is final once the running total of the
//! scores falls to its lowest yet, as nothing later can join it then; the
//! segmenter keeps only the segments not yet final, so its memory stays
//! small whatever the length of the sequence.
//!
//! `mmkt comp` scores each k-mer position +1 where the reads imply at least
//! about twice the copies the assemblies hold, and -1 elsewhere: the
//! segments are the collapsed stretches, with exact ends.
//!
//! ```
//! use mmkt::comp::segments::{Segment, Segmenter};
//!
//! let scores = [-1., 2., -1., 2., -5., 1., 1., -3.];
//! let mut s = Segmenter::new();
//! for x in scores {
//!     s.push(x);
//! }
//! // 2 - 1 + 2 at positions 1..4, then 1 + 1 at 5..7
//! assert_eq!(
//!     s.finish(),
//!     [Segment { start: 1, end: 4, score: 3. }, Segment { start: 5, end: 7, score: 2. }]
//! );
//! ```

/// A maximal segment: positions `start..end` (half-open, numbered from 0 in
/// the order [`Segmenter::push`] got them) and the sum of their scores.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment {
    /// The first position.
    pub start: usize,
    /// The position after the last.
    pub end: usize,
    /// The sum of the positions' scores (positive).
    pub score: f64,
}

/// A segment that may still grow: its ends, the running total before its
/// first position (`low`) and after its last (`high`), and the nearest one
/// to its left with a lower `low`.
#[derive(Clone, Copy, Debug)]
struct Open {
    start: usize,
    end: usize,
    low: f64,
    high: f64,
    lower: Option<usize>,
}

/// Finds the maximal scoring segments of scores given one position at a
/// time ([`push`](Segmenter::push)), in linear time; [`finish`](Segmenter::finish)
/// gives them in order. Optionally keeps the sums of other values over each
/// segment ([`sums`](Segmenter::sums), [`push_values`](Segmenter::push_values)),
/// and leaves out segments scoring under a least score
/// ([`min_score`](Segmenter::min_score)).
///
/// Ties go to the shorter segment: a stretch that adds nothing to a
/// segment's score is not joined to it.
///
/// ```
/// use mmkt::comp::segments::Segmenter;
///
/// // two collapsed stretches; the short one scores under 3 and is left out
/// let mut s = Segmenter::new().min_score(3.).sums(1);
/// for (i, x) in [1., 1., 1., 1., -1., -1., -1., 1., 1., -1.].into_iter().enumerate() {
///     s.push_values(x, &[i as f64]); // the sum of the positions, say
/// }
/// let segs = s.finish_with_sums();
/// assert_eq!(segs.len(), 1);
/// assert_eq!((segs[0].0.start, segs[0].0.end, segs[0].0.score), (0, 4, 4.));
/// assert_eq!(segs[0].1, [6.]); // 0 + 1 + 2 + 3
/// ```
#[derive(Clone, Debug, Default)]
pub struct Segmenter {
    /// Positions given.
    pos: usize,
    /// The running total of the scores.
    total: f64,
    /// Its lowest value so far (0 before any score).
    lowest: f64,
    min_score: f64,
    /// Values summed per segment.
    nsums: usize,
    /// The running totals of the values, over the positions given.
    sums: Vec<f64>,
    /// The positive run being read: its first position and the running
    /// total before it, with the running values then.
    run: Option<(usize, f64)>,
    run_sums: Vec<f64>,
    open: Vec<Open>,
    /// The running values at each open segment's start, then at its end
    /// (`2 * nsums` per segment, as `open`).
    open_sums: Vec<f64>,
    done: Vec<Segment>,
    /// The values summed over each done segment (`nsums` per segment).
    done_sums: Vec<f64>,
}

impl Segmenter {
    /// A segmenter keeping every maximal segment, with no values summed.
    pub fn new() -> Segmenter {
        Segmenter::default()
    }

    /// Leaves out segments scoring under `score` (default 0: none left
    /// out, as every maximal segment scores above 0).
    pub fn min_score(mut self, score: f64) -> Segmenter {
        self.min_score = score;
        self
    }

    /// Sums `n` values over each segment, given with each position's score
    /// by [`push_values`](Segmenter::push_values) (default none).
    ///
    /// # Panics
    ///
    /// If any position was given already.
    pub fn sums(mut self, n: usize) -> Segmenter {
        assert_eq!(self.pos, 0, "Segmenter::sums must come before the first position");
        self.nsums = n;
        self.sums = vec![0.; n];
        self.run_sums = vec![0.; n];
        self
    }

    /// Positions given so far.
    pub fn position(&self) -> usize {
        self.pos
    }

    /// The next position's score, with values of 0 if values are summed.
    pub fn push(&mut self, score: f64) {
        self.push_values(score, &[]);
    }

    /// The next position's score and its values to sum (the first
    /// [`sums`](Segmenter::sums) of them; missing ones count as 0).
    pub fn push_values(&mut self, score: f64, values: &[f64]) {
        if score > 0. {
            if self.run.is_none() {
                self.run = Some((self.pos, self.total));
                self.run_sums.copy_from_slice(&self.sums);
            }
            self.total += score;
        } else {
            self.close_run();
            self.total += score;
            if self.total <= self.lowest {
                self.lowest = self.total;
                self.settle();
            }
        }
        for (s, v) in self.sums.iter_mut().zip(values) {
            *s += v;
        }
        self.pos += 1;
    }

    /// The maximal segments, in order.
    pub fn finish(self) -> Vec<Segment> {
        self.finish_with_sums().into_iter().map(|(s, _)| s).collect()
    }

    /// The maximal segments, in order, each with the sums of its positions'
    /// values.
    pub fn finish_with_sums(mut self) -> Vec<(Segment, Vec<f64>)> {
        self.close_run();
        self.settle();
        let n = self.nsums;
        self.done.iter().enumerate().map(|(i, &s)| (s, self.done_sums[i * n..(i + 1) * n].to_vec())).collect()
    }

    /// Ends the positive run being read (at the current position): it is a
    /// new segment to place.
    fn close_run(&mut self) {
        let Some((start, low)) = self.run.take() else { return };
        let n = self.nsums;
        let mut seg = Open { start, end: self.pos, low, high: self.total, lower: None };
        let mut ends = [self.run_sums.as_slice(), self.sums.as_slice()].concat();
        loop {
            // the nearest open segment to the left with a lower start total
            let mut j = self.open.len().checked_sub(1);
            while let Some(i) = j {
                if self.open[i].low < seg.low {
                    break;
                }
                j = self.open[i].lower;
            }
            match j {
                Some(i) if self.open[i].high < seg.high => {
                    // it joins the new one, with all between them
                    let mut joined = self.open[i];
                    joined.end = seg.end;
                    joined.high = seg.high;
                    let mut e = self.open_sums[2 * n * i..2 * n * i + n].to_vec();
                    e.extend_from_slice(&ends[n..]);
                    self.open.truncate(i);
                    self.open_sums.truncate(2 * n * i);
                    seg = joined;
                    ends = e;
                }
                _ => {
                    seg.lower = j;
                    self.open.push(seg);
                    self.open_sums.extend_from_slice(&ends);
                    return;
                }
            }
        }
    }

    /// Moves every open segment to the done ones (those scoring enough):
    /// the running total is at its lowest, so none can grow.
    fn settle(&mut self) {
        let n = self.nsums;
        for (i, o) in self.open.iter().enumerate() {
            let score = o.high - o.low;
            if score >= self.min_score {
                self.done.push(Segment { start: o.start, end: o.end, score });
                let s = &self.open_sums[2 * n * i..2 * n * (i + 1)];
                self.done_sums.extend((0..n).map(|v| s[n + v] - s[v]));
            }
        }
        self.open.clear();
        self.open_sums.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The maximal segments by their recursive definition: the best
    /// stretch (the shortest of the best, then the leftmost), then the
    /// maximal segments left and right of it.
    fn brute(x: &[f64], from: usize, to: usize, out: &mut Vec<(usize, usize)>) {
        let mut best: Option<(f64, usize, usize)> = None;
        for a in from..to {
            let mut s = 0.;
            for (b, v) in x.iter().enumerate().take(to).skip(a) {
                s += v;
                let better = match best {
                    None => s > 0.,
                    Some((v, ba, bb)) => s > v + 1e-9 || ((s - v).abs() <= 1e-9 && b - a < bb - ba),
                };
                if better {
                    best = Some((s, a, b));
                }
            }
        }
        if let Some((_, a, b)) = best {
            brute(x, from, a, out);
            out.push((a, b + 1));
            brute(x, b + 1, to, out);
        }
    }

    #[test]
    fn as_the_definition_on_random_scores() {
        let mut r = 12345u64;
        let mut next = || {
            r ^= r << 13;
            r ^= r >> 7;
            r ^= r << 17;
            r
        };
        for case in 0..1200 {
            let n = 1 + (next() % 60) as usize;
            // real-valued scores (no ties), then +1/-1 as the copy-number
            // track scores (ties everywhere), then small integers
            let x: Vec<f64> = match case % 3 {
                0 => (0..n).map(|_| (next() % 2001) as f64 / 100. - 11.).collect(),
                1 => (0..n).map(|_| if next() % 5 < 2 { 1. } else { -1. }).collect(),
                _ => (0..n).map(|_| (next() % 5) as f64 - 2.).collect(),
            };
            let mut want = Vec::new();
            brute(&x, 0, n, &mut want);
            let mut s = Segmenter::new().sums(1);
            for (i, &v) in x.iter().enumerate() {
                s.push_values(v, &[i as f64]);
            }
            let got = s.finish_with_sums();
            let ends: Vec<(usize, usize)> = got.iter().map(|(g, _)| (g.start, g.end)).collect();
            assert_eq!(ends, want, "case {case}: {x:?}");
            for (g, sums) in &got {
                let score: f64 = x[g.start..g.end].iter().sum();
                assert!((g.score - score).abs() < 1e-6);
                assert_eq!(sums[0], (g.start..g.end).sum::<usize>() as f64);
            }
        }
    }

    #[test]
    fn ties_and_least_scores() {
        let mut s = Segmenter::new();
        for x in [1., -1., 1.] {
            s.push(x);
        }
        // the whole also scores 1, but the shorter ones are kept
        assert_eq!(s.finish(), [Segment { start: 0, end: 1, score: 1. }, Segment { start: 2, end: 3, score: 1. }]);
        let mut s = Segmenter::new().min_score(2.);
        for x in [1., -1., 1., 1., -3., 1.] {
            s.push(x);
        }
        assert_eq!(s.finish(), [Segment { start: 2, end: 4, score: 2. }]);
        assert!(Segmenter::new().finish().is_empty());
        let mut s = Segmenter::new();
        s.push(-1.);
        s.push(0.);
        assert!(s.finish().is_empty());
    }

    #[test]
    fn long_stream_settles() {
        // a positive stretch every 1000 positions in a million: open
        // segments never pile up
        let mut s = Segmenter::new().min_score(5.);
        let mut most = 0;
        for i in 0..1_000_000usize {
            s.push(if i % 1000 < 10 { 1. } else { -1. });
            most = most.max(s.open.len());
        }
        assert!(most <= 2, "{most}");
        let segs = s.finish();
        assert_eq!(segs.len(), 1000);
        assert_eq!(segs[7], Segment { start: 7000, end: 7010, score: 10. });
    }
}
