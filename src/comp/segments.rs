//! Maximal-scoring segments of a stream of scores (Ruzzo and Tompa 1999).
//!
//! Stand-in: the items [`organelle`](super::organelle) uses, with the names
//! agreed for the per-window track. The track's own module replaces this
//! file.

/// A segment of positions `start..end` (half-open) and its summed score.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment {
    /// The first position.
    pub start: usize,
    /// One past the last position.
    pub end: usize,
    /// The scores summed over the segment (positive).
    pub score: f64,
}

/// A candidate: positions `start..end`, the running total before `start`
/// (`l`) and at `end` (`r`), and the rightmost earlier candidate whose `l`
/// is lower than this one's.
#[derive(Clone, Copy, Debug)]
struct Cand {
    start: usize,
    end: usize,
    l: f64,
    r: f64,
    prev: Option<usize>,
}

/// All maximal-scoring segments of the scores pushed, in linear time and
/// in one pass (Ruzzo and Tompa's algorithm): disjoint, each with a
/// positive score, none extendable or mergeable to score more.
///
/// ```
/// use mmkt::comp::segments::Segmenter;
/// let mut s = Segmenter::new();
/// for x in [1.0, -0.25, 1.0, -3.0, 2.0] {
///     s.push(x);
/// }
/// let segs: Vec<(usize, usize)> = s.finish().iter().map(|g| (g.start, g.end)).collect();
/// assert_eq!(segs, [(0, 3), (4, 5)]);
/// ```
#[derive(Clone, Debug, Default)]
pub struct Segmenter {
    cands: Vec<Cand>,
    cum: f64,
    n: usize,
}

impl Segmenter {
    /// No scores yet.
    pub fn new() -> Segmenter {
        Segmenter::default()
    }

    /// The score of the next position.
    pub fn push(&mut self, score: f64) {
        let i = self.n;
        self.n += 1;
        if score > 0.0 {
            let mut c = Cand { start: i, end: i + 1, l: self.cum, r: self.cum + score, prev: None };
            loop {
                // the rightmost candidate with a lower total before it
                let mut j = self.cands.len().checked_sub(1);
                while let Some(x) = j {
                    if self.cands[x].l < c.l {
                        break;
                    }
                    j = self.cands[x].prev;
                }
                match j {
                    Some(x) if self.cands[x].r < c.r => {
                        c.start = self.cands[x].start;
                        c.l = self.cands[x].l;
                        self.cands.truncate(x);
                    }
                    found => {
                        c.prev = found;
                        self.cands.push(c);
                        break;
                    }
                }
            }
        }
        self.cum += score;
    }

    /// The maximal-scoring segments, in order.
    pub fn finish(self) -> Vec<Segment> {
        self.cands.into_iter().map(|c| Segment { start: c.start, end: c.end, score: c.r - c.l }).collect()
    }
}
