//! The peaks of a k-mer histogram, and the depth of one copy they point to.
//!
//! [`Histogram::peaks`] finds the peaks past the error valley;
//! [`Histogram::copy_depth`] finds the depth `d` that puts them on whole
//! multiples of `d` (`d`, `2d`, `3d` ... one peak per number of copies of
//! a k-mer in the genome), whatever the ploidy.
//!
//! On 6,242 ToL HiFi read sets (k = 31) whose GenomeScope 2 fit is 90% or
//! better, the depth was on one of GenomeScope's multiples of its k-mer
//! coverage (the coverage itself, or with one peak the genome's p copies)
//! within 10% for 92% of the 95% with a peak, and within 20% for 96%; it
//! is about 2% under GenomeScope's, a peak's top being a little under its
//! mean. It was right for 95-96% of genomes up to 1% heterozygous, 94% of
//! those 1-2%, 82% of those 2-5% and 70% above, and 86% of those
//! GenomeScope fitted with 3 to 6 copies. The depth of all the copies, `depth * highest_multiple(0.25)`,
//! was within 10% of GenomeScope's for 74%: in a genome more than about 2%
//! heterozygous, the peak of the k-mers on every copy is often under a
//! quarter of the one-copy peak, or not seen at all.
//!
//! ```
//! # fn main() -> mmkt::Result<()> {
//! # let mut seed = 7u64;
//! # let mut rnd = |n: u64| {
//! #     seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
//! #     (seed >> 33) % n
//! # };
//! # let hap1: Vec<u8> = (0..100_000).map(|_| b"ACGT"[rnd(4) as usize]).collect();
//! # let mut hap2 = hap1.clone();
//! # for i in (0..hap2.len()).step_by(60) {
//! #     hap2[i] = if hap2[i] == b'A' { b'C' } else { b'A' };
//! # }
//! // 150 bp reads from two 100 kb haplotypes that differ at one base in 60,
//! // about 15 reads deep each
//! let mut reads = Vec::new();
//! for hap in [&hap1, &hap2] {
//!     for _ in 0..12_000 {
//!         let at = rnd(100_000 - 150) as usize;
//!         reads.push(&hap[at..at + 150]);
//!     }
//! }
//! let h = mmkt::Counter::new(21)?.threads(2).count_seqs(&reads)?.histogram().clone();
//! // the k-mers on one haplotype about 15 times, those on both about 30
//! let cd = h.copy_depth().unwrap();
//! assert!((14.0..17.0).contains(&cd.depth), "{cd:?}");
//! assert_eq!(cd.peaks.iter().map(|p| p.1).collect::<Vec<_>>(), [Some(1), Some(2)]);
//! // the depth of both haplotypes: the highest multiple with a peak at least
//! // a quarter as high as the highest
//! assert_eq!(cd.highest_multiple(0.25), 2);
//! # Ok(()) }
//! ```

use crate::Histogram;

/// A peak of a k-mer histogram ([`Histogram::peaks`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    /// The count at the peak's top, on the histogram smoothed over five
    /// counts.
    pub count: u32,
    /// The top to a fraction of a count: the vertex of the parabola through
    /// the smoothed histogram at `count - 1`, `count` and `count + 1`.
    pub at: f64,
    /// The smoothed height at `count` over that of the highest peak (0-1].
    pub height: f64,
}

/// The depth of one copy, from a histogram's peaks
/// ([`Histogram::copy_depth`]).
#[derive(Clone, Debug, PartialEq)]
pub struct CopyDepth {
    /// How many times a k-mer with one copy in the genome is seen: fitted
    /// to the peaks on its multiples (a weighted least-squares line through
    /// 0 of the peaks' tops on their multiples, weighted by height).
    pub depth: f64,
    /// Every peak of the histogram with its multiple of `depth` (the
    /// copies of its k-mers), or `None` for a peak on no multiple (past
    /// [`MAX_MULTIPLE`] or between two).
    pub peaks: Vec<(Peak, Option<u32>)>,
}

/// The highest multiple of the depth a peak is put on: an octoploid's.
pub const MAX_MULTIPLE: u32 = 8;

impl CopyDepth {
    /// The highest multiple of [`depth`](CopyDepth::depth) whose peak is at
    /// least `min_height` of the highest, at least 1. In a diploid,
    /// `depth * highest_multiple(0.25)` is the depth of the k-mers on both
    /// haplotypes, whether or not the heterozygous peak (at `depth`) is the
    /// higher; a peak at twice the depth of both, the genome's duplicated
    /// k-mers, is lower than a quarter in most genomes.
    pub fn highest_multiple(&self, min_height: f64) -> u32 {
        self.peaks.iter().filter(|(p, _)| p.height >= min_height).filter_map(|&(_, m)| m).max().unwrap_or(1)
    }
}

/// Counts past this are not searched for peaks.
const LIMIT: u32 = 1000;

/// The settings of the peak search and the fit.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Tuning {
    /// How far from a multiple of the depth a peak may be, over the depth.
    pub tol: f64,
    /// How far a peak must rise over the lowest point since the last peak
    /// (or the valley): its height at least `1 + rise` times that.
    pub rise: f64,
    /// Whether the least height is of the highest peak's (else of the
    /// highest point past the valley's).
    pub of_peaks: bool,
    /// The least height of a peak, as a fraction.
    pub min_height: f64,
}

/// The settings used: chosen against GenomeScope (the test
/// `against_genomescope`). A 10% rise turns most of the wrong depths of
/// mmom's peaks (a blip in the error tail taken for a peak) into none.
pub(crate) const TUNING: Tuning = Tuning { tol: 0.2, rise: 0.1, of_peaks: false, min_height: 0.05 };

impl Histogram {
    /// The histogram's peaks, lowest count first: past the error valley
    /// (the first count whose next is no lower), on the distinct k-mers'
    /// histogram smoothed over five counts, local maxima over nine counts
    /// that rise at least 10% over the lowest point since the last peak (or
    /// the valley) and are at least 5% as high as the highest point past
    /// the valley, below count 1,000 and below nine tenths of the
    /// histogram's last count (which holds every higher count). Of two
    /// peaks closer than 5 counts the higher is kept. Empty when there is
    /// none: when the peaks have merged into a slope, or the error tail
    /// hides them.
    pub fn peaks(&self) -> Vec<Peak> {
        self.peaks_with(&TUNING)
    }

    pub(crate) fn peaks_with(&self, t: &Tuning) -> Vec<Peak> {
        let unique;
        let u = if self.is_unique() {
            self
        } else {
            unique = {
                let mut u = self.clone();
                u.set_unique(true);
                u
            };
            &unique
        };
        // the highest count with k-mers
        let Some(top) = u.iter().filter(|&(f, n)| f > 0 && n > 0).map(|(f, _)| f).max() else {
            return Vec::new();
        };
        let limit = top.min(LIMIT) as i64;
        let get = |x: i64| -> f64 {
            if x < 1 {
                return 0.0;
            }
            let n = u.get(x as u32);
            if n > 0 { n as f64 } else { 0.0 }
        };
        let mut valley = 1i64;
        while get(valley + 1) < get(valley) && get(valley + 1) > 0.0 {
            valley += 1;
        }
        // smoothed over x - 2 ..= x + 2, for x in valley + 1 .. limit
        let first = valley + 1;
        let smooth: Vec<f64> = (first..limit).map(|x| (-2..=2).map(|d| get(x + d)).sum::<f64>() / 5.0).collect();
        let at = |x: i64| if x >= first && x < limit { smooth[(x - first) as usize] } else { 0.0 };
        // local maxima over nine counts that rise enough, of two closer than
        // 5 counts the higher
        let mut found: Vec<(i64, f64)> = Vec::new();
        let mut low = f64::INFINITY;
        for (i, &y) in smooth.iter().enumerate() {
            let x = first + i as i64;
            low = low.min(y);
            if y > 0.0 && (x as f64) < 0.9 * limit as f64 && y >= (1.0 + t.rise) * low && (-4..=4).filter(|&d| d != 0).all(|d| y >= at(x + d)) {
                match found.last_mut() {
                    Some(last) if x < last.0 + 5 => {
                        if y > last.1 {
                            *last = (x, y);
                        }
                    }
                    _ => found.push((x, y)),
                }
                low = y;
            }
        }
        let max = if t.of_peaks { found.iter().map(|p| p.1).fold(0.0, f64::max) } else { smooth.iter().copied().fold(0.0, f64::max) };
        found
            .into_iter()
            .filter(|&(_, y)| y > t.min_height * max)
            .map(|(x, y)| {
                let (a, c) = (at(x - 1), at(x + 1));
                let curve = a - 2.0 * y + c;
                let off = if curve < 0.0 { (0.5 * (a - c) / curve).clamp(-0.5, 0.5) } else { 0.0 };
                Peak { count: x as u32, at: x as f64 + off, height: y / max }
            })
            .collect()
    }

    /// The depth of one copy: of the [peaks](Histogram::peaks), the one
    /// whose position `d` best puts the others on whole multiples of it
    /// (`2d`, `3d` ... up to [`MAX_MULTIPLE`]), whatever the ploidy. `None`
    /// when the histogram has no peaks.
    ///
    /// Each peak in turn is taken as `d`; the peaks above it are put, from
    /// the lowest, on the multiple of `d` nearest them when within a fifth
    /// of `d` of it, and `d` is fitted again to the peaks so far after
    /// each. The score is the height of the peaks on multiples, less that
    /// of the peaks on none, less a quarter for each multiple below the
    /// highest with no peak on it (so a low peak cannot claim the real
    /// ones as its 5th and 9th multiples). The highest score wins; on a
    /// tie, the larger `d`.
    ///
    /// The depth is that of one copy, which in a diploid is one
    /// haplotype's: with a heterozygous peak, `d` is its position and the
    /// k-mers on both haplotypes are at `2d`. A genome with one peak (no
    /// heterozygosity seen) gives that peak, whatever its number of copies.
    /// [`CopyDepth::highest_multiple`] gives the multiple of the highest
    /// peak that is the genome's own rather than a duplication's.
    pub fn copy_depth(&self) -> Option<CopyDepth> {
        self.copy_depth_with(&TUNING)
    }

    pub(crate) fn copy_depth_with(&self, t: &Tuning) -> Option<CopyDepth> {
        let peaks = self.peaks_with(t);
        let mut best: Option<(f64, CopyDepth)> = None;
        for i in 0..peaks.len() {
            let (depth, multiples) = fit_from(&peaks, i, t.tol);
            let mut score = 0.0;
            for (p, m) in peaks.iter().zip(&multiples) {
                score += if m.is_some() { p.height } else { -p.height };
            }
            let top = multiples.iter().flatten().copied().max().unwrap_or(1);
            let gaps = (1..top).filter(|&m| !multiples.contains(&Some(m))).count();
            score -= 0.25 * gaps as f64;
            if best.as_ref().is_none_or(|(s, b)| score > *s || (score == *s && depth > b.depth)) {
                let peaks = peaks.iter().copied().zip(multiples).collect();
                best = Some((score, CopyDepth { depth, peaks }));
            }
        }
        best.map(|(_, cd)| cd)
    }
}

/// The depth fitted taking peak `i` as one copy, and each peak's multiple:
/// on one when within `tol` of the depth of it.
fn fit_from(peaks: &[Peak], i: usize, tol: f64) -> (f64, Vec<Option<u32>>) {
    let mut multiples = vec![None; peaks.len()];
    multiples[i] = Some(1);
    let (mut sxy, mut syy) = (peaks[i].height * peaks[i].at, peaks[i].height);
    let mut d = peaks[i].at;
    for (j, p) in peaks.iter().enumerate().skip(i + 1) {
        let m = (p.at / d).round();
        if m >= 2.0 && m <= MAX_MULTIPLE as f64 && (p.at - m * d).abs() <= tol * d {
            multiples[j] = Some(m as u32);
            sxy += p.height * m * p.at;
            syy += p.height * m * m;
            d = sxy / syy;
        }
    }
    (d, multiples)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A histogram over [1, 32767] from distinct k-mers per count.
    fn hist(f: impl Fn(u32) -> f64) -> Histogram {
        let mut u = vec![0u64; 32768];
        for (c, x) in u.iter_mut().enumerate().skip(1) {
            *x = f(c as u32).round().max(0.0) as u64;
        }
        Histogram::from_unique(31, &u, 0)
    }

    /// A Poisson-like bump: `n` k-mers about `mean`.
    fn bump(c: u32, mean: f64, n: f64) -> f64 {
        let sd = mean.sqrt().max(1.0);
        let z = (c as f64 - mean) / sd;
        n * (-0.5 * z * z).exp() / (sd * (2.0 * std::f64::consts::PI).sqrt())
    }

    /// Errors: many k-mers seen once, falling fast.
    fn errors(c: u32) -> f64 {
        5e7 * 0.2f64.powi(c as i32 - 1)
    }

    #[test]
    fn diploids_and_polyploids() {
        // heterozygous diploid: one haplotype's k-mers at 15, both at 30
        let h = hist(|c| errors(c) + bump(c, 15.0, 2e6) + bump(c, 30.0, 4e6));
        let cd = h.copy_depth().unwrap();
        assert!((cd.depth - 15.0).abs() < 0.6, "{cd:?}");
        assert_eq!(cd.peaks.iter().map(|p| p.1).collect::<Vec<_>>(), [Some(1), Some(2)]);
        assert_eq!(cd.highest_multiple(0.25), 2);

        // the heterozygous peak the higher: still d and 2d
        let h = hist(|c| errors(c) + bump(c, 20.0, 6e6) + bump(c, 40.0, 3e6));
        let cd = h.copy_depth().unwrap();
        assert!((cd.depth - 20.0).abs() < 0.6, "{cd:?}");
        assert_eq!(cd.highest_multiple(0.25), 2);

        // homozygous: one peak, which is d
        let h = hist(|c| errors(c) + bump(c, 30.0, 4e6));
        let cd = h.copy_depth().unwrap();
        assert!((cd.depth - 30.0).abs() < 0.6, "{cd:?}");
        assert_eq!(cd.highest_multiple(0.25), 1);

        // autotetraploid: 1 to 4 copies at 25, 50, 75, 100 (deep enough
        // for the peaks to part: two Poisson bumps closer than about two
        // standard deviations make one)
        let h = hist(|c| errors(c) + bump(c, 25.0, 2e6) + bump(c, 50.0, 2e6) + bump(c, 75.0, 2e6) + bump(c, 100.0, 2e6));
        let cd = h.copy_depth().unwrap();
        assert!((cd.depth - 25.0).abs() < 0.6, "{cd:?}");
        assert_eq!(cd.peaks.iter().map(|p| p.1).collect::<Vec<_>>(), [Some(1), Some(2), Some(3), Some(4)]);
        assert_eq!(cd.highest_multiple(0.25), 4);

        // allotetraploid, no 3-copy peak: 25, 50, 100
        let h = hist(|c| errors(c) + bump(c, 25.0, 1e6) + bump(c, 50.0, 4e6) + bump(c, 100.0, 3e6));
        let cd = h.copy_depth().unwrap();
        assert!((cd.depth - 25.0).abs() < 0.6, "{cd:?}");
        assert_eq!(cd.peaks.iter().map(|p| p.1).collect::<Vec<_>>(), [Some(1), Some(2), Some(4)]);

        // a small bump past the valley does not take the real peaks as its
        // 3rd and 6th multiples, and a repeat's peak far out is on none
        let h = hist(|c| errors(c) + bump(c, 12.0, 1.5e5) + bump(c, 36.0, 2e6) + bump(c, 72.0, 4e6) + bump(c, 600.0, 2e6));
        let cd = h.copy_depth().unwrap();
        assert!((cd.depth - 36.0).abs() < 1.0, "{cd:?}");
        let ms: Vec<_> = cd.peaks.iter().map(|p| p.1).collect();
        assert_eq!(ms, [None, Some(1), Some(2), None], "{cd:?}");
    }

    /// The settings against GenomeScope: MMKT_PEAK_PACK names a TSV with a
    /// header and a line per read set (id, group, species, GenomeScope's
    /// ploidy, kcov, heterozygosity and full model fit, then the distinct
    /// k-mers at counts 1 to 1001, comma-separated); MMKT_PEAK_SHOW=
    /// "tol,rise,of_peaks,min_height" lists the wrong ones of a setting.
    /// Not part of the test suite.
    #[test]
    #[ignore]
    fn against_genomescope() {
        let Some(path) = std::env::var_os("MMKT_PEAK_PACK") else { return };
        struct Sp {
            id: String,
            ploidy: f64,
            kcov: f64,
            het: f64,
            h: Histogram,
        }
        let text = std::fs::read_to_string(path).unwrap();
        let mut sp = Vec::new();
        for line in text.lines().skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            let fit: f64 = f[6].parse().unwrap();
            if fit < 0.9 {
                continue;
            }
            let mut u = vec![0u64; 32768];
            for (i, n) in f[7].split(',').enumerate() {
                u[i + 1] = n.parse().unwrap();
            }
            sp.push(Sp { id: f[0].into(), ploidy: f[3].parse().unwrap(), kcov: f[4].parse().unwrap(), het: f[5].parse().unwrap(), h: Histogram::from_unique(31, &u, 0) });
        }
        println!("{} species with a GenomeScope fit >= 90%", sp.len());
        let near = |a: f64, b: f64| (a / b - 1.0).abs() <= 0.1;
        let show = std::env::var("MMKT_PEAK_SHOW").ok();
        for tol in [0.2] {
            for rise in [0.0, 0.05, 0.1, 0.2, 0.3] {
                for of_peaks in [false, true] {
                    for min_height in [0.05, 0.03] {
                        let t = Tuning { tol, rise, of_peaks, min_height };
                        let (mut none, mut ok, mut all25, mut all10, mut n2, mut ok2, mut np, mut okp) = (0, 0, 0, 0, 0, 0, 0, 0);
                        let mut hets = [(0, 0); 5];
                        let (mut ratios, mut ok20) = (Vec::new(), 0);
                        for s in &sp {
                            let p = s.ploidy;
                            let Some(cd) = s.h.copy_depth_with(&t) else {
                                none += 1;
                                continue;
                            };
                            // right: on one of GenomeScope's multiples (one copy,
                            // or, with no heterozygous peak, the genome's p)
                            let m = (1..=p as u32).min_by(|&a, &b| (cd.depth / (a as f64 * s.kcov)).ln().abs().total_cmp(&(cd.depth / (b as f64 * s.kcov)).ln().abs())).unwrap();
                            let r = cd.depth / (m as f64 * s.kcov);
                            ratios.push(r);
                            let good = near(cd.depth, m as f64 * s.kcov);
                            ok20 += ((r - 1.0).abs() <= 0.2) as usize;
                            ok += good as usize;
                            all25 += near(cd.depth * cd.highest_multiple(0.25) as f64, p * s.kcov) as usize;
                            all10 += near(cd.depth * cd.highest_multiple(0.1) as f64, p * s.kcov) as usize;
                            if p == 2.0 {
                                n2 += 1;
                                ok2 += good as usize;
                                let c = [0.005, 0.01, 0.02, 0.05, 1.0].iter().position(|&x| s.het <= x).unwrap();
                                hets[c].0 += 1;
                                hets[c].1 += good as usize;
                            } else {
                                np += 1;
                                okp += good as usize;
                            }
                            if !good && show.as_deref() == Some(&format!("{tol},{rise},{of_peaks},{min_height}")) {
                                let ps: Vec<String> = cd.peaks.iter().map(|(q, m)| format!("{:.1}:{:.2}:{}", q.at, q.height, m.map_or("-".into(), |m| m.to_string()))).collect();
                                println!("  {} p{} kcov {:.1} het {:.3}: d {:.1} {}", s.id, p, s.kcov, s.het, cd.depth, ps.join(","));
                            }
                        }
                        let pc = |a: usize, b: usize| 100.0 * a as f64 / b.max(1) as f64;
                        let hs: Vec<String> = hets.iter().map(|&(n, g)| format!("{:.0}", pc(g, n))).collect();
                        ratios.sort_by(f64::total_cmp);
                        let med = ratios.get(ratios.len() / 2).copied().unwrap_or(0.0);
                        println!(
                            "tol {tol} rise {rise} of_peaks {of_peaks:5} min {min_height}: none {none}, wrong {}, d right {:.1}% (20%: {:.1}%, median ratio {med:.3}; diploid {:.1}%, het <=.5/1/2/5/+ % {}; ploidy>2 {:.1}% of {np}), all copies 1/4 {:.1}%, 1/10 {:.1}%",
                            sp.len() - none - ok,
                            pc(ok, sp.len() - none),
                            pc(ok20, sp.len() - none),
                            pc(ok2, n2),
                            hs.join("/"),
                            pc(okp, np),
                            pc(all25, sp.len() - none),
                            pc(all10, sp.len() - none)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn no_peaks() {
        assert_eq!(hist(errors).copy_depth(), None);
        assert_eq!(hist(|_| 0.0).peaks(), []);
        let one = hist(|c| if c == 1 { 10.0 } else { 0.0 });
        assert_eq!(one.copy_depth(), None);
    }

    /// A histogram of k-mer instances has the same peaks.
    #[test]
    fn instance_mode_same_peaks() {
        let h = hist(|c| errors(c) + bump(c, 15.0, 2e6) + bump(c, 30.0, 4e6));
        let mut i = h.clone();
        i.set_unique(false);
        assert_eq!(h.peaks(), i.peaks());
    }
}
