//! K-mer count histograms, in FastK's `.hist` format.
//!
//! A histogram has a frequency range `[low, high]`. Entry `f` is the number
//! of distinct k-mers occurring `f` times ("unique" mode) or the number of
//! k-mer instances of those k-mers ("instance" mode, `f` times as many).
//! The end entries are open: `low` holds everything at or below it and
//! `high` everything at or above it, so the entries always sum to the
//! whole data set. Counting gives `[1, 32767]`.

use std::io::{self, Read, Write};
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use crate::error::IoContext;
use crate::fastk::{fastk_path, root_name};
use crate::util::comma;
use crate::{Error, Result};

/// Highest count FastK keeps (32,767); larger counts are clipped to it.
/// The histogram keeps the true number of instances of clipped k-mers.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// use mmkt::{Counter, MAX_COUNT};
/// let poly_a = vec![b'A'; 40_004]; // aaaaa 40,000 times
/// let c = Counter::new(5)?.threads(2).count_seqs([&poly_a])?;
/// assert_eq!(c.get("aaaaa".parse()?), Some(MAX_COUNT));
/// assert_eq!(c.histogram().get(MAX_COUNT.into()), 1);
/// assert_eq!(c.histogram().instances(), 40_000);
/// # Ok(()) }
/// ```
pub const MAX_COUNT: u16 = 0x7fff;

/// A k-mer count histogram, as FastK's `.hist` (read by Histex,
/// GeneScope.FK and MerquryFK).
///
/// Entry `f` is the number of distinct k-mers seen `f` times (unique mode,
/// the default) or the number of their instances (instance mode,
/// [`set_unique(false)`](Histogram::set_unique)). The end entries `low`
/// and `high` are open: they hold everything at or below `low`, at or
/// above `high`.
///
/// Frequencies are `u32`: counting gives `[1, 32767]` ([`MAX_COUNT`]), but
/// a histogram's range may reach past it (Logex `-h1:100000`; the top
/// entry then holds everything at or above 32767). Entries are `i64`, as
/// FastK stores them. A histogram read from a file carries its
/// [name](Histogram::name) for [`print_hist`]'s report.
///
/// ```
/// # fn main() -> mmkt::Result<()> {
/// use mmkt::Counter;
/// let counts = Counter::new(5)?.count_seqs([b"ACGTACGTAC".as_slice()])?;
/// let h = counts.histogram();
/// assert_eq!(h.k(), 5);
/// // ACGTA = TACGT reversed and CGTAC = GTACG reversed: 2 k-mers, 3 times each
/// assert_eq!(h.distinct(), 2);
/// assert_eq!(h.instances(), 6);
/// assert_eq!(h.get(3), 2);
/// # Ok(()) }
/// ```
#[derive(Clone, Debug)]
pub struct Histogram {
    /// For reports: the file name without extension, or as set.
    name: String,
    k: usize,
    low: u32,
    high: u32,
    unique: bool,
    /// Entries `low..=high`, then the two boundary counts of the other mode
    /// (for `low` and `high`), as libfastk keeps them.
    h: Vec<i64>,
}

/// Two histograms are equal when their contents are (names aside).
impl PartialEq for Histogram {
    fn eq(&self, o: &Histogram) -> bool {
        (self.k, self.low, self.high, self.unique, &self.h) == (o.k, o.low, o.high, o.unique, &o.h)
    }
}
impl Eq for Histogram {}

impl Histogram {
    /// A histogram over `[1, 32767]` from unique counts `unique[f]` for
    /// `f` in `1..=32767` (index 0 unused), with `clipped_instances` the
    /// total number of instances of the k-mers counted in entry 32767.
    pub(crate) fn from_unique(k: usize, unique: &[u64], clipped_instances: u64) -> Histogram {
        let high = MAX_COUNT as u32;
        let mut h = vec![0i64; high as usize + 2];
        for f in 1..=high as usize {
            h[f - 1] = unique.get(f).copied().unwrap_or(0) as i64;
        }
        h[high as usize] = h[0]; // instances at f = 1
        h[high as usize + 1] = clipped_instances as i64;
        Histogram { name: String::new(), k, low: 1, high, unique: true, h }
    }

    /// A histogram of `k`-mers over `[1, 32767]`, as counting makes it,
    /// from `(count, kmers)` pairs: `kmers` distinct k-mers seen `count`
    /// times each. Pairs with the same count add up, pairs with a count or
    /// a number of k-mers of 0 add nothing, and counts above 32767
    /// ([`MAX_COUNT`]) go in its entry, which keeps their true number of
    /// instances, as FastK's does. For counts made elsewhere, such as k-mers
    /// counted in memory, without writing a `.hist` file to read back.
    ///
    /// ```
    /// # fn main() -> mmkt::Result<()> {
    /// use mmkt::{Histogram, MAX_COUNT};
    /// let h = Histogram::from_counts(21, [(1, 500), (15, 40), (16, 60), (15, 2), (40_000, 1)])?;
    /// assert_eq!((h.get(1), h.get(15), h.get(16)), (500, 42, 60));
    /// assert_eq!(h.get(MAX_COUNT.into()), 1);
    /// assert_eq!(h.distinct(), 603);
    /// assert_eq!(h.instances(), 500 + 15 * 42 + 16 * 60 + 40_000);
    /// // the same as counting gives
    /// let c = mmkt::Counter::new(5)?.count_seqs(["ACGTACGTAC"])?;
    /// assert_eq!(&Histogram::from_counts(5, [(3, 2)])?, c.histogram());
    /// # Ok(()) }
    /// ```
    ///
    /// Errors: `k` outside 5..=64.
    pub fn from_counts(k: usize, counts: impl IntoIterator<Item = (u64, u64)>) -> Result<Histogram> {
        crate::kmer::check_k(k)?;
        let top = MAX_COUNT as u64;
        let mut unique = vec![0u64; top as usize + 1];
        let mut clipped = 0u64;
        for (count, kmers) in counts {
            if count == 0 || kmers == 0 {
                continue;
            }
            let f = count.min(top) as usize;
            unique[f] = unique[f].saturating_add(kmers);
            if count >= top {
                clipped = clipped.saturating_add(count.saturating_mul(kmers));
            }
        }
        Ok(Histogram::from_unique(k, &unique, clipped))
    }

    /// A histogram over `low..=high` (`body`, unique k-mers per count) with
    /// the instance totals of the two end bins, as Logex makes them.
    pub(crate) fn from_parts(k: usize, low: u32, high: u32, mut body: Vec<i64>, ilow: i64, ihigh: i64) -> Histogram {
        debug_assert_eq!(body.len(), (high - low) as usize + 1);
        body.push(ilow);
        body.push(ihigh);
        Histogram { name: String::new(), k, low, high, unique: true, h: body }
    }

    /// Reads a FastK `.hist` file (the `.hist` extension may be left off),
    /// written by mmkt or FastK. The file's size is checked against its
    /// header. Its [name](Histogram::name) is the file name up to its last
    /// `.` (FastK's `Root`): `kmers/reads.hist` and `kmers/reads` give `reads`.
    pub fn open(path: impl AsRef<Path>) -> Result<Histogram> {
        let name = root_name(&path.as_ref().to_string_lossy(), None);
        let path = fastk_path(path.as_ref(), "hist");
        let mut f = std::fs::File::open(&path).at(&path)?;
        let size = f.metadata().at(&path)?.len();
        let h = Histogram::read_from(&mut f).map_err(|e| match e {
            Error::Io { source, .. } => Error::format(&path, format!("not a FastK histogram: {source}")),
            Error::Format { msg, .. } => Error::format(&path, format!("not a FastK histogram: {msg}")),
            e => e,
        })?;
        let want = 28 + 8 * (h.high - h.low + 1) as u64;
        if size != want {
            return Err(Error::format(&path, format!("not a FastK histogram: {size} bytes, its header implies {want}")));
        }
        Ok(h.with_name(name))
    }

    /// Reads a histogram in FastK's binary layout from `r`: `k`, `low`,
    /// `high` (`i32`), the instance counts of the two end entries (`i64`),
    /// then one `i64` per frequency `low..=high`, all little-endian.
    pub fn read_from(r: &mut impl Read) -> Result<Histogram> {
        let at = Path::new("<histogram>");
        let mut b4 = [0u8; 4];
        let mut b8 = [0u8; 8];
        let mut int = |r: &mut dyn Read| -> Result<i32> {
            r.read_exact(&mut b4).at(at)?;
            Ok(i32::from_le_bytes(b4))
        };
        let k = int(r)?;
        let low = int(r)?;
        let high = int(r)?;
        if k <= 0 || low < 1 || high < low || high > 1 << 24 {
            return Err(Error::format(at, format!("bad header k={k} low={low} high={high}")));
        }
        let n = (high - low) as usize + 1;
        let mut h = vec![0i64; n + 2];
        let mut int64 = |r: &mut dyn Read| -> Result<i64> {
            r.read_exact(&mut b8).at(at)?;
            Ok(i64::from_le_bytes(b8))
        };
        let ilow = int64(r)?;
        let ihigh = int64(r)?;
        for x in h.iter_mut().take(n) {
            *x = int64(r)?;
        }
        h[n] = ilow;
        h[n + 1] = ihigh;
        Ok(Histogram { name: String::new(), k: k as usize, low: low as u32, high: high as u32, unique: true, h })
    }

    /// Writes it as a FastK `.hist` file (adding `.hist` if missing).
    pub fn write(&self, path: impl AsRef<Path>) -> Result<PathBuf> {
        let path = fastk_path(path.as_ref(), "hist");
        let mut buf = Vec::with_capacity(28 + 8 * self.h.len());
        self.write_to(&mut buf).at(&path)?;
        crate::fastk::write_atomic(&path, &buf)?;
        Ok(path)
    }

    /// Writes FastK's binary layout to `w` (always in unique mode, as FastK).
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// use mmkt::{Counter, Histogram};
    /// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC"])?;
    /// let mut buf = Vec::new();
    /// counts.histogram().write_to(&mut buf)?;
    /// assert_eq!(buf.len(), 28 + 8 * 32767); // a header, then one i64 per count 1..=32767
    /// assert_eq!(&Histogram::read_from(&mut buf.as_slice())?, counts.histogram());
    /// # Ok(()) }
    /// ```
    pub fn write_to(&self, w: &mut impl Write) -> io::Result<()> {
        let mut u = self.clone();
        u.set_unique(true);
        let n = u.h.len() - 2;
        w.write_all(&(u.k as i32).to_le_bytes())?;
        w.write_all(&(u.low as i32).to_le_bytes())?;
        w.write_all(&(u.high as i32).to_le_bytes())?;
        w.write_all(&u.h[n].to_le_bytes())?;
        w.write_all(&u.h[n + 1].to_le_bytes())?;
        let mut body = Vec::with_capacity(8 * n);
        for x in &u.h[..n] {
            body.extend_from_slice(&x.to_le_bytes());
        }
        w.write_all(&body)
    }

    /// The name [`print_hist`]'s report gives it ("Histogram of unique
    /// 21-mers of NAME"): set by [`Histogram::open`] from the file name,
    /// empty for a histogram made in memory unless set with
    /// [`with_name`](Histogram::with_name).
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The histogram with its name set to `name`.
    ///
    /// ```
    /// # fn main() -> mmkt::Result<()> {
    /// let counts = mmkt::Counter::new(5)?.count_seqs(["ACGTACGTAC"])?;
    /// let h = counts.histogram().clone().with_name("sample1");
    /// assert_eq!(h.name(), "sample1");
    /// assert_eq!(&h, counts.histogram()); // names don't affect equality
    /// # Ok(()) }
    /// ```
    pub fn with_name(mut self, name: impl Into<String>) -> Histogram {
        self.name = name.into();
        self
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.k
    }
    /// Lowest frequency (its entry includes everything below).
    pub fn low(&self) -> u32 {
        self.low
    }
    /// Highest frequency (its entry includes everything above).
    pub fn high(&self) -> u32 {
        self.high
    }
    /// Whether entries count distinct k-mers (true) or k-mer instances.
    pub fn is_unique(&self) -> bool {
        self.unique
    }

    /// Entry for frequency `f` (0 outside `[low, high]`).
    pub fn get(&self, f: u32) -> i64 {
        if f < self.low || f > self.high { 0 } else { self.h[(f - self.low) as usize] }
    }

    /// `(frequency, entry)` for every frequency in `[low, high]`.
    pub fn iter(&self) -> impl Iterator<Item = (u32, i64)> + '_ {
        (self.low..=self.high).map(|f| (f, self.get(f)))
    }

    /// Number of distinct k-mers (whatever the mode).
    pub fn distinct(&self) -> i64 {
        let mut u = self.clone();
        u.set_unique(true);
        u.h[..u.h.len() - 2].iter().fold(0i64, |a, &x| a.wrapping_add(x))
    }

    /// Number of k-mer instances (whatever the mode).
    pub fn instances(&self) -> i64 {
        let mut u = self.clone();
        u.set_unique(false);
        u.h[..u.h.len() - 2].iter().fold(0i64, |a, &x| a.wrapping_add(x))
    }

    /// Switches between unique and instance counts.
    pub fn set_unique(&mut self, unique: bool) {
        if self.unique != unique {
            self.toggle();
        }
    }

    fn toggle(&mut self) {
        let n = self.h.len() - 2;
        for i in 1..n.saturating_sub(1) {
            let f = (self.low as usize + i) as i64;
            if self.unique {
                self.h[i] = self.h[i].wrapping_mul(f);
            } else {
                self.h[i] /= f;
            }
        }
        self.unique = !self.unique;
        self.h.swap(n, 0);
        self.h.swap(n + 1, n - 1);
    }

    /// The histogram over `low..=high`, folding what lies outside into the
    /// end entries (libfastk's `Modify_Histogram`; what Histex `-h` shows).
    /// The new range must lie inside the current one. See the [crate
    /// docs](crate#histograms) for an example.
    pub fn with_range(&self, range: RangeInclusive<u32>) -> Result<Histogram> {
        let (low, high) = (*range.start(), *range.end());
        if low > high || low < self.low || high > self.high {
            return Err(Error::Invalid(format!(
                "Range of histogram, [{},{}], does not superset requested range",
                self.low, self.high
            )));
        }
        let mut out = self.clone();
        if low == self.low && high == self.high {
            return Ok(out);
        }
        let (ol, oh) = (self.low as usize, self.high as usize);
        let (l, hh) = (low as usize, high as usize);
        let at = |f: usize| self.h[f - ol];
        let mut under = at(ol);
        let mut over = at(oh);
        for i in ol + 1..=l {
            under = under.wrapping_add(at(i));
        }
        for i in (hh..oh).rev() {
            over = over.wrapping_add(at(i));
        }
        let n = self.h.len() - 2;
        let mut hunder = self.h[n];
        let mut hover = self.h[n + 1];
        for i in ol + 1..=l {
            hunder = hunder.wrapping_add(if self.unique { at(i).wrapping_mul(i as i64) } else { at(i) / i as i64 });
        }
        for i in (hh..oh).rev() {
            hover = hover.wrapping_add(if self.unique { at(i).wrapping_mul(i as i64) } else { at(i) / i as i64 });
        }
        let m = hh - l + 1;
        let mut h = vec![0i64; m + 2];
        h[..m].copy_from_slice(&self.h[l - ol..=hh - ol]);
        h[0] = under;
        h[m - 1] = over;
        h[m] = hunder;
        h[m + 1] = hover;
        out.h = h;
        out.low = low;
        out.high = high;
        Ok(out)
    }

    /// The boundary count of the other mode at `high`, as Histex `-G` uses.
    pub(crate) fn other_mode_high(&self) -> i64 {
        self.h[self.h.len() - 1]
    }
}

/// How [`print_hist`] (`mmkt hist`, Histex) prints a histogram.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HistStyle {
    /// Histex's default report.
    #[default]
    Report,
    /// `-A`: `freq<TAB>count` lines for non-zero entries.
    Ascii,
    /// `-G`: the variant GeneScope.FK reads.
    GeneScope,
}

/// Options for printing a histogram exactly as Histex does.
///
/// | Histex | `HistOptions` |
/// |---|---|
/// | (none) | `HistOptions::default()` |
/// | `-h10:200` | `{ range: Some(10..=200), .. }` |
/// | `-h200` | `{ range: Some(1..=200), .. }` |
/// | `-k` | `{ instances: true, .. }` |
/// | `-A` | `{ style: HistStyle::Ascii, .. }` |
/// | `-G` | `{ style: HistStyle::GeneScope, .. }` |
#[derive(Clone, Debug)]
pub struct HistOptions {
    /// Frequency range; `None` means Histex's default `[1, 100]`, clipped
    /// to the histogram's range.
    pub range: Option<RangeInclusive<u32>>,
    /// Count k-mer instances instead of distinct k-mers (`-k`).
    pub instances: bool,
    /// Report, tab-separated (`-A`), or GeneScope.FK's input (`-G`).
    pub style: HistStyle,
}

impl Default for HistOptions {
    fn default() -> Self {
        HistOptions { range: None, instances: false, style: HistStyle::Report }
    }
}

/// Prints `hist` byte for byte as Histex does (`mmkt hist`). The report's
/// title names it by [`Histogram::name`] (left out when empty).
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// use mmkt::{print_hist, Counter, HistOptions, HistStyle};
///
/// // counts: acgta 3, cgtac 3, aaaaa 2, ccccc 1, ccccg 1
/// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
/// let h = counts.histogram();
///
/// // Histex x (a histogram read from x.hist would be named x already)
/// let h = h.clone().with_name("x");
/// let mut out = Vec::new();
/// print_hist(&mut out, &h, &HistOptions::default())?;
/// assert_eq!(
///     String::from_utf8(out)?,
///     "\nHistogram of unique 5-mers of x\n\
///      \n  Input: 5 unique 5-mers\n\
///      \n     Freq:        Count   Cum. %\n\
///      \x20       3:            2    40.0%\n\
///      \x20       2:            1    60.0%\n\
///      \x20       1:            2   100.0%\n"
/// );
///
/// // Histex -A -k -h2 x: instances, counts 2 and up folded into 2
/// let mut out = Vec::new();
/// let opts = HistOptions { range: Some(1..=2), instances: true, style: HistStyle::Ascii };
/// print_hist(&mut out, &h, &opts)?;
/// assert_eq!(String::from_utf8(out)?, "1\t2\n2\t8\n");
/// # Ok(()) }
/// ```
pub fn print_hist(w: &mut impl Write, hist: &Histogram, opts: &HistOptions) -> Result<()> {
    let mut unique = !opts.instances;
    let (mut low, mut high, mut set) = match &opts.range {
        Some(r) => (*r.start(), *r.end(), true),
        None => (1, 100, false),
    };
    high = high.min(MAX_COUNT as u32);
    let gscope = opts.style == HistStyle::GeneScope;
    let ascii = opts.style != HistStyle::Report;
    if gscope {
        unique = true;
        if set {
            low = 1;
            high = high.max(1000);
        } else {
            high = 1000;
        }
        set = true;
    }
    if set {
        if low < hist.low || high > hist.high {
            return Err(Error::Invalid(format!(
                "Range of histogram, [{},{}], does not superset requested range",
                hist.low, hist.high
            )));
        }
    } else {
        low = low.max(hist.low);
        high = high.min(hist.high);
    }
    let mut h = hist.with_range(low..=high)?;
    h.set_unique(unique);

    let mut out = Vec::new();
    if ascii {
        let top = if gscope { h.other_mode_high() / high as i64 } else { h.get(high) };
        for f in low..=high {
            let c = if f == high { top } else { h.get(f) };
            if c > 0 {
                writeln!(out, "{f}\t{c}").unwrap();
            }
        }
    } else {
        let of = if hist.name.is_empty() { String::new() } else { format!(" of {}", hist.name) };
        if unique {
            write!(out, "\nHistogram of unique {}-mers{of}\n", h.k).unwrap();
        } else {
            write!(out, "\nHistogram of {}-mer instances{of}\n", h.k).unwrap();
        }
        let total: i64 = (low..=high).map(|f| h.get(f)).fold(0i64, |a, x| a.wrapping_add(x));
        write!(out, "\n  Input: {}", comma(total)).unwrap();
        if unique {
            writeln!(out, " unique {}-mers", h.k).unwrap();
        } else {
            writeln!(out, " {}-mer instances", h.k).unwrap();
        }
        if total == 0 {
            write!(out, "\n     Empty\n").unwrap();
        } else {
            write!(out, "\n     Freq:        Count   Cum. %\n").unwrap();
            let mut sum = h.get(high);
            let pct = |s: i64| crate::util::c_fixed(100.0 * s as f64 / total as f64, 5, 1);
            if sum > 0 {
                writeln!(out, " >= {high:5}: {sum:12}   {}%", pct(sum)).unwrap();
            }
            let mut f = high as i64 - 1;
            while f > low as i64 {
                let c = h.get(f as u32);
                sum = sum.wrapping_add(c);
                if c > 0 {
                    writeln!(out, "    {f:5}: {c:12}   {}%", pct(sum)).unwrap();
                }
                f -= 1;
            }
            if high > 1 && h.get(low) > 0 {
                if low == 1 {
                    writeln!(out, "    {:5}: {:12}   100.0%", 1, h.get(1)).unwrap();
                } else {
                    writeln!(out, " <= {low:5}: {:12}   100.0%", h.get(low)).unwrap();
                }
            }
        }
    }
    w.write_all(&out).at(Path::new("<stdout>"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Histogram {
        let mut u = vec![0u64; 32768];
        u[1] = 10;
        u[2] = 4;
        u[3] = 2;
        u[200] = 1;
        u[32767] = 1;
        Histogram::from_unique(21, &u, 40000)
    }

    #[test]
    fn roundtrip_binary() {
        let h = sample();
        let mut buf = Vec::new();
        h.write_to(&mut buf).unwrap();
        assert_eq!(buf.len(), 262164);
        let g = Histogram::read_from(&mut buf.as_slice()).unwrap();
        assert_eq!(g, h);
    }

    #[test]
    fn totals_and_ranges() {
        let h = sample();
        assert_eq!(h.distinct(), 18);
        assert_eq!(h.instances(), 10 + 8 + 6 + 200 + 40000);
        let r = h.with_range(2..=100).unwrap();
        assert_eq!(r.get(2), 14);
        assert_eq!(r.get(100), 2);
        assert_eq!(r.distinct(), 18);
        assert_eq!(r.instances(), h.instances());
    }
}
