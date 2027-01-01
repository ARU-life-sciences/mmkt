//! Lists of k-mers: reading them, and a k-mer table made from one
//! (`mmkt build`). There is no FastK program for this; the table written
//! is an ordinary FastK table, which FastK's tools and every mmkt command
//! read.
//!
//! A list is text, one k-mer per line, optionally followed by other fields
//! (tab- or space-separated): `mmkt table -A` output, the k-mer column of
//! `mmkt enrich`, or markers from any other tool. A k-mer and its reverse
//! complement are one k-mer, as in a table. Each line counts as one
//! occurrence of its k-mer, as if it were a sequence of k bases counted by
//! `mmkt count`, or with [`ListOptions::counts`] as many occurrences as its
//! second field says; repeats add up, and counts stop at 32767
//! ([`MAX_COUNT`]).
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-listmod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::list::{KmerList, ListOptions};
//! use mmkt::{Table, TableOptions};
//!
//! // ttttt is the reverse complement of aaaaa: one k-mer, listed twice
//! let text = "kmer\tcluster\nAAAAA\t1\nacgta\t2\nTTTTT\t1\n";
//! let list = KmerList::parse(text.as_bytes(), "markers.tsv", &ListOptions::default())?;
//! assert_eq!((list.k(), list.len(), list.lines()), (5, 2, 3));
//!
//! let stub = list.write_table(dir.join("markers"), &TableOptions::default())?;
//! let t = Table::open(&stub)?;
//! let all: Vec<String> = t.iter().map(|(x, c)| format!("{x} {c}")).collect();
//! assert_eq!(all, ["aaaaa 2", "acgta 1"]);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```

use std::io::BufRead;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::count::TableOptions;
use crate::error::IoContext;
use crate::fastk::ktab::{write_ktab, Keys, Piece};
use crate::kmer::{with_code, Code, ENCODE};
use crate::{Error, Kmer, Result, MAX_COUNT, MAX_K, MIN_K};

/// How the lines of a list are read.
#[derive(Clone, Debug, Default)]
pub struct ListOptions {
    /// The k-mers' length; `None` (the default) = the first k-mer's. Every
    /// k-mer must have it.
    pub k: Option<usize>,
    /// Take each line's second field as its k-mer's count (lines with a
    /// count of 0 are left out); by default every line counts 1.
    pub counts: bool,
}

/// A set of distinct canonical k-mers of one length, with counts, in table
/// order (by their codes). See the [module docs](self).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KmerList {
    k: usize,
    codes: Vec<u128>,
    counts: Vec<u16>,
    lines: u64,
}

impl KmerList {
    /// Reads the list in the file `path` (`-` is stdin). Blank lines and
    /// lines starting with `#` are skipped, and so is a first line whose
    /// first field is `kmer` (a header).
    pub fn read(path: impl AsRef<Path>, opts: &ListOptions) -> Result<KmerList> {
        let path = path.as_ref();
        if path == Path::new("-") {
            return KmerList::parse(std::io::stdin().lock(), "stdin", opts);
        }
        let f = std::fs::File::open(path).at(path)?;
        KmerList::parse(std::io::BufReader::with_capacity(1 << 20, f), &path.display().to_string(), opts)
    }

    /// Reads a list from `r`; `name` is the list's name in error messages.
    /// See [`read`](KmerList::read).
    pub fn parse(mut r: impl BufRead, name: &str, opts: &ListOptions) -> Result<KmerList> {
        let mut k = opts.k;
        if let Some(k) = k {
            check_k(k)?;
        }
        let mut pairs: Vec<(u128, u16)> = Vec::new();
        let (mut line, mut n, mut data) = (Vec::new(), 0u64, false);
        loop {
            line.clear();
            if r.read_until(b'\n', &mut line).map_err(|e| Error::io(name, e))? == 0 {
                break;
            }
            n += 1;
            let mut fields = line.split(|b| b.is_ascii_whitespace()).filter(|f| !f.is_empty());
            let Some(first) = fields.next() else { continue };
            if first[0] == b'#' {
                continue;
            }
            let header = !data && first.eq_ignore_ascii_case(b"kmer");
            data = true;
            if header {
                continue;
            }
            let at = |msg: String| Error::Invalid(format!("{name}, line {n}: {msg}"));
            let len = *k.get_or_insert(first.len());
            if first.len() != len {
                return Err(at(format!("{} has {} bases, not k = {len}", String::from_utf8_lossy(first), first.len())));
            }
            check_k(len).map_err(|e| at(e.to_string()))?;
            let mut x = 0u128;
            for &b in first {
                let c = ENCODE[b as usize];
                if c > 3 {
                    return Err(at(format!("{} is not a k-mer (a, c, g, t only)", String::from_utf8_lossy(first))));
                }
                x = (x << 2) | c as u128;
            }
            let x = x.min(x.revcomp(len));
            let count = if opts.counts {
                let f = fields.next().ok_or_else(|| at("no count (the second field)".into()))?;
                let s = std::str::from_utf8(f).unwrap_or("");
                let c: u64 = s.parse().map_err(|_| at(format!("{:?} is not a count", String::from_utf8_lossy(f))))?;
                if c == 0 {
                    continue;
                }
                c.min(MAX_COUNT as u64) as u16
            } else {
                1
            };
            pairs.push((x, count));
        }
        let lines = pairs.len() as u64;
        let k = k.ok_or_else(|| Error::Invalid(format!("{name} lists no k-mers, and no k was given")))?;
        let mut list = KmerList::from_codes(k, pairs);
        list.lines = lines;
        Ok(list)
    }

    /// The list of `kmers` (any orientation) with their counts; repeats
    /// add up (to at most [`MAX_COUNT`]), and counts of 0 are left out.
    /// Errors if a k-mer's length is not `k`.
    pub fn from_kmers(k: usize, kmers: impl IntoIterator<Item = (Kmer, u16)>) -> Result<KmerList> {
        check_k(k)?;
        let mut pairs = Vec::new();
        for (x, c) in kmers {
            if x.k() != k {
                return Err(Error::Invalid(format!("{x} has {} bases, not k = {k}", x.k())));
            }
            if c > 0 {
                pairs.push((x.canonical().bits(), c.min(MAX_COUNT)));
            }
        }
        let lines = pairs.len() as u64;
        let mut list = KmerList::from_codes(k, pairs);
        list.lines = lines;
        Ok(list)
    }

    /// Sorts canonical codes and adds up the counts of repeats.
    pub(crate) fn from_codes(k: usize, mut pairs: Vec<(u128, u16)>) -> KmerList {
        pairs.par_sort_unstable_by_key(|p| p.0);
        let (mut codes, mut counts) = (Vec::with_capacity(pairs.len()), Vec::with_capacity(pairs.len()));
        for (x, c) in pairs {
            if codes.last() == Some(&x) {
                let last = counts.last_mut().unwrap();
                *last = (*last as u32 + c as u32).min(MAX_COUNT as u32) as u16;
            } else {
                codes.push(x);
                counts.push(c);
            }
        }
        KmerList { k, codes, counts, lines: 0 }
    }

    /// The k-mers' length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Distinct k-mers.
    pub fn len(&self) -> usize {
        self.codes.len()
    }

    /// No k-mers?
    pub fn is_empty(&self) -> bool {
        self.codes.is_empty()
    }

    /// The k-mers read (lines with a k-mer, or k-mers given), repeats
    /// included.
    pub fn lines(&self) -> u64 {
        self.lines
    }

    /// The k-mers (canonical) and their counts, in table order.
    pub fn iter(&self) -> impl Iterator<Item = (Kmer, u16)> + '_ {
        self.codes.iter().zip(&self.counts).map(|(&x, &c)| (Kmer::from_bits(x, self.k), c))
    }

    /// The k-mers' codes (canonical, in order).
    pub(crate) fn codes(&self) -> &[u128] {
        &self.codes
    }

    /// Writes the list as the table `<prefix>.ktab` (FastK's layout, with
    /// `opts.parts` hidden part files), keeping the k-mers with counts of
    /// at least `opts.min_count`. Returns the stub's path. The table has no
    /// side file of true counts past the cap ([`over`](crate::over)): a
    /// list read from a table does not carry its side file over.
    pub fn write_table(&self, prefix: impl AsRef<Path>, opts: &TableOptions) -> Result<PathBuf> {
        let prefix = prefix.as_ref();
        with_code!(self.k, C => {
            let piece = Piece { base: C::default(), keys: Keys::U128(&self.codes), counts: &self.counts };
            crate::util::with_threads(opts.threads, || write_ktab(prefix, self.k, &[piece], opts.min_count.max(1), opts.parts))??;
        });
        Ok(crate::fastk::ktab_paths(prefix, 1).0)
    }
}

/// Errors unless a table can hold k-mers of length `k`.
fn check_k(k: usize) -> Result<()> {
    if (MIN_K..=MAX_K).contains(&k) {
        Ok(())
    } else {
        Err(Error::BadK { k, min: MIN_K, max: MAX_K })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str, opts: &ListOptions) -> Result<KmerList> {
        KmerList::parse(text.as_bytes(), "list", opts)
    }

    #[test]
    fn header_comments_counts_and_errors() {
        let l = parse("# made by hand\nKMER count\n\nacgtt 3\nAACGT\t4 x\nggggg 0\n", &ListOptions { counts: true, ..Default::default() }).unwrap();
        // acgtt and aacgt are one k-mer; ggggg (count 0) is left out
        let got: Vec<String> = l.iter().map(|(x, c)| format!("{x}:{c}")).collect();
        assert_eq!(got, ["aacgt:7"]);
        assert_eq!(l.lines(), 2);
        // a header only as the first data line
        assert!(parse("acgta\nkmer\n", &ListOptions::default()).unwrap_err().to_string().contains("line 2"));
        let e = parse("acgta\nacgt\n", &ListOptions::default()).unwrap_err().to_string();
        assert!(e.contains("line 2") && e.contains("not k = 5"), "{e}");
        assert!(parse("acgna\n", &ListOptions::default()).unwrap_err().to_string().contains("not a k-mer"));
        assert!(parse("acgta\n", &ListOptions { counts: true, ..Default::default() }).unwrap_err().to_string().contains("no count"));
        assert!(parse("acgt\n", &ListOptions::default()).is_err()); // k = 4
        assert!(parse("# nothing\n", &ListOptions::default()).is_err());
        assert_eq!(parse("", &ListOptions { k: Some(7), ..Default::default() }).unwrap().len(), 0);
    }

    #[test]
    fn counts_saturate() {
        let l = parse("aaaaa 30000\nttttt 30000\n", &ListOptions { counts: true, ..Default::default() }).unwrap();
        assert_eq!(l.iter().next().unwrap().1, MAX_COUNT);
        let l = parse("aaaaa 99999999999\n", &ListOptions { counts: true, ..Default::default() }).unwrap();
        assert_eq!(l.iter().next().unwrap().1, MAX_COUNT);
    }
}
