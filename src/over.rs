//! The true counts of the k-mers whose counts a table stops at
//! [`MAX_COUNT`] (32,767, as FastK stores them).
//!
//! A FastK table holds a count in 16 bits, so a k-mer seen 32,767 times or
//! more is stored with 32,767: rDNA, satellites, telomeres and organelles
//! in deep read sets. [`Overflow`] holds such k-mers with their true counts.
//!
//! Every count that writes a table writes their true counts too, when the
//! table holds any, in a side file beside it, `.ROOT.ktab.over` (hidden
//! like the table's parts, which are all FastK opens, so FastK and
//! MerquryFK read the table as before): `mmkt count -t` and
//! `mmkt compat count -t`,
//! [`Counts::write_table`](crate::Counts::write_table),
//! [`Counter::count_files_to`](crate::Counter::count_files_to) and
//! [`Counter::count_files_profiled_to`](crate::Counter::count_files_profiled_to).
//! `mmkt comp` uses it for the reads' counts past the cap; read it with
//! [`Table::overflow`]. A table with no k-mer at the cap has no side file.
//! Tables made otherwise (by `mmkt merge`, `combine`, `list` or `build`,
//! or by FastK) have none either, and their inputs' side files are not
//! carried over: for those, count the k-mers at the cap again in the reads
//! the table was made from
//! ([`Counter::count_set_exact`](crate::Counter::count_set_exact)), as
//! `mmkt comp --recount` does. True counts of `u32::MAX` (4.3 billion) or
//! more may be given as less.
//!
//! The side file is little-endian: the 8 bytes `MMKTOVER`, the version
//! (`u32`, 1), k (`u32`), the number of entries of the table it was written
//! for (`u64`) and its own number of k-mers (`u64`), then each k-mer's
//! canonical 2-bit code ([`Kmer::bits`], `u128`) and true count (`u64`),
//! in table order. A table written to the same path again takes the side
//! file away (and a count puts its own there); one whose entry count
//! differs from the file's is refused.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-over", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::over::Overflow;
//! use mmkt::{Counter, Kmer, Table, TableOptions};
//!
//! Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC"])?.write_table(dir.join("t"), &TableOptions::default())?;
//! let t = Table::open(dir.join("t"))?;
//! assert!(t.overflow()?.is_none()); // no side file
//!
//! let over = Overflow::new(5, [("TTTTT".parse::<Kmer>()?, 40_000)])?;
//! over.write_for(&t)?;
//! let over = t.overflow()?.unwrap();
//! assert_eq!(over.get("AAAAA".parse()?), Some(40_000)); // canonical: aaaaa
//! assert_eq!(over.get("CCCCC".parse()?), None);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```

use std::path::{Path, PathBuf};

use crate::error::IoContext;
use crate::fastk::split_name;
use crate::{Error, Kmer, Result, Table, MAX_COUNT, MAX_K};

/// The side file's first bytes.
const MAGIC: &[u8; 8] = b"MMKTOVER";
/// The side file's version.
const VERSION: u32 = 1;
/// Bytes before the k-mers.
const HEAD: usize = 32;
/// Bytes a k-mer takes.
const ENTRY: usize = 24;

/// K-mers with their true counts, where a table stops at [`MAX_COUNT`]: see
/// the [module docs](self).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Overflow {
    k: usize,
    bits: Vec<u128>,
    counts: Vec<u64>,
}

impl Overflow {
    /// The k-mers (any orientation) with their true counts; a k-mer given
    /// twice keeps the larger count.
    ///
    /// # Errors
    ///
    /// If `k` is not 1 to [`MAX_K`], or a k-mer's length is not `k`.
    pub fn new(k: usize, kmers: impl IntoIterator<Item = (Kmer, u64)>) -> Result<Overflow> {
        if !(1..=MAX_K).contains(&k) {
            return Err(Error::BadK { k, min: 1, max: MAX_K });
        }
        let mut pairs = Vec::new();
        for (x, n) in kmers {
            if x.k() != k {
                return Err(Error::Invalid(format!("{x} has {} bases, not k = {k}", x.k())));
            }
            pairs.push((x.canonical().bits(), n));
        }
        Ok(Overflow::from_pairs(k, pairs))
    }

    /// From canonical codes with their counts, in any order (a code given
    /// twice keeps the larger count).
    pub(crate) fn from_pairs(k: usize, mut pairs: Vec<(u128, u64)>) -> Overflow {
        pairs.sort_unstable();
        let (mut bits, mut counts): (Vec<u128>, Vec<u64>) = (Vec::with_capacity(pairs.len()), Vec::with_capacity(pairs.len()));
        for (x, n) in pairs {
            if bits.last() == Some(&x) {
                // sorted by count too: the last is the largest
                *counts.last_mut().unwrap() = n;
            } else {
                bits.push(x);
                counts.push(n);
            }
        }
        Overflow { k, bits, counts }
    }

    /// The k-mers' length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// How many k-mers it holds.
    pub fn len(&self) -> usize {
        self.bits.len()
    }

    /// Whether it holds none.
    pub fn is_empty(&self) -> bool {
        self.bits.is_empty()
    }

    /// The true count of a k-mer (either orientation), if held.
    ///
    /// # Panics
    ///
    /// If `kmer.k()` is not [`k`](Overflow::k).
    pub fn get(&self, kmer: Kmer) -> Option<u64> {
        assert_eq!(kmer.k(), self.k, "k-mer length differs from the overflow's k");
        self.get_bits(kmer.canonical().bits())
    }

    /// The true count of the k-mer with canonical code `x`, if held.
    #[inline]
    pub(crate) fn get_bits(&self, x: u128) -> Option<u64> {
        self.bits.binary_search(&x).ok().map(|i| self.counts[i])
    }

    /// The k-mers (canonical) with their true counts, in table order.
    pub fn iter(&self) -> impl Iterator<Item = (Kmer, u64)> + '_ {
        self.bits.iter().zip(&self.counts).map(|(&x, &n)| (Kmer::from_bits(x, self.k), n))
    }

    /// Writes the side file of `table` (`.ROOT.ktab.over` beside it), for
    /// its entries as they are now; [`Table::overflow`] reads it back.
    ///
    /// # Errors
    ///
    /// If the k-mers' k is not the table's, or the file cannot be written.
    pub fn write_for(&self, table: &Table) -> Result<()> {
        if table.k() != self.k {
            return Err(Error::Invalid(format!("the overflow's k ({}) is not the table's ({})", self.k, table.k())));
        }
        self.write_at(&side_path(table.as_fastk().path()), table.len() as u64)
    }

    /// Writes the side file `path` for a table of `entries` entries.
    pub(crate) fn write_at(&self, path: &Path, entries: u64) -> Result<()> {
        let mut b = Vec::with_capacity(HEAD + ENTRY * self.len());
        b.extend_from_slice(MAGIC);
        b.extend_from_slice(&VERSION.to_le_bytes());
        b.extend_from_slice(&(self.k as u32).to_le_bytes());
        b.extend_from_slice(&entries.to_le_bytes());
        b.extend_from_slice(&(self.len() as u64).to_le_bytes());
        for (x, n) in self.bits.iter().zip(&self.counts) {
            b.extend_from_slice(&x.to_le_bytes());
            b.extend_from_slice(&n.to_le_bytes());
        }
        crate::fastk::write_atomic(path, &b)
    }

    /// Writes the side file beside the table a count has just written at
    /// `prefix` (`entries` entries, of the k-mers seen at least `min_count`
    /// times), unless it holds no k-mer or `min_count` leaves its k-mers out
    /// of the table (above [`MAX_COUNT`]).
    pub(crate) fn write_beside(&self, prefix: &Path, min_count: u16, entries: u64) -> Result<()> {
        if self.is_empty() || min_count > MAX_COUNT {
            return Ok(());
        }
        self.write_at(&side_path(prefix), entries)
    }

    /// Reads the side file `path`, written for a table of `k` and `entries`
    /// entries; `None` if there is none.
    pub(crate) fn read_at(path: &Path, k: usize, entries: u64) -> Result<Option<Overflow>> {
        let b = match std::fs::read(path) {
            Ok(b) => b,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(Error::io(path, e)),
        };
        let bad = |why: String| Err(Error::format(path, why));
        let u32_at = |i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
        let u64_at = |i: usize| u64::from_le_bytes(b[i..i + 8].try_into().unwrap());
        if b.len() < HEAD || &b[..8] != MAGIC {
            return bad("not an mmkt overflow file".into());
        }
        if u32_at(8) != VERSION {
            return bad(format!("version {} (this mmkt reads {VERSION})", u32_at(8)));
        }
        let (fk, fe, n) = (u32_at(12) as usize, u64_at(16), u64_at(24));
        if fk != k {
            return bad(format!("k is {fk}, the table's {k}"));
        }
        if fe != entries {
            return bad(format!("written for a table of {fe} entries, but the table has {entries}: remove it, or count the table again"));
        }
        if (b.len() - HEAD) as u64 != n * ENTRY as u64 {
            return bad(format!("{} bytes for {n} k-mers", b.len()));
        }
        let (mut bits, mut counts) = (Vec::with_capacity(n as usize), Vec::with_capacity(n as usize));
        for e in b[HEAD..].as_chunks::<ENTRY>().0 {
            let x = u128::from_le_bytes(e[..16].try_into().unwrap());
            if bits.last().is_some_and(|&l| l >= x) {
                return bad("k-mers out of order".into());
            }
            bits.push(x);
            counts.push(u64::from_le_bytes(e[16..].try_into().unwrap()));
        }
        Ok(Some(Overflow { k, bits, counts }))
    }
}

/// The side file of the table at `path` (with or without `.ktab`):
/// `<dir>/.<root>.ktab.over`.
pub(crate) fn side_path(path: &Path) -> PathBuf {
    let (dir, root) = split_name(path, "ktab");
    dir.join(format!(".{root}.ktab.over"))
}

/// Takes away the side file of the table about to be written at `prefix`,
/// so it never outlives the table it was written for.
pub(crate) fn remove_side(prefix: &Path) -> Result<()> {
    let p = side_path(prefix);
    match std::fs::remove_file(&p) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(e).at(&p),
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn side_file_round_trips_and_checks() {
        let dir = std::env::temp_dir().join(format!("mmkt-test-over-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(".t.ktab.over");
        assert_eq!(side_path(&dir.join("t.ktab")), p);
        assert_eq!(side_path(&dir.join("t")), p);
        let o = Overflow::from_pairs(5, vec![(7, 40_000), (3, 33_000), (7, 50_000)]);
        assert_eq!((o.len(), o.get_bits(7), o.get_bits(3), o.get_bits(4)), (2, Some(50_000), Some(33_000), None));
        o.write_at(&p, 100).unwrap();
        assert_eq!(Overflow::read_at(&p, 5, 100).unwrap(), Some(o.clone()));
        // a table written again, or of another k
        assert!(Overflow::read_at(&p, 5, 101).unwrap_err().to_string().contains("101"));
        assert!(Overflow::read_at(&p, 6, 100).is_err());
        let mut b = std::fs::read(&p).unwrap();
        b.pop();
        std::fs::write(&p, &b).unwrap();
        assert!(Overflow::read_at(&p, 5, 100).is_err());
        remove_side(&dir.join("t")).unwrap();
        assert_eq!(Overflow::read_at(&p, 5, 100).unwrap(), None);
        remove_side(&dir.join("t")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }
}
