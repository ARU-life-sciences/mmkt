//! 2-bit k-mer coding, as FastK: `a=0, c=1, g=2, t=3`, first base in the
//! highest bits, so numeric order of codes is lexicographic order of bases.

use std::fmt;
use std::str::FromStr;

use crate::{Error, Result};

/// Largest k this build counts (k-mers are held in a `u64`).
pub const MAX_K: usize = 32;
/// Smallest k FastK accepts.
pub const MIN_K: usize = 5;

/// Code for a byte: 0..=3 for a/c/g/t in either case, 4 for anything else.
pub(crate) static ENCODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'a' as usize] = 0;
    t[b'A' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'C' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b'G' as usize] = 2;
    t[b't' as usize] = 3;
    t[b'T' as usize] = 3;
    t
};

/// Lower-case base for a 2-bit code (FastK prints k-mers in lower case).
pub(crate) const DECODE: [u8; 4] = *b"acgt";

/// Mask of the low `2k` bits.
#[inline(always)]
pub(crate) const fn mask(k: usize) -> u64 {
    if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 }
}

/// Reverse complement of a k-mer held in the low `2k` bits.
#[inline(always)]
pub(crate) fn revcomp(x: u64, k: usize) -> u64 {
    let x = !x;
    let x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
    let x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    x.swap_bytes() >> (64 - 2 * k)
}

/// Checks k is one this build can count.
pub(crate) fn check_k(k: usize) -> Result<()> {
    if (MIN_K..=MAX_K).contains(&k) {
        Ok(())
    } else {
        Err(Error::BadK { k, min: MIN_K, max: MAX_K })
    }
}

/// A k-mer of up to [`MAX_K`] bases, held as 2-bit codes (`a=0, c=1,
/// g=2, t=3`, first base in the highest bits, so numeric order is
/// alphabetical order). Printed in lower case, as FastK prints k-mers.
/// Tables and counts hold canonical k-mers; lookups such as
/// [`Table::get`](crate::Table::get) take either orientation.
///
/// ```
/// use mmkt::Kmer;
/// let x: Kmer = "TTGCA".parse()?;
/// assert_eq!(x.to_string(), "ttgca");
/// assert_eq!(x.reverse_complement().to_string(), "tgcaa");
/// assert_eq!(x.canonical().to_string(), "tgcaa");
/// assert_eq!(x.gc(), 2);
///
/// let mut buf = [0u8; 5];
/// x.write_bases(&mut buf);
/// assert_eq!(&buf, b"ttgca");
/// assert!(Kmer::from_bytes(b"ACGTN").is_err()); // not DNA
/// # Ok::<(), mmkt::Error>(())
/// ```
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Kmer {
    bits: u64,
    k: u8,
}

impl Kmer {
    /// The k-mer spelled by `seq` (a/c/g/t in either case; its length is k).
    pub fn from_bytes(seq: &[u8]) -> Result<Kmer> {
        if seq.is_empty() || seq.len() > MAX_K {
            return Err(Error::BadK { k: seq.len(), min: 1, max: MAX_K });
        }
        let mut bits = 0u64;
        for &b in seq {
            let c = ENCODE[b as usize];
            if c > 3 {
                return Err(Error::NotDna(String::from_utf8_lossy(seq).into_owned()));
            }
            bits = (bits << 2) | c as u64;
        }
        Ok(Kmer { bits, k: seq.len() as u8 })
    }

    /// The k-mer whose 2-bit codes are the low `2k` bits of `bits`.
    pub fn from_bits(bits: u64, k: usize) -> Kmer {
        assert!((1..=MAX_K).contains(&k), "k must be in 1..={MAX_K}");
        Kmer { bits: bits & mask(k), k: k as u8 }
    }

    /// Its length.
    pub fn k(&self) -> usize {
        self.k as usize
    }

    /// Its 2-bit codes, first base in the highest of the low `2k` bits.
    pub fn bits(&self) -> u64 {
        self.bits
    }

    /// The reverse complement.
    pub fn reverse_complement(&self) -> Kmer {
        Kmer { bits: revcomp(self.bits, self.k()), k: self.k }
    }

    /// The lexicographically smaller of the k-mer and its reverse complement:
    /// the form FastK counts and stores.
    pub fn canonical(&self) -> Kmer {
        let r = revcomp(self.bits, self.k());
        Kmer { bits: self.bits.min(r), k: self.k }
    }

    /// Whether it is its own canonical form.
    pub fn is_canonical(&self) -> bool {
        self.bits <= revcomp(self.bits, self.k())
    }

    /// Number of g and c bases.
    pub fn gc(&self) -> usize {
        (0..self.k()).filter(|&i| matches!((self.bits >> (2 * i)) & 3, 1 | 2)).count()
    }

    /// Writes the bases (lower case) into `out`, which must hold k bytes.
    pub fn write_bases(&self, out: &mut [u8]) {
        let k = self.k();
        for (i, o) in out[..k].iter_mut().enumerate() {
            *o = DECODE[((self.bits >> (2 * (k - 1 - i))) & 3) as usize];
        }
    }
}

impl fmt::Display for Kmer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut buf = [0u8; MAX_K];
        self.write_bases(&mut buf);
        f.write_str(std::str::from_utf8(&buf[..self.k()]).unwrap())
    }
}

impl fmt::Debug for Kmer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Kmer({self})")
    }
}

impl FromStr for Kmer {
    type Err = Error;
    fn from_str(s: &str) -> Result<Kmer> {
        Kmer::from_bytes(s.as_bytes())
    }
}

/// Calls `f(position, canonical)` for every k-mer of `seq` made only of
/// a/c/g/t, where `position` is the index of its first base. K-mers that
/// touch any other byte are skipped, as FastK does.
#[inline(always)]
pub(crate) fn for_each_canonical(seq: &[u8], k: usize, mut f: impl FnMut(usize, u64)) {
    let m = mask(k);
    let shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let c = ENCODE[b as usize] as u64;
        if c > 3 {
            valid = 0;
            continue;
        }
        fwd = ((fwd << 2) | c) & m;
        rev = (rev >> 2) | ((3 - c) << shift);
        valid += 1;
        if valid >= k {
            f(i + 1 - k, fwd.min(rev));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_canonical(s: &[u8]) -> String {
        let f: String = s.iter().map(|&b| (b as char).to_ascii_lowercase()).collect();
        let r: String = f
            .chars()
            .rev()
            .map(|c| match c {
                'a' => 't',
                'c' => 'g',
                'g' => 'c',
                _ => 'a',
            })
            .collect();
        f.min(r)
    }

    #[test]
    fn revcomp_all_k() {
        for k in 1..=32 {
            let s: Vec<u8> = (0..k).map(|i| b"ACGTTGCAAC"[i % 10]).collect();
            let x = Kmer::from_bytes(&s).unwrap();
            assert_eq!(x.canonical().to_string(), naive_canonical(&s), "k={k}");
            assert_eq!(x.reverse_complement().reverse_complement(), x);
        }
    }

    #[test]
    fn rolling_matches_naive() {
        let seq = b"ACGTNacgtaGGTTCAxTTTTTTTTTTAGCATCGATCG";
        for k in [5usize, 6, 7, 8] {
            let mut got = Vec::new();
            for_each_canonical(seq, k, |p, c| got.push((p, Kmer::from_bits(c, k).to_string())));
            let mut want = Vec::new();
            for p in 0..=seq.len() - k {
                let w = &seq[p..p + k];
                if w.iter().all(|&b| ENCODE[b as usize] < 4) {
                    want.push((p, naive_canonical(w)));
                }
            }
            assert_eq!(got, want, "k={k}");
        }
    }
}
