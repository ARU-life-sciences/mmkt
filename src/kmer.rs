//! 2-bit k-mer coding, as FastK: `a=0, c=1, g=2, t=3`, first base in the
//! highest bits, so numeric order of codes is lexicographic order of bases.
//!
//! A k-mer's code takes `2k` bits: a `u64` holds it for k <= 32 and a
//! `u128` for k up to 64. Code that handles k-mers is generic over the
//! [`Code`] type and compiled for each; the type is chosen once from k
//! ([`with_code!`]), so k <= 32 runs on 64-bit arithmetic only.

use std::fmt;
use std::str::FromStr;

use crate::radix::Word;
use crate::{Error, Result};

/// Largest k mmkt counts and reads (a k-mer's code fits in a `u128`).
pub const MAX_K: usize = 64;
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

/// The full 2-bit code of a k-mer: `u64` for k <= 32 ([`with_code!`] picks
/// it), `u128` above. Shifts, masks and comparisons come from [`Word`].
pub(crate) trait Code: Word {
    /// Bytes in the code.
    const BYTES: usize;

    /// Mask of the low `2k` bits.
    fn mask(k: usize) -> Self;

    /// Reverse complement of a k-mer held in the low `2k` bits.
    fn revcomp(self, k: usize) -> Self;

    /// Number of 2-bit codes that are c or g (1 or 2) in the value.
    fn gc(self) -> u32;

    /// The `BYTES` bytes at `p`, big-endian.
    ///
    /// # Safety
    /// `p` is valid for reads of `BYTES` bytes.
    unsafe fn load_be(p: *const u8) -> Self;

    /// Writes the value as `BYTES` bytes at `p`, big-endian.
    ///
    /// # Safety
    /// `p` is valid for writes of `BYTES` bytes.
    unsafe fn store_be(self, p: *mut u8);

    /// The value's low bits as a `W` (callers pass values that fit).
    fn word<W: Word>(self) -> W;

    /// A `W`'s value as a code.
    fn of_word<W: Word>(w: W) -> Self;

    /// The value as an index (callers pass values that fit).
    #[inline(always)]
    fn index(self) -> usize {
        self.to_u64() as usize
    }

    /// The counts in `counts` of the canonical k-mers `xs` (0 if absent),
    /// through the lookups for this width.
    fn count_many<K: crate::KmerCounts + ?Sized>(counts: &K, xs: &[Self], out: &mut [u16]);

    /// The k-mers of `counts` with codes in `lo..=last` and their counts
    /// ([`Sealed::segment`](crate::profile::Sealed)).
    fn segment<'a, K: crate::profile::Sealed + ?Sized>(counts: &'a K, lo: Self, last: Self, buf: &'a mut crate::profile::SegmentBuf<Self>) -> (&'a [Self], &'a [u16]);
}

impl Code for u64 {
    const BYTES: usize = 8;

    #[inline(always)]
    fn mask(k: usize) -> u64 {
        if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 }
    }

    #[inline(always)]
    fn revcomp(self, k: usize) -> u64 {
        let x = !self;
        let x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
        let x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
        x.swap_bytes() >> (64 - 2 * k)
    }

    #[inline(always)]
    fn gc(self) -> u32 {
        ((self ^ (self >> 1)) & 0x5555_5555_5555_5555).count_ones()
    }

    #[inline(always)]
    unsafe fn load_be(p: *const u8) -> u64 {
        u64::from_be_bytes(unsafe { p.cast::<[u8; 8]>().read_unaligned() })
    }

    #[inline(always)]
    unsafe fn store_be(self, p: *mut u8) {
        unsafe { (p as *mut [u8; 8]).write_unaligned(self.to_be_bytes()) }
    }

    #[inline(always)]
    fn word<W: Word>(self) -> W {
        W::from_u64(self)
    }

    #[inline(always)]
    fn of_word<W: Word>(w: W) -> u64 {
        w.to_u64()
    }

    #[inline]
    fn count_many<K: crate::KmerCounts + ?Sized>(counts: &K, xs: &[u64], out: &mut [u16]) {
        counts.count_many64(xs, out)
    }

    #[inline]
    fn segment<'a, K: crate::profile::Sealed + ?Sized>(counts: &'a K, lo: u64, last: u64, buf: &'a mut crate::profile::SegmentBuf<u64>) -> (&'a [u64], &'a [u16]) {
        counts.segment64(lo, last, buf)
    }
}

impl Code for u128 {
    const BYTES: usize = 16;

    #[inline(always)]
    fn mask(k: usize) -> u128 {
        if k >= 64 { u128::MAX } else { (1u128 << (2 * k)) - 1 }
    }

    #[inline(always)]
    fn revcomp(self, k: usize) -> u128 {
        const M2: u128 = 0x3333_3333_3333_3333_3333_3333_3333_3333;
        const M4: u128 = 0x0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F;
        let x = !self;
        let x = ((x >> 2) & M2) | ((x & M2) << 2);
        let x = ((x >> 4) & M4) | ((x & M4) << 4);
        x.swap_bytes() >> (128 - 2 * k)
    }

    #[inline(always)]
    fn gc(self) -> u32 {
        ((self ^ (self >> 1)) & 0x5555_5555_5555_5555_5555_5555_5555_5555).count_ones()
    }

    #[inline(always)]
    unsafe fn load_be(p: *const u8) -> u128 {
        u128::from_be_bytes(unsafe { p.cast::<[u8; 16]>().read_unaligned() })
    }

    #[inline(always)]
    unsafe fn store_be(self, p: *mut u8) {
        unsafe { (p as *mut [u8; 16]).write_unaligned(self.to_be_bytes()) }
    }

    #[inline(always)]
    fn word<W: Word>(self) -> W {
        W::from_u128(self)
    }

    #[inline(always)]
    fn of_word<W: Word>(w: W) -> u128 {
        w.to_u128()
    }

    #[inline]
    fn count_many<K: crate::KmerCounts + ?Sized>(counts: &K, xs: &[u128], out: &mut [u16]) {
        counts.count_many(xs, out)
    }

    #[inline]
    fn segment<'a, K: crate::profile::Sealed + ?Sized>(counts: &'a K, lo: u128, last: u128, buf: &'a mut crate::profile::SegmentBuf<u128>) -> (&'a [u128], &'a [u16]) {
        counts.segment128(lo, last, buf)
    }
}

/// Evaluates `$body` with `$c` naming the [`Code`] type for k-mers of
/// length `$k`: `u64` for k <= 32, else `u128`.
macro_rules! with_code {
    ($k:expr, $c:ident => $body:expr) => {
        if $k <= 32 {
            #[allow(dead_code)]
            type $c = u64;
            $body
        } else {
            #[allow(dead_code)]
            type $c = u128;
            $body
        }
    };
}
pub(crate) use with_code;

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
/// alphabetical order) in a `u128`. Printed in lower case, as FastK prints
/// k-mers. Tables and counts hold canonical k-mers; lookups such as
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
///
/// // up to 64 bases (FastK's default k is 40)
/// let long: Kmer = "ACGT".repeat(10).parse()?;
/// assert_eq!((long.k(), long.reverse_complement() == long), (40, true));
/// # Ok::<(), mmkt::Error>(())
/// ```
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Kmer {
    bits: u128,
    k: u8,
}

impl Kmer {
    /// The k-mer spelled by `seq` (a/c/g/t in either case; its length is k,
    /// 1 to [`MAX_K`]).
    pub fn from_bytes(seq: &[u8]) -> Result<Kmer> {
        if seq.is_empty() || seq.len() > MAX_K {
            return Err(Error::BadK { k: seq.len(), min: 1, max: MAX_K });
        }
        let mut bits = 0u128;
        for &b in seq {
            let c = ENCODE[b as usize];
            if c > 3 {
                return Err(Error::NotDna(String::from_utf8_lossy(seq).into_owned()));
            }
            bits = (bits << 2) | c as u128;
        }
        Ok(Kmer { bits, k: seq.len() as u8 })
    }

    /// The k-mer whose 2-bit codes are the low `2k` bits of `bits` (k is 1
    /// to [`MAX_K`]).
    pub fn from_bits(bits: u128, k: usize) -> Kmer {
        assert!((1..=MAX_K).contains(&k), "k must be in 1..={MAX_K}");
        Kmer { bits: bits & u128::mask(k), k: k as u8 }
    }

    /// The k-mer of length `k` whose code is `x` (crate code types).
    #[inline]
    pub(crate) fn of_code<C: Code>(x: C, k: usize) -> Kmer {
        Kmer { bits: x.to_u128(), k: k as u8 }
    }

    /// Its code as a `C` (which holds k-mers of its length).
    #[inline]
    pub(crate) fn code<C: Code>(&self) -> C {
        C::from_u128(self.bits)
    }

    /// Its length.
    pub fn k(&self) -> usize {
        self.k as usize
    }

    /// Its 2-bit codes, first base in the highest of the low `2k` bits.
    pub fn bits(&self) -> u128 {
        self.bits
    }

    /// The reverse complement.
    pub fn reverse_complement(&self) -> Kmer {
        Kmer { bits: self.bits.revcomp(self.k()), k: self.k }
    }

    /// The lexicographically smaller of the k-mer and its reverse complement:
    /// the form FastK counts and stores.
    pub fn canonical(&self) -> Kmer {
        let r = self.bits.revcomp(self.k());
        Kmer { bits: self.bits.min(r), k: self.k }
    }

    /// Whether it is its own canonical form.
    pub fn is_canonical(&self) -> bool {
        self.bits <= self.bits.revcomp(self.k())
    }

    /// Number of g and c bases.
    pub fn gc(&self) -> usize {
        self.bits.gc() as usize
    }

    /// Writes the bases (lower case) into `out`, which must hold k bytes.
    pub fn write_bases(&self, out: &mut [u8]) {
        let k = self.k();
        for (i, o) in out[..k].iter_mut().enumerate() {
            *o = DECODE[((self.bits >> (2 * (k - 1 - i))) & 3) as usize];
        }
    }
}

/// Appends the bases (lower case) of the k-mer of length `k` with code `x`
/// to `out`.
#[inline]
pub(crate) fn push_bases<C: Code>(out: &mut Vec<u8>, x: C, k: usize) {
    for i in (0..k).rev() {
        out.push(DECODE[x.digit(2 * i as u32) as usize & 3]);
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
/// touch any other byte are skipped, as FastK does. `C` holds k-mers of
/// length k.
#[inline(always)]
pub(crate) fn for_each_canonical<C: Code>(seq: &[u8], k: usize, mut f: impl FnMut(usize, C)) {
    let m = C::mask(k);
    let shift = 2 * (k as u32 - 1);
    let mut fwd = C::default();
    let mut rev = C::default();
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let c = ENCODE[b as usize] as u64;
        if c > 3 {
            valid = 0;
            continue;
        }
        fwd = ((fwd << 2) | C::from_u64(c)) & m;
        rev = (rev >> 2) | (C::from_u64(3 - c) << shift);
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

    fn lcg_seq(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGTacgtN"[((*seed >> 33) % 9) as usize]
            })
            .collect()
    }

    #[test]
    fn revcomp_all_k() {
        for k in 1..=64 {
            let s: Vec<u8> = (0..k).map(|i| b"ACGTTGCAAC"[i % 10]).collect();
            let x = Kmer::from_bytes(&s).unwrap();
            assert_eq!(x.canonical().to_string(), naive_canonical(&s), "k={k}");
            assert_eq!(x.reverse_complement().reverse_complement(), x);
            if k <= 32 {
                // the 64-bit code agrees with the 128-bit one
                let b = x.bits() as u64;
                assert_eq!(b.revcomp(k) as u128, x.reverse_complement().bits(), "k={k}");
                assert_eq!(u64::mask(k) as u128, u128::mask(k), "k={k}");
            }
        }
        assert!(Kmer::from_bytes(&[b'A'; 65]).is_err());
    }

    #[test]
    fn codes_at_the_boundaries() {
        // the highest and lowest bases of the widest codes
        for k in [31usize, 32, 33, 39, 40, 48, 63, 64] {
            let t: Kmer = "T".repeat(k).parse().unwrap();
            assert_eq!(t.bits(), u128::mask(k), "k={k}");
            assert_eq!(t.reverse_complement().bits(), 0, "k={k}");
            let g: Kmer = format!("G{}", "A".repeat(k - 1)).parse().unwrap();
            assert_eq!(g.bits(), 2u128 << (2 * (k - 1)), "k={k}");
            assert_eq!(g.reverse_complement().to_string(), format!("{}c", "t".repeat(k - 1)), "k={k}");
            assert_eq!(g.gc(), 1);
            let mut v = Vec::new();
            push_bases(&mut v, g.bits(), k);
            assert_eq!(v, g.to_string().as_bytes());
            assert_eq!(Kmer::from_bits(u128::MAX, k), t, "k={k}");
        }
    }

    #[test]
    fn rolling_matches_naive() {
        let mut seed = 5u64;
        let long = lcg_seq(400, &mut seed);
        let seqs: [&[u8]; 2] = [b"ACGTNacgtaGGTTCAxTTTTTTTTTTAGCATCGATCG", &long];
        for seq in seqs {
            for k in [5usize, 6, 7, 8, 31, 32, 33, 40, 63, 64] {
                if seq.len() < k {
                    continue;
                }
                let mut want = Vec::new();
                for p in 0..=seq.len() - k {
                    let w = &seq[p..p + k];
                    if w.iter().all(|&b| ENCODE[b as usize] < 4) {
                        want.push((p, naive_canonical(w)));
                    }
                }
                let mut got = Vec::new();
                for_each_canonical::<u128>(seq, k, |p, c| got.push((p, Kmer::from_bits(c, k).to_string())));
                assert_eq!(got, want, "k={k} u128");
                if k <= 32 {
                    let mut got = Vec::new();
                    for_each_canonical::<u64>(seq, k, |p, c| got.push((p, Kmer::from_bits(c as u128, k).to_string())));
                    assert_eq!(got, want, "k={k} u64");
                }
            }
        }
    }

    #[test]
    fn big_endian_bytes() {
        let x: u128 = 0x0102_0304_0506_0708_090A_0B0C_0D0E_0F10;
        let mut b = [0u8; 16];
        unsafe { x.store_be(b.as_mut_ptr()) };
        assert_eq!(b[0], 1);
        assert_eq!(b[15], 0x10);
        assert_eq!(unsafe { u128::load_be(b.as_ptr()) }, x);
        let y = 0x1122_3344_5566_7788u64;
        unsafe { y.store_be(b.as_mut_ptr()) };
        assert_eq!(unsafe { u64::load_be(b.as_ptr()) }, y);
        assert_eq!((x.word::<u32>(), x.word::<u64>()), (0x0D0E_0F10, 0x090A_0B0C_0D0E_0F10));
        assert_eq!(u128::of_word(7u32), 7);
    }
}
