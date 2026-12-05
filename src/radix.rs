//! In-cache MSD radix sort for the k-mers of one bucket, stored as `u32`,
//! `u64` or `u128` words (see [`Word`]).
//!
//! This is the counter's internal sort, public only so that benchmarks
//! (`examples/sortbench.rs`) can time it; it is not needed to use mmkt.
//!
//! ```
//! use mmkt::radix::msd_sort;
//! let mut keys: Vec<u64> = vec![0x2f, 0x01, 0x3a, 0x10, 0x01];
//! let mut tmp = vec![0u64; keys.len()];
//! msd_sort(&mut keys, &mut tmp, 6); // keys differ in their low 6 bits
//! assert_eq!(keys, [0x01, 0x01, 0x10, 0x2f, 0x3a]);
//! ```
//!
//! The keys of a bucket share their high bits, so only the low `bits` bits
//! are sorted. Each level splits at most 256 ways (few enough destinations
//! to stay within the TLB and L1), recursing until groups hold a few keys,
//! which insertion sort finishes. K-mer buckets are nearly uniform and
//! nearly unique, so this costs a few passes per key.

/// A word that holds a k-mer, or the part of it below its bucket bits:
/// `u32`, `u64` or `u128` (k-mers of 33 to 64 bases take 66 to 128 bits).
pub trait Word:
    Copy
    + Default
    + Ord
    + std::hash::Hash
    + Send
    + Sync
    + std::fmt::Debug
    + std::ops::Shl<u32, Output = Self>
    + std::ops::Shr<u32, Output = Self>
    + std::ops::BitAnd<Output = Self>
    + std::ops::BitOr<Output = Self>
    + std::ops::BitXor<Output = Self>
    + std::ops::Not<Output = Self>
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + 'static
{
    /// Bits in the word.
    const BITS: u32;
    /// The low bits of `x` (callers pass values that fit).
    fn from_u64(x: u64) -> Self;
    /// The low 64 bits of the value, zero-extended.
    fn to_u64(self) -> u64;
    /// The low bits of `x` (callers pass values that fit).
    fn from_u128(x: u128) -> Self;
    /// The value, zero-extended.
    fn to_u128(self) -> u128;
    /// The value shifted down by `shift` bits, as its low 64 bits: a radix
    /// digit before masking. `shift` is below 64, or below 128 for `u128`.
    fn digit(self, shift: u32) -> u64;
    /// 64 bits that depend on every bit of the value, for hash tables (the
    /// value itself where it fits).
    fn hash64(self) -> u64;
}

impl Word for u32 {
    const BITS: u32 = 32;
    #[inline(always)]
    fn from_u64(x: u64) -> u32 {
        x as u32
    }
    #[inline(always)]
    fn to_u64(self) -> u64 {
        self as u64
    }
    #[inline(always)]
    fn from_u128(x: u128) -> u32 {
        x as u32
    }
    #[inline(always)]
    fn to_u128(self) -> u128 {
        self as u128
    }
    #[inline(always)]
    fn digit(self, shift: u32) -> u64 {
        (self as u64) >> shift
    }
    #[inline(always)]
    fn hash64(self) -> u64 {
        self as u64
    }
}

impl Word for u64 {
    const BITS: u32 = 64;
    #[inline(always)]
    fn from_u64(x: u64) -> u64 {
        x
    }
    #[inline(always)]
    fn to_u64(self) -> u64 {
        self
    }
    #[inline(always)]
    fn from_u128(x: u128) -> u64 {
        x as u64
    }
    #[inline(always)]
    fn to_u128(self) -> u128 {
        self as u128
    }
    #[inline(always)]
    fn digit(self, shift: u32) -> u64 {
        self >> shift
    }
    #[inline(always)]
    fn hash64(self) -> u64 {
        self
    }
}

impl Word for u128 {
    const BITS: u32 = 128;
    #[inline(always)]
    fn from_u64(x: u64) -> u128 {
        x as u128
    }
    #[inline(always)]
    fn to_u64(self) -> u64 {
        self as u64
    }
    #[inline(always)]
    fn from_u128(x: u128) -> u128 {
        x
    }
    #[inline(always)]
    fn to_u128(self) -> u128 {
        self
    }
    #[inline(always)]
    fn digit(self, shift: u32) -> u64 {
        (self >> shift) as u64
    }
    #[inline(always)]
    fn hash64(self) -> u64 {
        // the high half folded in by a multiply, so that k-mers differing
        // only there still spread over a table
        (self as u64) ^ ((self >> 64) as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F)
    }
}

/// A word with its low `bits` bits set (every bit for `bits` >= its width).
#[inline(always)]
pub(crate) fn low<W: Word>(bits: u32) -> W {
    if bits >= W::BITS { !W::default() } else { !(!W::default() << bits) }
}

/// Sorts `data` in place by its low `bits` bits; `tmp` (at least as long)
/// is scratch.
pub fn msd_sort<W: Word>(data: &mut [W], tmp: &mut [W], bits: u32) {
    let n = data.len();
    debug_assert!(tmp.len() >= n);
    if n <= 32 {
        insertion_sort(data);
        return;
    }
    if bits == 0 {
        return; // all equal
    }
    let lg = 64 - (n as u64).leading_zeros();
    let d = lg.saturating_sub(2).clamp(1, 8).min(bits);
    let shift = bits - d;
    let radix = 1usize << d;
    let dmask = (radix - 1) as u64;

    let mut cnt = [0usize; 257];
    for &x in data.iter() {
        cnt[(x.digit(shift) & dmask) as usize + 1] += 1;
    }
    // All keys in one group: go straight to the next digit.
    let g = (data[0].digit(shift) & dmask) as usize;
    if cnt[g + 1] == n {
        msd_sort(data, tmp, shift);
        return;
    }
    for i in 1..=radix {
        cnt[i] += cnt[i - 1];
    }
    let mut pos = [0usize; 256];
    pos[..radix].copy_from_slice(&cnt[..radix]);
    let tmp = &mut tmp[..n];
    // SAFETY: positions come from a histogram of these keys; each lands
    // in 0..n exactly once.
    unsafe {
        let tp = tmp.as_mut_ptr();
        for &x in data.iter() {
            let p = pos.get_unchecked_mut((x.digit(shift) & dmask) as usize);
            *tp.add(*p) = x;
            *p += 1;
        }
    }
    data.copy_from_slice(tmp);
    if shift == 0 {
        return;
    }
    for i in 0..radix {
        let (a, b) = (cnt[i], cnt[i + 1]);
        if b - a > 32 {
            msd_sort(&mut data[a..b], &mut tmp[a..b], shift);
        } else if b - a > 1 {
            insertion_sort(&mut data[a..b]);
        }
    }
}

/// Largest input [`leaf_sort`] takes (its counters are `u16`).
pub const LEAF_MAX: usize = 8192;

/// Sorts `src` (at most [`LEAF_MAX`] keys, equal above their low `bits`
/// bits) into `dst` with one counting pass of about one slot per key, then
/// one insertion-sort pass over the result (keys are out of order only
/// within a slot, so this is about one comparison per key).
pub fn leaf_sort<W: Word>(src: &[W], dst: &mut [W], bits: u32) {
    let n = src.len();
    debug_assert!(n <= LEAF_MAX && dst.len() == n);
    if n <= 24 || bits == 0 {
        dst.copy_from_slice(src);
        if bits > 0 {
            insertion_sort(dst);
        }
        return;
    }
    let lg = 64 - (n as u64).leading_zeros();
    let d = lg.min(bits).min(13);
    let shift = bits - d;
    let radix = 1usize << d;
    let dmask = (radix - 1) as u64;
    // only the `radix` counters in use are zeroed
    let mut store = std::mem::MaybeUninit::<[u16; 1 << 13]>::uninit();
    // SAFETY: radix <= 2^13 u16s of the store, initialised by fill.
    let pos = unsafe { std::slice::from_raw_parts_mut(store.as_mut_ptr() as *mut u16, radix) };
    pos.fill(0);
    for &x in src {
        // SAFETY: the digit is < radix.
        unsafe { *pos.get_unchecked_mut((x.digit(shift) & dmask) as usize) += 1 };
    }
    // exclusive prefix sums, the running total in a register, and the
    // fullest slot
    let mut acc = 0u16;
    let mut most = 0u16;
    for p in pos.iter_mut() {
        let c = *p;
        most = most.max(c);
        *p = acc;
        acc += c;
    }
    // SAFETY: positions come from a histogram of these keys.
    unsafe {
        let dp = dst.as_mut_ptr();
        for &x in src {
            let p = pos.get_unchecked_mut((x.digit(shift) & dmask) as usize);
            *dp.add(*p as usize) = x;
            *p += 1;
        }
    }
    if shift == 0 {
        return;
    }
    if most as usize <= LEAF_SLOT_MAX {
        insertion_sort(dst);
        return;
    }
    // Keys sharing their top bits crowd a slot (repeat copies that differ
    // only near their end, many copies of a few k-mers): sort each slot's
    // keys on their own, so that a crowded slot costs n log n rather than
    // n^2 (a third off the sort of a plant assembly). `pos` now holds the
    // slots' ends.
    let mut a = 0usize;
    for &e in pos.iter() {
        let e = e as usize;
        match e - a {
            0 | 1 => {}
            m if m <= LEAF_SLOT_MAX => insertion_sort(&mut dst[a..e]),
            _ => dst[a..e].sort_unstable(),
        }
        a = e;
    }
}

/// The most keys of a [`leaf_sort`] slot that one insertion-sort pass over
/// all of them still finishes cheaply.
const LEAF_SLOT_MAX: usize = 16;


/// Splits `src` 2^d ways by the top `d` of its low `bits` bits into `dst`,
/// returning the group boundaries (`d <= 12`).
pub fn split_into<W: Word>(src: &[W], dst: &mut [W], bits: u32, d: u32) -> Vec<usize> {
    let shift = bits - d;
    let radix = 1usize << d;
    let dmask = (radix - 1) as u64;
    let mut cnt = vec![0usize; radix + 1];
    for &x in src {
        cnt[(x.digit(shift) & dmask) as usize + 1] += 1;
    }
    for i in 1..=radix {
        cnt[i] += cnt[i - 1];
    }
    let mut pos = cnt[..radix].to_vec();
    // SAFETY: positions come from a histogram of these keys.
    unsafe {
        let dp = dst.as_mut_ptr();
        for &x in src {
            let p = pos.get_unchecked_mut((x.digit(shift) & dmask) as usize);
            *dp.add(*p) = x;
            *p += 1;
        }
    }
    cnt
}

#[inline]
fn insertion_sort<W: Word>(a: &mut [W]) {
    for i in 1..a.len() {
        let x = a[i];
        let mut j = i;
        while j > 0 && a[j - 1] > x {
            a[j] = a[j - 1];
            j -= 1;
        }
        a[j] = x;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 11
    }

    #[test]
    fn sorts_like_std() {
        let mut seed = 7;
        for &(n, bits) in &[(0, 20), (5, 20), (33, 6), (100, 34), (5000, 34), (70000, 46), (3000, 9), (4000, 1), (300, 0)] {
            for dup in [false, true] {
                let high = 0xABu64 << 50;
                let mask = if bits == 0 { 0 } else { (1u64 << bits) - 1 };
                let mut v: Vec<u64> = (0..n).map(|_| high | (lcg(&mut seed) & mask)).collect();
                if dup {
                    for i in (0..v.len()).step_by(3) {
                        v[i] = v[i / 2];
                    }
                }
                let mut w = v.clone();
                w.sort_unstable();
                let mut tmp = vec![0u64; n];
                msd_sort(&mut v, &mut tmp, bits);
                assert_eq!(v, w, "n={n} bits={bits} dup={dup}");
            }
        }
    }

    #[test]
    fn leaf_sorts() {
        let mut seed = 3;
        for &(n, bits) in &[(0usize, 10u32), (20, 30), (25, 30), (720, 30), (8192, 40), (3000, 5), (500, 0)] {
            let mask = if bits == 0 { 0 } else { (1u64 << bits) - 1 };
            let mut v: Vec<u64> = (0..n).map(|_| (9 << 50) | (lcg(&mut seed) & mask)).collect();
            for i in (0..v.len()).step_by(4) {
                v[i] = v[i / 3];
            }
            let mut w = v.clone();
            w.sort_unstable();
            let mut out = vec![0u64; n];
            leaf_sort(&v, &mut out, bits);
            assert_eq!(out, w, "n={n} bits={bits}");
        }
    }

    #[test]
    fn sorts_u32_words() {
        let mut seed = 5;
        for &(n, bits) in &[(0usize, 20u32), (30, 32), (700, 32), (8192, 32), (70000, 30), (5000, 3)] {
            let mask = (1u64 << bits) - 1;
            let mut v: Vec<u32> = (0..n).map(|_| (lcg(&mut seed) & mask) as u32).collect();
            for i in (0..v.len()).step_by(5) {
                v[i] = v[i / 2];
            }
            let mut w = v.clone();
            w.sort_unstable();
            let mut out = vec![0u32; n];
            if n <= LEAF_MAX {
                leaf_sort(&v, &mut out, bits);
                assert_eq!(out, w, "leaf n={n} bits={bits}");
            }
            msd_sort(&mut v, &mut out, bits);
            assert_eq!(v, w, "msd n={n} bits={bits}");
        }
    }

    #[test]
    fn sorts_u128_words() {
        // keys of up to 128 bits whose digits lie above, across and below
        // bit 64 (k-mers of 33 to 64 bases below their bucket bits)
        let mut seed = 13;
        for &(n, bits) in &[(0usize, 70u32), (30, 128), (700, 66), (8192, 118), (70000, 100), (5000, 124), (3000, 65), (2000, 9)] {
            let mask = if bits == 128 { u128::MAX } else { (1u128 << bits) - 1 };
            let mut v: Vec<u128> = (0..n).map(|_| (((lcg(&mut seed) as u128) << 75) ^ ((lcg(&mut seed) as u128) << 30) ^ lcg(&mut seed) as u128) & mask).collect();
            for i in (0..v.len()).step_by(5) {
                v[i] = v[i / 2];
            }
            // some keys equal in their high 64 bits, differing below
            for i in (1..v.len()).step_by(7) {
                v[i] = (v[i - 1] & !0xFFFF_FFFFu128) | (lcg(&mut seed) as u128 & 0xFFFF_FFFF & mask);
            }
            let mut w = v.clone();
            w.sort_unstable();
            let mut out = vec![0u128; n];
            if n <= LEAF_MAX {
                leaf_sort(&v, &mut out, bits);
                assert_eq!(out, w, "leaf n={n} bits={bits}");
            }
            msd_sort(&mut v, &mut out, bits);
            assert_eq!(v, w, "msd n={n} bits={bits}");
        }
    }

    #[test]
    fn u128_word_digits() {
        let x: u128 = (0xABCDu128 << 100) | (0x1234u128 << 60) | 0x77;
        assert_eq!(x.digit(100) & 0xFFFF, 0xABCD);
        assert_eq!(x.digit(60) & 0xFFFF, 0x1234);
        assert_eq!(x.digit(0) & 0xFF, 0x77);
        assert_eq!(<u128 as Word>::from_u64(5).to_u128(), 5);
        assert_ne!(x.hash64(), (x ^ (1u128 << 90)).hash64());
        assert_eq!(7u64.hash64(), 7);
    }

    #[test]
    fn crowded_leaf_slots() {
        // keys sharing their top bits (one slot), as repeat copies give
        let mut seed = 11;
        for &(n, crowd) in &[(600usize, 300usize), (8192, 8000), (2000, 17), (5000, 2500)] {
            let mut v: Vec<u64> = (0..n).map(|_| lcg(&mut seed) & ((1u64 << 40) - 1)).collect();
            for x in v.iter_mut().take(crowd) {
                *x = (0x5A5u64 << 28) | (lcg(&mut seed) & 0xFFF_FFFF);
            }
            let mut w = v.clone();
            w.sort_unstable();
            let mut out = vec![0u64; n];
            leaf_sort(&v, &mut out, 40);
            assert_eq!(out, w, "n={n} crowd={crowd}");
        }
    }

    #[test]
    fn clustered_keys() {
        // many distinct keys sharing high bits (low-complexity sequence)
        let mut v: Vec<u64> = (0..20000u64).map(|i| (i * 7919) % 5000).collect();
        let mut w = v.clone();
        w.sort_unstable();
        let mut tmp = vec![0u64; v.len()];
        msd_sort(&mut v, &mut tmp, 40);
        assert_eq!(v, w);
    }
}
