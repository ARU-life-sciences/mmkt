//! Small helpers shared by the modules.

/// `n` with thousands separators, as FastK's `Print_Number(n, 0, ...)`.
pub(crate) fn comma(n: i64) -> String {
    if n < 1000 {
        return n.to_string();
    }
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    let first = s.len() % 3;
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (i + 3 - first) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// C's `printf("%W.Pf", x)`: rounds the exact binary value half to even,
/// which is what Rust's formatter does too.
pub(crate) fn c_fixed(x: f64, width: usize, prec: usize) -> String {
    format!("{x:width$.prec$}")
}

/// A raw pointer that may be shared between threads which write disjoint
/// elements through it.
#[derive(Clone, Copy)]
pub(crate) struct SyncPtr<T>(pub *mut T);
unsafe impl<T> Send for SyncPtr<T> {}
unsafe impl<T> Sync for SyncPtr<T> {}

/// A zeroed buffer of `n` plain integers (`T` must be valid as all-zero
/// bytes) in its own anonymous mapping. For experiments: `MMKT_POPULATE=1`
/// populates its pages in the `mmap` call rather than by page faults (no
/// faster on the farm's nodes, 2026-12), `MMKT_HUGEPAGES` asks for
/// transparent huge pages (2-3x slower there: compaction on fault).
pub(crate) struct Buf<T: Copy> {
    ptr: std::ptr::NonNull<T>,
    len: usize,
    mapped: usize,
}

// SAFETY: Buf owns its memory like a Vec does.
unsafe impl<T: Copy + Send> Send for Buf<T> {}
unsafe impl<T: Copy + Sync> Sync for Buf<T> {}

impl<T: Copy> Buf<T> {
    pub(crate) fn zeroed(n: usize) -> Buf<T> {
        let bytes = n * std::mem::size_of::<T>();
        if bytes == 0 {
            return Buf { ptr: std::ptr::NonNull::dangling(), len: n, mapped: 0 };
        }
        let populate = std::env::var_os("MMKT_POPULATE").is_some_and(|v| v == "1");
        let flags = libc::MAP_PRIVATE | libc::MAP_ANONYMOUS | if populate { libc::MAP_POPULATE } else { 0 };
        // SAFETY: a fresh private anonymous mapping; checked for failure.
        let p = unsafe { libc::mmap(std::ptr::null_mut(), bytes, libc::PROT_READ | libc::PROT_WRITE, flags, -1, 0) };
        if p == libc::MAP_FAILED {
            std::alloc::handle_alloc_error(std::alloc::Layout::array::<T>(n).expect("buffer size"));
        }
        if bytes >= 4 << 20 && std::env::var_os("MMKT_HUGEPAGES").is_some() {
            // SAFETY: advice only, on memory this buffer owns.
            unsafe { libc::madvise(p, bytes, libc::MADV_HUGEPAGE) };
        }
        Buf { ptr: std::ptr::NonNull::new(p as *mut T).expect("mmap"), len: n, mapped: bytes }
    }
}

impl<T: Copy> Buf<T> {
    /// Returns the pages wholly inside each of `ranges` (element indices)
    /// to the system, on all threads; those elements read as zero after.
    /// For memory that is written and then no longer needed, such as the
    /// space a sort leaves between buckets.
    pub(crate) fn release(&mut self, ranges: &[std::ops::Range<usize>]) {
        use rayon::prelude::*;
        if self.mapped == 0 {
            return;
        }
        // SAFETY: sysconf has no preconditions.
        let page = unsafe { libc::sysconf(libc::_SC_PAGESIZE) }.max(4096) as usize;
        let (base, sz, len) = (self.ptr.as_ptr() as usize, std::mem::size_of::<T>(), self.len);
        ranges.par_iter().with_min_len(64).for_each(|r| {
            let (s, e) = (r.start.min(len), r.end.min(len));
            let a = (base + s * sz).next_multiple_of(page);
            let b = (base + e * sz) / page * page;
            if b > a {
                // SAFETY: whole pages inside this mapping, which `&mut self`
                // holds; advice that only zeroes them.
                unsafe { libc::madvise(a as *mut libc::c_void, b - a, libc::MADV_DONTNEED) };
            }
        });
    }
}

impl<T: Copy> Drop for Buf<T> {
    fn drop(&mut self) {
        if self.mapped > 0 {
            // SAFETY: unmaps exactly the mapping made in `zeroed`.
            unsafe { libc::munmap(self.ptr.as_ptr() as *mut libc::c_void, self.mapped) };
        }
    }
}

impl<T: Copy> std::ops::Deref for Buf<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        // SAFETY: len elements of zero-initialised, owned memory.
        unsafe { std::slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }
}

impl<T: Copy> std::ops::DerefMut for Buf<T> {
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: as in deref, and &mut self is unique.
        unsafe { std::slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }
}

impl<T: Copy> Clone for Buf<T> {
    fn clone(&self) -> Buf<T> {
        let mut b = Buf::zeroed(self.len);
        b.copy_from_slice(self);
        b
    }
}

/// Hints the CPU to load the cache line at `p` (any address; never faults).
#[inline(always)]
pub(crate) fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetch is a hint and does not dereference.
    unsafe {
        std::arch::x86_64::_mm_prefetch(p as *const i8, std::arch::x86_64::_MM_HINT_T0)
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

/// Number of threads to use when none is given: `$LSB_DJOB_NUMPROC` under
/// LSF (the cores the job was given), else the machine's available
/// parallelism. Everywhere a thread count is asked for, 0 means this.
///
/// ```
/// assert!(mmkt::default_threads() >= 1);
/// ```
pub fn default_threads() -> usize {
    std::env::var("LSB_DJOB_NUMPROC")
        .ok()
        .and_then(|s| s.parse().ok())
        .filter(|&n: &usize| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(4, |n| n.get()))
}

/// `threads`, or [`default_threads`] if it is 0 (the crate's convention).
pub(crate) fn threads_or_default(threads: usize) -> usize {
    if threads == 0 { default_threads() } else { threads }
}

/// Runs `f` on a new rayon pool of `threads` threads (0 = all available),
/// so that what the library does in parallel never depends on the
/// caller's pool.
pub(crate) fn with_threads<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> crate::Result<R> {
    Ok(pool(threads)?.install(f))
}

/// A rayon pool of `threads` threads (0 = all available).
pub(crate) fn pool(threads: usize) -> crate::Result<rayon::ThreadPool> {
    let n = threads_or_default(threads);
    rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build()
        .map_err(|e| crate::Error::Invalid(format!("cannot start {n} threads: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bufs() {
        let mut b: Buf<u64> = Buf::zeroed(1 << 20);
        assert!(b.iter().all(|&x| x == 0));
        b[12345] = 7;
        let c = b.clone();
        assert_eq!(c[12345], 7);
        let e: Buf<u16> = Buf::zeroed(0);
        assert!(e.is_empty());
    }

    #[test]
    fn commas() {
        assert_eq!(comma(0), "0");
        assert_eq!(comma(999), "999");
        assert_eq!(comma(1000), "1,000");
        assert_eq!(comma(35190351), "35,190,351");
        assert_eq!(comma(1234567890), "1,234,567,890");
    }

    #[test]
    fn c_rounding() {
        // glibc printf("%5.1f") gives these
        assert_eq!(c_fixed(0.25, 5, 1), "  0.2");
        assert_eq!(c_fixed(0.35, 5, 1), "  0.3");
        assert_eq!(c_fixed(99.95, 5, 1), "100.0");
        assert_eq!(c_fixed(12.345, 5, 1), " 12.3");
    }
}
