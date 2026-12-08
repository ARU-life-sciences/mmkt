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
        // NORESERVE: a buffer with room for the worst case (as a merge's
        // output) is mostly never touched, so no swap is set aside for it,
        // and the kernel's overcommit guess does not refuse it
        // MAP_POPULATE is Linux's; elsewhere the pages fault in as written
        #[cfg(target_os = "linux")]
        let populate = if populate { libc::MAP_POPULATE } else { 0 };
        #[cfg(not(target_os = "linux"))]
        let populate = {
            let _ = populate;
            0
        };
        let flags = libc::MAP_PRIVATE | libc::MAP_ANONYMOUS | libc::MAP_NORESERVE | populate;
        // SAFETY: a fresh private anonymous mapping; checked for failure.
        let p = unsafe { libc::mmap(std::ptr::null_mut(), bytes, libc::PROT_READ | libc::PROT_WRITE, flags, -1, 0) };
        if p == libc::MAP_FAILED {
            std::alloc::handle_alloc_error(std::alloc::Layout::array::<T>(n).expect("buffer size"));
        }
        #[cfg(target_os = "linux")]
        if bytes >= 4 << 20 && std::env::var_os("MMKT_HUGEPAGES").is_some() {
            // SAFETY: advice only, on memory this buffer owns.
            unsafe { libc::madvise(p, bytes, libc::MADV_HUGEPAGE) };
        }
        MAPPED.fetch_add(bytes, std::sync::atomic::Ordering::Relaxed);
        Buf { ptr: std::ptr::NonNull::new(p as *mut T).expect("mmap"), len: n, mapped: bytes }
    }
}

/// Bytes mapped by live [`Buf`]s (resident or not), for `MMKT_RSS`.
static MAPPED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Where the memory is, for `MMKT_RSS`: resident anonymous and file
/// memory, the heap's bytes in use and free (glibc's `mallinfo2`, all
/// arenas; `mm`: its chunks in mappings of their own), and the [`Buf`]s'
/// mappings, in GiB.
pub(crate) fn mem_parts() -> String {
    let g = |b: f64| b / (1u64 << 30) as f64;
    let st = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let kb = |f: &str| st.lines().find(|l| l.starts_with(f)).and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok()).unwrap_or(0.0) * 1024.0;
    let (used, free, mm) = heap_stats().unwrap_or((0, 0, 0));
    let (used, free, mm) = (used as f64, free as f64, mm as f64);
    format!(
        "anon {:.3} file {:.3} heap-used {:.3} heap-free {:.3} heap-mm {:.3} bufs {:.3}",
        g(kb("RssAnon:")),
        g(kb("RssFile:")),
        g(used),
        g(free),
        g(mm),
        g(MAPPED.load(std::sync::atomic::Ordering::Relaxed) as f64)
    )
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

impl<T: Copy> Buf<T> {
    /// This buffer's mapping as `n` `U`s (plain integers too), its contents
    /// kept, if it is big enough; else it is unmapped. Pages already
    /// written are not faulted in again.
    pub(crate) fn reuse<U: Copy>(self, n: usize) -> Option<Buf<U>> {
        if self.mapped == 0 || n * std::mem::size_of::<U>() > self.mapped {
            return None;
        }
        let b = Buf { ptr: self.ptr.cast(), len: n, mapped: self.mapped };
        std::mem::forget(self);
        Some(b)
    }
}

impl<T: Copy> Drop for Buf<T> {
    fn drop(&mut self) {
        if self.mapped > 0 {
            MAPPED.fetch_sub(self.mapped, std::sync::atomic::Ordering::Relaxed);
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

/// Gives the heap's free memory back to the system. glibc keeps what is
/// freed in its arenas resident, so vectors of a few hundred kB freed in
/// their thousands (a bucket's sorted counts, once they become a hash table
/// or are spilled) would stay part of the process's memory: 2 GB of it when
/// 31-mers of 27 Gb of reads are counted in 12 GB. Cheap when there is
/// little to give back. On macOS, the free pages of every malloc zone
/// (`malloc_zone_pressure_relief`); elsewhere nothing.
pub(crate) fn trim_heap() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    // SAFETY: malloc_trim only releases free pages of the heap
    unsafe {
        libc::malloc_trim(0);
    }
    #[cfg(target_os = "macos")]
    // SAFETY: a null zone is every zone, and a goal of 0 as much as can be
    // given back; only free pages are released
    unsafe {
        malloc_zone_pressure_relief(std::ptr::null_mut(), 0);
    }
}

#[cfg(target_os = "macos")]
unsafe extern "C" {
    /// libSystem's (macOS 10.7 on; not in the libc crate).
    fn malloc_zone_pressure_relief(zone: *mut libc::c_void, goal: libc::size_t) -> libc::size_t;
}

/// Bytes the heap has handed out and not had back (glibc's `mallinfo2`:
/// every arena's chunks in use, and chunks in mappings of their own), where
/// the allocator says.
pub(crate) fn heap_in_use() -> Option<usize> {
    heap_stats().map(|(used, _, mm)| used + mm)
}

/// glibc's `mallinfo2`: the heap's bytes in use and free in its arenas, and
/// in chunks mapped on their own. Looked up when run, not linked, as glibc
/// has it only since 2.33 (2021): a build against an older one still links.
fn heap_stats() -> Option<(usize, usize, usize)> {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        type F = unsafe extern "C" fn() -> libc::mallinfo2;
        static FN: std::sync::OnceLock<Option<F>> = std::sync::OnceLock::new();
        let f = FN.get_or_init(|| {
            // SAFETY: a symbol lookup; if found, it is glibc's mallinfo2,
            // of this signature
            let p = unsafe { libc::dlsym(libc::RTLD_DEFAULT, c"mallinfo2".as_ptr()) };
            (!p.is_null()).then(|| unsafe { std::mem::transmute::<*mut libc::c_void, F>(p) })
        });
        // SAFETY: mallinfo2 only reads the allocator's statistics
        f.map(|f| {
            let m = unsafe { f() };
            (m.uordblks, m.fordblks, m.hblkhd)
        })
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    None
}

/// Bytes of memory this process may still use, if anything says: the least
/// of the free memory (`MemAvailable`), the room left under its control
/// group's limit (cgroup v2 or v1, as containers and Slurm set), and the
/// room left under its resident-memory limit (`ulimit -m`, which LSF sets
/// to a job's `-M`). [`default_memory`](crate::default_memory) is three
/// quarters of it (at most 12 GiB).
///
/// ```
/// if let Some(n) = mmkt::memory_available() {
///     println!("{:.1} GB to spare", n as f64 / 1e9);
/// }
/// ```
pub fn memory_available() -> Option<usize> {
    let mut least: Option<u64> = None;
    let mut take = |v: u64| least = Some(least.map_or(v, |l| l.min(v)));
    if let Ok(s) = std::fs::read_to_string("/proc/meminfo")
        && let Some(kb) = s.lines().find(|l| l.starts_with("MemAvailable:")).and_then(|l| l.split_whitespace().nth(1)?.parse::<u64>().ok())
    {
        take(kb * 1024);
    }
    if let Some(room) = cgroup_room() {
        take(room);
    }
    let mut r = libc::rlimit { rlim_cur: 0, rlim_max: 0 };
    // SAFETY: getrlimit writes the struct it is given.
    if unsafe { libc::getrlimit(libc::RLIMIT_RSS, &mut r) } == 0 && r.rlim_cur != libc::RLIM_INFINITY {
        #[allow(clippy::unnecessary_cast)] // rlim_t is 32 bits on 32-bit Linux
        take((r.rlim_cur as u64).saturating_sub(resident().unwrap_or(0)));
    }
    least.map(|l| l.min(usize::MAX as u64) as usize)
}

/// This process's resident memory (`VmRSS`), in bytes.
fn resident() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let kb: u64 = s.lines().find(|l| l.starts_with("VmRSS:"))?.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024)
}

/// The room left under this process's control-group memory limits.
fn cgroup_room() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let mut least: Option<u64> = None;
    for line in text.lines() {
        let mut f = line.splitn(3, ':');
        let (Some(_), Some(ctrl), Some(path)) = (f.next(), f.next(), f.next()) else { continue };
        let (dir, limit, usage) = if ctrl.is_empty() {
            (format!("/sys/fs/cgroup{path}"), "memory.max", "memory.current")
        } else if ctrl.split(',').any(|c| c == "memory") {
            (format!("/sys/fs/cgroup/memory{path}"), "memory.limit_in_bytes", "memory.usage_in_bytes")
        } else {
            continue;
        };
        let read = |f: &str| std::fs::read_to_string(format!("{dir}/{f}")).ok()?.trim().parse::<u64>().ok();
        // "max", or a huge number, is no limit
        if let Some(l) = read(limit).filter(|&l| l < 1 << 60) {
            let room = l.saturating_sub(read(usage).unwrap_or(0));
            least = Some(least.map_or(room, |m| m.min(room)));
        }
    }
    least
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
