//! Progress lines and details for the run log of a program using mmkt:
//! mm-io's `mmio::log`, with the "cli" feature. As mm-io's convention
//! has it, library code only adds to progress lines and details; it prints
//! nothing unless the program turned logging on (`mmio::log::init`), and
//! without the feature these do nothing at all.

/// What a progress line counts.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Unit {
    /// Bytes: `4.7 of 12.4 GB · 52 MB/s`.
    Bytes,
}

/// A progress line: the work done so far, added from any thread, once per
/// chunk of work (a batch of reads, a group of bins), never per record.
/// Clones add to the same line.
#[derive(Clone)]
pub(crate) struct Progress {
    #[cfg(feature = "cli")]
    p: mmio::log::Progress,
}

#[cfg(feature = "cli")]
impl Progress {
    /// `label` and the work to do, if known.
    pub(crate) fn new(label: &str, total: Option<u64>, unit: Unit) -> Progress {
        let unit = match unit {
            Unit::Bytes => mmio::log::Unit::Bytes,
        };
        Progress { p: mmio::log::progress(label, total, unit) }
    }

    #[inline]
    pub(crate) fn add(&self, n: u64) {
        self.p.add(n);
    }

    /// Ends it (`LABEL done: …` at the verbose level and in the run log file).
    pub(crate) fn finish(self) {
        self.p.finish();
    }

    /// mmft's options to open an input on `threads` threads, adding the
    /// bytes read from the file (compressed bytes, for compressed input) to
    /// this line, each byte once however mmft reads it.
    pub(crate) fn opener(&self, threads: usize) -> mmft::OpenOptions {
        let mut o = mmft::OpenOptions::new();
        o.threads(threads);
        let p = self.p.clone();
        o.progress(move |n| p.add(n));
        o
    }

    /// The count so far.
    #[cfg(test)]
    pub(crate) fn done(&self) -> u64 {
        self.p.done()
    }
}

#[cfg(not(feature = "cli"))]
impl Progress {
    pub(crate) fn new(_label: &str, _total: Option<u64>, _unit: Unit) -> Progress {
        Progress {}
    }

    #[inline]
    pub(crate) fn add(&self, _n: u64) {}

    pub(crate) fn finish(self) {}

    pub(crate) fn opener(&self, threads: usize) -> mmft::OpenOptions {
        let mut o = mmft::OpenOptions::new();
        o.threads(threads);
        o
    }
}

/// A detail (`-v`): `mmkt [0:01:02] MESSAGE`, with `format!` arguments,
/// which are not formatted unless the line goes somewhere.
macro_rules! detail {
    ($($arg:tt)+) => {{
        #[cfg(feature = "cli")]
        mmio::log::detail!($($arg)+);
        #[cfg(not(feature = "cli"))]
        {
            let _ = ::core::format_args!($($arg)+);
        }
    }};
}
pub(crate) use detail;

/// A warning: `mmkt [0:01:02] warning: MESSAGE`, with `format!` arguments,
/// which are not formatted unless the line goes somewhere.
macro_rules! warning {
    ($($arg:tt)+) => {{
        #[cfg(feature = "cli")]
        mmio::log::warn!($($arg)+);
        #[cfg(not(feature = "cli"))]
        {
            let _ = ::core::format_args!($($arg)+);
        }
    }};
}
pub(crate) use warning;
