//! Progress lines and details for the run log of a program using mmkt:
//! mm-io's `mmio::log`, with the "cli" feature. As mm-io's convention
//! has it, library code only adds to progress lines and details; it prints
//! nothing unless the program turned logging on (`mmio::log::init`), and
//! without the feature these do nothing at all.

/// What a progress line counts.
#[derive(Clone, Copy, Debug)]
#[cfg_attr(not(feature = "cli"), allow(dead_code))]
pub(crate) enum Unit {
    /// Bytes: `4.7 of 12.4 GB · 52 MB/s`.
    Bytes,
    /// Things named by the noun: `1.21 G bases · 52 M bases/s`.
    Count(&'static str),
}

/// A progress line: the work done so far, added from any thread, once per
/// chunk of work (a batch of reads, a group of bins), never per record.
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
            Unit::Count(noun) => mmio::log::Unit::Count(noun),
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
}

#[cfg(not(feature = "cli"))]
impl Progress {
    pub(crate) fn new(_label: &str, _total: Option<u64>, _unit: Unit) -> Progress {
        Progress {}
    }

    #[inline]
    pub(crate) fn add(&self, _n: u64) {}

    pub(crate) fn finish(self) {}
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
