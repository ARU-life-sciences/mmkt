//! FastK's on-disk table layout, read directly.
//!
//! FastK names outputs from a path `<dir>/<root>`: a table is the stub
//! `<dir>/<root>.ktab` and hidden parts `<dir>/.<root>.ktab.1 .. .T`.
//!
//! - The stub holds `k`, the number of parts, the count cutoff the table
//!   was made with and the number of prefix bytes `ibyte` (four `i32`s),
//!   then a cumulative index of `i64` counts over the `2^(8 ibyte)` first
//!   bytes of the k-mers' 2-bit codes.
//! - Each part holds `k` (`i32`) and its number of entries (`i64`), then the
//!   entries: the k-mer's 2-bit code without its first `ibyte` bytes
//!   (big-endian) and its count (`u16`, little-endian).
//!
//! [`Table`](crate::Table) is the public way in; [`FastkTable`] is the same
//! table with k-mers as raw 2-bit codes (`u64`) and the layout exposed, for
//! the crate's own use.

use std::path::{Path, PathBuf};

pub(crate) mod ktab;

pub use ktab::FastkTable;

/// `path` with extension `.ext` added unless it already ends in it
/// (case-insensitive, as FastK's `Root`).
pub(crate) fn fastk_path(path: &Path, ext: &str) -> PathBuf {
    let (dir, root) = split_name(path, ext);
    dir.join(format!("{root}.{ext}"))
}

/// FastK's `PathTo` and `Root(name, ".ext")`: the directory (`.` if none)
/// and the file name without a trailing `.ext`.
pub(crate) fn split_name(path: &Path, ext: &str) -> (PathBuf, String) {
    let s = path.to_string_lossy();
    let (dir, base) = match s.rfind('/') {
        Some(i) => (PathBuf::from(&s[..i.max(1)]), &s[i + 1..]),
        None => (PathBuf::from("."), &s[..]),
    };
    let suffix = format!(".{ext}");
    let root = if base.len() > suffix.len() && base[base.len() - suffix.len()..].eq_ignore_ascii_case(&suffix) {
        &base[..base.len() - suffix.len()]
    } else {
        base
    };
    (dir, root.to_string())
}

/// FastK's `Root(name, NULL)`: the file name up to its last `.`, or whole.
pub(crate) fn root_name(name: &str, _ext: Option<&str>) -> String {
    let base = name.rsplit('/').next().unwrap_or(name);
    match base.rfind('.') {
        Some(i) => base[..i].to_string(),
        None => base.to_string(),
    }
}

/// Paths of a table's stub and its `parts` hidden part files.
pub(crate) fn ktab_paths(prefix: &Path, parts: usize) -> (PathBuf, Vec<PathBuf>) {
    let (dir, root) = split_name(prefix, "ktab");
    let stub = dir.join(format!("{root}.ktab"));
    let hidden = (1..=parts).map(|p| dir.join(format!(".{root}.ktab.{p}"))).collect();
    (stub, hidden)
}

/// Writes `bytes` to `path` atomically: to a temporary name in the same
/// directory, then renamed over `path`, so readers see the old file or the
/// whole new one, never a partial one.
pub(crate) fn write_atomic(path: &Path, bytes: &[u8]) -> crate::Result<()> {
    write_atomic_parts(path, &[bytes])
}

/// [`write_atomic`] of the concatenation of `parts`, without making it.
pub(crate) fn write_atomic_parts(path: &Path, parts: &[&[u8]]) -> crate::Result<()> {
    use crate::error::IoContext;
    use std::io::Write;
    let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let tmp = path.with_file_name(format!(".{name}.tmp{}", std::process::id()));
    let mut f = std::fs::File::create(&tmp).at(&tmp)?;
    for p in parts {
        f.write_all(p).at(&tmp)?;
    }
    drop(f);
    std::fs::rename(&tmp, path).at(path)
}

/// `xs` as the little-endian bytes FastK's files hold (`int64` indices of
/// values below 2^63): the same memory on a little-endian machine.
pub(crate) fn u64s_le(xs: &[u64]) -> std::borrow::Cow<'_, [u8]> {
    if cfg!(target_endian = "little") {
        // SAFETY: any u64 memory is valid as bytes, and the length is exact.
        std::borrow::Cow::Borrowed(unsafe { std::slice::from_raw_parts(xs.as_ptr() as *const u8, std::mem::size_of_val(xs)) })
    } else {
        std::borrow::Cow::Owned(xs.iter().flat_map(|x| x.to_le_bytes()).collect())
    }
}

/// Before rewriting a multi-file output (table or profiles) whose stub is
/// `stub`: checks its directory exists, then removes the old stub. The stub
/// is written last (atomically), so a stub on disk always means a complete
/// output, even if a run is killed part-way.
pub(crate) fn begin_output(stub: &Path) -> crate::Result<()> {
    check_output_dir(stub)?;
    match std::fs::remove_file(stub) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(crate::Error::io(stub, e)),
        _ => Ok(()),
    }
}

/// Fails if the table stub `stub`, about to be written, is one of the
/// input tables (the same file, through any path): its parts would be
/// truncated while they are read (FastK asks whether to go on; the run
/// then destroys the input).
pub(crate) fn check_not_input(stub: &Path, inputs: &[&ktab::FastkTable]) -> crate::Result<()> {
    use std::os::unix::fs::MetadataExt;
    let Ok(m) = std::fs::metadata(stub) else { return Ok(()) };
    for t in inputs {
        if let Ok(n) = std::fs::metadata(t.path())
            && n.dev() == m.dev()
            && n.ino() == m.ino()
        {
            return Err(crate::Error::Invalid(format!(
                "Output table {} is one of the input tables (it would be overwritten while it is read): choose another name",
                stub.display()
            )));
        }
    }
    Ok(())
}

/// Fails early, with the directory named, if `path`'s directory is missing.
pub(crate) fn check_output_dir(path: &Path) -> crate::Result<()> {
    let dir = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => Path::new("."),
    };
    if dir.is_dir() {
        Ok(())
    } else {
        Err(crate::Error::io(dir, std::io::Error::new(std::io::ErrorKind::NotFound, "output directory does not exist")))
    }
}

/// Removes hidden part files `.<root>.<ext>.N` for every `N > keep`, left
/// over from an earlier run with more parts, and for a table its side file
/// of true counts (`.<root>.ktab.over`), which the new table writes anew if
/// it has one.
pub(crate) fn remove_stale_parts(prefix: &Path, ext: &str, keep: usize) {
    if ext == "ktab" {
        // a table's side file of true counts holds for the table it was
        // written with (crate::over)
        let _ = crate::over::remove_side(prefix);
    }
    let (dir, root) = split_name(prefix, ext);
    let lead = format!(".{root}.{ext}.");
    if let Ok(rd) = std::fs::read_dir(&dir) {
        for e in rd.flatten() {
            let name = e.file_name();
            let name = name.to_string_lossy();
            if let Some(n) = name.strip_prefix(&lead).and_then(|n| n.parse::<usize>().ok()) {
                if n > keep {
                    let _ = std::fs::remove_file(e.path());
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(split_name(Path::new("a/b/x.ktab"), "ktab"), (PathBuf::from("a/b"), "x".into()));
        assert_eq!(split_name(Path::new("x"), "ktab"), (PathBuf::from("."), "x".into()));
        assert_eq!(split_name(Path::new("/x.KTAB"), "ktab"), (PathBuf::from("/"), "x".into()));
        assert_eq!(fastk_path(Path::new("o/x"), "hist"), PathBuf::from("o/x.hist"));
        assert_eq!(root_name("dir/chr1.fa", None), "chr1");
        assert_eq!(root_name("dir/chr1_T1", None), "chr1_T1");
    }
}
